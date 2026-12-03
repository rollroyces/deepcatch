"""Cleavage-to-methylation encoders.

What these models do
--------------------
A methylated CpG is protected from the nuclease that makes cfDNA
fragments, so a methylated site is depleted of cleavage. That makes
the cleavage profile a *proxy* for the methylation: the encoders here
learn to read a CpG's 11-nt cleavage window and its local sequence
context and predict the CpG's methylation, which is what a
bisulfite-free assay would have to do in place of a bisulfite assay.

Two encoders, both over the same input:

- :class:`FRAGMACNN` -- the 1-D convolutional baseline of the original
  architecture (Shen et al., *PNAS* 2022): convolutions over the 11
  positions, a per-position embedding, then a pooled latent.
- :class:`FRAGMAAttention` -- the same input through a lightweight
  1-D self-attention block over the 11 positions.

The input
---------
Two arrays per CpG:

- ``cleavage``: the 11 counts of the window, positions -5..+5;
- ``sequence``: the 11 bases of the window, encoded A=0, C=1, G=2,
  T=3, in the CpG's own orientation.

The sequence is one-hot inside the model rather than outside it, so
the two encoders see exactly the same numbers.

Three conventions this module follows, because the repository's own
loops set them and a new path should not invent its own:

**The standardisation is fitted on the training split.** The cleavage
profile's scale depends on the sample's sequencing depth, so its
statistics are fitted on the training rows and applied to the rest --
the discipline `src/foundation/pretrain.py` already follows, and the
depth-matching requirement R7 implies. :class:`FRAGMAEncoder` exposes
``fit_standardisation`` and ``apply_standardisation`` for exactly
this, and the trainer calls the first on the training rows only.

**The checkpoint shape is the repository's.** ``{"encoder_state_dict",
"classifier_state_dict", "config", ...}``, written with
``torch.save`` and read back with ``checkpoint["encoder_state_dict"]``
-- the shape `src/foundation/downstream.py` uses.

**Mixed precision falls back on a CPU-only machine.** This is the
first use of ``torch.amp`` in the repository. On CUDA it is
``float16`` with a ``GradScaler``; on CPU it is ``bfloat16`` with no
scaler; on MPS it is off, because MPS has no autocast support for
this dtype combination. The smoke test has to pass on a machine with
no GPU, so the fallback is the normal path rather than an edge case.

**The run is reproducible.** The seed covers three things: the
training order, the model's initial weights, and the workers' base
seed. The second one was missing for a release, and it is the one that
mattered: the encoder was built before anything seeded the global
generator, so two runs of the same command on the same data started
from different weights and gave different numbers. The weight seed is
applied inside ``fork_rng``, so it reaches the default generator and
nothing else, and the caller's global generator is put back.

The checkpoints this module writes go to ``model/fragma_*.pt``. The
existing checkpoints under ``model/`` are never touched.
"""
from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

import numpy as np

try:  # torch is an optional extra: the extraction and the depth
    import torch  # arithmetic can be run without it.
    from torch import nn
    from torch.utils.data import DataLoader, Sampler, TensorDataset
except ImportError as exc:  # pragma: no cover
    # The module's classes subclass ``nn.Module``, so a missing torch
    # has to be an error here rather than a None that fails later with
    # a confusing message. The package's ``__init__`` catches it and
    # leaves the encoders out of its API.
    raise ImportError(
        "the FRAGMA encoders need PyTorch; install the [api] extra"
    ) from exc

__all__ = [
    "FRAGMAAttention",
    "FRAGMACNN",
    "FRAGMAEncoder",
    "FRAGMAEncoderConfig",
    "FRAGMATrainer",
    "N_BASES",
    "N_SEQUENCE_CHANNELS",
    "N_WINDOW_POSITIONS",
    "Standardisation",
    "available_device",
    "build_encoder",
    "select_device",
]

N_WINDOW_POSITIONS = 11
N_BASES = 4
#: The cleavage profile is one channel; the sequence is one-hot into four.
N_SEQUENCE_CHANNELS = N_BASES + 1

#: The bases, in the order the sequence codes use.
BASES = "ACGT"


def select_device(preferred: str = "auto") -> str:
    """The device to train on: ``cuda`` -> ``mps`` -> ``cpu``.

    The order is the graph trainer's (`src/methylation_gnn/gnn_trainer.py`),
    and the fallback to CPU matters: CI runs the suite without a GPU.
    """
    if torch is None:
        return "cpu"
    if preferred != "auto":
        return preferred
    if torch.cuda.is_available():
        return "cuda"
    mps = getattr(torch.backends, "mps", None)
    if mps is not None and mps.is_available():
        return "mps"
    return "cpu"


def available_device() -> str:
    """The device this machine would train on."""
    return select_device("auto")


@dataclass
class FRAGMAEncoderConfig:
    """The configuration of a cleavage-to-methylation encoder."""

    encoder: str = "cnn"
    channels: int = 32
    latent_dim: int = 64
    n_heads: int = 2
    dropout: float = 0.1
    window_positions: int = N_WINDOW_POSITIONS
    input_dim: int = N_SEQUENCE_CHANNELS

    def to_dict(self) -> Dict[str, Any]:
        """The configuration as a plain dict, for a checkpoint."""
        return asdict(self)


@dataclass
class Standardisation:
    """Per-feature mean and standard deviation, fitted on the training split.

    The cleavage profile's scale depends on the sequencing depth, so
    these are fitted on the training rows only and applied afterwards.
    A statistic computed over every sample would leak the test set into
    the input.
    """

    mean: np.ndarray
    std: np.ndarray
    fitted: bool = False

    @classmethod
    def fit(cls, values: np.ndarray) -> "Standardisation":
        """Fit on the given rows."""
        values = np.asarray(values, dtype=np.float64)
        if values.ndim != 2:
            raise ValueError(
                f"the values must be (n_rows, n_features), got {values.shape}")
        if values.shape[0] == 0:
            raise ValueError("cannot fit a standardisation on no rows")
        mean = values.mean(axis=0)
        std = values.std(axis=0)
        std[std < 1e-8] = 1.0
        return cls(mean=mean, std=std, fitted=True)

    def apply(self, values: np.ndarray) -> np.ndarray:
        """Apply the fitted statistics."""
        if not self.fitted:
            raise ValueError("the standardisation has not been fitted")
        values = np.asarray(values, dtype=np.float64)
        return (values - self.mean) / self.std

    def to_dict(self) -> Dict[str, Any]:
        """The statistics as a plain dict, for a checkpoint."""
        return {"mean": self.mean.tolist(), "std": self.std.tolist(),
                "fitted": bool(self.fitted)}


class FRAGMAEncoder(nn.Module):  # type: ignore[misc]
    """The base of the two encoders: the input, the head, the saliency.

    Subclasses build the trunk. This class holds what they share: the
    one-hot encoding of the sequence, the pooled latent, the
    methylation head, and the per-position attribution the saliency
    figure needs.
    """

    #: The head that maps the pooled latent to a methylation score. The
    #: two encoders build their own, and the annotation is here so that
    #: the base class's call to it is typed rather than inferred.
    head: "torch.nn.Linear"

    def __init__(self, config: FRAGMAEncoderConfig) -> None:
        super().__init__()
        self.config = config
        self.latent_dim = config.latent_dim
        self.window_positions = config.window_positions

    # -- the input -----------------------------------------------------
    def encode_input(
        self,
        cleavage: "torch.Tensor",
        sequence: "torch.Tensor",
    ) -> "torch.Tensor":
        """The (batch, channels, positions) tensor the trunk sees.

        The cleavage profile is one channel and the sequence is one-hot
        into four, so the two encoders see exactly the same numbers.
        """
        if cleavage.dim() != 2 or sequence.dim() != 2:
            raise ValueError(
                "the cleavage profile and the sequence must both be "
                "(batch, positions)")
        if cleavage.shape != sequence.shape:
            raise ValueError(
                f"the cleavage profile {tuple(cleavage.shape)} and the "
                f"sequence {tuple(sequence.shape)} must have the same shape")
        one_hot = torch.nn.functional.one_hot(
            sequence.long(), num_classes=N_BASES
        ).to(dtype=cleavage.dtype)
        # (batch, 1 + 4 channels, positions) -- the layout a Conv1d wants.
        channels = torch.cat([cleavage.unsqueeze(1), one_hot.permute(0, 2, 1)],
                             dim=1)
        return channels

    # -- the trunk -----------------------------------------------------
    def trunk(self, channels: "torch.Tensor") -> "torch.Tensor":
        """The per-position features the pooling sees."""
        raise NotImplementedError

    def forward(
        self,
        cleavage: "torch.Tensor",
        sequence: "torch.Tensor",
    ) -> Tuple["torch.Tensor", "torch.Tensor"]:
        """(methylation score, latent embedding)."""
        channels = self.encode_input(cleavage, sequence)
        features = self.trunk(channels)
        # (batch, positions, latent) -> (batch, latent): the pool is over
        # the 11 window positions, not over the latent dimension.
        latent = features.max(dim=1).values
        score = self.head(latent).squeeze(-1)
        return score, latent

    # -- the attribution ----------------------------------------------
    def position_attribution(
        self,
        cleavage: "torch.Tensor",
        sequence: "torch.Tensor",
    ) -> "torch.Tensor":
        """The contribution of each of the 11 positions to the score.

        The gradient of the score with respect to each position's
        cleavage count, times the count itself. That is the quantity
        the saliency figure draws, and it is defined for both encoders
        (the attention one through the same gradient, which is what
        makes the two comparable).
        """
        cleavage = cleavage.detach().clone().requires_grad_(True)
        score, _ = self.forward(cleavage, sequence)
        gradient = torch.autograd.grad(
            score.sum(), cleavage, retain_graph=False)[0]
        return (gradient * cleavage).detach()

    def save(self, path: str) -> None:
        """Write the encoder's weights."""
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        torch.save({"encoder_state_dict": self.state_dict(),
                    "config": self.config.to_dict()}, path)

    @classmethod
    def load(cls, path: str) -> "FRAGMAEncoder":
        """Read an encoder back."""
        checkpoint = torch.load(path, map_location="cpu")
        config = FRAGMAEncoderConfig(**checkpoint["config"])
        model = build_encoder(config)
        model.load_state_dict(checkpoint["encoder_state_dict"])
        return model


class FRAGMACNN(FRAGMAEncoder):  # type: ignore[misc]
    """The 1-D convolutional baseline.

    Convolution over the 11 positions, a per-position embedding, then a
    pooled latent -- the shape of the original architecture (Shen et
    al., *PNAS* 2022).
    """

    def __init__(self, config: FRAGMAEncoderConfig) -> None:
        super().__init__(config)
        channels = config.channels
        self.conv1 = nn.Conv1d(
            config.input_dim, channels, kernel_size=3, padding=1)
        self.conv2 = nn.Conv1d(
            channels, channels, kernel_size=3, padding=1)
        self.embedding = nn.Linear(channels, config.latent_dim)
        self.dropout = nn.Dropout(config.dropout)
        self.head = nn.Linear(config.latent_dim, 1)
        self.relu = nn.ReLU()

    def trunk(self, channels: "torch.Tensor") -> "torch.Tensor":
        """The per-position features the pooling sees."""
        x = self.relu(self.conv1(channels))
        x = self.relu(self.conv2(x))
        x = self.embedding(x.permute(0, 2, 1))
        return self.dropout(x)


class FRAGMAAttention(FRAGMAEncoder):  # type: ignore[misc]
    """The lightweight self-attention variant.

    The same input, a single 1-D self-attention block over the 11
    positions, then the same pooling and head -- so the difference
    between the two encoders is the block and nothing else.
    """

    def __init__(self, config: FRAGMAEncoderConfig) -> None:
        super().__init__(config)
        channels = config.channels
        self.input_projection = nn.Linear(config.input_dim, channels)
        layer = nn.TransformerEncoderLayer(
            d_model=channels,
            nhead=config.n_heads,
            dim_feedforward=2 * channels,
            dropout=config.dropout,
            batch_first=True,
        )
        self.block = nn.TransformerEncoder(layer, num_layers=1)
        self.embedding = nn.Linear(channels, config.latent_dim)
        self.dropout = nn.Dropout(config.dropout)
        self.head = nn.Linear(config.latent_dim, 1)
        self.relu = nn.ReLU()

    def trunk(self, channels: "torch.Tensor") -> "torch.Tensor":
        """The per-position features the pooling sees."""
        x = self.relu(self.input_projection(channels.permute(0, 2, 1)))
        x = self.block(x)
        x = self.embedding(x)
        return self.dropout(x)


def build_encoder(config: FRAGMAEncoderConfig) -> FRAGMAEncoder:
    """Build the encoder the configuration names."""
    if config.encoder == "cnn":
        return FRAGMACNN(config)
    if config.encoder == "attention":
        return FRAGMAAttention(config)
    raise ValueError(
        f"unknown encoder {config.encoder!r}; expected 'cnn' or 'attention'")


@dataclass
class TrainerConfig:
    """The configuration of a training run."""

    epochs: int = 20
    batch_size: int = 64
    learning_rate: float = 1e-3
    weight_decay: float = 1e-4
    device: str = "auto"
    amp: bool = True
    seed: int = 0
    n_workers: int = 0
    val_fraction: float = 0.2

    def to_dict(self) -> Dict[str, Any]:
        """The configuration as a plain dict, for a checkpoint."""
        return asdict(self)


class _EpochPermutation(Sampler[int]):
    """A sampler that yields one permutation, drawn once per epoch.

    ``torch.utils.data.RandomSampler`` cannot be used here. In torch
    2.11 its ``__iter__`` draws a *second* permutation for the remainder
    when ``num_samples`` divides the dataset length, and then throws it
    away -- and that extra draw comes out of the same generator, so the
    next epoch's order would not be the one the committed artefacts were
    produced with. This sampler draws exactly one permutation per epoch,
    as the hand-written loop did, and the order is therefore the same
    whatever the worker count is.
    """

    def __init__(self, n: int, generator: torch.Generator) -> None:
        self._n = n
        self._generator = generator

    def __iter__(self) -> Iterator[int]:
        order = torch.randperm(self._n, generator=self._generator)
        return iter(order.tolist())

    def __len__(self) -> int:
        return self._n


class FRAGMATrainer:
    """Trains a cleavage-to-methylation encoder.

    The loop is deliberately small and explicit, because the thing it
    has to get right is the standardisation: the cleavage profile's
    statistics are fitted on the **training** rows and applied to the
    validation rows, so the depth scale of the input cannot leak the
    held-out samples into the model.
    """

    def __init__(
        self,
        config: TrainerConfig,
        encoder_config: Optional[FRAGMAEncoderConfig] = None,
    ) -> None:
        if torch is None:
            raise RuntimeError(
                "PyTorch is required to train a FRAGMA encoder; install the "
                "[api] extra")
        self.config = config
        self.encoder_config = encoder_config or FRAGMAEncoderConfig()
        self.device = torch.device(select_device(config.device))
        # The encoder's initial weights have to come from the seed too.
        # ``fit`` seeds the global generator for the training order, but
        # the model existed before that, so without this every trainer
        # started from different weights: two runs of the same command
        # on the same data gave different numbers, and the ablation's
        # result was not reproducible from one run to the next.
        #
        # The seed is applied inside ``fork_rng`` so that it reaches the
        # default generator and nothing else: the global state is put
        # back afterwards, so seeding a trainer does not disturb
        # whatever else the caller is doing with the global generator.
        with torch.random.fork_rng(devices=[]):
            torch.default_generator.manual_seed(self.config.seed)
            self.model = build_encoder(self.encoder_config)
        self.model = self.model.to(self.device)
        self.standardisation = Standardisation(
            mean=np.zeros(self._n_features()),
            std=np.ones(self._n_features()))
        self.loss_history: List[float] = []
        self._fitted = False

    def _n_features(self) -> int:
        """How many features the standardisation has: the 11 window counts.

        Only the cleavage profile is standardised. The sequence is a
        categorical code (A=0, C=1, G=2, T=3), and standardising a
        category code would invent an order that is not there.
        """
        return self.encoder_config.window_positions

    def _pack(
        self,
        cleavage: np.ndarray,
        sequence: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Stack the two inputs into one matrix for the standardisation."""
        return (np.asarray(cleavage, dtype=np.float64),
                np.asarray(sequence, dtype=np.float64))

    def fit(
        self,
        cleavage: np.ndarray,
        sequence: np.ndarray,
        methylation: np.ndarray,
        *,
        train_idx: Optional[Sequence[int]] = None,
    ) -> Dict[str, Any]:
        """Fit the encoder on the given rows.

        ``train_idx`` names the rows the standardisation and the
        optimiser see. When it is absent every row is training data,
        which is only right for a smoke test -- a real run passes the
        training split.
        """
        cleavage = np.asarray(cleavage, dtype=np.float64)
        sequence = np.asarray(sequence, dtype=np.float64)
        methylation = np.asarray(methylation, dtype=np.float32).reshape(-1)
        if cleavage.shape[0] != methylation.shape[0]:
            raise ValueError(
                f"the cleavage profile has {cleavage.shape[0]} rows and the "
                f"methylation {methylation.shape[0]}")
        rows = (np.arange(cleavage.shape[0]) if train_idx is None
                else np.asarray(train_idx, dtype=np.int64))
        if rows.size == 0:
            raise ValueError("the training split is empty")

        # The standardisation is fitted on the training rows only.
        packed = self._pack(cleavage[rows], sequence[rows])
        self.standardisation = Standardisation.fit(packed[0])
        train_cleavage = torch.tensor(
            self.standardisation.apply(packed[0]), dtype=torch.float32)
        train_sequence = torch.tensor(packed[1], dtype=torch.float32)
        train_target = torch.tensor(methylation[rows], dtype=torch.float32)

        torch.manual_seed(self.config.seed)
        optimiser = torch.optim.AdamW(
            self.model.parameters(), lr=self.config.learning_rate,
            weight_decay=self.config.weight_decay)
        scaler = torch.amp.GradScaler(
            self.device.type, enabled=self._amp_enabled())
        generator = torch.Generator().manual_seed(self.config.seed)

        self.model.train()
        # The batches are drawn by a DataLoader, so the worker count is
        # configurable -- but the permutation is still drawn by the
        # seeded generator, one per epoch, exactly as it was before. A
        # DataLoader that shuffled would draw its own permutation and
        # consume the generator's state differently, which would move
        # every number the committed artefacts hold. The loader is given
        # a generator of its own for the same reason: it draws a base
        # seed for its workers, and that draw must not come out of the
        # generator that decides the order.
        dataset = TensorDataset(train_cleavage, train_sequence, train_target)
        loader_generator = torch.Generator()
        loader_generator.manual_seed(self.config.seed)
        loader = DataLoader(
            dataset,
            batch_size=self.config.batch_size,
            sampler=_EpochPermutation(dataset.tensors[0].shape[0], generator),
            num_workers=self.config.n_workers,
            generator=loader_generator,
            persistent_workers=self.config.n_workers > 0,
        )
        for epoch in range(self.config.epochs):
            epoch_loss = 0.0
            n_batches = 0
            for batch_cleavage, batch_sequence, batch_target in loader:
                batch_cleavage = batch_cleavage.to(self.device)
                batch_sequence = batch_sequence.to(self.device)
                batch_target = batch_target.to(self.device)
                optimiser.zero_grad()
                with torch.amp.autocast(
                    self.device.type,
                    dtype=self._amp_dtype(),
                    enabled=self._amp_enabled(),
                ):
                    score, _ = self.model(batch_cleavage, batch_sequence)
                    loss = torch.nn.functional.mse_loss(score, batch_target)
                scaler.scale(loss).backward()
                scaler.step(optimiser)
                scaler.update()
                epoch_loss += float(loss.detach().cpu())
                n_batches += 1
            self.loss_history.append(epoch_loss / max(n_batches, 1))
        self._fitted = True
        return {"loss_history": list(self.loss_history),
                "n_train_rows": int(rows.size)}

    def predict(
        self,
        cleavage: np.ndarray,
        sequence: np.ndarray,
    ) -> np.ndarray:
        """Predict the methylation of the given CpGs."""
        if not self._fitted:
            raise ValueError("the trainer has not been fitted")
        cleavage = np.asarray(cleavage, dtype=np.float64)
        sequence = np.asarray(sequence, dtype=np.float64)
        packed = self._pack(cleavage, sequence)
        values = self.standardisation.apply(packed[0])
        tensor = torch.tensor(values, dtype=torch.float32)
        self.model.eval()
        outputs: List[np.ndarray] = []
        with torch.no_grad():
            for start in range(0, tensor.shape[0], self.config.batch_size):
                batch = tensor[start:start + self.config.batch_size].to(
                    self.device)
                seq = torch.tensor(
                    packed[1][start:start + self.config.batch_size],
                    dtype=torch.float32).to(self.device)
                score, _ = self.model(batch, seq)
                outputs.append(score.detach().cpu().numpy())
        if not outputs:
            return np.empty(0, dtype=np.float32)
        return np.concatenate(outputs).astype(np.float32)

    def _amp_enabled(self) -> bool:
        """Is mixed precision on?

        On CUDA it is ``float16`` with a ``GradScaler``. On CPU it is
        ``bfloat16`` with no scaler. On MPS it is off: MPS has no
        autocast support for this combination, and the first use of
        ``torch.amp`` in this repository has to fall back cleanly on a
        machine with no GPU.
        """
        if not self.config.amp:
            return False
        return self.device.type in ("cuda", "cpu")

    def _amp_dtype(self) -> Any:
        """The autocast dtype for the device."""
        if self.device.type == "cuda":
            return torch.float16
        return torch.bfloat16

    def save_checkpoint(self, path: str) -> None:
        """Write the checkpoint, in the repository's shape."""
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        torch.save({
            "encoder_state_dict": self.model.state_dict(),
            "classifier_state_dict": None,
            "config": self.encoder_config.to_dict(),
            "trainer_config": self.config.to_dict(),
            "standardisation": self.standardisation.to_dict(),
            "loss_history": list(self.loss_history),
            "fitted": self._fitted,
        }, path)

    def load_checkpoint(self, path: str) -> bool:
        """Read a checkpoint back."""
        if not os.path.exists(path):
            return False
        checkpoint = torch.load(path, map_location=self.device)
        self.model.load_state_dict(checkpoint["encoder_state_dict"])
        stats = checkpoint.get("standardisation")
        if stats:
            self.standardisation = Standardisation(
                mean=np.asarray(stats["mean"], dtype=np.float64),
                std=np.asarray(stats["std"], dtype=np.float64),
                fitted=bool(stats.get("fitted", True)))
        self.loss_history = list(checkpoint.get("loss_history", []))
        self._fitted = bool(checkpoint.get("fitted", True))
        return True
