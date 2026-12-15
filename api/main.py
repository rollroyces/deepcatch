"""
DeepCatch Fragmentomics API — FastAPI Application
==================================================

Local REST API for cfDNA fragment end motif cancer detection.

.. rubric:: Endpoints

- ``GET  /health`` — Health check with model/device info
- ``POST /predict`` — Predict cancer from DNA sequence or FASTA file
- ``GET  /docs`` — Interactive Swagger/OpenAPI documentation

.. rubric:: Quick Start

.. code-block:: bash

    pip install fastapi uvicorn torch
    cd deepcatch
    python -m api.main

    # Or with uvicorn directly:
    uvicorn api.main:app --host 0.0.0.0 --port 8000 --reload

.. rubric:: Design Notes for Apple Silicon

- The model and tokenizer are loaded once at startup into shared memory.
- Requests are processed synchronously (model is <1 MB — inference is fast).
- MPS device is auto-detected and used when available.
- All inputs are validated via Pydantic schemas.
- OpenAPI docs are auto-generated at ``/docs``.

.. rubric:: Integration With Agentic Frameworks

The OpenAPI spec at ``/openapi.json`` enables zero-code integration
with LangChain tools, OpenAI function calling, and other agent frameworks.

Example LangChain tool:

.. code-block:: python

    from langchain.tools import StructuredTool
    import requests

    def predict_cfDNA(sequence: str) -> dict:
        resp = requests.post(
            "http://localhost:8000/predict",
            json={"sequence": sequence, "method": "ensemble"}
        )
        return resp.json()

    tool = StructuredTool.from_function(predict_cfDNA)
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path
from typing import Optional, Union

# Ensure deepcatch is importable when run as module
_workspace = Path(__file__).resolve().parent.parent
if str(_workspace) not in sys.path:
    sys.path.insert(0, str(_workspace))

from src.fragmentomics.version import package_version  # noqa: E402

# ── FastAPI imports ──────────────────────────────────────────────
try:
    from fastapi import FastAPI, HTTPException
    from fastapi.middleware.cors import CORSMiddleware
    from fastapi.openapi.utils import get_openapi
except ImportError:
    raise ImportError(
        "fastapi is required. Install: pip install fastapi uvicorn"
    )

import numpy as np

from .schemas import (
    ClassicalResult,
    ExplanationResult,
    HealthResponse,
    MotifAttribution,
    NeuralResult,
    PredictRequest,
    PredictResponse,
    TokenizationInfo,
)

# ── Model imports (lazy) ────────────────────────────────────────
_model: Optional["MotifDiversityModel"] = None
_tokenizer: Optional["DNATokenizer"] = None
_device: str = "cpu"
_torch_available: bool = False

# ── The model's real state ──────────────────────────────────────
#
# The model is only usable when a trained checkpoint was actually
# loaded. Constructing MotifDiversityModel() gives RANDOM WEIGHTS, and
# a random network still produces a probability, so without this the
# service answered "cancer" from an untrained model and reported
# status="healthy". That is the one behaviour this repository must
# never have, so the state is tracked explicitly and the service
# refuses to answer when it is not "trained".
#
#   "absent"    -- no checkpoint file
#   "mismatched"-- the checkpoint's vocabulary does not match the
#                  tokenizer's
#   "error"     -- the checkpoint could not be loaded
#   "untrained" -- torch is unavailable, so there is no model at all
#   "trained"   -- a checkpoint was loaded and its vocabulary matched
_MODEL_STATE: str = "absent"
_MODEL_STATE_DETAIL: str = "the service has not started yet"
_CHECKPOINT_PATH: Optional[str] = None
_CHECKPOINT_SHA256: Optional[str] = None

# The text every response carries. It is the short form of MODEL.md's
# Limitations section and it is asserted against the model card by
# test/test_api_reports_version_and_limitations.py.
_LIMITATIONS = (
    "Research use only. Not clinically validated, not a medical device, "
    "not FDA-approved, not for patient use. The motif-diversity signal "
    "measured on the open-data cohort does not transfer to an unseen "
    "study (leave-one-study-out AUC 0.6805), and no clinical cohort, "
    "prospective validation or regulatory submission exists. See "
    "MODEL.md for the full limitations."
)


def _sha256(path: Path) -> str:
    """The checkpoint's digest, so a response can name what it loaded."""
    import hashlib

    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _init_model():
    """Initialize model and tokenizer (called once at startup)."""
    global _model, _tokenizer, _device, _torch_available
    global _MODEL_STATE, _MODEL_STATE_DETAIL
    global _CHECKPOINT_PATH, _CHECKPOINT_SHA256

    from model.tokenizer import get_or_train_tokenizer, DNATokenizer
    from model.motif_model import (
        MotifDiversityModel,
        _get_device,
        _HAS_TORCH,
    )

    _torch_available = _HAS_TORCH
    _tokenizer = get_or_train_tokenizer()

    if not _HAS_TORCH:
        _MODEL_STATE = "untrained"
        _MODEL_STATE_DETAIL = (
            "PyTorch is not installed, so no model can be served")
        return

    import torch
    _device = _get_device()
    _model = MotifDiversityModel(
        vocab_size=_tokenizer.vocab_size,
        d_model=64,
        n_heads=4,
        n_layers=2,
        dropout=0.1,
    )

    # Try loading trained checkpoint
    ckpt_path = (Path(__file__).resolve().parent.parent / "model"
                 / "motif_model_checkpoint.pt")
    _CHECKPOINT_PATH = str(ckpt_path)
    if not ckpt_path.exists():
        _MODEL_STATE = "absent"
        _MODEL_STATE_DETAIL = (
            f"no checkpoint at {ckpt_path}; the model would be random "
            "weights")
        print(f"  No checkpoint at {ckpt_path} -- refusing to serve")
        return
    try:
        ckpt = torch.load(ckpt_path, map_location=_device, weights_only=True)
        if ckpt.get("config", {}).get("vocab_size") != _tokenizer.vocab_size:
            _MODEL_STATE = "mismatched"
            _MODEL_STATE_DETAIL = (
                "the checkpoint's vocabulary size does not match the "
                "tokenizer's")
            print(f"  Checkpoint vocab mismatch -- refusing to serve")
        else:
            _model.load_state_dict(ckpt["model_state_dict"])
            _MODEL_STATE = "trained"
            _MODEL_STATE_DETAIL = "a trained checkpoint was loaded"
            _CHECKPOINT_SHA256 = _sha256(ckpt_path)
            print(f"  Loaded trained checkpoint: {ckpt_path}")
    except Exception as e:
        _MODEL_STATE = "error"
        _MODEL_STATE_DETAIL = f"the checkpoint could not be loaded: {e}"
        print(f"  Checkpoint load failed: {e} -- refusing to serve")

    _model.to(_device)
    _model.eval()


def _read_fasta(path: str) -> str:
    """Read a single sequence from a FASTA file."""
    seq_parts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                continue
            seq_parts.append(line.upper())
    return "".join(seq_parts)


# ── FastAPI App ─────────────────────────────────────────────────

app = FastAPI(
    title="DeepCatch Fragmentomics API",
    description=(
        "Local cancer detection from cfDNA fragment end motif patterns. "
        "Provides classical MDS, neural self-attention model, and "
        "Integrated Gradients explanations."
    ),
    version=package_version(),
    docs_url="/docs",
    redoc_url="/redoc",
    openapi_url="/openapi.json",
)

# ── CORS ─────────────────────────────────────────────────────────
#
# The middleware used to be allow_origins=["*"] WITH
# allow_credentials=True. Starlette reflects the caller's Origin in that
# configuration, so any web page could drive a locally running
# clinical instance with the user's ambient authority. An explicit
# origin list is required now, and credentials are only enabled when
# such a list is configured (they cannot be combined with a wildcard
# safely).
_CORS_ORIGINS = [
    origin.strip()
    for origin in os.environ.get("DEEPCATCH_CORS_ORIGINS", "").split(",")
    if origin.strip()
]
if not _CORS_ORIGINS:
    _CORS_ORIGINS = ["http://localhost", "http://127.0.0.1"]
if _CORS_ORIGINS:
    app.add_middleware(
        CORSMiddleware,
        allow_origins=_CORS_ORIGINS,
        allow_credentials=True,
        allow_methods=["GET", "POST"],
        allow_headers=["Content-Type", "Authorization"],
    )


@app.on_event("startup")
async def startup_event():
    """Load model and tokenizer into shared memory."""
    _init_model()


# ── Endpoints ───────────────────────────────────────────────────

@app.get("/health", response_model=HealthResponse)
async def health_check():
    """
    Health check.

    Reports the model's REAL state. It used to answer
    ``status="healthy"`` with ``model_loaded=True`` even when the
    checkpoint was missing and the network was randomly initialised,
    which certified a service that could not answer correctly. The
    status is now ``healthy`` only when a trained checkpoint was
    actually loaded, and ``degraded`` otherwise.
    """
    return HealthResponse(
        status="healthy" if _MODEL_STATE == "trained" else "degraded",
        model_loaded=_MODEL_STATE == "trained",
        model_state=_MODEL_STATE,
        model_state_detail=_MODEL_STATE_DETAIL,
        checkpoint_path=_CHECKPOINT_PATH,
        checkpoint_sha256=_CHECKPOINT_SHA256,
        device=_device,
        vocab_size=_tokenizer.vocab_size if _tokenizer else 0,
        torch_available=_torch_available,
        version=package_version(),
        limitations=_LIMITATIONS,
    )


@app.post("/predict", response_model=PredictResponse)
async def predict(
    request: PredictRequest,
):
    """
    Predict cancer from cfDNA fragment end motif frequencies.

    Accepts either a raw nucleotide sequence or a FASTA file path.
    The pipeline:

    1. Tokenize the DNA sequence with BPE subword tokenizer.
    2. Compute classical MDS (Simpson + Shannon diversity).
    3. Run the neural self-attention model.
    4. Optionally compute Integrated Gradients explanations.
    5. Return structured JSON with all results.

    **Example request (sequence):**

    .. code-block:: json

        {
            "sequence": "ACGTACGTNNACGTACGTACGT...",
            "method": "ensemble",
            "threshold": 0.5,
            "include_explanation": true
        }

    **Example request (file):**

    .. code-block:: json

        {
            "fasta_path": "/data/samples/sample_001.fasta",
            "method": "ensemble"
        }
    """
    t0 = time.perf_counter()

    # ── Determine input source ──
    if request.sequence is not None:
        sequence = request.sequence.upper()
        method = request.method.value
        threshold = request.threshold
        include_explanation = request.include_explanation
        include_attention = request.include_attention
    else:
        # The path was already confined to the service's data root by
        # the schema's validator. It is checked again here so that a
        # rejection is a clear 422 with a reason, rather than a
        # union-resolution error that names the wrong field.
        root = Path(
            os.environ.get("DEEPCATCH_DATA_ROOT", str(Path.cwd() / "data"))
        ).expanduser().resolve()
        try:
            resolved = Path(request.fasta_path).resolve()
        except OSError:
            resolved = None
        if resolved is None or not resolved.is_relative_to(root):
            raise HTTPException(
                status_code=422,
                detail=(
                    "the FASTA path must be inside the service's data root "
                    f"({root})"
                ),
            )
        sequence = _read_fasta(str(resolved))
        method = request.method.value
        threshold = request.threshold
        include_explanation = request.include_explanation
        include_attention = request.include_attention

    # ── Fail closed ────────────────────────────────────────────────
    # A request that needs the neural model must not be answered by
    # random weights. The classical MDS is a deterministic statistic
    # and is still returned for inspection, but it never produces a
    # verdict on its own here: the 0.5 threshold on it is a
    # convenience default, not a validated operating point.
    needs_model = method in ("neural", "ensemble")
    if needs_model and _MODEL_STATE != "trained":
        raise HTTPException(
            status_code=503,
            detail=(
                "This service cannot answer: no trained model is loaded "
                f"(state: {_MODEL_STATE} -- {_MODEL_STATE_DETAIL}). "
                "Serving a score from randomly initialised weights would "
                "produce a verdict with no evidential basis, so the "
                "request is refused rather than answered."),
        )

    if not sequence:
        raise HTTPException(
            status_code=400, detail="Empty sequence after parsing."
        )

    # ── Tokenize ──
    if _tokenizer is None:
        raise HTTPException(
            status_code=503,
            detail="Tokenizer not initialized. Call /health first.",
        )

    frequencies = _tokenizer.count_frequencies(sequence)
    num_tokens = int(np.sum(frequencies * _tokenizer.vocab_size))

    tokenization = TokenizationInfo(
        vocab_size=_tokenizer.vocab_size,
        num_tokens=len(_tokenizer.encode(sequence)),
        sequence_length=len(sequence),
        method="bpe",
    )

    # ── Classical MDS ──
    classical: Optional[ClassicalResult] = None
    if method in ("classical", "ensemble"):
        from model.motif_model import compute_classical_mds

        # Reconstruct raw counts for MDS
        total_tokens = len(_tokenizer.encode(sequence))
        if total_tokens > 0:
            counts = (frequencies * total_tokens).astype(np.int64)
        else:
            counts = np.zeros(_tokenizer.vocab_size, dtype=np.int64)

        mds_simpson = compute_classical_mds(counts, method="simpson")
        mds_shannon = compute_classical_mds(counts, method="shannon")

        # Simple threshold for classical MDS (data-driven, default 0.5)
        classical_pred = "cancer" if mds_simpson > 0.5 else "healthy"

        classical = ClassicalResult(
            mds_simpson=round(mds_simpson, 6),
            mds_shannon=round(mds_shannon, 6),
            prediction=classical_pred,
        )

    # ── Neural Model ──
    neural: Optional[NeuralResult] = None
    explanation: Optional[ExplanationResult] = None
    ensemble_verdict: Optional[str] = None

    if method in ("neural", "ensemble"):
        if _model is None or not _torch_available:
            # Unreachable: the request was refused above. Kept as a
            # belt-and-braces guard so this branch can never answer.
            raise HTTPException(
                status_code=503,
                detail="no model is available to score this request",
            )
        else:
            from model.motif_model import MotifPredictor

            predictor = MotifPredictor(
                _model, device=_device, threshold=threshold
            )
            result = predictor.predict(frequencies)

            neural = NeuralResult(
                probability=round(result["probability"], 6),
                prediction=result["prediction"],
                threshold=threshold,
            )

            # ── Integrated Gradients ──
            if include_explanation:
                from model.interpret import explain_prediction

                expl = explain_prediction(
                    frequencies,
                    _model,
                    tokenizer=_tokenizer,
                    top_k=10,
                    n_steps=50,
                )
                explanation = ExplanationResult(
                    top_motifs=[
                        MotifAttribution(**m) for m in expl["top_motifs"]
                    ],
                    bottom_motifs=[
                        MotifAttribution(**m) for m in expl["bottom_motifs"]
                    ],
                    convergence_delta=expl.get("convergence_delta"),
                )

    # ── Ensemble Verdict ──
    if method == "ensemble" and classical is not None and neural is not None:
        # Ensemble: neural model is primary, classical is tiebreaker
        if neural.probability >= threshold:
            ensemble_verdict = "cancer"
        elif neural.probability < 0.3 and classical.prediction == "healthy":
            ensemble_verdict = "healthy"
        else:
            # Uncertain zone: use log-odds average
            import math

            def _logit(p: float) -> float:
                eps = 1e-8
                return math.log(max(p, eps) / max(1 - p, eps))

            def _sigmoid(x: float) -> float:
                return 1.0 / (1.0 + math.exp(-x))

            neural_logit = _logit(neural.probability)
            classical_logit = (
                1.0 if classical.mds_simpson > 0.5 else -1.0
            )
            avg_logit = (neural_logit + classical_logit) / 2
            ensemble_prob = _sigmoid(avg_logit)
            ensemble_verdict = (
                "cancer" if ensemble_prob >= threshold else "healthy"
            )

    elapsed_ms = (time.perf_counter() - t0) * 1000

    return PredictResponse(
        status="ok",
        method=method,
        classical=classical,
        neural=neural,
        explanation=explanation,
        tokenization=tokenization,
        ensemble_verdict=ensemble_verdict,
        compute_time_ms=round(elapsed_ms, 2),
        version=package_version(),
        limitations=_LIMITATIONS,
        model_state=_MODEL_STATE,
    )


@app.get("/")
async def root():
    """Redirect to docs."""
    return {
        "service": "DeepCatch Fragmentomics API",
        "version": package_version(),
        "docs": "/docs",
        "health": "/health",
        "predict": "/predict",
    }


# ── Entry Point ─────────────────────────────────────────────────

def main():
    """Entry point for ``python -m api.main``."""
    import uvicorn

    host = os.environ.get("DEEPCATCH_HOST", "0.0.0.0")
    port = int(os.environ.get("DEEPCATCH_PORT", "8000"))

    print(f"🦾 DeepCatch API starting on http://{host}:{port}")
    print(f"   Device:     {_device}")
    print(f"   Model:      {'loaded' if _model else 'not loaded'}")
    print(f"   Tokenizer:  vocab_size={_tokenizer.vocab_size if _tokenizer else 'N/A'}")
    print(f"   Docs:       http://{host}:{port}/docs")

    uvicorn.run(
        "api.main:app",
        host=host,
        port=port,
        reload=False,
        log_level="info",
    )


if __name__ == "__main__":
    main()
