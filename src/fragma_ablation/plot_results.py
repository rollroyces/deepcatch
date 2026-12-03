"""The two figures the FRAGMA ablation produces.

``depth_decay.png``
    AUROC (and Pearson r) against the simulated depth, for the three
    fusion modes and both encoders. The point of the figure is what
    happens to the **bisulfite-free** mode as the depth falls: if the
    cleavage-inferred channel carries the signal, its curve tracks the
    full multi-modal one; if it does not, the curve collapses onto the
    no-methylation baseline.

``cleavage_saliency.png``
    The mean cleavage profile across the 11 window positions next to
    the encoder's attribution for each position, with positions **0**
    and **-1** marked. Position 0 is the CpG's cytosine and position
    -1 the base immediately upstream of it, so the figure shows
    whether the model is looking at the cytosine or somewhere else.

Both figures read only **real** benchmark outputs. If they are absent,
the script refuses to draw: a figure of synthetic numbers is a
figure nobody can tell from a real one, and this repository's rule is
that a synthetic number never reaches a plot.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Any, Dict, List, Optional, Sequence

import numpy as np

__all__ = [
    "DEPTH_DECAY",
    "SALIGNY",
    "load_ablation",
    "plot_cleavage_saliency",
    "plot_depth_decay",
]

DEPTH_DECAY = "depth_decay.png"
SALIGNY = "cleavage_saliency.png"

#: The window positions, -5..+5.
POSITIONS = list(range(-5, 6))

#: The two positions the saliency figure marks: the cytosine and the
#: base immediately upstream of it.
HIGHLIGHTED = (0, -1)

#: The colours the three fusion modes are drawn in.
MODE_COLOURS = {
    "full_multimodal": "#1f77b4",
    "bisulfite_free_fragma": "#d62728",
    "no_methylation_baseline": "#7f7f7f",
}


def load_ablation(path: str) -> Dict[str, Any]:
    """Read an ablation artefact.

    A smoke-test artefact is refused: its numbers are synthetic, and a
    figure drawn from them would be indistinguishable from a real one.
    """
    with open(path, encoding="utf-8") as handle:
        result = json.load(handle)
    if result.get("smoke_test"):
        raise ValueError(
            f"{path} is a smoke-test artefact; its numbers are synthetic "
            "and must not be drawn")
    return result


def _auc_by_depth(
    result: Dict[str, Any],
) -> Dict[str, Dict[float, float]]:
    """{mode: {depth: mean AUROC}} from an ablation artefact."""
    out: Dict[str, Dict[float, float]] = {}
    for row in result.get("results", []):
        depth = float(row["depth"])
        for mode, auc in row["auc_mean"].items():
            out.setdefault(mode, {})[depth] = float(auc)
    return out


def _r_by_depth(result: Dict[str, Any]) -> Dict[str, Dict[float, float]]:
    """{mode: {depth: mean Pearson r}} from an ablation artefact."""
    out: Dict[str, Dict[float, List[float]]] = {}
    for row in result.get("results", []):
        depth = float(row["depth"])
        for seed in row.get("per_seed", []):
            for mode, values in seed.items():
                if isinstance(values, dict) and "pearson_r" in values:
                    out.setdefault(mode, {}).setdefault(depth, []).append(
                        float(values["pearson_r"]))
    return {mode: {depth: float(np.mean(v)) for depth, v in depths.items()}
            for mode, depths in out.items()}


def plot_depth_decay(
    ablation_path: str,
    out_path: str,
    *,
    encoder: Optional[str] = None,
    title: str = "FRAGMA-style bisulfite-free ablation",
) -> str:
    """Draw the depth-decay figure and return where it was written."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    result = load_ablation(ablation_path)
    rows = result.get("results", [])
    if encoder is None:
        encoders = sorted({str(row["encoder"]) for row in rows})
        encoder = encoders[0] if encoders else None
    rows = [row for row in rows if str(row["encoder"]) == encoder]
    if not rows:
        raise ValueError(f"{ablation_path} holds no rows for the encoder")
    aucs = _auc_by_depth({"results": rows})
    rs = _r_by_depth({"results": rows})

    figure, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for mode, values in sorted(aucs.items()):
        depths = sorted(values)
        colour = MODE_COLOURS.get(mode, None)
        axes[0].plot(depths, [values[d] for d in depths], marker="o",
                     label=mode.replace("_", " "), color=colour)
    axes[0].set_xlabel("simulated depth (x)")
    axes[0].set_ylabel("AUROC")
    axes[0].invert_xaxis()
    axes[0].set_title(f"depth decay ({encoder})")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    for mode, values in sorted(rs.items()):
        depths = sorted(values)
        colour = MODE_COLOURS.get(mode, None)
        axes[1].plot(depths, [values[d] for d in depths], marker="o",
                     label=mode.replace("_", " "), color=colour)
    axes[1].set_xlabel("simulated depth (x)")
    axes[1].set_ylabel("Pearson r")
    axes[1].invert_xaxis()
    axes[1].set_title(f"score correlation ({encoder})")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.3)

    figure.suptitle(title)
    figure.tight_layout()
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    figure.savefig(out_path, dpi=160)
    plt.close(figure)
    return out_path


def plot_cleavage_saliency(
    cleavage: np.ndarray,
    attribution: np.ndarray,
    out_path: str,
    *,
    title: str = "What the encoder looks at",
) -> str:
    """Draw the saliency figure and return where it was written.

    ``cleavage`` is ``(n_rows, 11)`` and ``attribution`` is
    ``(n_rows, 11)``: the mean input profile per position and the
    encoder's attribution per position. Positions 0 and -1 are marked.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cleavage = np.asarray(cleavage, dtype=float)
    attribution = np.asarray(attribution, dtype=float)
    if cleavage.shape != attribution.shape:
        raise ValueError(
            f"the profile {cleavage.shape} and the attribution "
            f"{attribution.shape} must have the same shape")
    if cleavage.ndim != 2 or cleavage.shape[1] != len(POSITIONS):
        raise ValueError(
            f"the profile must be (n_rows, {len(POSITIONS)}), got "
            f"{cleavage.shape}")

    mean_profile = cleavage.mean(axis=0)
    mean_attribution = attribution.mean(axis=0)

    figure, axes = plt.subplots(1, 2, figsize=(11, 4.0))
    axes[0].bar(POSITIONS, mean_profile, color="#4c78a8")
    axes[0].set_title("mean cleavage profile")
    axes[0].set_xlabel("window position")
    axes[0].set_ylabel("cleavage events")
    axes[1].bar(POSITIONS, mean_attribution, color="#e45756")
    axes[1].set_title("mean attribution")
    axes[1].set_xlabel("window position")
    axes[1].set_ylabel("gradient x input")
    for axis in axes:
        axis.set_xticks(POSITIONS)
        axis.axvline(0.0, color="black", linewidth=1.2, linestyle="--")
        axis.axvline(-1.0, color="black", linewidth=0.8, linestyle=":")
        axis.grid(alpha=0.3, axis="y")
    # The labels are placed in axes coordinates so they stay readable
    # whatever the data's range is.
    axes[0].annotate("0: the cytosine", xy=(0.5, 0.96),
                     xycoords="axes fraction", ha="center", va="top",
                     fontsize=8)
    axes[1].annotate("-1: the base upstream of the cytosine",
                     xy=(0.5, 0.96), xycoords="axes fraction",
                     ha="center", va="top", fontsize=8)

    figure.suptitle(title)
    figure.tight_layout()
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    figure.savefig(out_path, dpi=160)
    plt.close(figure)
    return out_path


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--ablation", required=True,
                        help="the ablation JSON to draw the depth decay from")
    parser.add_argument("--out-dir", required=True,
                        help="where to write the figures")
    parser.add_argument("--encoder", default=None,
                        help="the encoder to draw (default: the first one)")
    args = parser.parse_args(argv)

    os.makedirs(args.out_dir, exist_ok=True)
    path = plot_depth_decay(
        args.ablation, os.path.join(args.out_dir, DEPTH_DECAY),
        encoder=args.encoder)
    print(f"[FRAGMA] wrote {path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
