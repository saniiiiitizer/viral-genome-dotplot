"""Chaos Game Representation (CGR) fractal generator."""

from pathlib import Path
from typing import List, Tuple

import matplotlib.pyplot as plt

CORNERS = {
    "A": (0.0, 0.0),
    "C": (0.0, 1.0),
    "G": (1.0, 1.0),
    "T": (1.0, 0.0),
}


def compute_cgr(seq: str) -> Tuple[List[float], List[float]]:
    """Compute (xs, ys) Chaos Game Representation coordinates for a DNA string."""
    x, y = 0.5, 0.5
    xs: List[float] = []
    ys: List[float] = []

    for base in seq.upper():
        corner = CORNERS.get(base)
        if corner is not None:
            cx, cy = corner
            x = (x + cx) * 0.5
            y = (y + cy) * 0.5
            xs.append(x)
            ys.append(y)

    return xs, ys


def plot_cgr(seq: str, title: str, out_path: Path | str, show: bool = False) -> None:
    """Plot and save the Chaos Game Representation of a DNA sequence."""
    xs, ys = compute_cgr(seq)
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.plot(xs, ys, ",k", alpha=0.6)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])

    ax.text(-0.04, -0.04, "A", fontsize=14, fontweight="bold", ha="center", va="center")
    ax.text(-0.04,  1.04, "C", fontsize=14, fontweight="bold", ha="center", va="center")
    ax.text( 1.04,  1.04, "G", fontsize=14, fontweight="bold", ha="center", va="center")
    ax.text( 1.04, -0.04, "T", fontsize=14, fontweight="bold", ha="center", va="center")

    ax.set_title(f"Chaos Game Representation: {title}", pad=18)
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)
