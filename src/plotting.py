"""Dot-plot and inversion visualization helpers."""

from pathlib import Path
from typing import Optional, Sequence

import matplotlib.pyplot as plt

from src.kmer import find_inversion_matches, find_matches


def plot_dotplot(
    seq_a: str,
    seq_b: str,
    k: int,
    label_a: str,
    label_b: str,
    title: str,
    out_path: Path | str,
    show: bool = False,
) -> None:
    """Generate and save a forward-strand dot plot."""
    xs, ys = find_matches(seq_a, seq_b, k=k)
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8, 8))
    ax.plot(xs, ys, ",k")
    ax.set_xlabel(f"{label_a} position (bp)")
    ax.set_ylabel(f"{label_b} position (bp)")
    ax.set_title(f"{title} (k={k}) | {len(xs):,} matches")
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(out, dpi=300)
    if show:
        plt.show()
    plt.close(fig)


def plot_k_comparison(
    seq_a: str,
    seq_b: str,
    label_a: str,
    label_b: str,
    title: str,
    out_path: Path | str,
    ks: Sequence[int] = (7, 11, 15),
    show: bool = False,
) -> None:
    """Compare dot plots across multiple k-mer sizes side by side."""
    if not ks:
        raise ValueError("ks must contain at least one window size")

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, len(ks), figsize=(6 * len(ks), 6))
    if len(ks) == 1:
        axes = [axes]

    for ax, k in zip(axes, ks):
        xs, ys = find_matches(seq_a, seq_b, k=k)
        ax.plot(xs, ys, ",k")
        ax.set_title(f"k = {k} ({len(xs):,} hits)")
        ax.set_xlabel(f"{label_a} position")
        ax.set_ylabel(f"{label_b} position")
        ax.set_aspect("equal")

    fig.suptitle(title, fontsize=14, y=1.02)
    fig.tight_layout()
    fig.savefig(out, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)


def plot_dotplot_with_inversions(
    seq_a: str,
    seq_b: str,
    k: int,
    label_a: str,
    label_b: str,
    title: str,
    out_path: Path | str,
    marker_size: Optional[float] = None,
    show: bool = False,
) -> None:
    """Plot forward (black) and reverse-complement (red) k-mer matches."""
    fx, fy = find_matches(seq_a, seq_b, k=k)
    rx, ry = find_inversion_matches(seq_a, seq_b, k=k)

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8, 8))
    if marker_size is None:
        ax.plot(fx, fy, ",k", label=f"Forward ({len(fx):,})")
        ax.plot(rx, ry, ",r", label=f"Reverse-complement ({len(rx):,})")
    else:
        ax.scatter(fx, fy, s=marker_size, c="black", label=f"Forward ({len(fx):,})")
        ax.scatter(rx, ry, s=marker_size, c="red", label=f"Reverse-complement ({len(rx):,})")

    ax.set_xlabel(f"{label_a} position (bp)")
    ax.set_ylabel(f"{label_b} position (bp)")
    ax.set_title(f"{title} (k={k})")
    ax.set_aspect("equal")
    ax.legend(markerscale=6 if marker_size is None else 2, loc="upper left")
    fig.tight_layout()
    fig.savefig(out, dpi=300)
    if show:
        plt.show()
    plt.close(fig)
