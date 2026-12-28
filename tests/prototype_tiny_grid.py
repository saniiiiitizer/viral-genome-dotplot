"""20x20 hand-built dot-plot matrix prototype (vectorized with NumPy)."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def tiny_dot_plot(a: str, b: str) -> np.ndarray:
    """Return a 2D binary match matrix for two small sequences."""
    arr_a = np.array(list(a.upper()))
    arr_b = np.array(list(b.upper()))
    return (arr_b[:, None] == arr_a[None, :]).astype(int)


def main() -> None:
    seq_a = "ACGTACGTNNTTGGCCAATT".replace("N", "A")
    seq_b_same = seq_a
    seq_b_mutated = "ACGTACGTGGGGGGCCAATT"

    out_path = Path("results") / "sanity_checks" / "tiny_20x20_dotplot.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(11, 5))
    for ax, grid, seq_y, title in [
        (axes[0], tiny_dot_plot(seq_a, seq_b_same), seq_b_same, "Self-Comparison"),
        (axes[1], tiny_dot_plot(seq_a, seq_b_mutated), seq_b_mutated, "Mutated Comparison"),
    ]:
        ax.imshow(grid, cmap="Greys", origin="lower")
        ax.set_title(title)
        ax.set_xlabel("seq_a position")
        ax.set_ylabel("seq_b position")
        ax.set_xticks(range(len(seq_a)))
        ax.set_yticks(range(len(seq_y)))
        ax.set_xticklabels(list(seq_a))
        ax.set_yticklabels(list(seq_y))

    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"Saved prototype grid to {out_path}")


if __name__ == "__main__":
    main()
