"""CLI entry point for the viral genome comparison pipeline."""

import argparse
from pathlib import Path

from src.cgr import plot_cgr
from src.io_utils import load_fasta
from src.metrics import jaccard_similarity, mash_distance
from src.plotting import (
    plot_dotplot,
    plot_dotplot_with_inversions,
    plot_k_comparison,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare viral genomes using dot plots, inversions, CGR, Jaccard, and Mash."
    )
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument("--k", type=int, default=11, help="Primary k-mer size (default: 11)")
    parser.add_argument("--show", action="store_true", help="Display plots interactively")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    dot_dir = args.results_dir / "dotplots"
    cgr_dir = args.results_dir / "cgr"
    dot_dir.mkdir(parents=True, exist_ok=True)
    cgr_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load genomes
    phix = load_fasta(args.data_dir / "NC_001422.1.fasta")
    sars2 = load_fasta(args.data_dir / "NC_045512.2.fasta")
    sars1 = load_fasta(args.data_dir / "NC_004718.3.fasta")

    print("Loaded viral genomes:")
    for name, seq in [("phiX174", phix), ("SARS-CoV-2", sars2), ("SARS-CoV", sars1)]:
        print(f"  {name:12s} | {len(seq):,} bp | Unique chars: {sorted(set(seq))}")

    # 2. Dot plots
    plot_dotplot(
        phix, phix, k=args.k,
        label_a="phiX174", label_b="phiX174",
        title="phiX174 Self-Comparison",
        out_path=dot_dir / f"phix174_self_k{args.k}.png",
        show=args.show,
    )
    plot_dotplot(
        sars2, sars1, k=args.k,
        label_a="SARS-CoV-2 (NC_045512.2)", label_b="SARS-CoV (NC_004718.3)",
        title="SARS-CoV-2 vs. SARS-CoV",
        out_path=dot_dir / f"sars2_vs_sars1_k{args.k}.png",
        show=args.show,
    )
    plot_k_comparison(
        phix, phix,
        label_a="phiX174", label_b="phiX174",
        title="phiX174 Self-Comparison: Effect of Window Size k",
        out_path=dot_dir / "phix174_self_k7_11_15.png",
        show=args.show,
    )
    plot_k_comparison(
        sars2, sars1,
        label_a="SARS-CoV-2", label_b="SARS-CoV",
        title="SARS-CoV-2 vs. SARS-CoV: Effect of Window Size k",
        out_path=dot_dir / "sars2_vs_sars1_k7_11_15.png",
        show=args.show,
    )

    # 3. Reverse-complement inversion dot plots
    plot_dotplot_with_inversions(
        phix, phix, k=args.k,
        label_a="phiX174", label_b="phiX174",
        title="phiX174 Self-Comparison with Inversions",
        out_path=dot_dir / f"phix174_inversions_k{args.k}.png",
        show=args.show,
    )
    plot_dotplot_with_inversions(
        sars2, sars1, k=args.k,
        label_a="SARS-CoV-2 (NC_045512.2)", label_b="SARS-CoV (NC_004718.3)",
        title="SARS-CoV-2 vs. SARS-CoV with Inversions",
        out_path=dot_dir / f"sars2_vs_sars1_inversions_k{args.k}.png",
        show=args.show,
    )

    # 4. Chaos Game Representation (CGR)
    plot_cgr(phix,  "phiX174 (NC_001422.1)",    cgr_dir / "cgr_phix174.png", show=args.show)
    plot_cgr(sars2, "SARS-CoV-2 (NC_045512.2)", cgr_dir / "cgr_sars2.png",   show=args.show)
    plot_cgr(sars1, "SARS-CoV (NC_004718.3)",   cgr_dir / "cgr_sars1.png",   show=args.show)

    # 5. Quantitative similarity metrics
    print("\nSARS-CoV-2 vs. SARS-CoV (Jaccard & Mash Estimate):")
    for k in (7, 11, 15):
        score, shared, total = jaccard_similarity(sars2, sars1, k=k)
        d, identity, _ = mash_distance(sars2, sars1, k=k)
        print(
            f"  k = {k:2d} | Jaccard: {score:.4f} ({shared:,}/{total:,}) | "
            f"Mash Distance: {d:.4f} | Est. Identity: {identity*100:.2f}%"
        )

    print(f"\nDone. Figures saved to: {args.results_dir.resolve()}")


if __name__ == "__main__":
    main()
