"""Synthetic repeat+inversion test, negative controls, and benchmarks."""

from pathlib import Path
import random
import time

from src.io_utils import load_fasta
from src.kmer import find_matches, reverse_complement
from src.metrics import jaccard_similarity
from src.plotting import plot_dotplot_with_inversions


def run_synthetic_inversion_test(out_dir: Path) -> None:
    random.seed(42)
    base = "".join(random.choices("ACGT", k=200))
    chunk = base[40:65]
    test_seq = (
        base[:100] + chunk + base[100:150] + reverse_complement(chunk) + base[150:]
    )
    plot_dotplot_with_inversions(
        test_seq, test_seq, k=11,
        label_a="Synthetic sequence",
        label_b="Synthetic sequence",
        title="Sanity Test: Deliberate Repeat + Inversion",
        out_path=out_dir / "synthetic_repeat_inversion.png",
        marker_size=8,
    )
    print(f"Saved synthetic test plot to {out_dir / 'synthetic_repeat_inversion.png'}")


def run_control_checks_and_benchmarks(data_dir: Path) -> None:
    phix = load_fasta(data_dir / "NC_001422.1.fasta")
    sars2 = load_fasta(data_dir / "NC_045512.2.fasta")
    sars1 = load_fasta(data_dir / "NC_004718.3.fasta")

    print("\n--- k-mer Jaccard Sanity Checks (k=11) ---")
    for name, a, b in [
        ("phiX174 vs phiX174 (self-check)", phix, phix),
        ("SARS-CoV-2 vs phiX174 (negative control)", sars2, phix),
    ]:
        score, shared, total = jaccard_similarity(a, b, k=11)
        print(f"  {name:42s} | Score: {score:.4f} | Shared: {shared:,} / {total:,}")

    print("\n--- Benchmarks: find_matches (k=11) ---")
    for label, a, b in [
        ("phiX174 self-comparison", phix, phix),
        ("SARS-CoV-2 vs SARS-CoV", sars2, sars1),
    ]:
        start = time.perf_counter()
        xs, _ = find_matches(a, b, k=11)
        elapsed = time.perf_counter() - start
        print(f"  {label:26s} | {elapsed:.4f} s | {len(xs):,} matches")


if __name__ == "__main__":
    out = Path("results") / "sanity_checks"
    run_synthetic_inversion_test(out)
    data = Path("data")
    if all((data / f).is_file() for f in ("NC_001422.1.fasta", "NC_045512.2.fasta", "NC_004718.3.fasta")):
        run_control_checks_and_benchmarks(data)
    else:
        print("\nFASTA files not found in data/; skipped genome controls & benchmarks.")
