"""FASTA file loading and basic DNA sequence utilities."""

from pathlib import Path
from typing import Set

VALID_BASES: Set[str] = {"A", "C", "G", "T"}


def load_fasta(path: Path | str) -> str:
    """Load a FASTA file into a single uppercase nucleotide string.

    Ignores header lines starting with '>' and strips whitespace.
    Raises FileNotFoundError if missing, or ValueError if empty.
    """
    fasta_path = Path(path)
    if not fasta_path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    with fasta_path.open("r", encoding="utf-8") as f:
        seq = "".join(
            line.strip() for line in f if not line.startswith(">")
        ).upper()

    if not seq:
        raise ValueError(f"No sequence data found in {fasta_path}")
    return seq


def is_valid_kmer(word: str) -> bool:
    """Return True if a k-mer contains only standard DNA bases (A, C, G, T)."""
    return set(word).issubset(VALID_BASES)
