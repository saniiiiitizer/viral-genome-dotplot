"""k-mer indexing, reverse-complement transform, and exact match finding."""

from collections import defaultdict
from typing import Dict, List, Tuple

from src.io_utils import is_valid_kmer

COMPLEMENT_TABLE = str.maketrans("ACGTacgt", "TGCAtgca")


def reverse_complement(seq: str) -> str:
    """Return the uppercase reverse complement of a DNA sequence.

    Non-ACGT characters (e.g., 'N' or other IUPAC ambiguity codes) are preserved.
    """
    return seq.upper()[::-1].translate(COMPLEMENT_TABLE)


def find_matches(
    seq_a: str,
    seq_b: str,
    k: int = 11,
    skip_ambiguous: bool = True,
) -> Tuple[List[int], List[int]]:
    """Find all exact k-mer matches between seq_a (x) and seq_b (y).

    Returns (xs, ys) of 0-based start coordinates.
    """
    if k <= 0:
        raise ValueError(f"k must be positive, got {k}")

    a = seq_a.upper()
    b = seq_b.upper()
    if len(a) < k or len(b) < k:
        return [], []

    index: Dict[str, List[int]] = defaultdict(list)
    for i in range(len(a) - k + 1):
        word = a[i : i + k]
        if skip_ambiguous and not is_valid_kmer(word):
            continue
        index[word].append(i)

    xs: List[int] = []
    ys: List[int] = []
    for j in range(len(b) - k + 1):
        word = b[j : j + k]
        if skip_ambiguous and not is_valid_kmer(word):
            continue
        for i in index.get(word, ()):
            xs.append(i)
            ys.append(j)

    return xs, ys


def find_inversion_matches(
    seq_a: str,
    seq_b: str,
    k: int = 11,
    skip_ambiguous: bool = True,
) -> Tuple[List[int], List[int]]:
    """Find reverse-complement k-mer matches mapped back to original seq_b coords."""
    rc_b = reverse_complement(seq_b)
    rx, rj = find_matches(seq_a, rc_b, k=k, skip_ambiguous=skip_ambiguous)
    len_b = len(seq_b)
    ry = [len_b - k - j for j in rj]
    return rx, ry
