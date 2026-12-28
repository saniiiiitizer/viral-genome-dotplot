"""Alignment-free similarity metrics: k-mer Jaccard index and Mash distance."""

import math
from typing import Set, Tuple

from src.io_utils import is_valid_kmer


def get_kmers(seq: str, k: int) -> Set[str]:
    """Return the set of unique valid (ACGT-only) k-mers in seq."""
    if k <= 0:
        raise ValueError(f"k must be positive, got {k}")
    s = seq.upper()
    if len(s) < k:
        return set()
    return {
        word
        for i in range(len(s) - k + 1)
        if is_valid_kmer(word := s[i : i + k])
    }


def jaccard_similarity(
    seq_a: str,
    seq_b: str,
    k: int = 11,
) -> Tuple[float, int, int]:
    """Compute k-mer Jaccard similarity between two DNA sequences.

    Returns (jaccard_score, intersection_size, union_size).
    """
    set_a = get_kmers(seq_a, k)
    set_b = get_kmers(seq_b, k)

    intersection = len(set_a & set_b)
    union = len(set_a | set_b)
    if union == 0:
        return 0.0, 0, 0
    return intersection / union, intersection, union


def mash_distance(
    seq_a: str,
    seq_b: str,
    k: int = 11,
) -> Tuple[float, float, float]:
    """Estimate Mash distance and sequence identity from k-mer Jaccard index.

    Returns (distance, estimated_identity, jaccard_score).
    """
    j, _, _ = jaccard_similarity(seq_a, seq_b, k=k)
    if j == 0.0:
        return 1.0, 0.0, j
    if j == 1.0:
        return 0.0, 1.0, j

    d = -(1.0 / k) * math.log((2.0 * j) / (1.0 + j))
    estimated_identity = max(0.0, 1.0 - d)
    return d, estimated_identity, j
