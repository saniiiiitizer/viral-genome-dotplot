"""Unit tests for core sequence, k-mer, CGR, and similarity functions."""

import unittest

from src.cgr import compute_cgr
from src.kmer import find_inversion_matches, find_matches, reverse_complement
from src.metrics import get_kmers, jaccard_similarity, mash_distance


class TestViralDotPlotCore(unittest.TestCase):
    def test_reverse_complement_case_and_ambiguous(self) -> None:
        self.assertEqual(reverse_complement("acgtN"), "NACGT")

    def test_find_matches_skips_ambiguous(self) -> None:
        a = "ACGT" + "NNNN" + "ACGT"
        xs, ys = find_matches(a, a, k=4, skip_ambiguous=True)
        # Only the two ACGT k-mers should match (at positions 0 and 8)
        self.assertEqual(set(zip(xs, ys)), {(0, 0), (0, 8), (8, 0), (8, 8)})

    def test_find_matches_edge_cases(self) -> None:
        self.assertEqual(find_matches("AC", "AC", k=5), ([], []))
        with self.assertRaises(ValueError):
            find_matches("ACGT", "ACGT", k=0)

    def test_inversion_coordinate_mapping(self) -> None:
        # 'ACGTACGT' is a palindrome; reversed copy maps cleanly back
        seq = "AAAACCCCGGGGTTTT"
        rc = reverse_complement(seq)
        rx, ry = find_inversion_matches(seq, rc, k=4)
        self.assertIn((0, len(rc) - 4), set(zip(rx, ry)))

    def test_get_kmers_rejects_iupac(self) -> None:
        kmers = get_kmers("ACGTRACGT", k=4)
        self.assertEqual(kmers, {"ACGT"})

    def test_jaccard_and_mash_extremes(self) -> None:
        j_self, _, _ = jaccard_similarity("ACGTACGT", "ACGTACGT", k=4)
        self.assertEqual(j_self, 1.0)
        d_self, id_self, _ = mash_distance("ACGTACGT", "ACGTACGT", k=4)
        self.assertEqual((d_self, id_self), (0.0, 1.0))

        d_diff, id_diff, j_diff = mash_distance("AAAAAAAA", "CCCCCCCC", k=4)
        self.assertEqual((d_diff, id_diff, j_diff), (1.0, 0.0, 0.0))

    def test_cgr_skips_invalid_bases(self) -> None:
        xs, ys = compute_cgr("ACNGT")
        self.assertEqual(len(xs), 4)
        self.assertEqual(len(ys), 4)


if __name__ == "__main__":
    unittest.main()
