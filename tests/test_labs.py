import unittest

from biotoolkit.lab1_dna import (
    complement,
    reverse_complement,
    gc_content,
    hydrogen_bonds,
    is_palindromic_site,
    find_sites,
    most_gc_rich_window,
    parse_fasta,
    storage_mb,
)

from biotoolkit.lab6_motif_search import (
    hamming,
    total_distance,
    brute_force_median,
    nearest_windows,
    median_string_bb,
)


SAMPLE = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"

FASTA = """>seq1 test
ATGCGTTAGCGGCCATTGAATTCAAGCTTGG
GGCCCGATATATTAGCGCGCGCGAATT
>seq2
TTTTAAAATATATATAGAATTCAAAA
"""

OFFICIAL_DNA = [
    "ACGTTTGACCGA",
    "TTACGTAGGCAT",
    "GGACGTCTATTC",
    "CCATACGTAGGA",
]


class TestLab1DNA(unittest.TestCase):

    def test_complement(self):
        self.assertEqual(complement("ATGCGTTAGC"), "TACGCAATCG")

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ATGCGTTAGC"), "GCTAACGCAT")

    def test_gc_content(self):
        self.assertEqual(gc_content("ATGCGTTAGC"), 0.5)
        self.assertAlmostEqual(gc_content("GATTACAGG"), 0.4444444444, places=6)
        self.assertEqual(gc_content(""), 0.0)

    def test_hydrogen_bonds(self):
        self.assertEqual(hydrogen_bonds("GATTACA"), 16)

    def test_palindromic_sites(self):
        self.assertTrue(is_palindromic_site("GAATTC"))
        self.assertTrue(is_palindromic_site("GGCC"))
        self.assertFalse(is_palindromic_site("GAATTG"))

    def test_find_sites_expected_positions(self):
        self.assertEqual(find_sites(SAMPLE, "GAATTC"), [18])
        self.assertEqual(find_sites(SAMPLE, "AAGCTT"), [24])
        self.assertEqual(find_sites(SAMPLE, "GGCC"), [11, 32])

    def test_find_sites_overlapping(self):
        self.assertEqual(find_sites("AAAAA", "AAA"), [1, 2, 3])

    def test_gc_rich_window(self):
        self.assertEqual(
            most_gc_rich_window(SAMPLE, 20),
            (17, "GAATTCAAGCTTGGGGCCCG", 0.6)
        )

    def test_parse_fasta(self):
        result = parse_fasta(FASTA)

        self.assertEqual(list(result), ["seq1", "seq2"])

        self.assertEqual(len(result["seq1"]), 58)
        self.assertAlmostEqual(
            gc_content(result["seq1"]), 0.5172413793, places=6
        )

        self.assertEqual(len(result["seq2"]), 26)
        self.assertAlmostEqual(
            gc_content(result["seq2"]), 0.0769230769, places=6
        )

    def test_storage_mb(self):
        self.assertEqual(storage_mb(3_100_000_000, 2), 775.0)

    def test_lowercase_normalization(self):
        self.assertEqual(reverse_complement("atgc"), "GCAT")

    def test_empty_sequence_behavior(self):
        self.assertEqual(complement(""), "")
        self.assertEqual(reverse_complement(""), "")
        self.assertEqual(find_sites("", "A"), [])

    def test_invalid_nucleotide(self):
        with self.assertRaises(ValueError):
            complement("ATNX")

    def test_fasta_duplicate_and_sequence_before_header(self):
        with self.assertRaises(ValueError):
            parse_fasta(">x\nACGT\n>x\nTTTT")

        with self.assertRaises(ValueError):
            parse_fasta("ACGT\n>x")

    def test_gc_window_validation(self):
        with self.assertRaises(ValueError):
            most_gc_rich_window("ACGT", 5)

        with self.assertRaises(ValueError):
            most_gc_rich_window("ACGT", 0)

    def test_storage_validation(self):
        with self.assertRaises(ValueError):
            storage_mb(-1)


class TestLab6MotifSearch(unittest.TestCase):

    def test_hamming(self):
        self.assertEqual(hamming("ACGT", "ACGA"), 1)
        self.assertEqual(hamming("AAAA", "TTTT"), 4)
        self.assertEqual(hamming("ACGT", "ACGT"), 0)

    def test_hamming_different_lengths(self):
        with self.assertRaises(ValueError):
            hamming("ACG", "ACGT")

    def test_hamming_lowercase(self):
        self.assertEqual(hamming("acgt", "ACGA"), 1)
        self.assertEqual(hamming("A", "a"), 0)

    def test_total_distance(self):
        dna = ["CGGC", "TTCC", "ATCT"]
        self.assertEqual(total_distance("TC", dna), 1)

    def test_brute_force_median(self):
        dna = ["CGGC", "TTCC", "ATCT"]
        self.assertEqual(brute_force_median(dna, 2), ("TC", 1))

    def test_nearest_windows(self):
        dna = ["CGGC", "TTCC", "ATCT"]
        self.assertEqual(nearest_windows("TC", dna), [3, 2, 2])

    def test_median_string_bb(self):
        dna = ["CGGC", "TTCC", "ATCT"]

        result = median_string_bb(dna, 2)

        self.assertEqual(result[:2], ("TC", 1))
        self.assertGreater(result[2], 0)
        self.assertGreater(result[3], 0)

    def test_official_median_string_bb(self):
        self.assertEqual(
            median_string_bb(OFFICIAL_DNA, 4),
            ("ACGT", 0, 33, 4)
        )

    def test_empty_dna(self):
        with self.assertRaises(ValueError):
            total_distance("AC", [])

    def test_invalid_motif_length(self):
        with self.assertRaises(ValueError):
            median_string_bb(["ACGT"], 5)

    def test_total_distance_motif_too_long(self):
        with self.assertRaises(ValueError):
            total_distance("ACGTA", ["ACGT"])

    def test_nearest_windows_motif_too_long(self):
        with self.assertRaises(ValueError):
            nearest_windows("ACGTA", ["ACGT"])

    def test_brute_force_motif_too_long(self):
        with self.assertRaises(ValueError):
            brute_force_median(["ACGT"], 5)

    def test_median_string_bb_motif_too_long(self):
        with self.assertRaises(ValueError):
            median_string_bb(["ACGT"], 5)

    def test_lowercase_dna(self):
        self.assertEqual(hamming("acgt", "ACGA"), 1)


if __name__ == "__main__":
    unittest.main()