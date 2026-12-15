import unittest
from biotoolkit.lab1_dna import (
    complement, reverse_complement, gc_content, hydrogen_bonds,
    is_palindromic_site, find_sites, most_gc_rich_window, parse_fasta, storage_mb,
)
from biotoolkit.lab5_motif_score import ( profile, consensus, score, info_content, windows, greedy_motif_search, brute_force_motif, brute_force_motif_parallel)

SAMPLE = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"
FASTA = ">seq1 test\nATGCGTTAGCGGCCATTGAATTCAAGCTTGG\nGGCCCGATATATTAGCGCGCGCGAATT\n>seq2\nTTTTAAAATATATATAGAATTCAAAA\n"

class TestLab1DNA(unittest.TestCase):
    def test_complement(self): self.assertEqual(complement("ATGCGTTAGC"), "TACGCAATCG")
    def test_reverse_complement(self): self.assertEqual(reverse_complement("ATGCGTTAGC"), "GCTAACGCAT")
    def test_gc_content(self):
        self.assertEqual(gc_content("ATGCGTTAGC"), 0.5)
        self.assertAlmostEqual(gc_content("GATTACAGG"), 0.4444444444, places=6)
        self.assertEqual(gc_content(""), 0.0)
    def test_hydrogen_bonds(self): self.assertEqual(hydrogen_bonds("GATTACA"), 16)
    def test_palindromic_sites(self):
        self.assertTrue(is_palindromic_site("GAATTC")); self.assertTrue(is_palindromic_site("GGCC")); self.assertFalse(is_palindromic_site("GAATTG"))
    def test_find_sites_expected_positions(self):
        self.assertEqual(find_sites(SAMPLE, "GAATTC"), [18])
        self.assertEqual(find_sites(SAMPLE, "AAGCTT"), [24])
        self.assertEqual(find_sites(SAMPLE, "GGCC"), [11, 32])
    def test_find_sites_overlapping(self): self.assertEqual(find_sites("AAAAA", "AAA"), [1, 2, 3])
    def test_gc_rich_window(self): self.assertEqual(most_gc_rich_window(SAMPLE, 20), (17, "GAATTCAAGCTTGGGGCCCG", 0.6))
    def test_parse_fasta(self):
        result = parse_fasta(FASTA)
        self.assertEqual(list(result), ["seq1", "seq2"])
        self.assertEqual(len(result["seq1"]), 58); self.assertAlmostEqual(gc_content(result["seq1"]), 0.5172413793, places=6)
        self.assertEqual(len(result["seq2"]), 26); self.assertAlmostEqual(gc_content(result["seq2"]), 0.0769230769, places=6)
    def test_storage_mb(self): self.assertEqual(storage_mb(3_100_000_000, 2), 775.0)
    def test_lowercase_normalization(self): self.assertEqual(reverse_complement("atgc"), "GCAT")
    def test_empty_sequence_behavior(self):
        self.assertEqual(complement(""), ""); self.assertEqual(reverse_complement(""), ""); self.assertEqual(find_sites("", "A"), [])
    def test_invalid_nucleotide(self):
        with self.assertRaises(ValueError): complement("ATNX")
    def test_fasta_duplicate_and_sequence_before_header(self):
        with self.assertRaises(ValueError): parse_fasta(">x\nACGT\n>x\nTTTT")
        with self.assertRaises(ValueError): parse_fasta("ACGT\n>x")
    def test_gc_window_validation(self):
        with self.assertRaises(ValueError): most_gc_rich_window("ACGT", 5)
        with self.assertRaises(ValueError): most_gc_rich_window("ACGT", 0)
    def test_storage_validation(self):
        with self.assertRaises(ValueError): storage_mb(-1)


class TestLab5Motif(unittest.TestCase):
    def test_profile(self):
        result = profile(["AT", "AG"])

        self.assertEqual(result["A"], [2, 0])
        self.assertEqual(result["C"], [0, 0])
        self.assertEqual(result["G"], [0, 1])
        self.assertEqual(result["T"], [0, 1])

    def test_consensus(self):
        self.assertEqual(consensus(["AT", "AG"]), "AT")

    def test_score(self):
        self.assertEqual(score(["AT", "AT"]), 4)
        self.assertEqual(score(["AT", "AG"]), 3)

    def test_info_content(self):
        self.assertAlmostEqual(info_content([2, 2]), 1.0)
        self.assertAlmostEqual(info_content([4, 0, 0, 0]), 2.0)

    def test_windows(self): self.assertEqual( windows("ACGT", 2), ["AC", "CG", "GT"] )

    def test_greedy_search(self):
        result = greedy_motif_search( ["ACGT", "ACGT", "ACGT"], 2 )

        self.assertEqual(len(result), 3)
        self.assertTrue(all(len(motif) == 2 for motif in result))

    # Test serial brute-force search.
    def test_brute_force(self):
        positions, result_score = brute_force_motif(
            ["ACGT", "ACGT"], 2 )

        self.assertEqual(positions, (1, 1))
        self.assertEqual(result_score, 4)

    def test_parallel_brute_force(self):
        positions, result_score = brute_force_motif_parallel(
            ["ACGT", "ACGT"],
            2,
            2
        )

        self.assertEqual(positions, (1, 1))
        self.assertEqual(result_score, 4)

    def test_serial_and_parallel_agree(self):
        dna = ["ACGT", "ACGT", "ACGT"]

        serial_result = brute_force_motif(dna, 2)
        parallel_result = brute_force_motif_parallel(dna, 2, 2)

        self.assertEqual(serial_result, parallel_result)

    def test_invalid_jobs(self):
        with self.assertRaises(ValueError):
            brute_force_motif_parallel(["ACGT", "ACGT"], 2, 0)

    def test_invalid_motif_length(self):
        with self.assertRaises(ValueError):
            brute_force_motif_parallel(["ACGT", "ACGT"], 5, 2)


if __name__ == "__main__": unittest.main()
