import unittest
from collections import Counter

from biotoolkit.lab1_dna import (
    complement, reverse_complement, gc_content, hydrogen_bonds,
    is_palindromic_site, find_sites, most_gc_rich_window, parse_fasta, storage_mb,
)
from biotoolkit.lab5_motif_score import ( profile, consensus, score, info_content, windows, greedy_motif_search, brute_force_motif, brute_force_motif_parallel)

from biotoolkit.lab3_pdp_brute import (
    brute_force_pdp, delta_multiset, mirror, n_from_len,
)

from biotoolkit.lab4_pdp_bb import distances, partial_digest, spdp

from biotoolkit.lab6_motif_search import (
    hamming, total_distance, brute_force_median,
    nearest_windows, median_string_bb,
)

from biotoolkit.lab7_rearrangements import (
    reverse, simple_reversal_sort, bfs_distances, pancake_sort,
)


SAMPLE = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"

FASTA = (
    ">seq1 test\n"
    "ATGCGTTAGCGGCCATTGAATTCAAGCTTGG\n"
    "GGCCCGATATATTAGCGCGCGCGAATT\n"
    ">seq2\n"
    "TTTTAAAATATATATAGAATTCAAAA\n"
)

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
        self.assertAlmostEqual(gc_content(result["seq1"]), 0.5172413793, places=6)
        self.assertEqual(len(result["seq2"]), 26)
        self.assertAlmostEqual(gc_content(result["seq2"]), 0.0769230769, places=6)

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

"//////////////////////////////////////////////////////////////////////"
class TestLab3PDPBrute(unittest.TestCase):
    """Lab 3: Brute Force Partial Digest Problem."""

    def test_delta_multiset_basic(self):
        self.assertEqual(
            sorted(delta_multiset([0, 2, 4, 7, 10]).elements()),
            [2, 2, 3, 3, 4, 5, 6, 7, 8, 10],
        )

    def test_delta_multiset_task1(self):
        self.assertEqual(
            sorted(delta_multiset([0, 3, 5, 9]).elements()),
            [2, 3, 4, 5, 6, 9],
        )

    def test_n_from_len_valid_and_invalid(self):
        self.assertEqual(n_from_len(10), 5)
        self.assertIsNone(n_from_len(5))
        self.assertEqual(n_from_len(0), 1)

    def test_mirror(self):
        self.assertEqual(mirror([0, 3, 6, 8, 10]), [0, 2, 4, 7, 10])

    def test_brute_force_pdp_running_example(self):
        L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
        self.assertEqual(
            brute_force_pdp(L),
            [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]],
        )

    def test_brute_force_pdp_small(self):
        self.assertEqual(
            brute_force_pdp([1, 2, 3]),
            [[0, 1, 3], [0, 2, 3]],
        )

    def test_brute_force_pdp_empty(self):
        self.assertEqual(brute_force_pdp([]), [])

"////////////////////////////////////////////////////////////////////////////////////"
class TestLab4(unittest.TestCase):
    """Lab 4: Branch and Bound PDP + SPDP."""

    def test_distances_basic(self):
        self.assertEqual(distances(5, [0, 2, 7, 10]), Counter({5: 2, 3: 1, 2: 1}))

    def test_partial_digest_regression(self):
        L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
        sols, stats = partial_digest(L)
        self.assertEqual(sols, [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual(stats, {"calls": 7, "tested": 10})

    def test_partial_digest_empty(self):
        sols, stats = partial_digest([])
        self.assertEqual(sols, [])
        self.assertEqual(stats, {"calls": 0, "tested": 0})

    def test_partial_digest_small(self):
        sols, stats = partial_digest([1, 2, 3])
        self.assertEqual(sols, [[0, 1, 3], [0, 2, 3]])

    def test_spdp(self):
        w, pairs, maps = spdp([2, 4, 5, 9, 10, 12], [2, 2, 5, 5])
        self.assertEqual(w, 14)
        self.assertEqual(pairs, [(2, 12), (4, 10), (5, 9)])
        self.assertEqual(maps, [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]])

"////////////////////////////////////////////////////////////////"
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

    def test_official_vectors(self):
        self.assertEqual(brute_force_median(OFFICIAL_DNA, 4), ("ACGT", 0))
        self.assertEqual(nearest_windows("ACGT", OFFICIAL_DNA), [1, 3, 3, 5])
        self.assertEqual(hamming("AAAAAA", "ACAAAC"), 2)
        self.assertEqual(total_distance("AC", ["GGACTT", "TTCAGG"]), 1)

    def test_lowercase_bb(self):
        low = [s.lower() for s in OFFICIAL_DNA]
        self.assertEqual(median_string_bb(low, 4), ("ACGT", 0, 33, 4))

    def test_invalid_symbol(self):
        with self.assertRaises(ValueError):
            median_string_bb(["ACNGT"], 2)

"////////////////////////////////////////////////////////////////////////////////////////////////"
class TestLab7Rearrangements(unittest.TestCase):
    """Lab 7: Genome Rearrangements."""

    def test_reverse(self):
        self.assertEqual(
            reverse((1, 2, 3, 4, 5, 6), 2, 4),
            (1, 4, 3, 2, 5, 6)
        )

    def test_simple_reversal_sort(self):
        result = simple_reversal_sort((2, 3, 4, 5, 1))
        self.assertEqual(len(result), 2)
        self.assertEqual(
            result,
            [
                ((1, 5), (1, 5, 4, 3, 2)),
                ((2, 5), (1, 2, 3, 4, 5))
            ]
        )

    def test_bfs_distances(self):
        distances = bfs_distances(5)
        self.assertEqual(len(distances), 120)
        self.assertEqual(max(distances.values()), 4)
        self.assertEqual(distances[(2, 3, 4, 5, 1)], 2)

    def test_bfs_prefix_only(self):
        distances = bfs_distances(5, prefix_only=True)
        self.assertEqual(len(distances), 120)
        self.assertEqual(distances[(2, 3, 4, 5, 1)], 2)

    def test_pancake_sort(self):
        self.assertEqual(pancake_sort((3, 1, 4, 2)), [3, 4, 2, 3])

    def test_single_element(self):
        self.assertEqual(reverse((1,), 1, 1), (1,))
        self.assertEqual(simple_reversal_sort((1,)), [])
        self.assertEqual(bfs_distances(1), {(1,): 0})
        self.assertEqual(pancake_sort((1,)), [])

    def test_six_element_example(self):
        permutation = (6, 1, 2, 3, 4, 5)

        steps = simple_reversal_sort(permutation)
        distances = bfs_distances(6)

        self.assertEqual(len(steps), 5)
        self.assertEqual(distances[permutation], 2)
        self.assertEqual(max(distances.values()), 5)

        ratio = len(steps) / distances[permutation]
        self.assertEqual(ratio, 2.5)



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

