from biotoolkit.lab6_motif_search import (
    hamming,
    total_distance,
    brute_force_median,
    nearest_windows,
    median_string_bb,
)

dna = [
    "ACGTTTGACCGA",
    "TTACGTAGGCAT",
    "GGACGTCTATTC",
    "CCATACGTAGGA"
]

print("Brute Force:", brute_force_median(dna, 4))
print("Nearest Windows:", nearest_windows("ACGT", dna))
print("Branch and Bound:", median_string_bb(dna, 4))