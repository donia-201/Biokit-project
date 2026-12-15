
# BioKit - Lab 2 operations.

# Public functions:
#     transcribe(dna)
#     translate(mrna)
#     classify(original, mutated)
#     pcr_copies(cycles, efficiency=1.0)
#     cycles_needed(target, efficiency=1.0)
#     digest(seq, site, cut_offset)
#     copy_sequential(s, n)
#     copy_doubling(s, n)

# Sequence policy:
# - DNA inputs accept A, C, G, T (upper- or lowercase).
# - mRNA inputs accept A, C, G, U (upper- or lowercase).
# - Empty sequences are allowed where meaningful.
# - Invalid symbols or invalid numeric arguments raise ValueError or TypeError.
# - Translation starts at the first AUG, stops at the first stop codon,
#   and ignores an incomplete trailing codon.
# - Digest returns fragment STRINGS, not lengths.
# - Copy functions return (list_of_copies, operation_count).



from math import isfinite


BASES = "TCAG"

AMINO = (
    "FFLLSSSSYY**CC*W"
    "LLLLPPPPHHQQRRRR"
    "IIIMTTTTNNKKSSRR"
    "VVVVAAAADDEEGGGG"
)

CODON_TABLE = {
    a + b + c: AMINO[16 * i + 4 * j + k]
    for i, a in enumerate(BASES)
    for j, b in enumerate(BASES)
    for k, c in enumerate(BASES)
}


def _normalize_dna(dna):
   
    if not isinstance(dna, str):
        raise TypeError("DNA sequence must be a string.")

    dna = dna.upper()

    if any(base not in "ACGT" for base in dna):
        raise ValueError("DNA sequence may contain only A, C, G, and T.")

    return dna


def _normalize_rna(mrna):
  
    if not isinstance(mrna, str):
        raise TypeError("mRNA sequence must be a string.")

    mrna = mrna.upper()

    if any(base not in "ACGU" for base in mrna):
        raise ValueError("mRNA sequence may contain only A, C, G, and U.")

    return mrna


def _validate_non_negative_integer(value, name):

    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an integer.")

    if value < 0:
        raise ValueError(f"{name} must be non-negative.")


def transcribe(dna):

    dna = _normalize_dna(dna)
    return dna.replace("T", "U")


def translate(mrna):

    mrna = _normalize_rna(mrna)

    start = mrna.find("AUG")
    if start == -1:
        return ""

    protein = []


    for i in range(start, len(mrna) - 2, 3):
        codon = mrna[i:i + 3]

        # The table uses T (DNA alphabet), while mRNA uses U.
        dna_style_codon = codon.replace("U", "T")
        amino_acid = CODON_TABLE[dna_style_codon]

        if amino_acid == "*":
            break

        protein.append(amino_acid)

    return "".join(protein)


def classify(original, mutated):

    original = _normalize_rna(original)
    mutated = _normalize_rna(mutated)

    length_difference = len(mutated) - len(original)

    if length_difference % 3 != 0:
        return "Frameshift"

    original_protein = translate(original)
    mutated_protein = translate(mutated)

    if original_protein == mutated_protein:
        return "Silent"

    if (
        len(mutated_protein) < len(original_protein)
        and original_protein.startswith(mutated_protein)
    ):
        return "Nonsense"

    return "Missense"


def pcr_copies(cycles, efficiency=1.0):

    _validate_non_negative_integer(cycles, "cycles")

    if isinstance(efficiency, bool) or not isinstance(efficiency, (int, float)):
        raise TypeError("efficiency must be a number.")

    if not isfinite(efficiency) or not 0 <= efficiency <= 1:
        raise ValueError("efficiency must be between 0 and 1.")

    return (1 + efficiency) ** cycles


def cycles_needed(target, efficiency=1.0):
   
    if isinstance(target, bool) or not isinstance(target, (int, float)):
        raise TypeError("target must be a number.")

    if not isfinite(target) or target <= 0:
        raise ValueError("target must be a positive finite number.")

    if isinstance(efficiency, bool) or not isinstance(efficiency, (int, float)):
        raise TypeError("efficiency must be a number.")

    if not isfinite(efficiency) or not 0 <= efficiency <= 1:
        raise ValueError("efficiency must be between 0 and 1.")

    if target <= 1:
        return 0

    if efficiency == 0:
        raise ValueError("target cannot be reached with zero efficiency.")

    cycles = 0
    while pcr_copies(cycles, efficiency) < target:
        cycles += 1

    return cycles


def digest(seq, site, cut_offset):

    seq = _normalize_dna(seq)
    site = _normalize_dna(site)

    if site == "":
        raise ValueError("restriction site must not be empty.")

    if isinstance(cut_offset, bool) or not isinstance(cut_offset, int):
        raise TypeError("cut_offset must be an integer.")

    if not 0 <= cut_offset <= len(site):
        raise ValueError("cut_offset must be between 0 and len(site).")

    cuts = []
    start = seq.find(site)

    while start != -1:
        cuts.append(start + cut_offset)
        # +1 deliberately allows overlapping recognition-site matches.
        start = seq.find(site, start + 1)

    fragments = []
    previous_cut = 0

    for cut in cuts + [len(seq)]:
        fragments.append(seq[previous_cut:cut])
        previous_cut = cut

    return fragments


def copy_sequential(s, n):

    if not isinstance(s, str):
        raise TypeError("s must be a string.")

    _validate_non_negative_integer(n, "n")

    copies = [s for _ in range(2 ** n)]
    return copies, 2 ** n


def copy_doubling(s, n):

    if not isinstance(s, str):
        raise TypeError("s must be a string.")

    _validate_non_negative_integer(n, "n")

    pool = [s]

    for _ in range(n):
        pool = pool + pool

    return pool, n


if __name__ == "__main__":

    dna = "ATGGCTTGGGGCTAA"

    print("1) Transcription:")
    mrna = transcribe(dna)
    print("DNA :", dna)
    print("mRNA:", mrna)

    print("\n2) Translation:")
    print("Protein:", translate(mrna))

    print("\n3) Mutation classification:")
    original = "AUGGCUUGGGGCUAA"
    examples = {
        "Silent": "AUGGCCUGGGGCUAA",
        "Missense": "AUGGAUUGGGGCUAA",
        "Nonsense": "AUGGCUUGAGGCUAA",
        "Frameshift": "AUGAGCUUGGGGCUAA",
    }
    for expected_type, changed in examples.items():
        print(expected_type, "->", classify(original, changed))

    print("\n4) PCR:")
    print("30 cycles, 100% efficiency:", pcr_copies(30, 1.0))
    print("Cycles for 10^6 at 100%:", cycles_needed(10**6, 1.0))
    print("Cycles for 10^9 at 90%:", cycles_needed(10**9, 0.9))

    print("\n5) Restriction digest:")
    fragments = digest("TTGAATTCAAGGGAATTCCCT", "GAATTC", 1)
    print("Fragments:", fragments)
    print("Fragment lengths:", [len(fragment) for fragment in fragments])

    print("\n6) String duplication:")
    sequential, sequential_operations = copy_sequential("ATGC", 10)
    doubling, doubling_rounds = copy_doubling("ATGC", 10)
    print("Sequential:", len(sequential), "copies,", sequential_operations, "operations")
    print("Doubling:", len(doubling), "copies,", doubling_rounds, "rounds")

