from itertools import product

from .lab1_dna import _normalize_dna

ALPHABET = "ACGT"


def _check(dna: list, l: int) -> list:
    """Return the sequences in uppercase after validating them against l."""
    seqs = [_normalize_dna(s) for s in dna]
    if not seqs:
        raise ValueError("At least one DNA sequence is required")
    if l < 1 or l > min(len(s) for s in seqs):
        raise ValueError("Motif length must be between 1 and the shortest sequence length")
    return seqs


def hamming(a: str, b: str) -> int:
    """Return the number of mismatches between two strings of equal length."""
    if len(a) != len(b):
        raise ValueError("Hamming distance needs strings of equal length")
    return sum(x != y for x, y in zip(a.upper(), b.upper()))


def total_distance(w: str, dna: list) -> int:
    """Return the sum over all sequences of the distance to the closest window."""
    w = _normalize_dna(w)
    l = len(w)
    dna = _check(dna, l)
    return sum(min(hamming(w, s[i:i + l]) for i in range(len(s) - l + 1)) for s in dna)


def brute_force_median(dna: list, l: int) -> tuple:
    """Try all 4**l words; return (median string, total distance)."""
    dna = _check(dna, l)
    best = min(("".join(w) for w in product(ALPHABET, repeat=l)),
               key=lambda w: total_distance(w, dna))
    return best, total_distance(best, dna)


def nearest_windows(v: str, dna: list) -> list:
    """Return the 1-based start of the closest window to v in each sequence."""
    v = _normalize_dna(v)
    l, out = len(v), []
    for s in _check(dna, l):
        d = [hamming(v, s[i:i + l]) for i in range(len(s) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna: list, l: int) -> tuple:
    """Branch and bound search.

    Return (median string, total distance, vertices visited, leaves examined).
    """
    dna = _check(dna, l)
    best = [None, float("inf")]
    visited = [0]
    leaves = [0]

    def visit(p: str) -> None:
        visited[0] += 1
        if p and total_distance(p, dna) >= best[1]:
            return  # bypass
        if len(p) == l:
            leaves[0] += 1
            best[0], best[1] = p, total_distance(p, dna)
            return
        for c in ALPHABET:
            visit(p + c)

    visit("")
    return best[0], best[1], visited[0], leaves[0]
