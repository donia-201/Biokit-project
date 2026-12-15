
from collections import Counter
from itertools import product
import math
def profile(sub: list[str]) -> dict[str, list[int]]:
    # Get the length of the motifs.
    l = len(sub[0])
    return {
        b: [sum(s[i] == b for s in sub) for i in range(l)] for b in "ACGT"
    }


def consensus(sub: list[str]) -> str:
    # Get the length of the motifs.
    l = len(sub[0])
    return "".join( Counter(s[i] for s in sub).most_common(1)[0][0]for i in range(l))

def score(sub: list[str]) -> int:
    # Calculate the profile matrix.
    p = profile(sub)
    return sum( max(p[b][i] for b in "ACGT")for i in range(len(sub[0])) )

def info_content(counts: list[int]) -> float:
    # Calculate the total number of nucleotides in the column.
    t = sum(counts)
    return 2 + sum( (c / t) * math.log2(c / t) for c in counts if c > 0 )


def consensus_score(dna: list[str],  s: tuple[int, ...], l: int) -> int:
    motifs = [seq[p - 1:p - 1 + l]for seq, p in zip(dna, s) ]
    # Calculate the score of the extracted motifs.
    return score(motifs)


def windows(s: str, l: int) -> list[str]:
    # Generate every substring of length l.
    # The final starting index is len(s) - l.
    return [s[i:i + l]  for i in range(len(s) - l + 1)]


def greedy_motif_search(dna: list[str], l: int) -> list[str]:
    bp = max(
        (
            (a, b)
            for a in windows(dna[0], l)
            for b in windows(dna[1], l)
        ),
        key=lambda ab: score(list(ab))
    )

    # Convert the selected pair into a list of motifs.
    ch = list(bp)

    # Process all remaining DNA sequences.
    for s in dna[2:]:
        best_window = max(windows(s, l),key=lambda w: score(ch + [w]))
        ch.append(best_window)
    return ch


def brute_force_motif(dna: list[str],l: int) -> tuple[tuple[int, ...] | None, int]:
    best: tuple[int, ...] | None = None
    bs: int = -1
    for sv in product( *[   range(1, len(s) - l + 2)   for s in dna]):
        sc = consensus_score(dna, sv, l)
        if sc > bs:
            best = sv
            bs = sc
    return best, bs


def brute_force_motif_parallel(dna: list[str],l: int,jobs: int = 1) -> tuple[tuple[int, ...] | None, int]:
    from .parallel import parallel_brute_force_motif
    return parallel_brute_force_motif(dna, l, jobs)
