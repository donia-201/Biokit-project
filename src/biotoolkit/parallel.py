from concurrent.futures import ProcessPoolExecutor
from itertools import product
import math
from .lab5_motif_score import consensus_score


def search_motif_chunk(task: tuple[list[str], int, list[int]]) -> tuple[tuple[int, ...] | None, int]:
    dna, l, first_positions = task
    best_positions: tuple[int, ...] | None = None
    best_score: int = -1
    remaining_positions = [ range(1, len(seq) - l + 2) for seq in dna[1:]]
    for first_position in first_positions:
        combinations = product(*remaining_positions)

        for other_positions in combinations:
            positions = (first_position,) + other_positions
            current_score = consensus_score(dna, positions, l)

            if current_score > best_score:
                best_score = current_score
                best_positions = positions

    return best_positions, best_score


def parallel_brute_force_motif( dna: list[str], l: int, jobs: int = 1) -> tuple[tuple[int, ...] | None, int]:

    if not isinstance(jobs, int) or isinstance(jobs, bool) or jobs < 1:
        raise ValueError("jobs must be a positive integer")

    if not dna:
        raise ValueError("DNA sequences cannot be empty")

    if not isinstance(l, int) or isinstance(l, bool) or l < 1:
        raise ValueError("motif length must be a positive integer")

    if any(len(seq) < l for seq in dna):
        raise ValueError("motif length exceeds a DNA sequence")
    first_positions = list(range(1, len(dna[0]) - l + 2))

    
    chunk_size = math.ceil(len(first_positions) / jobs)
    chunks = [ first_positions[i:i + chunk_size] for i in range(0, len(first_positions), chunk_size) ]
    tasks = [ (dna, l, chunk) for chunk in chunks ]

    with ProcessPoolExecutor(max_workers=jobs) as executor:
        results = list( executor.map(search_motif_chunk, tasks)  )

    valid_results = [ result for result in results if result[0] is not None]
    best_positions, best_score = min( valid_results, key=lambda result: (-result[1], result[0]))
    return best_positions, best_score
