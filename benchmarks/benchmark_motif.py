
"""
Benchmark Lab 5: Brute-force Motif Search.

Compares the serial algorithm against parallel execution
using 2, 4, and 8 worker processes.
"""

import random
import time
import csv
from pathlib import Path
from statistics import median

from biotoolkit.lab5_motif_score import brute_force_motif
from biotoolkit.parallel import parallel_brute_force_motif


# --------------------------------------------------
# 1. Generate reproducible DNA sequences
# --------------------------------------------------

def generate_dna(seed=42):
    """Generate the same DNA input every time."""
    random.seed(seed)

    bases = "ACGT"

    # Generate 6 DNA sequences, each 15 bases long.
    dna = [
        "".join(random.choice(bases) for _ in range(15))
        for _ in range(6)
    ]

    return dna


# --------------------------------------------------
# 2. Measure execution time
# --------------------------------------------------

def measure_time(function, *args):
    """Run a function and return its result and execution time."""

    start = time.perf_counter()

    result = function(*args)

    end = time.perf_counter()

    elapsed = end - start

    return result, elapsed


# --------------------------------------------------
# 3. Run the benchmark
# --------------------------------------------------

def run_benchmark():

    # Generate fixed input using seed 42.
    dna = generate_dna(seed=42)

    # Motif length.
    motif_length = 5

    # Number of repetitions for timing.
    repeats = 3

    # Worker counts to test.
    worker_counts = [1, 2, 4, 8]

    print("=" * 65)
    print("LAB 5 - BRUTE FORCE MOTIF BENCHMARK")
    print("=" * 65)

    print("\nDNA input:")
    for sequence in dna:
        print(sequence)

    print("\nMotif length:", motif_length)
    print("Repetitions:", repeats)

    # --------------------------------------------------
    # 4. Measure serial execution
    # --------------------------------------------------

    serial_times = []
    serial_result = None

    print("\nRunning serial algorithm...")

    for _ in range(repeats):

        result, elapsed = measure_time(
            brute_force_motif,
            dna,
            motif_length
        )

        serial_times.append(elapsed)

        # Save the serial result.
        serial_result = result

    # Use median to reduce timing variation.
    serial_time = median(serial_times)

    print("Serial positions:", serial_result[0])
    print("Serial score:", serial_result[1])
    print(f"Serial time: {serial_time:.6f} seconds")

    # --------------------------------------------------
    # 5. Measure parallel execution
    # --------------------------------------------------

    results_table = []

    for jobs in worker_counts:

        if jobs == 1:
            # K=1 represents the serial baseline.
            parallel_time = serial_time
            parallel_result = serial_result

        else:

            execution_times = []
            parallel_result = None

            print(f"\nRunning parallel algorithm with K={jobs}...")

            for _ in range(repeats):

                result, elapsed = measure_time(
                    parallel_brute_force_motif,
                    dna,
                    motif_length,
                    jobs
                )

                execution_times.append(elapsed)
                parallel_result = result

            parallel_time = median(execution_times)

        # --------------------------------------------------
        # 6. Verify correctness
        # --------------------------------------------------

        if parallel_result != serial_result:
            raise AssertionError(
                f"Incorrect result for K={jobs}: "
                f"{parallel_result} != {serial_result}"
            )

        # --------------------------------------------------
        # 7. Calculate speedup
        # --------------------------------------------------

        speedup = serial_time / parallel_time

        results_table.append({
            "workers": jobs,
            "time": parallel_time,
            "speedup": speedup,
            "correct": True
        })

    # --------------------------------------------------
    # 8. Display benchmark results
    # --------------------------------------------------

    print("\n" + "=" * 65)
    print("BENCHMARK RESULTS")
    print("=" * 65)

    print(
        f"{'Workers':<12}"
        f"{'Time (s)':<18}"
        f"{'Speedup':<15}"
        f"{'Correct':<10}"
    )

    print("-" * 55)

    for row in results_table:

        print(
            f"{row['workers']:<12}"
            f"{row['time']:<18.6f}"
            f"{row['speedup']:<15.3f}"
            f"{row['correct']}"
        )

    # --------------------------------------------------
    # 9. Save results to CSV
    # --------------------------------------------------

    output_file = Path(__file__).with_name("motif_results.csv")

    with open(output_file, "w", newline="") as file:

        writer = csv.writer(file)

        writer.writerow([
            "Workers",
            "Execution Time (seconds)",
            "Speedup",
            "Correctness"
        ])

        for row in results_table:

            writer.writerow([
                row["workers"],
                f"{row['time']:.6f}",
                f"{row['speedup']:.3f}",
                row["correct"]
            ])

    print("\nResults saved to:", output_file)
    print("\nAll parallel results match the serial result.")


# --------------------------------------------------
# 10. Program entry point
# --------------------------------------------------

if __name__ == "__main__":
    run_benchmark()
