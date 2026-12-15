
"""Command-line interface for BioKit Labs 1 and 7."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

from . import lab1_dna as dna
from biotoolkit.lab5_motif_score import ( profile, consensus, score,info_content, greedy_motif_search, brute_force_motif,brute_force_motif_parallel)
from . import lab7_rearrangements as rearrangements


def _parse_permutation(value: str) -> tuple[int, ...]:
    try:
        permutation = tuple(int(x.strip()) for x in value.split(","))
    except ValueError:
        raise ValueError(
            "Invalid permutation. Use comma-separated integers, e.g. 3,1,4,2"
        )

    if not permutation:
        raise ValueError("Permutation cannot be empty")

    if sorted(permutation) != list(range(1, len(permutation) + 1)):
        raise ValueError(
            "Input must be a permutation of consecutive integers starting from 1"
        )

    return permutation


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="toolkit",
        description="BioKit command-line toolkit"
    )

    sub = parser.add_subparsers(dest="command", required=True)

    # ================= LAB 1 =================

    p = sub.add_parser("fasta", help="summarize FASTA records")
    p.add_argument("--input", required=True)
    p.add_argument("--window", type=int, default=None)

    for name, help_text in [
        ("complement", "DNA complement"),
        ("reverse-complement", "DNA reverse complement"),
        ("gc", "GC fraction"),
        ("bonds", "hydrogen-bond count")
    ]:
        q = sub.add_parser(name, help=help_text)
        q.add_argument("--sequence", required=True)

    p = sub.add_parser(
        "find-sites",
        help="find overlapping restriction-site occurrences"
    )
    p.add_argument("--sequence", required=True)
    p.add_argument("--site", required=True)

    p = sub.add_parser(
        "palindrome",
        help="test restriction-site reverse-complement palindrome"
    )
    p.add_argument("--site", required=True)

    p = sub.add_parser(
        "gc-window",
        help="find the most GC-rich window"
    )
    p.add_argument("--sequence", required=True)
    p.add_argument("--window", type=int, default=20)

    p = sub.add_parser(
        "storage",
        help="estimate DNA storage size"
    )
    p.add_argument("--bases", type=int, required=True)
    p.add_argument("--bits", type=int, default=2)

    motif = sub.add_parser("motif", help="Lab 5 motif analysis")
    motif.add_argument("dna", nargs="+", help="DNA sequences to analyze" )
    motif.add_argument( "-l", "--length", type=int, required=True, help="Length of the motif"  )
    motif.add_argument("-j", "--jobs", type=int, default=1, help="Number of parallel processes")
    motif.add_argument( "-a", "--algorithm", choices=["score", "greedy", "brute", "parallel"], default="parallel", help="Algorithm to execute" )

    gui = sub.add_parser("gui", help="open the optional Tkinter Lab 1 GUI")
    sub.add_parser("gui", help="open the optional Tkinter Lab 1 GUI")

    # ================= LAB 7 =================

    p = sub.add_parser(
        "reverse",
        help="reverse a segment of a permutation"
    )
    p.add_argument("--permutation", required=True)
    p.add_argument("--i", type=int, required=True)
    p.add_argument("--j", type=int, required=True)

    # reversals is the instructor-required command.
    # reversal-sort is kept as an alias for the old command.
    p = sub.add_parser(
        "reversals",
        aliases=["reversal-sort"],
        help="analyze a permutation using BFS and simple reversal sort"
    )
    p.add_argument("--permutation", required=True)

    p = sub.add_parser(
        "bfs",
        help="calculate exact reversal distances using BFS"
    )
    p.add_argument("--n", type=int, required=True)
    p.add_argument(
        "--prefix-only",
        action="store_true",
        help="use prefix reversals only"
    )
    p.add_argument(
        "--permutation",
        default=None,
        help="optional permutation to look up"
    )

    p = sub.add_parser(
        "pancake",
        help="sort using pancake prefix flips"
    )
    p.add_argument("--permutation", required=True)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:

        # ================= LAB 1 =================

        if args.command == "fasta":
            records = dna.parse_fasta(
                Path(args.input).read_text(encoding="utf-8")
            )

            print(f"Records: {len(records)}")

            for name, seq in records.items():
                print(
                    f"{name}: length={len(seq)}, "
                    f"GC={dna.gc_content(seq):.3f}"
                )

                if args.window is not None:
                    if 0 < args.window <= len(seq):
                        print(
                            "  GC-rich window (0-based): "
                            f"{dna.most_gc_rich_window(seq, args.window)}"
                        )
                    else:
                        print(
                            f"  GC-rich window: unavailable "
                            f"(window={args.window}, length={len(seq)})"
                        )

        elif args.command in {
            "complement", "reverse-complement", "gc", "bonds"
        }:
            seq = args.sequence

            result = {
                "complement": dna.complement,
                "reverse-complement": dna.reverse_complement,
                "gc": dna.gc_content,
                "bonds": dna.hydrogen_bonds
            }[args.command](seq)

            print(
                result if not isinstance(result, float)
                else f"{result:.6f}"
            )

        elif args.command == "find-sites":
            print(dna.find_sites(args.sequence, args.site))

        elif args.command == "palindrome":
            print(dna.is_palindromic_site(args.site))

        elif args.command == "gc-window":
            print(dna.most_gc_rich_window(args.sequence, args.window))

        elif args.command == "storage":
            print(f"{dna.storage_mb(args.bases, args.bits):.3f} MB")
        elif args.command == "motif":
            if args.length <= 0:
                raise ValueError("Motif length must be positive.")

            if args.jobs <= 0:
                raise ValueError("Number of processes must be positive.")
            sequences = [seq.upper() for seq in args.dna]

            if any(len(seq) < args.length for seq in sequences):
                raise ValueError("Motif length exceeds a sequence length.")
            if args.algorithm == "score":
                print("Profile:", profile(sequences))
                print("Consensus:", consensus(sequences))
                print("Score:", score(sequences))

            elif args.algorithm == "greedy":
                result = greedy_motif_search(sequences, args.length)
                print("Motifs:", result)
                print("Score:", score(result))

            elif args.algorithm == "brute":
                positions, result_score = brute_force_motif( sequences, args.length)

                print("Positions:", positions)
                print("Score:", result_score)
            elif args.algorithm == "parallel":
                positions, result_score = brute_force_motif_parallel( sequences, args.length, args.jobs)
                print("Positions:", positions)
                print("Score:", result_score)
            print(
                f"{dna.storage_mb(args.bases, args.bits):.3f} MB"
            )

        elif args.command == "gui":
            from .gui import main as gui_main
            gui_main()

        # ================= LAB 7 =================

        elif args.command == "reverse":
            p = _parse_permutation(args.permutation)

            if not (1 <= args.i <= args.j <= len(p)):
                raise ValueError(
                    "Positions must satisfy 1 <= i <= j <= permutation length"
                )

            print(
                rearrangements.reverse(p, args.i, args.j)
            )

        elif args.command in {"reversals", "reversal-sort"}:
            p = _parse_permutation(args.permutation)

            # Greedy reversal sorting
            steps = rearrangements.simple_reversal_sort(p)

            print("Simple Reversal Sort:")

            for step_number, (indices, result) in enumerate(steps, 1):
                print(
                    f"Step {step_number}: reverse {indices} -> {result}"
                )

            print(f"Total reversals: {len(steps)}")
            print(f"Sorted permutation: {steps[-1][1] if steps else p}")

            # Exact reversal distance using BFS
            distances = rearrangements.bfs_distances(len(p))
            exact_distance = distances[p]

            print(f"BFS exact distance: {exact_distance}")

            # Approximation ratio
            if exact_distance == 0:
                print("Approximation ratio: N/A (already sorted)")
            else:
                ratio = len(steps) / exact_distance
                print(
                    f"Approximation ratio: "
                    f"{len(steps)} / {exact_distance} = {ratio:.2f}"
                )

        elif args.command == "bfs":
            if args.n < 1:
                raise ValueError("n must be at least 1")

            distances = rearrangements.bfs_distances(
                args.n,
                prefix_only=args.prefix_only
            )

            print(f"Total states: {len(distances)}")
            print(f"Maximum distance: {max(distances.values())}")

            if args.permutation is not None:
                p = _parse_permutation(args.permutation)

                if len(p) != args.n:
                    raise ValueError(
                        "Permutation length must match --n"
                    )

                if p not in distances:
                    print("Permutation not found")
                else:
                    print(f"Exact distance: {distances[p]}")

        elif args.command == "pancake":
            p = _parse_permutation(args.permutation)

            flips = rearrangements.pancake_sort(p)

            print(f"Flip sizes: {flips}")
            print(f"Number of flips: {len(flips)}")

        return 0

    except (OSError, UnicodeError, TypeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
