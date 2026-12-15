# BioKit API & Behavior Contract — Lab 1 Foundation

**Course:** Bioinformatics Algorithms, Fall 2026–2027  
**Team size:** 6  
**Submission target:** December 15, 2026  
**Runtime:** Python 3.10+ standard library only; `dependencies = []`.

## 1. Ownership

| Component | Primary owner | Secondary reviewer | Status |
|---|---|---|---|
| `lab1_dna.py` | [Your name] | [Reviewer] | Implemented |
| `lab5_motif_score.py` | [Sohaila] | [chromocode] | Implemented |
| lab6_motif_search.py | Shahd | zahwa | Implemented |
| `parallel.py` | [Sohaila] | [chromocode] | Implemented |
| `cli.py` | [Your name] | [Reviewer] | Lab 1 commands implemented |
| `repl.py`, `__main__.py` | [Your name] | [Reviewer] | Lab 1 registry implemented |
| `gui.py` | [Your name] | [Reviewer] | Optional Tkinter Lab 1 GUI |
| `pipeline.py` | [Assigned owner] | [Reviewer] | Integration placeholder; Labs 2-7 pending |
| `tests/test_labs.py` | [Your name] | [Reviewer] | Lab 1 tests implemented |
| `tests/test_pipeline.py` | [Assigned owner] | [Reviewer] | Full parity tests deferred |
| `pyproject.toml` | [Your name] | [Reviewer] | Implemented |
| `lab4_pdp_bb.py` | [Mariam] | [Donia] | Implemented |
| Other Labs 2-7 modules | [Respective owners] | [Reviewers] | Pending / In progress |

Replace bracketed ownership fields with actual team names before submission.

## 2. Global conventions
- Python 3.10+; standard library only at runtime.
- DNA input is normalized to uppercase. Invalid DNA symbols raise `ValueError`.
- Restriction-site positions returned by `find_sites` are 1-based; overlapping hits are included.
- `most_gc_rich_window` returns a 0-based start index, matching Lab 1.
- Empty `gc_content` returns `0.0`; empty complement/reverse-complement return `""`.
- FASTA parser returns an insertion-ordered dictionary; IDs are the first header token.

## 3. Lab 1 public API
| Function | Signature / behavior |
|---|---|
| `complement` | `complement(seq: str) -> str` |
| `reverse_complement` | `reverse_complement(seq: str) -> str` |
| `gc_content` | `gc_content(seq: str) -> float` |
| `hydrogen_bonds` | `hydrogen_bonds(seq: str) -> int` |
| `is_palindromic_site` | `is_palindromic_site(site: str) -> bool` |
| `find_sites` | `find_sites(seq: str, site: str) -> list[int]`; 1-based, overlaps allowed |
| `most_gc_rich_window` | `most_gc_rich_window(seq: str, w: int = 20) -> tuple[int, str, float]`; 0-based start, first tie wins |
| `parse_fasta` | `parse_fasta(text: str) -> dict[str, str]` |
| `storage_mb` | `storage_mb(n_bases: int, bits: int = 2) -> float`; decimal MB |

## 4. Interfaces
- CLI entry point: `toolkit`; implemented Lab 1 commands: `fasta`, `complement`, `reverse-complement`, `gc`, `bonds`, `find-sites`, `palindrome`, `gc-window`, `storage`, `gui`.
- REPL entry point: `biotoolkit`; safe AST allowlist supports literals, variable references, assignment, and registered Lab 1 function calls. No unrestricted `eval`/`exec`.
- GUI: optional Tkinter interface, calling shared `lab1_dna` functions.
- Pipeline: `run_pipeline` is reserved until Labs 2-7 are integrated; it raises `NotImplementedError` rather than emitting incomplete or fabricated reports.

## 5. Edge cases
- Empty DNA: complement and reverse complement `""`; GC `0.0`; `find_sites` `[]`.
- Lowercase DNA: normalized to uppercase.
- Invalid symbols: `ValueError` with first invalid position.
- Empty/too-long/zero GC window: `ValueError`.
- FASTA: ignore blank lines; reject sequence before header, empty header, duplicate IDs, and invalid bases.
- Enzyme absent: `find_sites` returns `[]`.
- Storage: nonnegative base count and positive integer bits required.

## 6. Testing
Run `python -m unittest discover -s tests -v`. Lab 1 regression tests assert the handout's concrete expected values. Full REPL/CLI report parity is deferred until the six-stage pipeline exists.

## 7. Pending integration
Labs 2-7 owners should implement their public APIs from the instructor contract without changing signatures. The final pipeline and full CLI subcommands are enabled after all modules are integrated.
---

## 8. Lab 4: Restriction Mapping by Branch and Bound

### Public API

| Function | Signature / behavior |
|---|---|
| `distances` | `distances(y: int, X: list[int]) -> Counter[int]` |
| `partial_digest` | `partial_digest(L: list[int] \| Counter[int]) -> tuple[list[list[int]], dict[str, int]]` |
| `place` | `place(L: Counter[int], X: list[int], w: int, sols: list[list[int]], stats: dict[str, int]) -> None` |
| `spdp` | `spdp(gamma: list[int], lam: list[int]) -> tuple[int, list[tuple[int, int]], list[list[int]]]` |

### Conventions
- Multisets use `collections.Counter` (not `set`) to preserve multiplicity.
- PDP solutions are lexicographically sorted for determinism.
- `stats` has keys `"calls"` and `"tested"`.
- `place` mutates `sols` and `stats` in place.
- Candidate `y` and `w - y` are tested separately, except when `y == w - y` (counted once).

### Edge cases
- `partial_digest([])` returns `([], {"calls": 0, "tested": 0})` without calling `max([])`.

### Regression vector
```python
L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
solutions, stats = partial_digest(L)
assert solutions == [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]]
assert stats == {"calls": 7, "tested": 10}
w, pairs, maps = spdp([2, 4, 5, 9, 10, 12], [2, 2, 5, 5])
assert w == 14
assert pairs == [(2, 12), (4, 10), (5, 9)]
assert maps == [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]]
```


## 9. Lab 6: Algorithms for Finding Regulatory Motifs

### Public API

| Function | Signature / behavior |
|---|---|
| `hamming` | `hamming(a: str, b: str) -> int` — Return the number of differing positions between equal-length strings. |
| `total_distance` | `total_distance(word: str, dna: list[str]) -> int` — Sum the minimum Hamming distance between the word and any window in each DNA sequence. |
| `brute_force_median` | `brute_force_median(dna: list[str], l: int) -> tuple[str, int]` — Find the median string by testing all `4**l` possible patterns. |
| `nearest_windows` | `nearest_windows(v: str, dna: list[str]) -> list[int]` — Return the 1-based start position of the closest window in each sequence. |
| `median_string_bb` | `median_string_bb(dna: list[str], l: int) -> tuple[str, int, int, int]` — Return the median pattern, total distance, vertices visited, and leaves fully examined using branch and bound. |

### Conventions

- DNA alphabet: `ACGT`.
- DNA input is normalized to uppercase.
- Hamming distance requires equal-length strings.
- `nearest_windows` returns 1-based start positions.
- `total_distance` uses the minimum distance over windows in each sequence, not the sum of all window distances.
- Branch and bound uses depth-first search over prefixes.
- A prefix is bypassed when its total distance is greater than or equal to the best distance found.
- The empty prefix must not be evaluated using `total_distance`.

### Search Tree

For motif length `l`:

- Total vertices: `(4**(l+1) - 1) / 3`
- Total leaves: `4**l`

Expected values:

| Motif length | Vertices | Leaves |
|---|---:|---:|
| 6 | 5,461 | 4,096 |
| 8 | 87,381 | 65,536 |

### Official Regression Vector

```python
dna = [
    "ACGTTTGACCGA",
    "TTACGTAGGCAT",
    "GGACGTCTATTC",
    "CCATACGTAGGA"
]

assert brute_force_median(dna, 4) == ("ACGT", 0)

assert nearest_windows("ACGT", dna) == [1, 3, 3, 5]

assert median_string_bb(dna, 4) == ("ACGT", 0, 33, 4)
```

### Additional Experiments

**Task 4 — Equivalence Theorem**

Compare the maximum Motif Finding score with:

` t * l - minimum_total_distance `

Using `random.seed(3)`, the expected pairs are:

```python
[(10, 10), (10, 10), (11, 11)]
```

All three pairs must be equal.

**Task 5 — Planted Motif**

- Generate 10 random DNA sequences of length 60.
- Plant the motif `ACGTGCAT` in each sequence with exactly one substitution.
- Use `median_string_bb(dna, 8)`.

Expected:
- Median motif: `ACGTGCAT`
- Total distance: `10`
- Approximately 1,865 vertices visited out of 87,381.

### Edge Cases

- Reject an empty DNA collection.
- Reject motif lengths smaller than 1 or greater than the shortest sequence.
- Handle lowercase DNA consistently.
- Reject unequal string lengths in Hamming distance.
- Avoid evaluating the empty prefix in branch and bound.

### Deliverables

- `lab6_motif_search.py` containing all five public functions.
- Official regression tests.
- Printed outputs for Tasks 1–5.
- Built-in `unittest` tests; no third-party runtime dependencies.
