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
| `parallel.py` | [Sohaila] | [chromocode] | Implemented |
| `cli.py` | [Your name] | [Reviewer] | Lab 1 commands implemented |
| `repl.py`, `__main__.py` | [Your name] | [Reviewer] | Lab 1 registry implemented |
| `gui.py` | [Your name] | [Reviewer] | Optional Tkinter Lab 1 GUI |
| `pipeline.py` | [Assigned owner] | [Reviewer] | Integration placeholder; Labs 2-7 pending |
| `tests/test_labs.py` | [Your name] | [Reviewer] | Lab 1 tests implemented |
| `tests/test_pipeline.py` | [Assigned owner] | [Reviewer] | Full parity tests deferred |
| `pyproject.toml` | [Your name] | [Reviewer] | Implemented |
| Labs 2-7 modules | [Respective owners] | [Reviewers] | Reserved placeholders |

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
