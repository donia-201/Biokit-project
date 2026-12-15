"""Lab 4: Restriction Mapping by Branch and Bound (PLACE + SPDP)."""

from __future__ import annotations

from collections import Counter
from itertools import product


def distances(y: int, X: list[int]) -> Counter[int]:
    """Return a Counter of absolute distances from y to every point in X."""
    return Counter(abs(y - x) for x in X)


def place(
    L: Counter[int],
    X: list[int],
    w: int,
    sols: list[list[int]],
    stats: dict[str, int],
) -> None:
    """Recursive PLACE helper. Mutates sols and stats."""
    stats["calls"] += 1

    if not L:
        sols.append(sorted(X))
        return

    y = max(L)
    candidates = [y]
    if w - y != y:
        candidates.append(w - y)

    for cand in candidates:
        d = distances(cand, X)
        stats["tested"] += 1

        if any(L[k] < v for k, v in d.items()):
            continue

        new_L = L - d
        if any(v < 0 for v in new_L.values()):
            continue

        if cand <= 0 or cand >= w or cand in X:
            continue

        place(new_L, X + [cand], w, sols, stats)


def partial_digest(
    L: list[int] | Counter[int],
) -> tuple[list[list[int]], dict[str, int]]:
    """Solve the Partial Digest Problem using PLACE."""
    stats = {"calls": 0, "tested": 0}

    if not L:
        return [], stats

    L_counter = L if isinstance(L, Counter) else Counter(L)

    w = max(L_counter)
    L_counter = L_counter.copy()
    L_counter[w] -= 1
    if L_counter[w] <= 0:
        del L_counter[w]

    sols: list[list[int]] = []
    place(L_counter, [0, w], w, sols, stats)

    unique = sorted({tuple(s) for s in sols})
    return [list(s) for s in unique], stats


def spdp(
    gamma: list[int],
    lam: list[int],
) -> tuple[int, list[tuple[int, int]], list[list[int]]]:
    """Solve the Simplified Partial Digest Problem."""
    if not gamma or not lam:
        return 0, [], []

    # w = max + min of gamma
    w = max(gamma) + min(gamma)
    gamma_set = {x for x in gamma if 0 < x < w}

    # Build mirror pairs (x, w - x)
    seen: set[tuple[int, int]] = set()
    pairs: list[tuple[int, int]] = []
    for x in sorted(gamma_set):
        partner = w - x
        if partner in gamma_set:
            key = (min(x, partner), max(x, partner))
            if key not in seen:
                seen.add(key)
                pairs.append(key)
    pairs.sort()

    lam_counter = Counter(lam)
    valid_maps: list[list[int]] = []

    if pairs:
        for choice in product(*pairs):
            points = sorted([0, w, *choice])
            fragments = [
                points[i + 1] - points[i] for i in range(len(points) - 1)
            ]
            if Counter(fragments) == lam_counter:
                valid_maps.append(points)
    else:
        if Counter([w]) == lam_counter:
            valid_maps.append([0, w])

    unique_maps = sorted({tuple(m) for m in valid_maps})
    return w, pairs, [list(m) for m in unique_maps]