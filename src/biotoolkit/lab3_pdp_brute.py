"""Lab 3: Restriction Mapping by Brute Force (PDP)."""

from __future__ import annotations

from collections import Counter
from itertools import combinations
from math import comb


def delta_multiset(X: list[int]) -> Counter[int]:
    """Return Counter of all pairwise absolute distances in X."""
    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int) -> int | None:
    """If m = n(n-1)/2, return n; otherwise None."""
    if m < 0:
        return None
    # حل المعادلة: n^2 - n - 2m = 0
    # n = (1 + sqrt(1 + 8m)) / 2
    discriminant = 1 + 8 * m
    root = int(discriminant ** 0.5)
    if root * root == discriminant and (1 + root) % 2 == 0:
        n = (1 + root) // 2
        if n * (n - 1) // 2 == m:
            return n
    return None


def mirror(X: list[int]) -> list[int]:
    """Reflect point set around its width w = max(X)."""
    if not X:
        return []
    w = max(X)
    return sorted(w - x for x in X)


def brute_force_pdp(L: list[int] | Counter[int]) -> list[list[int]]:
    """Solve the Partial Digest Problem by brute force."""
    if not L:
        return []

    L_counter = L if isinstance(L, Counter) else Counter(L)
    n = n_from_len(sum(L_counter.values()))
    if n is None or n < 2:
        return []

    w = max(L_counter)
    # المرشحين الداخليين = القيم المميزة في L أصغر من w
    candidates = sorted(x for x in set(L_counter) if 0 < x < w)
    k = n - 2  # عدد النقط الداخلية

    if k > len(candidates):
        return []

    solutions: list[list[int]] = []
    for interior in combinations(candidates, k):
        X = sorted([0, w, *interior])
        if delta_multiset(X) == L_counter:
            solutions.append(X)

    # Determinism
    unique = sorted({tuple(s) for s in solutions})
    return [list(s) for s in unique]