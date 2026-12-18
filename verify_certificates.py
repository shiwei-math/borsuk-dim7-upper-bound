"""Exact finite checks for the 30-cell cover and the three-cap estimate.

Python 3.10 or newer, standard library only. Coordinates in the code start at 0.
"""

if not __debug__:
    raise SystemExit("Refusing to run with -O (assertions disabled).")

import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, prod


EXPECTED = {
    "PARITY_SECTION": {
        "axis_cells": 6,
        "word_cells": 24,
        "cells": 30,
        "generic_cases": 240,
        "odd_axis_memberships": 96,
        "ambient_pairs": 66798,
        "section_rays": 8106,
        "section_pairs": 2380326,
        "bounds_d7": (33, 32),
    },
    "THREE_CAP": {
        "quartic": (1, 26, -223, 280, 784),
        "mobius": (F(64, 49), F(64, 21), F(464, 441), F(608, 189), F(400, 81)),
        "contact_margin": F(1, 21),
        "vs_squared_bounds": (F(6, 35), F(8, 49)),
        "z_threshold": F(11, 70),
        "cut_lower_bound": F(313, 700),
    },
}


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def scaled(c, x):
    return tuple(c * a for a in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def primitive(x):
    divisor = gcd(*x)
    assert divisor, "zero section generator"
    return tuple(a // divisor for a in x)


def hyperplane_section(rays):
    """Keep zero-height rays and match each positive ray with each negative ray."""
    height = {x: sum(x[:3]) for x in rays}
    pos = [x for x in rays if height[x] > 0]
    neg = [x for x in rays if height[x] < 0]
    cut = {x for x in rays if height[x] == 0}
    for x, y in product(pos, neg):
        cut.add(primitive(add(scaled(-height[y], x), scaled(height[x], y))))
    assert cut and all(sum(x[:3]) == 0 for x in cut)
    return cut


def check_nonobtuse(label, rays):
    """Check ordered pairs, including the diagonal, within this generator list."""
    assert rays
    ordered = sorted(rays)
    for x in ordered:
        for y in ordered:
            value = dot(x, y)
            assert value >= 0, ("negative generator product", label, x, y, value)
    return len(ordered) ** 2


def verify_parity_section(mutate):
    ix = range(6)
    e = [tuple(int(i == j) for i in ix) for j in ix]
    signs = list(product((-1, 1), repeat=6))
    cells = {}

    # Undo the global sign change in an axis cone.
    for i, s in product(range(3, 6), (-1, 1)):
        u = scaled(s, e[i])
        rays = {u} | {add(u, scaled(t, e[j])) for j in ix if j != i for t in (-1, 1)}
        rays |= {add(u, w) for w in signs if w[i] == s and prod(w) == -1}
        assert len(rays) == 27
        cells[i, s] = rays
    axis_cells = len(cells)

    # Undo coordinatewise multiplication by each retained word.
    for w in signs:
        if prod(w) != 1 or len(set(w[:3])) < 2:
            continue
        axes = [scaled(w[i], e[i]) for i in ix]
        rays = {add(axes[i], axes[j]) for i, j in combinations(ix, 2)}
        for j in ix:
            flipped = add(w, scaled(-2, axes[j]))
            rays.add(flipped)
            rays |= {add(flipped, axes[i]) for i in ix if i != j}
        assert len(rays) == 51
        cells[w] = rays
    assert len(cells) == 30

    # Products alone do not distinguish the two choices of parity for the axes.
    odd_axis_memberships = 0
    for w in signs:
        if prod(w) == -1:
            for i in range(3, 6):
                ray = add(w, scaled(w[i], e[i]))
                assert ray in cells[i, w[i]], ("missing odd axis generator", i, w)
                odd_axis_memberships += 1

    # The lone sign in the first triple cannot be at the minimum.
    generic_cases = 0
    for w in signs:
        if len(set(w[:3])) != 2:
            continue
        (lone,) = [i for i in range(3) if w[:3].count(w[i]) == 1]
        for j in ix:
            if j == lone:
                continue
            label = w if prod(w) == 1 else add(w, scaled(-2 * w[j], e[j]))
            assert label in cells, ("missing word", w, j)
            if prod(w) == -1:
                assert w in cells[label], ("missing flipped generator", w, j)
                for i in ix:
                    if i != j:
                        assert add(w, scaled(w[i], e[i])) in cells[label]
            generic_cases += 1
    assert generic_cases == 240

    if mutate:
        # Reverse e_4 without changing the size of its generator list.
        cells[3, 1].remove(e[3])
        cells[3, 1].add(scaled(-1, e[3]))

    ambient_pairs = section_pairs = section_rays = 0
    for label, rays in cells.items():
        ambient_pairs += check_nonobtuse(label, rays)
        cut = hyperplane_section(rays)
        section_pairs += check_nonobtuse(label, cut)
        section_rays += len(cut)
    assert ambient_pairs == 6 * 27**2 + 24 * 51**2
    assert (section_rays, section_pairs) == (8106, 2380326)
    return {
        "axis_cells": axis_cells,
        "word_cells": len(cells) - axis_cells,
        "cells": len(cells),
        "generic_cases": generic_cases,
        "odd_axis_memberships": odd_axis_memberships,
        "ambient_pairs": ambient_pairs,
        "section_rays": section_rays,
        "section_pairs": section_pairs,
        "bounds_d7": (len(cells) + 3, len(cells) + 2),
    }


def verify_three_cap_polynomial():
    """Compute P and (1+x)^4 P((lo+hi*x)/(1+x)) in ascending powers."""
    base = (1, 13, -28)
    square = [0] * 5
    for i, a in enumerate(base):
        for j, b in enumerate(base):
            square[i + j] += a * b
    square[2] -= 336
    square[3] += 3 * 336
    p = tuple(square)
    assert p == (1, 26, -223, 280, 784)

    lo, hi = F(1, 7), F(1, 3)
    assert 13 > 28 * hi
    q = tuple(
        sum(
            c * comb(i, j) * lo ** (i - j) * hi**j * comb(4 - i, k - j)
            for i, c in enumerate(p)
            for j in range(i + 1)
            if 0 <= k - j <= 4 - i
        )
        for k in range(5)
    )
    assert min(q) > 0
    assert q[-1] == sum(c * hi**i for i, c in enumerate(p)) == F(400, 81)

    # Check the bounds used to contradict U >= s on either side of alpha = 1/5.
    pivot = F(1, 5)
    s2 = (1 + lo) / 2
    assert s2 == F(4, 7)
    margin = 3 * s2 - 1 - 2 * hi
    assert margin == F(1, 21)
    vs2_high = s2 * (1 + pivot) / 4
    assert vs2_high == F(6, 35) > F(2, 5) ** 2
    assert (1 - pivot) / 2 == F(2, 5)
    z_threshold = (3 * s2 - 1 - 2 * pivot) / 2
    assert z_threshold == F(11, 70)
    assert (1 - 3 * pivot) / 4 > F(3, 10) ** 2
    vs2_low = s2 * (1 + lo) / 4
    assert vs2_low == F(8, 49) > F(2, 5) ** 2
    lower = z_threshold * F(3, 10) + F(2, 5)
    assert lower > (1 - lo) / 2 == F(3, 7)
    return {
        "quartic": p,
        "mobius": q,
        "contact_margin": margin,
        "vs_squared_bounds": (vs2_high, vs2_low),
        "z_threshold": z_threshold,
        "cut_lower_bound": lower,
    }


def main():
    args = sys.argv[1:]
    if args not in ([], ["--mutate"]):
        print("usage: python -B verify_certificates.py [--mutate]", file=sys.stderr)
        return 2

    results = {
        "PARITY_SECTION": verify_parity_section(mutate=bool(args)),
        "THREE_CAP": verify_three_cap_polynomial(),
    }
    assert results == EXPECTED, ("unexpected certificate values", results, EXPECTED)
    for case, values in results.items():
        print(case, values)
    print("PASS", len(results), "cases")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
