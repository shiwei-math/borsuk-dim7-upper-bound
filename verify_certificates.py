"""Exact finite checks for the 30-cell cover and the three-cap estimate.

Python 3.10 or newer, standard library only. Coordinates in the code start at 0.
"""

if not __debug__:
    raise SystemExit("Refusing to run with -O (assertions disabled).")

import random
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
    "COVERAGE_SAMPLE": {
        "points": 5000,
        "distinct_cells_hit": 30,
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
    }, cells


def _decompose_balanced(b):
    """Express nonnegative b with 2*max(b) <= sum(b) as sum of pair indicators e_i+e_j."""
    v = [F(x) for x in b]
    coeffs = {}
    while True:
        nz = [i for i, val in enumerate(v) if val > 0]
        if not nz:
            return coeffs
        total = sum(v)
        assert len(nz) >= 2 and 2 * max(v) <= total
        nz.sort(key=lambda i: (-v[i], i))
        i, j = nz[0], nz[1]
        if len(nz) == 2:
            step = v[i]
            assert v[j] == step
        else:
            k = nz[2]
            # Keep 2*max <= total after removing step*(e_i + e_j):
            # remaining sum is total - 2*step, third entry is v[k], so require 2*v[k] <= total - 2*step.
            step = min(v[j], (total - 2 * v[k]) / 2)
        assert step > 0
        pair = (min(i, j), max(i, j))
        coeffs[pair] = coeffs.get(pair, F(0)) + step
        v[i] -= step
        v[j] -= step
        assert v[i] >= 0 and v[j] >= 0


def verify_coverage_sample(cells):
    """Reconstruct 5,000 seeded generic integer points of H using Section 2's exact rule."""
    rng = random.Random(20261218)
    e = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    hit = set()
    points = 0
    while points < 5000:
        x1 = rng.randint(-10000, 10000)
        x2 = rng.randint(-10000, 10000)
        x0 = -(x1 + x2)
        x3 = rng.randint(-10000, 10000)
        x4 = rng.randint(-10000, 10000)
        x5 = rng.randint(-10000, 10000)
        x = (x0, x1, x2, x3, x4, x5)
        abs_x = [abs(v) for v in x]
        if 0 in abs_x or len(set(abs_x)) < 6:
            continue
        assert sum(x[:3]) == 0
        s = tuple(1 if v > 0 else -1 for v in x)
        a = min(abs_x)
        j_min = abs_x.index(a)
        B = [sum(abs_x) - abs_x[i] for i in range(6)]
        even = prod(s) == 1

        axis_idx = None
        for i in range(6):
            if (even and abs_x[i] >= B[i]) or ((not even) and abs_x[i] >= B[i] - 3 * a):
                axis_idx = i
                break

        recon = [F(0)] * 6
        if axis_idx is not None:
            assert axis_idx >= 3
            label = (axis_idx, s[axis_idx])
            rays = cells[label]
            si = s[axis_idx]
            y = [si * v for v in x]
            assert y[axis_idx] > 0
            if not even:
                # Odd axis remainder: subtract a * (e_i + sigma_odd)
                odd_vec = tuple(1 if k == axis_idx else s[k] * si for k in range(6))
                g = tuple(si * ((2 if k == axis_idx else odd_vec[k])) for k in range(6))
                assert g in rays
                for k in range(6):
                    recon[k] += F(a) * g[k]
                y = [y[k] - a * (2 if k == axis_idx else odd_vec[k]) for k in range(6)]
            # Now y[axis_idx] >= sum_{k != axis_idx} |y[k]|
            rem = y[axis_idx] - sum(abs(y[k]) for k in range(6) if k != axis_idx)
            assert rem >= 0
            g_axis = scaled(si, e[axis_idx])
            assert g_axis in rays
            for k in range(6):
                recon[k] += F(rem) * g_axis[k]
            for k in range(6):
                if k != axis_idx and y[k] != 0:
                    tk = 1 if y[k] > 0 else -1
                    g_pair = add(scaled(si, e[axis_idx]), scaled(si * tk, e[k]))
                    assert g_pair in rays
                    for m in range(6):
                        recon[m] += F(abs(y[k])) * g_pair[m]
        else:
            if even:
                w = s
                label = w
                rays = cells[label]
                b = [abs_x[k] for k in range(6)]
                # Even word: already balanced (no axis test fired => 2*max(b) < sum(b))
                pair_coeffs = _decompose_balanced(b)
                for (i, j), c in pair_coeffs.items():
                    g = add(scaled(w[i], e[i]), scaled(w[j], e[j]))
                    assert g in rays
                    for m in range(6):
                        recon[m] += c * g[m]
            else:
                w = add(s, scaled(-2 * s[j_min], e[j_min]))
                label = w
                rays = cells[label]
                # Express in coordinates scaled by w: y_k = w_k x_k => y[j_min] = -a, others = abs_x[k] >= a
                b = [0 if k == j_min else abs_x[k] - a for k in range(6)]
                # Subtract a * q_j where q_j = s (flipped w at j_min)
                assert s in rays
                tot_b = sum(b)
                max_b = max(b)
                if 2 * max_b <= tot_b:
                    # Balanced case: a * s + pair sums
                    for m in range(6):
                        recon[m] += F(a) * s[m]
                    pair_coeffs = _decompose_balanced(b)
                    for (i, j), c in pair_coeffs.items():
                        g = add(scaled(w[i], e[i]), scaled(w[j], e[j]))
                        assert g in rays
                        for m in range(6):
                            recon[m] += c * g[m]
                else:
                    i_exc = b.index(max_b)
                    E = 2 * max_b - tot_b
                    assert 0 < E < a
                    g_inc = add(s, scaled(w[i_exc], e[i_exc]))
                    assert g_inc in rays
                    for m in range(6):
                        recon[m] += F(E) * g_inc[m] + F(a - E) * s[m]
                    b[i_exc] -= E
                    assert 2 * max(b) == sum(b)
                    pair_coeffs = _decompose_balanced(b)
                    for (i, j), c in pair_coeffs.items():
                        g = add(scaled(w[i], e[i]), scaled(w[j], e[j]))
                        assert g in rays
                        for m in range(6):
                            recon[m] += c * g[m]

        assert tuple(recon) == tuple(F(v) for v in x), ("reconstruction mismatch", x, label, recon)
        hit.add(label)
        points += 1

    assert len(hit) == 30
    return {"points": points, "distinct_cells_hit": len(hit)}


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

    parity_summary, cells = verify_parity_section(mutate=bool(args))
    results = {
        "PARITY_SECTION": parity_summary,
        "COVERAGE_SAMPLE": verify_coverage_sample(cells),
        "THREE_CAP": verify_three_cap_polynomial(),
    }
    assert results == EXPECTED, ("unexpected certificate values", results, EXPECTED)
    for case, values in results.items():
        print(case, values)
    print("PASS", len(results), "cases")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
