"""Exact arithmetic verification of all finite certificates in:
"A 33-part Borsuk bound in dimension seven, four-dimensional generalized
permutahedra, and projector secant covers" by Shiwei Chen.

Requires Python 3.10+ (standard library only; zero floating-point arithmetic).
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, gcd, prod


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def scaled(c, x):
    return tuple(c * a for a in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def primitive(x):
    d = gcd(*x)
    if d == 0:
        raise ValueError("zero ray encountered")
    return tuple(a // d for a in x)


def hyperplane_section(rays):
    """Intersect the positive hull of rays in R^6 with H = {x0 + x1 + x2 = 0}."""
    height = {x: sum(x[:3]) for x in rays}
    pos = [x for x in rays if height[x] > 0]
    neg = [x for x in rays if height[x] < 0]
    out = {x for x in rays if height[x] == 0}
    for x, y in product(pos, neg):
        out.add(primitive(add(scaled(-height[y], x), scaled(height[x], y))))
    if not out or any(sum(x[:3]) != 0 for x in out):
        raise AssertionError("invalid hyperplane section")
    return out


def check_nonobtuse(label, rays):
    if not rays:
        raise AssertionError(f"empty generator set for {label}")
    ordered = sorted(rays)
    for x in ordered:
        for y in ordered:
            val = dot(x, y)
            if val < 0:
                raise AssertionError(f"negative dot product in {label}: {x} . {y} = {val}")
    return len(ordered) ** 2


def verify_parity_section():
    """Verify Proposition 2.1: 30-cell nonobtuse cover of S^4 via H = {x1+x2+x3=0}."""
    ix = range(6)
    e = [tuple(int(i == j) for i in ix) for j in ix]
    signs = list(product((-1, 1), repeat=6))
    cells = {}

    for i, s in product(range(3, 6), (-1, 1)):
        u = scaled(s, e[i])
        rays = {u} | {add(u, scaled(t, e[j])) for j in ix if j != i for t in (-1, 1)}
        rays |= {add(u, w) for w in signs if w[i] == s and prod(w) == -1}
        assert len(rays) == 27
        cells[(i, s)] = rays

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

    generic_count = 0
    for w in signs:
        if len(set(w[:3])) != 2:
            continue
        (lone,) = [i for i in range(3) if w[:3].count(w[i]) == 1]
        for j in ix:
            if j == lone:
                continue
            key = w if prod(w) == 1 else add(w, scaled(-2 * w[j], e[j]))
            assert key in cells
            generic_count += 1
    assert generic_count == 240

    ambient_pairs = section_pairs = section_rays = 0
    for key, rays in cells.items():
        ambient_pairs += check_nonobtuse(key, rays)
        cut = hyperplane_section(rays)
        section_pairs += check_nonobtuse(key, cut)
        section_rays += len(cut)

    assert ambient_pairs == 6 * 27**2 + 24 * 51**2 == 66798
    assert (section_rays, section_pairs) == (8106, 2380326)
    return {
        "cells": len(cells),
        "generic_cases": generic_count,
        "ambient_pairs": ambient_pairs,
        "section_rays": section_rays,
        "section_pairs": section_pairs,
        "bounds_d7": (33, 32),
    }


def verify_three_cap_polynomial():
    """Verify exact polynomial positivity on [1/7, 1/3] in Section 2.2."""
    p = (1, 26, -223, 280, 784)
    v = (1, 13, -28)
    conv = [
        sum(a * b for i, a in enumerate(v) for j, b in enumerate(v) if i + j == k)
        - (336 if k == 2 else -1008 if k == 3 else 0)
        for k in range(5)
    ]
    assert conv == list(p)
    lo, hi = F(1, 7), F(1, 3)
    q = tuple(
        sum(
            c * comb(i, j) * lo ** (i - j) * hi**j * comb(4 - i, k - j)
            for i, c in enumerate(p)
            for j in range(i + 1)
            if 0 <= k - j <= 4 - i
        )
        for k in range(5)
    )
    assert q == (F(64, 49), F(64, 21), F(464, 441), F(608, 189), F(400, 81))
    assert min(q) > 0 and 13 > 28 * hi
    assert 3 * F(4, 7) - 1 - 2 * hi == F(1, 21)
    assert F(6, 35) > F(2, 5) ** 2
    assert (3 * F(4, 7) - 1 - 2 * F(1, 5)) / 2 == F(11, 70)
    assert (1 - 3 * F(1, 5)) / 4 > F(3, 10) ** 2 and F(8, 49) > F(2, 5) ** 2
    assert F(11, 70) * F(3, 10) + F(2, 5) > F(3, 7)
    return q


def verify_cycle_lemma():
    """Verify Lemma 3.1 by exhaustive refutation of compatible 80-wall blockers."""
    S = range(5)
    orders = list(permutations(S))
    full = (1 << len(orders)) - 1
    cmp_mask = {
        (i, j): sum(1 << k for k, p in enumerate(orders) if p.index(i) < p.index(j))
        for i, j in permutations(S, 2)
    }
    masks = {full}
    for i, j in combinations(S, 2):
        masks = {m & q for m in masks for q in (full, cmp_mask[i, j], cmp_mask[j, i])} - {0}
    assert len(masks) == 4231

    cycles = sorted({frozenset(zip(p, p[1:] + p[:1])) for p in orders}, key=sorted)
    assert len(cycles) == 24

    walls = {}
    swaps = {}
    idx = {p: a for a, p in enumerate(orders)}
    for a, p in enumerate(orders):
        for j in range(4):
            b = idx[p[:j] + (p[j + 1], p[j]) + p[j + 2 :]]
            key = (tuple(sorted(p[:j])), tuple(sorted(p[j : j + 2])))
            swaps[a, j] = (b, 1 << walls.setdefault(key, len(walls)))
    assert len(walls) == 80

    connected = 0
    rows = []
    for m in sorted(masks, reverse=True):
        rel = {ij for ij, q in cmp_mask.items() if m & q == m}
        if not all(
            any((i, j) in rel or (j, i) in rel for i in block for j in S if j not in block)
            for size in (1, 2)
            for block in combinations(S, size)
        ):
            continue
        connected += 1
        blocked = sum(1 << j for j, cyc in enumerate(cycles) if cyc.isdisjoint(rel))
        if not blocked:
            continue
        zero = pos = 0
        for a in bits(m):
            for j in range(4):
                b, w = swaps[a, j]
                if (m >> b) & 1:
                    zero |= w
                else:
                    pos |= w
        assert not (zero & pos)
        rows.append((m, zero, pos, blocked))
    assert connected == 3060 and len(rows) == 1080

    rows.sort(key=lambda r: (r[0].bit_count() - 5) * 12 // r[3].bit_count())
    compatible = [
        sum(
            1 << j
            for j, (n, z2, p2, _) in enumerate(rows)
            if not (m & n or z1 & p2 or p1 & z2)
        )
        for m, z1, p1, _ in rows
    ]
    hits = [sum(1 << j for j, row in enumerate(rows) if row[3] & (1 << i)) for i in range(24)]
    assert {m.bit_count() for m in hits} == {115}

    visits = Counter()

    def search(pool, todo, depth):
        visits[depth] += 1
        if todo == 0:
            raise AssertionError("found a compatible family blocking all 24 Hamilton cycles")
        branch = min((pool & hits[i] for i in bits(todo)), key=int.bit_count)
        for i in bits(branch):
            pool &= ~(1 << i)
            search(pool & compatible[i], todo & ~rows[i][3], depth + 1)

    search((1 << len(rows)) - 1, (1 << len(cycles)) - 1, 0)
    hist = tuple(visits[d] for d in range(max(visits) + 1))
    assert hist == (1, 115, 3387, 18696, 12019, 1071, 112, 19, 10, 15)
    return {"posets": len(masks), "connected": connected, "blockers": len(rows), "nodes": sum(hist)}


def verify_remaining_certificates():
    """Verify the remaining exact rational examples in Sections 3.3, 4, 5, and 6."""
    # Section 3.3: P = conv(S_5 . (3,1,0,0,0)) + disk(1/100)
    pts = sorted(set(permutations((3, 1, 0, 0, 0))))
    assert len(pts) == 20
    norms = {sum((F(a) - F(4, 5)) ** 2 for a in p) for p in pts}
    dists = {sum((a - b) ** 2 for a, b in zip(p, q)) for p, q in combinations(pts, 2)}
    assert norms == {F(34, 5)} and max(dists) == 20
    assert 20 < F(9, 2) ** 2 and F(34, 5) < F(261, 100) ** 2
    low = F(34, 5) / (F(9, 2) + F(1, 50)) ** 2
    high = (F(261, 100) + F(1, 100)) ** 2 / 20
    assert low == F(4250, 12769) and high == F(17161, 50000)
    assert F(30936, 100000) < low and high < F(36635, 100000)

    # Section 4: 5D bent-cut host
    r, s, a, alpha = F(3, 5), F(4, 5), F(7, 25), F(1, 3)
    c, f = F(1, 3), (alpha + r * F(1, 3)) / s
    assert f == F(2, 3) and f * f == alpha + c * c and c * c + 2 * f * f == 1
    z, b = F(13, 25), F(21, 100)
    assert z * z + b * b + F(2, 3) < 1 and z * z + b * b > F(9, 29)

    # Section 5: quadric monomials, spectral-gap examples, minor identity
    exps = [(0, 0), (1, 0), (0, 1), (1, 1)]
    monomials = Counter(add(x, y) for i, x in enumerate(exps) for y in exps[i:])
    assert len(monomials) == 9
    for a1, b1, c1, d1 in product(range(3), repeat=4):
        assert (a1 * b1 - c1 * d1) ** 2 - (a1 * a1 - c1 * c1) * (b1 * b1 - d1 * d1) == (a1 * d1 - b1 * c1) ** 2

    # Section 6: static Jung-ball pentagram inequalities
    assert (4 * F(5, 7) - 1) ** 2 < 5 < (4 * 1 - 1) ** 2
    s2 = lambda val: (val - F(1, 3)) / (val + 1)
    assert s2(F(5, 7)) == F(2, 9) and s2(F(1)) == F(1, 3)
    edges = [(i, (i + 2) % 5) for i in range(5)]
    assert sum(all(w[i] + w[j] == 1 for i, j in edges) for w in product((0, 1), repeat=5)) == 0

    return {"permutahedron_rho": (low, high), "bent_cut_c_F": (c, f), "pentagram_2colorings": 0}


def main():
    r1 = verify_parity_section()
    r2 = verify_three_cap_polynomial()
    r3 = verify_cycle_lemma()
    r4 = verify_remaining_certificates()
    print("1. Parity section (N_5 <= 30, b(7) <= 33):", r1)
    print("2. Three-cap Mobius coefficients:", r2)
    print("3. 4D generalized permutahedra cycle lemma:", r3)
    print("4. Examples, quadric & static-ball checks:", r4)
    print("All exact certificates verified.")


if __name__ == "__main__":
    main()
