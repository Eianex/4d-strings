"""R086 and R087. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R086: the R082 criterion (the strict R039 trio with distinct labels, plus a lattice the twist
preserves) for asymmetric twists. There the supersymmetric twist acts only on the right
lattice, so the condition moves from the left E6 to the right lattice. We test every rank-six
simply-laced root lattice, with all its automorphisms and with Weyl elements only (these act
trivially on the discriminant, like the theta of R083).
R087: where "distinct labels" comes from. Parity in the label group plus the R046 minima.
"""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import gcd

import numpy as np
import sympy as sp

from strings4d.intrinsic_fusion import parity_shells
from test_orbit_index import internal_twists, planes, supersymmetric
from test_plane_order import NAMES, plane_orders_distinct, r039_trio

TYPES = [("A", 1), ("A", 2), ("A", 3), ("A", 4), ("A", 5), ("A", 6),
         ("D", 4), ("D", 5), ("D", 6), ("E", 6)]
TRIO = {"Z6-II", "Z8-II", "Z12-II"}      # strict R039 trio with distinct labels (R082)


def cartan(kind, n):
    c = 2*np.eye(n, dtype=np.int64)
    links = [(i, i+1) for i in range(n-1)]
    if kind == "D":
        links = [(i, i+1) for i in range(n-2)]+[(n-3, n-1)]
    if kind == "E":
        links = [(i, i+1) for i in range(4)]+[(2, 5)]
    for i, j in links:
        c[i, j] = c[j, i] = -1
    return c


def group(c, diagram):
    """W (diagram False) or Aut = W x| diagram symmetries (diagram True), root coordinates."""
    n = len(c)
    one = np.eye(n, dtype=np.int64)
    gens = [one-np.outer(c@u, u) for u in one]
    if diagram:
        gens += [one[list(p)] for p in permutations(range(n))
                 if all(c[p[i], p[j]] == c[i, j] for i in range(n) for j in range(n))]
    seen, pending = {one.tobytes(): one}, [one]
    while pending:
        u = pending.pop()
        for s in gens:
            v = u@s
            if v.tobytes() not in seen:
                seen[v.tobytes()] = v
                pending.append(v)
    return np.array(list(seen.values()))


def cyclotomic_types(elements):
    """Characteristic polynomials as sorted tuples of cyclotomic indices."""
    n = elements.shape[1]
    power, traces = elements.copy(), []
    for _ in range(n):
        traces.append(np.trace(power, axis1=1, axis2=2))
        power = power@elements
    x = sp.Symbol('x')
    cyclo = {m: sp.Poly(sp.cyclotomic_poly(m, x), x) for m in range(1, 40)}
    out = set()
    for row in {tuple(r) for r in np.array(traces).T.tolist()}:
        e = [1]
        for k in range(1, n+1):
            e.append(sum((-1)**(i-1)*e[k-i]*row[i-1] for i in range(1, k+1))//k)
        poly, combo = sp.Poly(sum((-1)**k*e[k]*x**(n-k) for k in range(n+1)), x), []
        for m, phi in cyclo.items():
            while poly.degree() and poly.rem(phi).is_zero:
                poly = poly.quo(phi)
                combo.append(m)
        out.add(tuple(sorted(combo)))
    return out


def cycle_of_copies(types, length):
    """An m-cycle of identical components with product h: eigenvalues the m-th roots of
    those of h, i.e. charpoly(h)(x^m)."""
    out = set()
    for combo in types:
        angles = Counter(((Fraction(k, m)+r)/length) % 1 for m in combo
                         for k in range(m) if gcd(k, m) == 1 for r in range(length))
        dens = Counter(a.denominator for a in angles.elements())
        out.add(tuple(sorted(d for d, c in dens.items()
                             for _ in range(c//sum(gcd(k, d) == 1 for k in range(d))))))
    return out


def product_types(a, b):
    return {tuple(sorted(x+y)) for x in a for y in b}


def cycle_partitions(r, top=None):
    top = r if top is None else top
    if r == 0:
        yield ()
    for k in range(min(r, top), 0, -1):
        for rest in cycle_partitions(r-k, k):
            yield (k,)+rest


def lattice_types(components, table, permute):
    out = {()}
    for kind, r in Counter(components).items():
        options = set()
        for cycles in (cycle_partitions(r) if permute else [(1,)*r]):
            part = {()}
            for m in cycles:
                part = product_types(part, cycle_of_copies(table[kind], m) if m > 1
                                     else table[kind])
            options |= part
        out = product_types(out, options)
    return out


def name(combo):
    """The supersymmetric Z_N of a fixed-point-free charpoly (Phi_2 counted per plane)."""
    twos = combo.count(2)
    if 1 in combo or twos % 2:
        return None
    key = tuple(sorted([2]*(twos//2)+[m for m in combo if m != 2]))
    angles = [v for m in key for v in planes(m)]
    return NAMES.get(key) if supersymmetric(angles) else None


def rank_six_lattices():
    out = []

    def grow(rest, start, current):
        if rest == 0:
            out.append(tuple(current))
        for i in range(start, len(TYPES)):
            if TYPES[i][1] <= rest:
                grow(rest-TYPES[i][1], i, current+[TYPES[i]])
    grow(6, 0, [])
    return out


def label(components):
    return "+".join(f"{k}{n}"+(f"^{r}" if r > 1 else "")
                    for (k, n), r in sorted(Counter(components).items()))


def test_asymmetric_twists_with_the_r082_criterion():
    aut = {t: cyclotomic_types(group(cartan(*t), True)) for t in TYPES}
    weyl = {t: cyclotomic_types(group(cartan(*t), False)) for t in TYPES}
    full, inner = {}, {}
    for lat in rank_six_lattices():
        full[label(lat)] = {name(c) for c in lattice_types(lat, aut, True)}-{None}
        inner[label(lat)] = {name(c) for c in lattice_types(lat, weyl, False)}-{None}
    assert len(full) == 16
    # Control: E6 with all automorphisms is the R082 list.
    assert full["E6"] == {"Z3", "Z4", "Z6-I", "Z6-II", "Z12-I"}
    # All automorphisms: the strict trio leaves Z6-II alone only on four lattices.
    only = sorted(k for k, v in full.items() if v & TRIO == {"Z6-II"})
    assert only == ["A1+A2+A3", "A1+A5", "A2+A4", "E6"]
    assert full["A2+D4"] & TRIO == TRIO          # R083's right lattice admits all three
    assert {k for k, v in full.items() if v & TRIO - {"Z6-II"}} == {
        "A1^6", "A1^4+A2", "A1^2+A2^2", "A1^2+D4", "A1+D5", "A2^3", "A2+D4", "D6"}
    # Weyl elements only (trivial on the discriminant, as R083's theta): on A2 + D4 the
    # strict trio is Z6-II alone, but A1 + D5 keeps Z8-II, which repeats the order eight.
    assert {k: v & TRIO for k, v in inner.items() if v & TRIO} == {
        "A1+A5": {"Z6-II"}, "A1+D5": {"Z8-II"}, "A2+D4": {"Z6-II"}, "E6": {"Z6-II"}}
    assert inner["A2+D4"] == {"Z6-II"}
    z8 = [ang for c, ang in internal_twists(6) if NAMES.get(c) == "Z8-II"][0]
    assert r039_trio(z8) and not plane_orders_distinct(z8)


def test_distinct_labels_from_parity_and_minima():
    # In Z_N the trio with c at the order-two label N/2: equal labels for a and b need
    # 2l = N/2 mod N, solvable iff 4 divides N.
    for n in range(2, 200, 2):
        assert any((2*k-n//2) % n == 0 for k in range(n)) == (n % 4 == 0)
    # R040 reading with sector minima w(l) = |l|/N: minimal trios (a, b, c) with label of c
    # N/2 and non-zero labels; equal labels only when 4 | N.
    for n in range(2, 61, 2):
        def w(k, n=n):
            k %= n
            return Fraction(min(k, n-k), n)
        trios = [(i, j) for i in range(1, n) for j in range(1, n)
                 if (i+j+n//2) % n == 0 and w(i)+w(j)+w(n//2) == 1]
        assert any(i == j for i, j in trios) == (n % 4 == 0)
    # D = 4: the loose trio (a and b may share a label) is Z4, Z6-II, Z8-II, Z12-II; the
    # equal-label case is Z4 alone, and N = 2 mod 4 leaves Z6-II without using E6.
    good = {NAMES[c]: ang for c, ang in internal_twists(6) if supersymmetric(ang)}
    loose = {k: ang for k, ang in good.items() if r039_trio(ang, distinct=False)}
    order = {k: int(np.lcm.reduce([v.denominator for v in ang])) for k, ang in loose.items()}
    assert order == {"Z4": 4, "Z6-II": 6, "Z8-II": 8, "Z12-II": 12}
    assert [k for k, ang in loose.items() if not r039_trio(ang)] == ["Z4"]
    assert [k for k, n in order.items() if n % 4 == 2] == ["Z6-II"]
    # D = 2 has the same parity filter but a repeated order: (1/6, 1/3, 1/2; 1/3).
    two = [ang for c, ang in internal_twists(8) if supersymmetric(ang)
           and r039_trio(ang, distinct=False)
           and int(np.lcm.reduce([v.denominator for v in ang])) % 4 == 2]
    assert [sorted(a) for a in two] == [sorted(Fraction(1, d) for d in (6, 3, 2, 3))]
    # R046's rank-six lattice: label minima 24h = 0, 4, 8, 12, 8, 4, so weight 1/2 is the
    # minimum of label 3 only; the minimal trios with c of label 3 have labels {1, 2} or
    # {4, 5}: distinct labels and weights 1/6, 1/3, forced by the minima.
    shells = dict(parity_shells(3))
    minima = [min(h for k, h in shells.values() if k == i) for i in range(6)]
    assert minima == [0, 4, 8, 12, 8, 4]
    assert [i for i in range(6) if minima[i] == 12] == [3]
    pairs = {tuple(sorted((i, j))) for i in range(1, 6) for j in range(1, 6)
             if (i+j+3) % 6 == 0 and minima[i]+minima[j] == 12}
    assert pairs == {(1, 2), (4, 5)}
