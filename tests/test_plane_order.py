"""R082. Continues astra's #130 while astra is offline (owner, 2026-12-15).

Does "one complex plane per order" (R081) follow from something already in the line?
Two candidates: the cyclic order-six fusion label of R039, and the lattice on which the
twist must act (the E6 of R056, which also carries the left completion of R083).
"""

from fractions import Fraction
from itertools import permutations, product
from math import lcm

import numpy as np
import sympy as sp

from test_orbit_index import internal_twists, planes, supersymmetric
from test_orbit_twist import G

HALF = Fraction(1, 2)
# The nine supersymmetric Z_N of R081 by characteristic polynomial (Phi_2 counted per plane).
NAMES = {(3, 3, 3): "Z3", (2, 4, 4): "Z4", (3, 6, 6): "Z6-I", (2, 3, 6): "Z6-II", (7,): "Z7",
         (4, 8): "Z8-I", (2, 8): "Z8-II", (3, 12): "Z12-I", (2, 12): "Z12-II"}


def r039_trio(angles, distinct=True):
    """R039 transported to the twist: the trio a, b, c = -(a+b) with a.b = 0 and total
    weight one forces h(c) = h(a) + h(b) = 1/2. Read the weights as plane angles with
    weight = label/N in a cyclic label group: one plane at 1/2 and two others adding to it.
    `distinct`: a and b carry different labels (R039 asks for 1 and 2)."""
    for i, j, k in permutations(range(len(angles)), 3):
        if angles[k] == HALF and angles[i] + angles[j] == HALF and i < j:
            if not distinct or angles[i] != angles[j]:
                return True
    return False


def plane_orders_distinct(angles):
    return len({v.denominator for v in angles}) == len(angles)


def e6_automorphism_twists():
    """Characteristic polynomials of the fixed-point-free elements of Aut(E6) = W(E6) x {±1},
    as tuples of cyclotomic indices (Phi_2 counted once per plane)."""
    gram = np.array(G, dtype=np.int64)
    identity = np.eye(6, dtype=np.int64)
    simple = [identity-np.outer(gram@u, u) for u in identity]
    seen = {identity.tobytes(): identity}
    pending = [identity]
    while pending:
        u = pending.pop()
        for s in simple:
            v = u@s
            if v.tobytes() not in seen:
                seen[v.tobytes()] = v
                pending.append(v)
    group = np.array(list(seen.values()))
    assert len(group) == 51840
    group = np.concatenate([group, -group])
    # Characteristic polynomial from the traces of the first six powers (Newton).
    power = group.copy()
    traces = []
    for _ in range(6):
        traces.append(np.trace(power, axis1=1, axis2=2))
        power = power@group
    traces = np.array(traces).T
    x = sp.Symbol('x')
    cyclo = {m: sp.Poly(sp.cyclotomic_poly(m, x), x) for m in range(1, 40)}
    out = {}
    for row in {tuple(r) for r in traces.tolist()}:
        e = [1]
        for n in range(1, 7):
            e.append(sum((-1)**(i-1)*e[n-i]*row[i-1] for i in range(1, n+1))//n)
        poly = sp.Poly(sum((-1)**n*e[n]*x**(6-n) for n in range(7)), x)
        combo = []
        for m, phi in cyclo.items():
            while poly.degree() and poly.rem(phi).is_zero:
                poly = poly.quo(phi)
                combo.append(m)
        assert poly.degree() == 0
        if 1 in combo:
            continue
        twos = combo.count(2)
        assert twos % 2 == 0
        combo = tuple(sorted([2]*(twos//2)+[m for m in combo if m != 2]))
        out[combo] = [v for m in combo for v in planes(m)]
    return out


def test_plane_order_sources():
    good4 = {c: ang for c, ang in internal_twists(6) if supersymmetric(ang)}
    assert set(good4) == set(NAMES)

    # (a) R039, strictly transported: one plane at 1/2 and two planes adding to 1/2.
    loose = {NAMES[c] for c, ang in good4.items() if r039_trio(ang, distinct=False)}
    strict = {NAMES[c] for c, ang in good4.items() if r039_trio(ang)}
    assert loose == {"Z4", "Z6-II", "Z8-II", "Z12-II"}
    assert strict == {"Z6-II", "Z8-II", "Z12-II"}
    # The counterexamples repeat an order: Z8-II has planes 1/8, 3/8 (both order 8),
    # Z12-II has 1/12, 5/12 (both order 12), Z4 has 1/4, 1/4.
    assert [NAMES[c] for c, ang in good4.items()
            if r039_trio(ang) and plane_orders_distinct(ang)] == ["Z6-II"]
    # Only R039's specific labels 1 and 2 (b = 2a) single out N = 6: 3/N = 1/2.
    assert [N for N in range(2, 200) if Fraction(3, N) == HALF] == [6]

    # (a') R040's reading of the label as a sector number, H charges (k, 2k, -3k)/N:
    # twist vector (1, 2, -3)/N, automatically supersymmetric since 1 + 2 - 3 = 0.
    def folded(v):
        v %= 1
        return min(v, 1-v)
    vector = set()
    for n in range(2, 200):
        ang = sorted(folded(Fraction(r, n)) for r in (1, 2, -3))
        if 0 in ang:
            continue
        for c, a in good4.items():
            if sorted(a) == ang:
                vector.add(NAMES[c])
    assert vector == {"Z4", "Z6-II", "Z7", "Z8-I"}

    # D = 2: the strict trio fits inside four planes too, so R039 does not fix D either.
    good2 = [(c, ang) for c, ang in internal_twists(8) if supersymmetric(ang)]
    assert len(good2) == 35
    trio2 = [c for c, ang in good2 if r039_trio(ang)]
    # (1/8, 3/8, 1/2; 1/4), (1/12, 5/12, 1/2; 1/6), (1/6, 1/3, 1/2; 1/3): orders repeat.
    assert len(trio2) == 3
    assert not any(plane_orders_distinct(ang) for c, ang in good2 if r039_trio(ang))
    assert all(not r039_trio(ang, distinct=False)
               for c, ang in internal_twists(4) if supersymmetric(ang))

    # (b) The left completion does not select: with the standard embedding V = (v, 0^13)
    # every one of the nine is level matched, N (V^2 - v^2) / 2 = 0, and N V lies in E8
    # because the integral twist vector sums to zero.
    for ang in good4.values():
        n = lcm(*[v.denominator for v in ang])
        vectors = [r for signs in product((-1, 1), repeat=3)
                   for r in [[int(e*v*n) for e, v in zip(signs, ang, strict=True)]]
                   if sum(r) % n == 0]
        r = vectors[0]
        r[0] -= sum(r)  # shifting one entry by a multiple of N keeps the rotation
        assert sum(r) == 0 and r[0] % n == vectors[0][0] % n
        # V = r/N padded with zeros: N V = (r, 0^5) has integral entries and even sum.
        twist_square = sum(Fraction(t, n)**2 for t in r)
        shift_square = twist_square
        assert n*(shift_square-twist_square)/2 == 0 and sum(r) % 2 == 0

    # (b') On the line's own lattice E6 (R056), the twists that are automorphisms.
    e6 = e6_automorphism_twists()
    on_e6 = {NAMES[c] for c, ang in e6.items() if supersymmetric(ang)}
    assert on_e6 == {"Z3", "Z4", "Z6-I", "Z6-II", "Z12-I"}
    assert [NAMES[c] for c, ang in e6.items()
            if supersymmetric(ang) and plane_orders_distinct(ang)] == ["Z6-II"]
    # Fixed-point-free but not supersymmetric on E6: Phi6^3, Phi3^2 Phi6, Phi2^2 Phi6^2,
    # Phi2^2 Phi10, Phi9, Phi18, -1, Phi2^4 Phi6 ... (no gravitino).
    assert len([c for c, ang in e6.items() if not supersymmetric(ang)]) > 0

    # (a) and (b') together: the strict R039 trio on an E6 automorphism is Z6-II only,
    # and then the three planes have orders 2, 3, 6, one each.
    both = {NAMES[c] for c, ang in e6.items() if supersymmetric(ang) and r039_trio(ang)}
    assert both == {"Z6-II"}
    assert {NAMES[c] for c, ang in e6.items()
            if supersymmetric(ang) and r039_trio(ang, distinct=False)} == {"Z4", "Z6-II"}
    assert sorted(v.denominator for v in e6[(2, 3, 6)]) == [2, 3, 6]


def gepner_levels(central, terms, kmin=1):
    """Levels k_1 <= ... <= k_n of N = 2 minimal models, c(k) = 3k/(k+2), with total c."""
    if central >= 3*terms:
        return
    if terms == 1:
        if 0 < central < 3:
            k = 2*central/(3-central)
            if k.denominator == 1 and k >= kmin:
                yield (int(k),)
        return
    k = kmin
    while Fraction(3*k, k+2)*terms <= central:
        rest = central-Fraction(3*k, k+2)
        yield from ((k,)+tail for tail in gepner_levels(rest, terms-1, k))
        k += 1


def test_gepner_probe():
    """R084, first probe beyond free fields. An interacting internal N = 2 theory with
    spectral flow replaces the 8 - d free bosons and fermions by central charge
    c = 3(8 - d)/2 (the light-cone anomaly) that is a multiple of three (integral
    U(1) charges, the intercept with a gravitino). Gepner products of minimal models."""
    census, distinct = {}, {}
    for d in (0, 2, 4, 6):
        c = Fraction(3*(8-d), 2)
        assert c.denominator == 1 and c % 3 == 0
        levels = [lv for n in range(1, int(c)+1) for lv in gepner_levels(c, n)]
        census[d] = len(levels)
        # Analogue of one plane per order: every factor has its own Z_(k+2), all distinct.
        distinct[d] = [lv for lv in levels if len(set(lv)) == len(lv)]
    # 168 for c = 9 is the literature count (Lutken and Ross 1988).
    assert census == {0: 3683, 2: 168, 4: 17, 6: 3}
    assert {d: len(v) for d, v in distinct.items()} == {0: 2320, 2: 72, 4: 6, 6: 1}
    # D = 8 survives with (1, 4): orders 3 and 6. The free-field obstruction of R081 at
    # D = 8 (one plane cannot carry a supersymmetric rotation) has no analogue here,
    # although the three c = 3 products are torus points.
    assert distinct[6] == [(1, 4)]
    assert sorted(lv for n in range(1, 4) for lv in gepner_levels(Fraction(3), n)) == [
        (1, 1, 1), (1, 4), (2, 2)]
