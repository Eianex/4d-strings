"""R098. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R096 observed that every completion built so far has a uniform left frame shape prod_{d|N} d^m
and asked whether uniformity can be derived. Counterexample: left twists (w0, 1, w2, w3) of
N(E6^4) (Weyl classes of order dividing 6, copy 1 = visible E6 untouched, F = the A2(2) fixed
by w0 in copy 0) with *non-uniform* (generalised) frame shapes that pass every consistency check
(even unimodular Gamma, g^3 even, quantised spins, integral NSV degeneracies, vacuum energies
matched to the Z6-II right movers mod 1/n_k, trivial lift signs) and give integral,
anomaly-free (Green-Schwarz) spectra with the visible shifts 000240 and 000123.

All of them have order six, so no power g^k (0 < k < 6) is trivial on the left and, as R085's
bound says, no twisted state has visible norm 2: the R083 reading holds. Uniformity is what makes
the three readings of the divisor rule agree (order N, vacuum -1/N, D - 2 fixed strands); for a
non-uniform shape only the order reading gives D = 4.
"""

from collections import Counter
from fractions import Fraction

import pytest
import sympy as sp
from sympy import divisor_sigma

from strings4d.e6_left_twists import (
    cyclotomic_exponents,
    is_uniform,
    left_twist,
    order,
    vacuum,
    vacuum_matched_twists,
    weyl_e6_classes,
)
from strings4d.niemeier_e6 import (
    GluedModelE6,
    a2_2_plane_in_component,
    even_orbit_signs_trivial,
    massless_untwisted_roots,
)
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_chirality import invariant_basis
from test_left_completion import PERM
from test_orbit_twist import G
from test_other_completions import (
    ORDER_SIX,
    ORDER_THREE,
    chiral_content,
    consistent,
    doublet_quarks,
    rows_for,
)
from test_power_completions import Shell, anomaly

# Carter names of the W(E6) classes of order dividing 6, by cyclotomic profile.
CARTER = {
    ((1, 6),): "1", ((1, 5), (2, 1)): "A1", ((1, 4), (2, 2)): "2A1", ((1, 3), (2, 3)): "3A1",
    ((1, 2), (2, 4)): "4A1", ((1, 4), (3, 1)): "A2", ((1, 2), (3, 2)): "2A2", ((3, 3),): "3A2",
    ((1, 3), (2, 1), (3, 1)): "A2+A1", ((1, 2), (2, 2), (3, 1)): "A2+2A1",
    ((1, 1), (2, 1), (3, 2)): "2A2+A1", ((1, 2), (2, 2), (6, 1)): "D4",
    ((1, 1), (2, 1), (3, 1), (6, 1)): "A5", ((2, 2), (3, 1), (6, 1)): "A5+A1",
    ((3, 1), (6, 2)): "E6(a2)",
}


def name(key):
    return CARTER[tuple(sorted(cyclotomic_exponents(key[0]).items()))]


def keys_by_name():
    return {name(k): k for k in weyl_e6_classes()}


def shape_str(s):
    return " ".join(f"{d}^{s[d]}" for d in sorted(s))


# The eight non-uniform consistent twists (copy 0, copy 2, copy 3) and, for 000123, the net
# quark doublets of SU(2)_s and SU(2)_t (R088 sign: -1 per family).
NON_UNIFORM = {
    ("D4", "1", "A5+A1"): "1^11 2^2 3^-1 6^2",
    ("D4", "A2", "D4"): "1^11 2^2 3^-1 6^2",
    ("4A1", "1", "E6(a2)"): "1^11 2^2 3^-1 6^2",
    ("D4", "E6(a2)", "2A2"): "1^8 2^-1 6^3",
    ("D4", "2A2", "4A1"): "1^5 2^5 3^1 6^1",
    ("4A1", "A2", "A5+A1"): "1^5 2^5 3^1 6^1",
    ("4A1", "D4", "2A2"): "1^5 2^5 3^1 6^1",
    ("4A1", "4A1", "3A2"): "1^-1 2^8 3^3",
}
FAMILIES = {("D4", "1", "A5+A1"): (0, 0), ("D4", "A2", "D4"): (-2, -1),
            ("D4", "E6(a2)", "2A2"): (-1, -1), ("4A1", "4A1", "3A2"): (-4, -4)}


# The other four with an A2(2) plane in copy 0 fail (lattice checks or lift signs); copy 0 of
# class 2A2 or A2+2A1 has no A2(2) plane.
INCONSISTENT = [("D4", "A1", "A5"), ("D4", "3A1", "2A2+A1"), ("D4", "A2+2A1", "A2+2A1"),
                ("4A1", "A2+A1", "A5")]


def test_vacuum_matched_census():
    """Left twists (w0, 1, w2, w3), w0 with a rank-2 fixed lattice: 26 have vacuum energies
    matched to 6A mod 1/n_k in every sector. Their shapes: the uniform 6A, 1^6 3^6, 1^8 2^8,
    and five non-uniform ones, four of them of order six. Level matching of the vacuum alone does
    not force uniformity."""
    assert len(weyl_e6_classes()) == 15
    cands = vacuum_matched_twists()
    assert len(cands) == 26
    shapes = Counter(shape_str(s) for _, s in cands)
    uniform = {shape_str(s) for _, s in cands if is_uniform(s)}
    assert uniform == {"1^2 2^2 3^2 6^2", "1^6 3^6", "1^8 2^8"}
    assert set(shapes) - uniform == {"1^11 2^2 3^-1 6^2", "1^8 2^-1 6^3", "1^5 2^5 3^1 6^1",
                                     "1^15 3^3", "1^-1 2^8 3^3"}
    assert {order(s) for _, s in cands if not is_uniform(s)} == {3, 6}
    names = {tuple(name(k) for k in keys): shape_str(s) for keys, s in cands}
    assert all(names[k] == v for k, v in NON_UNIFORM.items())


def parse(s):
    return {int(d): int(v) for d, v in (t.split("^") for t in s.split())}


def model(names):
    by = keys_by_name()
    g = left_twist(tuple(by[n] for n in names))
    ku, kw = a2_2_plane_in_component(g, 0)
    return GluedModelE6(ku, kw, g)


@pytest.mark.parametrize("names", sorted(NON_UNIFORM))
def test_non_uniform_twists_are_consistent(names):
    m = model(names)
    assert consistent(m) and even_orbit_signs_trivial(m)
    x = sp.Symbol("x")
    for k in (1, 2, 3):
        p = sp.Poly(m.action(k).charpoly(x).as_expr(), x)
        while p.eval(1) == 0:
            p = p.quo(sp.Poly(x-1, x))
        d2 = sp.Rational(abs(p.eval(1)), abs(m.invariant_lattice(k).det()))
        assert sp.sqrt(d2).is_integer                       # NSV degeneracy
    assert order(parse(NON_UNIFORM[names])) == 6


@pytest.mark.parametrize("names", INCONSISTENT)
def test_other_non_uniform_twists_fail(names):
    m = model(names)
    assert not (consistent(m) and even_orbit_signs_trivial(m))


def spectrum(names, rep):
    m = model(names)
    b1, g1 = invariant_basis(m, 1)
    shape = parse(NON_UNIFORM[names])
    shape[1] -= 2                                   # the two light-cone bosons
    shape = {d: v for d, v in shape.items() if v}
    target = sp.zeros(1, 30)
    target[0, 6:12] = sp.Matrix([rep])*PERM.T
    a = target*m.form*b1.T*g1.inv()
    assert a*b1 == target and all(v.is_integer for v in a)
    a = tuple(int(v) for v in a)
    assert (sp.Matrix([a])*g1*sp.Matrix([a]).T)[0] % 12 == 0

    def left(_, sh):
        return Shell(g1, {tuple([0]*g1.rows): 1}, [Fraction(int(t), 6) for t in sh], shape,
                     charge_matrix=g1)

    tw = twisted_net(m, a, left)
    sectors = {0: untwisted_net(m, a, massless_untwisted_roots(m)), 1: tw[1], 2: tw[2],
               3: tw[3]}
    rows, gi = rows_for(rep), g1.inv()
    total, lab, norms = Counter(), Counter(), {}
    for k, src in sectors.items():
        norms[k] = set()
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            assert abs(2*n-round(2*n)) < 1e-6
            n = sp.Rational(round(2*n), 2)
            total[q] += n
            for sign in (1, -1):
                lam = (sp.Matrix([[sign*v for v in q]])*gi*b1)[0, 6:12]*PERM
                lab[tuple(lam*G*rows.T)] += sign*n
                norms[k].add((lam*G*lam.T)[0])
    return g1, total, lab, norms


@pytest.mark.parametrize("names", sorted(FAMILIES))
def test_non_uniform_spectra(names):
    """Integral, anomaly free up to Green-Schwarz in all rank(Gamma^g) charges, no twisted state
    of visible norm 2 (order six: the R083 reading holds), and the 000123 families."""
    for rep in (ORDER_THREE, ORDER_SIX):
        g1, total, lab, norms = spectrum(names, rep)
        assert anomaly(total, g1)[1] == 0
        assert all(x < 2 for k in (1, 2, 3) for x in norms[k])
        if rep == ORDER_SIX:
            content = chiral_content({0: {k: v for k, v in lab.items() if v}})
            fam = (doublet_quarks(content, "s"), doublet_quarks(content, "t"))
            assert fam == FAMILIES[names]


def readings(shape):
    """D from the divisor rule D = 2 + 24/sigma(N) with N = the order, with N = -1/E(g) (the
    intercept reading; None if not an integer with sigma(N) | 24), and D = 2 + m_1."""
    n = order(shape)
    d_order = 2+Fraction(24, int(divisor_sigma(n)))
    e = -1/vacuum(shape, 1) if vacuum(shape, 1) else None
    d_vac = (2+Fraction(24, int(divisor_sigma(int(e))))
             if e and e.denominator == 1 and 24 % divisor_sigma(int(e)) == 0 else None)
    return d_order, d_vac, 2+shape.get(1, 0)


def test_the_three_readings_agree_only_for_uniform_shapes():
    """6A: order 6, vacuum -1/6, two 1-cycles: D = 4 three times. The non-uniform order-six
    shapes keep D = 4 from the order; the vacuum gives 10 or 8 (or 4 for 1^-1 2^8 3^3, whose
    1-cycle count is -1), the 1-cycles 13, 10, 7, 1."""
    assert readings({1: 2, 2: 2, 3: 2, 6: 2}) == (4, 4, 4)
    got = {}
    for s in sorted(set(NON_UNIFORM.values())):
        got[s] = readings(parse(s))
    assert got == {"1^11 2^2 3^-1 6^2": (4, 10, 13), "1^8 2^-1 6^3": (4, 8, 10),
                   "1^5 2^5 3^1 6^1": (4, 8, 7), "1^-1 2^8 3^3": (4, 4, 1)}
