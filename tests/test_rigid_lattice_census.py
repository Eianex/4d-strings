"""Exact census of the Wilson-line backgrounds of the rigid Z6-II models
(notes/rigid-lattice-census.md).

opus-5.5-high (subagent), 2026-12-15. Exact arithmetic (floats only to pick a generic chamber or
to locate lattice points that are then checked exactly). About two minutes.

1. The 23 glue-code constructions are the Niemeier lattices with roots (even, unimodular, no
   extra roots), and with Leech their automorphism groups satisfy the Siegel mass formula.
2. The diagram groups G (stored generators from PARI qfauto, or brute force) have the orders of
   SPLAG Table 16.1, so O(L) = W ⋊ G is known exactly.
3. O(A2(2)) acts faithfully on the discriminant group: the gluing I + F -> L is unique, so the
   backgrounds are exactly the O(L)-orbits of A2(2) planes.
4. The orbit census is exact and certified: sum over orbits of |O(L)| / |O(I)| = N2 / 12 planes,
   and sum over vector orbits = number of norm-4 vectors. A8^3 has 21 backgrounds (the hash
   survey merged two different A8 A5^2 lattices), A2^12 has 6.
5. The stored census (382 backgrounds) and the central-shift orbits of the original background.
6. The vectorised spectrum agrees with strings4d.niemeier_e6_shift.shift_counts, and its twisted
   momenta agree with an exact rational enumeration where the old float search fails.
7. Two new three-family models without an anomalous U(1): one where every regular colour x weak
   embedding gives 3 or 10 families, and the most promising one (both wall flags off).
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product

import numpy as np
import sympy as sp

import strings4d.niemeier_glue as NG
import strings4d.rigid_lattice_census as C
from strings4d.rigid_wilson_lines import invariant_data

# plane orbits per Niemeier lattice (scratch census, all certified); Leech has one.
PLANE_ORBITS = {
    "D24": 2, "D16E8": 8, "E8^3": 4, "A24": 3, "D12^2": 8, "A17E7": 13, "D10E7^2": 19,
    "A15D9": 17, "D8^3": 14, "A12^2": 11, "A11D7E6": 45, "E6^4": 9, "A9^2D6": 34, "D6^4": 15,
    "A8^3": 21, "A7^2D5^2": 54, "A6^4": 19, "A5^4D4": 39, "D4^6": 9, "A4^6": 15, "A3^8": 13,
    "A2^12": 6, "A1^24": 3,
}
CO0 = 8315553613086720000


@cache
def _norm(kind, n, i):
    return NG.class_norm(kind, n, i)


def _o_l(name):
    w = 1
    for k, n in NG.GLUE[name][0]:
        w *= NG.weyl_order(k, n)
    return w * NG.G_ORDER[name]


def test_glue_codes_give_the_23_niemeier_lattices():
    for name in NG.NAMES:
        g = NG.gram(name)
        assert g.det() == 1 and all(g[i, i] % 2 == 0 for i in range(24)), name
        comps = NG.GLUE[name][0]
        words = NG.code(name)
        det_r = 1
        for k, n in comps:
            det_r *= {"A": n + 1, "D": 4}.get(k, {6: 3, 7: 2, 8: 1}.get(n))
        assert len(words) ** 2 == det_r, name                     # self-dual code
        least = min((sum(_norm(k, n, i) for (k, n), i in zip(comps, w, strict=True))
                     for w in words if any(w)), default=None)
        assert least is None or least >= 4, name                  # no roots beyond R


def test_mass_formula_confirms_the_24_automorphism_groups():
    """Sum over the 24 Niemeier lattices of 1/|O(L)| = |B_12|/24 prod_{j<12} |B_2j|/(4j)."""
    mass = sum(Fraction(1, _o_l(n)) for n in NG.NAMES) + Fraction(1, CO0)
    expect = Fraction(abs(sp.bernoulli(12))) / 24
    for j in range(1, 12):
        expect *= Fraction(abs(sp.bernoulli(2 * j))) / (4 * j)
    assert mass == expect


def test_diagram_groups_have_the_splag_orders():
    for name in ("D4^6", "A3^8", "A2^12", "A1^24"):              # stored, from PARI qfauto
        assert all(C.preserves_lattice(name, p) for p in C.G_GENERATORS[name])
        assert C.g_order(name) == NG.G_ORDER[name]
    for name in ("A8^3", "E6^4", "A5^4D4", "D24"):               # brute force
        assert len(C.g_bruteforce(name)) == NG.G_ORDER[name]


def test_a2_2_glue_is_unique():
    """The 12 automorphisms of F = A2(2) act as 12 different maps on F*/F (order 12), so
    O(F) -> O(q_F) is a bijection: I = F^perp determines (L, F) up to isometry."""
    gf = sp.Matrix([[4, -2], [-2, 4]])
    autos = [m for m in (sp.Matrix(2, 2, list(e)) for e in
                         product(range(-1, 2), repeat=4))
             if m * gf * m.T == gf]
    assert len(autos) == 12
    dual = gf.inv()
    reps = [sp.Matrix([[i, j]]) * dual for i in range(6) for j in range(6)]
    classes = {tuple(x % 1 for x in v): v for v in reps}
    assert len(classes) == 12
    actions = {tuple(sorted((k, tuple(x % 1 for x in v * m)) for k, v in classes.items()))
               for m in autos}
    assert len(actions) == 12


def test_exact_plane_census_of_a8_cubed():
    r = C.plane_census("A8^3")
    assert r["certified"] and r["N2"] == r["pair_orbit_sum"] and r["N4"] == r["u_orbit_sum"]
    assert len(r["planes"]) == PLANE_ORBITS["A8^3"] == 21
    labels = Counter(p["label"] for p in r["planes"])
    assert labels["A8 A5^2"] == 2 and len(labels) == 20
    assert "A6 A5^2 A1^3" in labels                               # the repository's model
    assert sum(p["orbit"] for p in r["planes"]) == r["N2"] // 12


def test_exact_plane_census_of_a2_twelve():
    r = C.plane_census("A2^12")
    assert r["certified"] and r["G"] == 190080
    assert sorted(p["label"] for p in r["planes"]) == [
        "A2^10", "A2^3 A1^9", "A2^4 A1^6", "A2^6", "A2^6 A1^4", "A2^9"]


def test_census_totals():
    assert sum(PLANE_ORBITS.values()) + 1 == 382


def test_original_background_shift_orbits():
    """The repository's background (roots A6 A5^2 A1^3): 72 central classes mod I*, and the 24
    level-matched order-6 ones fall into 7 orbits of O(I) (the hash survey listed 12 up to sign)."""
    r = C.plane_census("A8^3")
    (p,) = [p for p in r["planes"] if p["label"] == "A6 A5^2 A1^3"]
    s = C.shift_orbits("A8^3", p)
    o6 = [o for o in s["orbits"] if o["order"] == 6 and o["lm"]]
    assert s["classes"] == 72 and len(o6) == 7 and sum(o["size"] for o in o6) == 24
    assert sorted(o["size"] for o in o6) == [2, 2, 4, 4, 4, 4, 4]


def test_fast_spectrum_agrees_with_shift_counts():
    """The vectorised sector counts equal strings4d.niemeier_e6_shift.shift_counts (untwisted and
    theta^3 sectors here; the theta^2 twisted momenta are checked exactly in the next test)."""
    from strings4d.niemeier_e6_shift import shift_counts
    r = C.plane_census("A8^3")
    (p,) = [p for p in r["planes"] if p["label"] == "A7 A6 A3 A2"]
    s = C.shift_orbits("A8^3", p)
    a = list([o for o in s["orbits"] if o["order"] == 6 and o["lm"]][0]["a"])
    for k in (1, 3):
        assert C.shift_counts_fast(s["model"], a, k) == shift_counts(s["model"], a, k)


def test_twisted_momenta_match_exact_enumeration():
    """A model where the float lattice-point search with a 1e-9 margin (used by
    niemeier_e6_shift.shift_counts) gives a non-integer count: the enumeration of
    twisted_momenta_fast (fractional centre, margin, exact norm test) finds the same 182 theta^2
    momenta as an exact rational Fincke-Pohst enumeration."""
    from strings4d.leech import short_vectors_exact
    u = np.array([12] * 11 + [0] * 7 + [12, 24, 24, 36, 24, 12])
    w = np.array([-2, 8, 6, 4, 2, 0, -2, -4, -6, -8, -10, 12, 12, 12, 12, 12, 6, 6, -4, -12, -8,
                  -12, -4, 4])
    m = C.background("A11D7E6", u, w)
    a = (0, 2, 4, 0, 0, 2, 2, 4, 0, 2, 1, 3, 0, 2, 4, 0, 0, 2, 0, 2, 1, 4)
    fast = Counter(C.twisted_momenta_fast(m, a, 2))
    f = C._twisted_frame(m, 2)
    h = -2 * sp.Matrix([list(a)]) * f["b1"] / 6
    c0 = (h * m.form * f["left"].T) * f["gli"]
    cen = c0 * f["tmi"]
    exact: Counter = Counter()
    for v in short_vectors_exact(f["gr"], 2, center=[-Fraction(str(x)) for x in cen]):
        c = (sp.Matrix([v]) + cen) * f["tm"]
        nn = (c * f["gl"] * c.T)[0]
        if nn == 2:
            exact[(tuple(c * f["q"]), nn)] += 1
    assert not all(x.is_integer for x in c0)
    assert sum(exact.values()) == 182 and fast == exact


def test_racah_speiser_on_su4_su2_su2():
    """The irrep counter used for the wall flags: (4, 1, 2) of SU(4) x SU(2) x SU(2) is found
    once in its own weights, and the 6 of SU(4) once in its weights."""
    cart = np.array([[2, -1, 0, 0, 0], [-1, 2, -1, 0, 0], [0, -1, 2, 0, 0], [0, 0, 0, 2, 0],
                     [0, 0, 0, 0, 2]], dtype=np.int64)
    four = [(1, 0, 0), (-1, 1, 0), (0, -1, 1), (0, 0, -1)]
    lab = Counter(w + (0, r) for w in four for r in (1, -1))
    assert C.irrep_multiplicity(lab, cart, (1, 0, 0, 0, 1)) == 1
    assert C.irrep_multiplicity(lab, cart, (0, 0, 1, 0, 1)) == 0
    six = [(0, 1, 0), (1, -1, 1), (-1, 0, 1), (1, 0, -1), (-1, 1, -1), (0, -1, 0)]
    assert C.irrep_multiplicity(Counter(w + (0, 0) for w in six), cart, (0, 1, 0, 0, 0)) == 1


def test_new_three_family_model_without_anomalous_u1():
    """A11D7E6, background "A11 D4 A2^2" (plane u, w below), central shift a/6: chiral, the
    Green-Schwarz check passes, no anomalous U(1), and every regular SU(3) x SU(2) embedding that
    carries net (3, 2) doublets gives 3 families (138 embeddings) or 10 (24 embeddings)."""
    u = np.array([0] * 11 + [12, 24, 24, 24, 24, 12, 12, 12, 24, 24, 36, 24, 12])
    w = np.array([0] * 12 + [-12] + [0] * 6 + [-12] + [0] * 4)
    m = C.background("A11D7E6", u, w)
    _, g1 = invariant_data(m)
    _, rq = C.i_root_charges("A11D7E6", m, u, w)
    assert rq.shape[0] == 2 * (66 + 12 + 3 + 3)  # roots of A11 D4 A2^2
    a = (0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 3, 2, 4, 2, 2, 0, 0, 0, 0, 0, 0)
    fs = C.spectrum_fast(m, list(a))
    chiral, gs, anom = C.anomaly_data(fs, g1)
    assert sum(fs.values()) == 528 and chiral == 480 and gs and not anom
    reg, _, _ = C.family_indices(fs, g1, rq, diagonal=False)
    assert reg == {3: 138, 10: 24}


def test_best_new_three_family_model_passes_both_wall_flags():
    """A7^2D5^2, background "A7 A5 A2^2 A1^3": no anomalous U(1), four regular embeddings with
    exactly three net families, colour and weak both inside the SU(6). For the first one the
    colour x weak lies in an SU(5) with 11 Standard-Model-singlet fields charged under it and
    outside it (wall A flag off), and an SU(4) x SU(2)_R has 4 (4, 1, 2) and 4 (4b, 1, 2)
    (wall B flag off). Group theory only: no vacuum or hypercharge is claimed."""
    u = np.array([0] * 14 + [8, 16, 16, 8, 8, 8, 16, 16, 8, 8])
    w = np.array([0, 0, 0, 0, 0, 0, 0, 2, 4, 6, 8, 10, 12, 6, -4, -8, -4, -2, 2, -4, -8, -4, 2,
                  -2])
    m = C.background("A7^2D5^2", u, w)
    _, g1 = invariant_data(m)
    _, rq = C.i_root_charges("A7^2D5^2", m, u, w)
    assert rq.shape[0] == 2 * (28 + 15 + 3 + 3 + 1 + 1 + 1)
    a = (0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 3, 3, 0, 2, 0, 0, 0, 0, 0, 1, 0)
    fs = C.spectrum_fast(m, list(a))
    chiral, gs, anom = C.anomaly_data(fs, g1)
    assert sum(fs.values()) == 582 and chiral == 382 and gs and not anom
    reg, _, three = C.family_indices(fs, g1, rq, diagonal=False)
    assert reg == {1: 43, 2: 8, 3: 4, 4: 15, 10: 1}
    e = [t for t in three if t[0] == "regular"][0]
    fl = C.wall_flags(fs, g1, rq, e[2], e[3], e[4])
    assert fl["gg"] and fl["su5_breakers"] == 11 and (4, 4) in fl["ps"]
