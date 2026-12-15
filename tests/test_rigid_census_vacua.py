"""Standard-Model vacua of the new three-family census models, and the exact shift_counts
(notes/rigid-census-vacua.md).

opus-5.5-high (subagent), 2026-12-15. Exact arithmetic (floats only inside the lattice-point
enumeration of strings4d.rigid_lattice_census.spectrum_fast, whose results are checked exactly).

1. strings4d.niemeier_e6_shift.shift_counts enumerates lattice points exactly. On A11D7E6 #42
   (the first background where the old float search with a 1e-9 margin failed) it now agrees
   with the census's fast spectrum in the untwisted and theta^2 sectors; the old routine stopped
   with a non-integer count in theta^2 and silently lost 6 untwisted fields (355 instead of 361).
2. A5^4D4 #24 "A5^2 D4 A2^2" (no anomalous U(1)): colour in an SU(6), weak in an SU(3). The
   hypercharge found by the exact face search (k_Y = 5/3) gives exactly three net families; a
   conflict-free 19-vev support is exactly D-flat (positive integer weights, no FI term), has a
   kernel of dimension 3 and leaves exactly SU(3) x SU(2) x U(1)_Y x SU(3)_hidden. It has
   rule-passing cubic F-term sources, and 232 vector-like Standard-Model-charged multiplets with
   fractional electric charge: it does not improve on the vacua of notes/rigid-wl-three.md.
3. A7^2D5^2 #25 (the census's "most promising" model): in the class colour + weak inside the
   SU(6), the only three-family hypercharge of the faces searched is the Georgi-Glashow one, and
   every Standard-Model singlet with Y = 0 is an SU(5) singlet: SU(5) cannot be broken (wall A).
4. A5^4D4 #23 (found by the cheap ranking of the other models): a hypercharge with k_Y = 7/3 and
   no fractional electric charge at all, and a 7-vev kernel-1 D-flat support leaving exactly
   SM x SU(3) x SU(6)^2, F-flat (no source passing twist, H and block rules) through degree 4.
"""

from fractions import Fraction

import numpy as np
import sympy as sp

import strings4d.rigid_census_vacua as V
import strings4d.rigid_lattice_census as C
import strings4d.rigid_wl_three as T

# A11D7E6 #42 "A8 D6 A4": plane and central shift of tests/test_rigid_lattice_census.py
U42 = np.array([12] * 11 + [0] * 7 + [12, 24, 24, 36, 24, 12])
W42 = np.array([-2, 8, 6, 4, 2, 0, -2, -4, -6, -8, -10, 12, 12, 12, 12, 12, 6, 6, -4, -12, -8,
                -12, -4, 4])
A42 = (0, 2, 4, 0, 0, 2, 2, 4, 0, 2, 1, 3, 0, 2, 4, 0, 0, 2, 0, 2, 1, 4)


def test_shift_counts_is_exact_on_a11d7e6_42():
    """Regression for the float-margin bug: untwisted and theta^2 counts of A11D7E6 #42 are
    integral and give 361 and 182 fields, as the fast exact spectrum C.shift_counts_fast (the
    whole dictionaries were compared when the bug was fixed); the untwisted sector contains the
    fields the old search missed, e.g. the one with charge q0 and H-momentum r0."""
    from strings4d.niemeier_e6_shift import shift_counts
    m = C.background("A11D7E6", U42, W42)
    q0 = tuple(sp.Rational(x) for x in ("0", "0", "0", "0", "-1/3", "0", "0", "0", "0", "0", "0",
                                        "0", "0", "0", "0", "1", "23/6", "-82/3", "0", "0", "23/3",
                                        "0"))
    r0 = (Fraction(-1, 2), Fraction(1, 3), Fraction(1, 6), Fraction(0))
    for k, total in ((1, 361), (2, 182)):
        sc = shift_counts(m, list(A42), k)
        assert sum(sc.values()) == total and all(n > 0 for n in sc.values())
        if k == 1:
            assert sc[q0, r0] == 1


def _v(xs):
    return tuple(Fraction(x) for x in xs)


# A5^4D4 #24 and its three-family data (agents/opus-5.5-high/rigid/census/vacua/, hyp.py, vac2.py)
U24 = [6] * 5 + [0] * 10 + [6] * 5 + [0] * 4
W24 = [0] * 4 + [-6] + [0] * 10 + [-6] + [0] * 8
A24 = (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 4, 3, 0, 3, 0, 0, 0, 0, 0, 0, 0)
E24 = (_v(["-1"] + ["0"] * 21), _v(["2", "-1"] + ["0"] * 20),
       _v("0 0 0 0 -2 0 0 0 0 -2 0 0 0 0 0 0 -1 6 2 -1 0 0".split()))
Y24 = _v("0 1/6 0 0 5/2 0 0 1/2 -1/2 7/2 0 0 0 0 0 0 -1/2 -3 -2 1 -1 -1".split())
S24 = [0, 15, 25, 33, 54, 66, 90, 104, 117, 119, 124, 127, 131, 136, 158, 160, 165, 171, 172]
W24_VEV = [2, 1, 2, 2, 2, 1, 1, 1, 2, 1, 2, 2, 1, 2, 1, 1, 1, 1, 1]


def test_a5_4d4_24_standard_model_vacuum_at_the_d_term_level():
    cm = V.CensusModel("A5^4D4", U24, W24, A24)
    M = cm.M
    assert len(M.fields) == 654 and len(cm.fset) == 654 and not any(cm.L)
    # Y commutes with colour and weak; k_Y = 2 Y.Y = 5/3; exactly three net families
    assert all(M.ip(Y24, v) == 0 for v in E24) and 2 * M.ip(Y24, Y24) == Fraction(5, 3)
    assert V.net_families(M, E24, Y24) == T.target(3, 1)
    # the support: 19 conflict-free Y = 0 singlets, exactly D-flat with integer |vev|^2
    cands = cm.singlets(E24, Y24)
    assert len(cands) == 177
    S = [cands[i] for i in S24]
    assert cm.conflict_free(S)
    assert all(sum(w * s[j] for w, s in zip(W24_VEV, S, strict=True)) == 0 for j in range(22))
    assert len(V.kernel(S)) == 3
    # unbroken: SU(3)_c (6 roots), SU(2)_w (2), one U(1) (= Y), hidden SU(3) (6 roots)
    assert T.stabiliser(M, E24, S) == (6, 2, 1, (2, 6, 6))
    assert all(M.ip(Y24, s) == 0 for s in S)
    # cubic F-terms psi.phi.phi: four fail the H-momentum rule, four pass twist and H (astra's
    # block rule does not remove them either: agents/.../census/vacua/fterms_A54D4_24_s1_log.txt)
    cubic = [x for x in V.sources(cm, S, 3, block=False) if x[1] == 3]
    assert sorted(r for *_, r in cubic) == ["H"] * 4 + ["pass"] * 4
    # electric charges: 232 multiplets (vector-like pairs) with fractional charge
    mult = V.multiplets(M, E24, Y24)
    frac = sum(m for (nm, y), m in mult.items() if V.fractional(nm, y))
    assert frac == 232
    assert mult["(1,1)", Fraction(1, 2)] == mult["(1,1)", Fraction(-1, 2)] == 79


# A7^2D5^2 #25, colour and weak inside the SU(6)
U25 = [0] * 14 + [8, 16, 16, 8, 8, 8, 16, 16, 8, 8]
W25 = [0, 0, 0, 0, 0, 0, 0, 2, 4, 6, 8, 10, 12, 6, -4, -8, -4, -2, 2, -4, -8, -4, 2, -2]
A25 = (0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 3, 3, 0, 2, 0, 0, 0, 0, 0, 1, 0)
E25 = (_v("0 0 -1 0 0 0 -1".split() + ["0"] * 15), _v("0 0 2 -1".split() + ["0"] * 18),
       _v("0 0 0 1 -2 1".split() + ["0"] * 16))
Y25 = _v("0 0 0 5/6 0 -1/2 -1/3".split() + ["0"] * 15)


def test_a7_2d5_2_25_georgi_glashow_hypercharge_keeps_su5():
    cm = V.CensusModel("A7^2D5^2", U25, W25, A25)
    M = cm.M
    assert len(M.fields) == 582 and not any(cm.L)
    assert 2 * M.ip(Y25, Y25) == Fraction(5, 3)
    assert V.net_families(M, E25, Y25) == T.target(3, -1)
    cands = cm.singlets(E25, Y25)
    assert len(cands) == 307
    # every Y = 0 singlet fixes an SU(5) (20 roots) containing colour and weak, and no U(1)
    # survives besides those inside it: the vevs cannot break SU(5)
    assert T.stabiliser(M, E25, cands) == (20, 20, 0, (6, 20))


# A5^4D4 #23 "A5^2 A2^2 A1^4": the integer-charge hypercharge found by the K = 0 ranking
# (agents/opus-5.5-high/rigid/census/vacua/: rank.py, top.py, mkrec.py, vac2.py, towers2.py)
U23 = [0] * 5 + [3, 6, 9, 6, 3] + [0] * 5 + [3, 6, 9, 6, 3, 6, 6, 3, 3]
W23 = [0] * 5 + [-3, -6, -9, -6, -3] + [0] * 5 + [3, 0, -3, 0, 3, 0, 6, 3, 3]
A23 = (0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 4, 2, 0, 3, 0, 0, 0, 0, 0, 0, 0)
E23 = (_v(["-1"] + ["0"] * 21), _v(["2", "-1"] + ["0"] * 20),
       _v("0 -1 1 0 1 0 0 0 0 4 0 -7 -2 -1 2 8 0 -6 0 0 -4 0".split()))
Y23 = _v("0 2/3 -1/6 0 -5/2 0 0 0 0 -1/2 0 5/2 0 -1/2 -4 -13 0 9 0 0 5 0".split())
S23 = [5, 14, 33, 37, 18, 29, 6]
W23_VEV = [3, 1, 3, 4, 3, 2, 2]


def test_a5_4d4_23_integer_charges_and_kernel_one_vacuum():
    """k_Y = 7/3 (sin^2 theta_W = 3/10), three net families, every Standard-Model-charged state
    with integer electric charge; a 7-vev kernel-1 D-flat support leaving exactly
    SM x SU(3) x SU(6)^2, with no rule-passing F-term source through degree 4."""
    cm = V.CensusModel("A5^4D4", U23, W23, A23)
    M = cm.M
    assert not any(cm.L)
    assert all(M.ip(Y23, v) == 0 for v in E23) and 2 * M.ip(Y23, Y23) == Fraction(7, 3)
    assert V.net_families(M, E23, Y23) == T.target(3, 1)
    mult = V.multiplets(M, E23, Y23)
    assert not any(V.fractional(nm, y) for (nm, y) in mult)
    assert sum(m for (nm, y), m in mult.items() if (nm, y) != ("(1,1)", 0)) == 91
    cands = cm.singlets(E23, Y23)
    assert len(cands) == 45
    S = [cands[i] for i in S23]
    assert cm.conflict_free(S)
    assert all(sum(w * s[j] for w, s in zip(W23_VEV, S, strict=True)) == 0 for j in range(22))
    assert len(V.kernel(S)) == 1
    # unbroken: SU(3)_c, SU(2)_w, U(1)_Y, hidden SU(3) x SU(6) x SU(6)
    assert T.stabiliser(M, E23, S) == (6, 2, 1, (2, 6, 6, 30, 30))
    # kernel 1: every source is psi.phi^n1.I^t; none passes twist, H and the block rule to degree 4
    assert all(r != "pass" for *_, r in V.sources(cm, S, 4))
