"""Tests for front A-8 (notes/front-a-8.md, R1160-R1167). Fast ones (a few seconds): the
ground-state phases of the A2 Coxeter twist in the shift frame and their cancellation of the
ninths, the D4 centraliser (no further R-symmetry), the exact segment enumeration. The model-B
checks need the full spectrum (about 30 s) and run with STRINGS4D_SLOW=1."""
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_a8 as f8

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def test_r1160_ground_phases_cancel_the_ninths():
    """delta.P at the unique least-norm A2 momentum of sector a, class k; the scalar's H-momentum
    in the 1/3 plane is q_2 = -a/3 mod 1 (engine convention), so -q_2/3 = a/9 mod 1/3 and the
    total phase is in thirds for every twisted sector and class."""
    table = {(a, k): f8.ground_phase(a, k) for a in (1, 2, 4, 5) for k in range(3)}
    assert table[(1, 0)] == Fr(2, 9) and table[(1, 1)] == table[(1, 2)] == Fr(8, 9)
    assert table[(2, 0)] == Fr(7, 9) and table[(2, 1)] == table[(2, 2)] == Fr(1, 9)
    for (a, k), g in table.items():
        assert len(f8.a2_min_vectors(a, k)) == 1
        assert f8.a2_dot(*f8.a2_min_vectors(a, k) * 2) == Fr(2, 9)     # vacuum energy 1/9
        assert ((g + Fr(a, 9)) * 3).denominator == 1
        assert f8.naive_phase(a, (0, Fr(1, 2) - Fr(a, 3), 0)) * 9 % 3 != 0  # naive: ninths
    # the class dependence is quadratic: equal for k = 1, 2, different from k = 0
    for a in (1, 2, 4, 5):
        assert table[(a, 1)] == table[(a, 2)] != table[(a, 0)]
    assert f8.ground_phase(0, 0) == f8.ground_phase(3, 0) == 0


def test_r1160_completions_segment():
    """m w1 + n w2 + p w3 = target with a one-dimensional kernel (w1 + w2 - 2 w3 = 0 has mixed
    signs): the integer points of the segment."""
    import sympy as sp
    w = [(1, 0), (0, 1), (Fr(1, 2), Fr(1, 2))]
    m = sp.Matrix([[sp.Rational(x) for x in v] for v in w]).T
    k = [1, 1, -2]
    sols = f8.completions((Fr(2), Fr(2)), m, k)
    assert sorted(sols) == [(0, 0, 4), (1, 1, 2), (2, 2, 0)]


@SLOW
def test_r1161_no_other_r_symmetry():
    """Rotations of D4 commuting with theta_D4, trivial on D4*/D4 and orientation preserving on
    both planes are exactly the powers of theta_D4 (angles 1/6, 1/2): no R-symmetry beyond rho
    and g itself."""
    rots = f8.d4_centralizer_rotations()
    h, t, s = Fr(1, 2), Fr(1, 3), Fr(1, 6)
    assert Counter(rots) == Counter({(0, 0, 0, 0): 1, (0, 0, t, 2 * t): 2, (h, h, h, h): 1,
                                     (s, h, h, 5 * s): 2})


@pytest.fixture(scope="module")
def b():
    return f8.model_b()


@SLOW
def test_r1160_phases_model_b(b):
    st, s, ph = b
    assert s == (Fr(1, 2),) * 3
    c = Counter((st[i][0], ph[i]) for i in range(len(st)) if ph[i] is not None)
    assert all((p * 3).denominator == 1 for _, p in c)
    naive = {f8.naive_phase(a, r, s) for a, _, r in st if a in (2, 4, 5)}
    assert any(p.denominator == 9 for p in naive)
    # gauge-invariant untwisted U1 U2 U3 couplings fix PHI_W: bosonic q = unit vectors
    assert f8.PHI_W == Fr(2, 3)


@SLOW
def test_r1162_yukawas_with_r_rule(b):
    """The trilinear and quartic checks of front A-6 (R1155) redone with the R rule, and the tau
    check with the correct H_d (front A-6 used y = -1/2: the charges summed to -1)."""
    from strings4d import front_a6 as f6
    st, s, ph = b
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    y = list(f8.Y3)
    sing = f6.y_neutral_singlets(list(st), y, a5, s)

    def ok(idx):
        return sum(ph[i] for i in idx) % 1 == f8.PHI_W

    def count(want, extra=None):
        c = f6.trilinear_couplings(list(st), y, a5, want, s, extra=extra)
        return Counter(x for x, i in c if ok(i))

    top = [f8.LAB["Q"], f8.LAB["u"], f8.LAB["Hu"]]
    bot = [f8.LAB["Q"], f8.LAB["d"], f8.LAB["Hd"]]
    tau = [f8.LAB["L"], f8.LAB["e"], f8.LAB["Hd"]]
    assert count(top) == Counter({(5, 3, 4): 18})
    assert count(top, sing) == Counter()                        # (2,2,4,4) killed by R
    assert count(bot) == Counter({(2, 4, 0): 18, (5, 4, 3): 6})
    assert count(tau) == Counter({(3, 5, 4): 2, (4, 5, 3): 2})   # a cubic tau-type term exists


@SLOW
def test_r1163_vacua(b):
    """Two vacua: exact D-flat point with the FI term, F-flat to all orders (gauge, sector and R
    rules), the hidden SU(6) broken to one SU(3), SU(3)_F and SU(3)_b4 broken, SU(3)_b3 and the
    SM unbroken, Y3 unbroken, every fractional charge confinable."""
    st, s, ph = b
    ta = f8.anomalous_direction(st, s)
    for vac, rank, nfree in ((f8.VACUUM_A, 12, 2), (f8.VACUUM_B, 14, 0), (f8.VACUUM_C, 14, 0)):
        v = f8.vacuum_states(vac, st, ph)
        assert all(f8.sm_label(st[i][1]) == (0, False, 0) for i in v)
        n, lam = f8.d_flat_point(v, st, ta)
        assert lam > 0 and all(x > 0 for x in n)
        assert f8.dangerous_all_orders(v, st, ph) == []
        un = f8.unbroken_roots(v, st)
        assert {k: len(r) for k, r in un.items()} == {"A5@b2": 6, "A2@b3": 6, "A2@b4": 0,
                                                     "A2@D4": 0}
        import sympy as sp
        assert sp.Matrix([list(st[i][1]) for i in v]).rank() == rank
        assert 22 - rank - 8 == nfree                             # extra unbroken U(1)s
        tot, free = f8.fractional_states(v, st, ph)
        assert tot == 54 and free == 0


@SLOW
def test_r1164_masses_and_top(b):
    """Vacuum A, all orders: vector-like ranks per class (one SU(3) x SU(2) component) and the
    leading Yukawas: top cubic from the 1/6-sector doublet only."""
    st, s, ph = b
    v = f8.vacuum_states(f8.VACUUM_A, st, ph)
    kern = f8._kernel_vector(v, st)
    conj = {"Q": f8.LAB["Qbar"], "u": (-1, False, Fr(-2, 3)), "d": (-1, False, Fr(1, 3)),
            "e": (0, False, Fr(1)), "Hd": f8.LAB["Hu"]}
    ranks = {}
    for name, lb in conj.items():
        a = f8.states_with(st, ph, f8.LAB[name])
        k0 = f8.sm_component(st[a[0]][1])
        a = [i for i in a if f8.sm_component(st[i][1]) == k0]
        bb = [j for j in f8.states_with(st, ph, lb)
              if f8.sm_component(st[j][1]) == f8.neg_component(k0)]
        ent = {(i, j): 1 for i in a for j in bb if f8.terms_all_orders((i, j), v, st, ph, kern)}
        ranks[name] = (len(a), len(bb), f8.structural_rank(ent, a, bb))
    assert ranks == {"Q": (4, 1, 0), "u": (7, 4, 0), "d": (17, 14, 7), "e": (14, 11, 5),
                     "Hd": (10, 7, 5)}
    y = f8.yukawa_pattern(("Q", "u", "Hu"), v, st, ph, kern)
    cubic = {st[i][0] for (i, _, _), o in y.items() if o == 3}
    assert cubic == {5}


@SLOW
def test_r1163_r_rule_decides_flatness(b):
    """Without the R rule (gauge and sector rules only) vacua A and B have dangerous terms; vacuum
    C is F-flat to all orders even then."""
    st, s, ph = b
    for vac, n in ((f8.VACUUM_A, 5), (f8.VACUUM_B, 3), (f8.VACUUM_C, 0)):
        v = f8.vacuum_states(vac, st, ph)
        assert len(f8.dangerous_all_orders(v, st, ph, r_rule=False)) == n
