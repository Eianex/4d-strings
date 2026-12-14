"""Original-frame oscillator gap and full-rank rational cusp of the A8 candidate."""

from itertools import product

import sympy as sp

from strings4d.leech_plane import D4_BASIS
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8
from strings4d.repaired_lift import RepairData
from strings4d.z6ii_chirality import TWIST_V


def original_model():
    act = next(a for a in frame_actions() if len(a.cycles) == 3
               and a.cycles[1].returns == (1, 2, 3, 3))
    x = [2, -5, -12, -10, -8, -6, -4, -2]
    y = [8, 7, 6, 5, 4, 3, 2, 1]
    return GluedModelA8(sp.Matrix([x+x+y])/9, -sp.Matrix([y+x+x])/9, act)


def test_original_sixth_oscillator_is_not_massless_in_a8():
    m = original_model()
    rd = RepairData(m)
    h = sp.Matrix([[12, -12, 54, 10, -16, -12, -8, -4, 4, 1, 14, 10, -4, -18,
                    -12, -6, 9, 0, 0, 0, 0, 0, -2, -30, 16, 0, 3, -3]]) / 12
    a = m.action()[:24, :24]
    i = sp.eye(a.rows)
    left_ranks = tuple(a.rows-b.rank() for b in (a-i, a+i, a*a+a+i, a*a-a+i))
    assert left_ranks == (8, 4, 8, 4)
    assert rd.k1.rows == 6 and (m.theta-sp.eye(6)).rank() == 6
    half = sp.Rational(1, 2)
    assert tuple(x % 1 for x in rd.k1*rd.g*h.T) == (half, half, 0, 0, half, half)
    theta = (sp.Rational(1, 6), sp.Rational(1, 3), half)
    conformal = [t*(1-t)/2 for t in theta]
    assert 2*conformal[0]+4*conformal[1]+2*conformal[2] == sp.Rational(5, 6)
    right_boson = sum(conformal)
    assert right_boson == sp.Rational(11, 36)
    for sign in (-1, 1):
        for choices, parity in (((-half, half), 0), ((-1, 0, 1), 1)):
            minimum = min(sum((q+sign*v)**2 for q, v in zip(r, TWIST_V, strict=True))
                          for r in product(choices, repeat=4) if sum(r) % 2 == parity)
            assert right_boson+minimum/2 == half


def test_a8_has_a_g_invariant_maximal_rational_null_plane():
    m = original_model()
    assert m.act.sign == 1
    permutation = m.act.coordinate_permutation()
    cycles, seen = [], set()
    for start in range(27):
        cycle, i = [], start
        while i not in seen:
            seen.add(i)
            cycle.append(i)
            i = permutation[i]
        if cycle:
            cycles.append(cycle)

    to_left = ORTHO.T*(ORTHO*ORTHO.T).inv()

    def left(cycle, pattern):
        row = sp.zeros(1, 27)
        for i, x in zip(cycle, pattern, strict=True):
            row[i] = x
        return row*to_left

    def right(a, d):
        return sp.Matrix([a]).row_join(sp.Matrix([d])*D4_BASIS.inv())

    t = [left(c, (1, -1)) for c in cycles if len(c) == 2]
    s = [left(c, (1, -1, 1, -1, 1, -1)) for c in cycles if len(c) == 6]
    z = [left(c, (1, 1, 0, -1, -1, 0)) for c in cycles if len(c) == 6]
    p = next(left(c, (1, -1, 0)) for c in cycles if len(c) == 3)
    sign1 = ((t[0]+t[1])/2).row_join(right((0, 0), (0, 0, 0, 1)))
    sign2 = ((s[0]+s[1])/2).row_join(right((0, 0), (1, -1, 1, 0)))
    third = p.row_join(right((1, 0), (0, 0, 0, 0)))
    sixth = ((z[0]+z[1])/2).row_join(right((0, 0), (1, 1, 0, 0)))
    g = m.action()
    u = sp.Matrix.vstack(sign1, sign2, third, third*g, sixth, sixth*g)
    assert u.rank() == u.col_join(u*g).rank() == 6
    assert u*m.form*u.T == sp.zeros(6)
    positives = sp.diag(1, 3, sp.Matrix([[2, -1], [-1, 2]]), sp.Matrix([[2, 1], [1, 2]]))
    dual = u[:, :24].row_join(-u[:, 24:])
    assert dual*m.form*dual.T == sp.zeros(6)
    assert u*m.form*dual.T == 2*positives
    c = u*m.coords.T*(m.coords*m.coords.T).inv()
    assert c*m.coords == u
    assert tuple(sp.ilcm(*(x.q for x in c.row(i))) for i in range(6)) == (2, 1, 1, 1, 2, 2)
