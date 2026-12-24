"""Model B (R1155): exact right Cartan lift and cubic/quartic selection screen.

Run with src of read-only Opus commit 66b8948 on PYTHONPATH.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product

import sympy as sp

from strings4d import front_a5 as f5
from strings4d import front_a6 as f6
from strings4d.leech import _int_row_reduce
from strings4d.leech_plane import D4_BASIS
from strings4d.niemeier_a5d4 import A5_BASIS

BA = sp.Matrix([[1, -1, 0], [0, 1, -1]])
SA = sp.Matrix([[-sp.Rational(1, 3), 0, sp.Rational(1, 3)]])
SD = sp.Matrix([[0, sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(1, 2)]])
S = (*SA, *SD)
ANGLES = (F(1, 6), F(1, 3), F(-1, 2))
Y = tuple(F(x) for x in (
    "0 0 0 -1/6 -1/6 1/3  1/6 1/6 -1/6 -1/6 1/6 -1/6 "
    "1/6 1/6 1/6 -1/6 -1/6 -1/6  0 0 0 0 0 0  -1/2 -1/2 -1/2 1/2"
).split())
TARGETS = {
    "top": [(-1, True, F(-1, 6)), (1, False, F(2, 3)), (0, True, F(-1, 2))],
    "bottom": [(-1, True, F(-1, 6)), (1, False, F(-1, 3)), (0, True, F(1, 2))],
    "tau": [(0, True, F(1, 2)), (0, False, F(-1)), (0, True, F(-1, 2))],
    "mass": [(1, True, F(1, 6)), (-1, True, F(-1, 6)), (0, False, 0)],
}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add(*xs):
    return tuple(map(sum, zip(*xs, strict=True)))


def scale(k, x):
    return tuple(k * a for a in x)


def shell(basis, cen, cap):
    inv = (basis * basis.T).inv()
    runs = []
    for i, c in enumerate(cen):
        rad = sp.sqrt(cap * inv[i, i])
        runs.append(range(int(sp.ceiling(-c-rad)), int(sp.floor(-c+rad))+1))
    out = []
    for a in product(*runs):
        w = (sp.Matrix([a]) + cen) * basis
        if w.dot(w) <= cap:
            out.append((tuple(w), w.dot(w)))
    return out


@cache
def right(k, c, cap):
    a = sp.Matrix([c[:2]]) + k * SA * BA.T * (BA * BA.T).inv()
    d = sp.Matrix([c[2:]]) + k * SD * D4_BASIS.inv()
    return tuple(
        (*x, *y) for x, n in shell(BA, a, cap)
        for y, m in shell(D4_BASIS, d, cap - n) if n + m == cap
    )


def lift(orb, spec, a5, d4):
    st = Counter(f6.chiral_states("diagonal", a5, d4, orb, spec))
    s = f6.gaugino_weight(orb, spec)
    assert s == (F(1, 2),) * 3
    _, _, co, _, m = f5.gamma("diagonal")
    assert m.gn == sp.diag(BA * BA.T, D4_BASIS * D4_BASIS.T)
    assert m.theta[:2, :2] == sp.Matrix([[0, 1], [-1, -1]])
    assert D4_BASIS.inv() * m.theta[2:, 2:] * D4_BASIS == sp.Matrix(
        [[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]]
    )
    cart = sp.diag(*([A5_BASIS] * 4), D4_BASIS)
    pc = co[:, :24] * cart
    den = sp.ilcm(*(x.q for x in pc))
    _, u, rank = _int_row_reduce((pc * den).tolist())
    assert rank == 22
    gen = sp.Matrix(u)[:rank, :] * co
    lc = gen[:, :24] * cart
    piv = list(lc.rref()[1])
    inv = lc[:, piv].inv()
    V = tuple(F(x, 12) for b in a5 for x in b) + tuple(F(x, 12) for x in d4)
    d2 = dot(V, V) - dot(S, S) - dot(ANGLES, ANGLES)
    assert d2 == 1
    assert 2 * dot(Y, Y) == 3
    stats, data = Counter(), {}
    for (k, w, r), n in st.items():
        if r == s:
            continue
        p = sp.Matrix([w]) - k * sp.Matrix([V])
        z = p[:, piv] * inv
        assert all(q.is_integer for q in z) and z * lc == p
        c = tuple(x % 1 for x in z * gen[:, 24:])
        cap = sp.Rational(3, 4) - dot(r, r)
        assert 0 <= cap < 2
        ps = right(k, c, cap)
        stats[k, len(ps)] += 1
        chosen = [
            q for q in ps
            if (dot(w, V) - dot(q, S) + dot(r, ANGLES) - F(k, 2) * d2) % 1 == 0
        ]
        assert n == len(chosen) == 1
        data[k, w, r] = chosen[0]
    assert stats == {(0, 1): 22, (2, 1): 42, (3, 2): 118, (4, 1): 48, (5, 1): 114}
    return data, s


def screen(states, data, s):
    n = len(states)
    hh = add(*(x[2] for x in states), scale(n-2, s))
    pp = add(*(data[x] for x in states))
    if n == 3:
        return "H" if any(hh) else "Cartan" if any(pp) else "allowed"
    assert n == 4
    if sum(abs(x) for x in hh) != 1 or any(x.denominator != 1 for x in hh):
        return "H"
    axis = next(i for i, x in enumerate(hh) if x)
    if dot(pp, pp) != 2 or (any(pp[:3]) and any(pp[3:])):
        return "Cartan"
    if (axis == 1) != bool(any(pp[:3])):
        return "plane"
    q = scale(-1, pp)
    # PCO momentum conservation and invariance under the same shift:
    # delta r=-h, delta p_R=q, hence q.S+h.v=0 modulo one.
    if (dot(q, S) + hh[axis] * ANGLES[axis]) % 1:
        return "phase"
    if not any(
        dot(data[x], q) == hh[axis] * (x[2][axis] + s[axis]) - 1
        for x in states
    ):
        return "OPE"
    return "allowed"  # necessary only; does not yet test transformed current coefficients


def couplings(data, s, a5):
    st = list(data)
    sing = f6.y_neutral_singlets(st, list(Y), a5, s)
    assert len(sing) == 75
    summary = {}
    for name, want in TARGETS.items():
        for n in (3, 4):
            c = Counter(
                (sec, screen([st[i] for i in ix], data, s))
                for sec, ix in f6.trilinear_couplings(
                    st, list(Y), a5, want, s, extra=sing if n == 4 else None
                )
            )
            summary[name, n] = c
            print(name, n, c, flush=True)
    assert summary["top", 3] == {((5, 3, 4), "allowed"): 18}
    assert summary["top", 4] == {((2, 2, 4, 4), "H"): 18, ((5, 3, 4, 0), "plane"): 18}
    assert summary["bottom", 3] == {((2, 4, 0), "allowed"): 18, ((5, 4, 3), "allowed"): 6}
    assert summary["bottom", 4] == {
        ((5, 3, 5, 5), "allowed"): 36, ((2, 3, 5, 2), "allowed"): 18,
        ((2, 4, 4, 2), "H"): 18, ((2, 5, 0, 5), "Cartan"): 18,
        ((2, 5, 3, 2), "Cartan"): 18, ((5, 3, 5, 5), "Cartan"): 6,
        ((5, 4, 5, 4), "plane"): 6,
    }
    assert not summary["tau", 3] and not summary["tau", 4] and not summary["mass", 3]
    assert summary["mass", 4] == {
        ((0, 2, 0, 4), "H"): 18, ((0, 2, 4, 0), "H"): 18, ((0, 2, 2, 2), "H"): 36,
        ((0, 5, 2, 5), "allowed"): 6, ((0, 5, 5, 2), "allowed"): 6,
    }


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    couplings(data, s, a5)


if __name__ == "__main__":
    check()
