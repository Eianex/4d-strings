"""Physical cubic/quartic/quintic coefficients on the A23 Wilson-B support.

Read-only Opus 7b6e0c6. The right Cartan conjugation is the same A2+D4
as in earlier dot work, but the left Wilson-line lattice is reconstructed.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import numpy as np
import sympy as sp
from opus_a23_wilson_b_vac import SCALE, Witness, integer
from opus_model_b_higher import Search, current_norms
from opus_model_b_yukawa import ANGLES, S, add, dot, right

# isort: split
from strings4d import front_a23 as a

# isort: split
from strings4d.leech import _int_row_reduce

# isort: split
from strings4d.niemeier_completion import GluedModelNiemeier


def cartan_data(wm, e, lift):
    base = GluedModelNiemeier(e.name, e.ku, e.kw, sp.eye(24))
    sm, p = a.W.wilson_shift_model(e, lift, wm.av, 3)
    co = p * base.coords
    cart = e.root_to_ortho
    lc = co[:, :24] * cart
    den = sp.ilcm(*(x.q for x in lc))
    _, u, r = _int_row_reduce((lc * den).tolist())
    assert r == 22
    u = sp.Matrix(u)
    gen = u[:r, :] * co
    ker = u[r:, :] * co
    assert abs(ker[:, 24:].det()) == 1 and all(t.is_Integer for t in ker[:, 24:])
    L = gen[:, :24] * cart
    pi = list(L.rref()[1])
    inv = L[:, pi].inv()
    V = tuple(sp.Matrix([sm.h]) * sm.ambient * cart)
    d2 = dot(V, V) - dot(S, S) - dot(ANGLES, ANGLES)
    assert d2 == sp.Rational(61, 3)
    X = integer(np.array([f[2] for f in wm.fields]) * SCALE)
    data = {}
    stats = Counter()
    for i, (k, h, _) in enumerate(wm.fields):
        w = tuple(sp.Rational(int(x), SCALE) for x in X[i])
        r = tuple(x - F(1, 2) for x in h)
        z = (sp.Matrix([w]) - k * sp.Matrix([V]))[:, pi] * inv
        assert all(q.is_Integer for q in z) and z * L == sp.Matrix([w]) - k * sp.Matrix([V])
        c = tuple(x % 1 for x in z * gen[:, 24:])
        cap = sp.Rational(3, 4) - dot(r, r)
        ps = right(k, c, cap)
        stats[k, len(ps)] += 1
        chosen = [q for q in ps if (dot(w, V) - dot(q, S) + dot(r, ANGLES) - F(k, 2) * d2) % 1 == 0]
        assert len(chosen) == 1
        data[i] = (k, w, r, chosen[0])
    assert len(set(data.values())) == len(data) == 272
    assert stats == {(5, 1): 81, (3, 2): 75, (0, 1): 74, (2, 1): 21, (4, 1): 21}
    print("right Cartan reconstruction", stats, flush=True)
    return data


def blocks(data):
    q = Search.__new__(Search)
    q.h = [tuple(int(6 * x) for x in data[j][2]) for j in range(len(data))]
    q.p = [tuple(int(6 * x) for x in data[j][3]) for j in range(len(data))]
    q.types = list(zip(q.h, q.p, strict=True))
    q.roots = {}
    for axis, sig in product(range(3), (-1, 1)):
        roots = product((-1, 0, 1), repeat=3 if axis == 1 else 4)
        q7 = [
            ((*r, 0, 0, 0, 0) if axis == 1 else (0, 0, 0, *r))
            for r in roots
            if dot(r, r) == 2 and (axis != 1 or sum(r) == 0)
        ]
        q.roots[axis, sig] = [r for r in q7 if (dot(r, S) + sig * ANGLES[axis]) % 1 == 0]
    return q


def physical(data):
    cubics = [
        (24, 162, 169),
        (26, 162, 134),
        (102, 220, 184),
        (63, 17, 18),
        (63, 82, 184),
        (67, 68, 5),
        (125, 137, 9),
        (143, 17, 119),
        (143, 121, 9),
        (24, 56, 35),
        (26, 53, 35),
    ]
    for ix in cubics:
        assert sum(data[i][0] for i in ix) % 6 == 0
        assert not any(add(*(data[i][1] for i in ix)))
        assert not any(add(*(data[i][2] for i in ix), (F(1, 2),) * 3))
        assert not any(add(*(data[i][3] for i in ix)))
    q = blocks(data)
    norms = current_norms()
    tests = [
        ((23, 257, 199, 85), (-30, -30, -12, -12, -30, -30)),
        ((264, 243, 116, 192), (-12, -30, -30, -30, -30, -12)),
        ((108, 64, 84, 136, 171), (-18, -30, 0, -24, -12, -18, -24, -30, 0, -24)),
    ]
    for ix, expected in tests:
        n = len(ix)
        assert not any(add(*(data[i][1] for i in ix)))
        lg = tuple(36 * dot(data[ix[i]][1], data[ix[j]][1]) for i, j in combinations(range(n), 2))
        assert lg == expected
        selected = [
            b for b in q.blocks(ix) if tuple(v[2] for v in b) == (0, 0, 0, *([1] * (n - 3)))
        ]
        assert len(selected) == 1
        b = selected[0]
        assert q.gram(ix, b, (0, 1, 2)) == lg
        coeff = []
        for h, r, k in b:
            if k:
                axis = next(i for i, v in enumerate(h) if v)
                coeff.append(norms[axis, h[axis]][tuple(z // 6 for z in r[3:])])
        assert all(x > 0 for x in coeff)
        cuts = [
            dot(v, v)
            for i in range(2, n // 2 + 1)
            for c in combinations(ix, i)
            if (v := add(*(data[j][1] for j in c)))
        ]
        assert min(cuts) == F(7, 3)
        print(
            "physical nonzero",
            ix,
            "left=right",
            lg,
            "coeff squares",
            coeff,
            "cut min",
            min(cuts),
            flush=True,
        )
    for ix in [(24, 220, 167, 184), (26, 220, 133, 184)]:
        # H wants plane 1/3 (A2), compensation is D4: no block.
        assert not list(q.blocks(ix))
    print("11 physical cubic amplitudes; two quartics and one quintic positive diagonal integrals")


def main():
    e, lift, s, grp, fr = a.base()
    kb = a.W.left_lattice(e)
    wm = a.build(e, lift, np.array([float(x) for x in a.MODEL_B]), "B")
    Y = a.minimal_hypercharge(wm, fr, kb, "all", anomaly_free=True)["ys"][0]
    Witness(wm, fr, Y).flatness()
    physical(cartan_data(wm, e, lift))


if __name__ == "__main__":
    main()
