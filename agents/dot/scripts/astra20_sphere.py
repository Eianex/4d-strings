"""Zero-momentum sphere integral for the fixed-picture source 42 of R474."""

from collections import Counter
from itertools import combinations

import sympy as sp
from astra20_flat_seven import CANDIDATES, A, T, full_singlets
from astra20_right_block import gram
from astra20_right_cartan import CLASSES, H, projected_reps, shell
from astra20_right_ope import shell_a


def exponents():
    label = CANDIDATES[1]
    m, *_ = A._model()
    y, spec = full_singlets()
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    ops = [v[i] for i in label]
    glue = projected_reps(m, both=True)
    L = []
    R = []
    F = []
    d = [(1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0)]
    dress = {i: (2, sp.zeros(1, 3), sp.Matrix([u])) for i, u in zip((0, 27, 51), d, strict=False)}
    dress[66] = (1, sp.Matrix([[-1, 1, 0]]), sp.zeros(1, 4))
    for i, (w, k, rb) in zip(label, ops, strict=False):
        L.append(sp.Matrix([w]) / T.SCALE)
        a, d = glue(w, k)
        pa, pd = shell_a(k, a), shell(k, CLASSES[d], H)
        h = sp.Matrix([rb])
        s = sp.zeros(1, 2)
        if i in (42, 44):
            s = sp.ones(1, 2) * (sp.Rational(1, 2) if i == 42 else -sp.Rational(1, 2))
            h -= sp.ones(1, 3) / 2
            f = -sp.Rational(1, 2)
        elif i in dress:
            j, qa, qd = dress[i]
            h[0, j] -= 1
            pa += qa
            pd += qd
            f = 0
        else:
            f = -1
        R.append(sp.Matrix.hstack(pa, pd, h, s))
        F.append(f)
    GL = sp.Matrix.vstack(*L) * sp.Matrix(T.LF.tolist()) * sp.Matrix.vstack(*L).T
    GR = gram(R) - sp.Matrix(F) * sp.Matrix(F).T
    assert sum(R, sp.zeros(1, 12)) == sp.zeros(1, 12) and sum(F) == -2
    assert GL.diagonal() == sp.Matrix([[2] * 7])
    assert GL - GR == sp.diag(1, 0, 0, 1, 2, 0, 0)
    assert all(GL[i, j] <= 0 for i in range(7) for j in range(i))
    assert GL * sp.ones(7, 1) == sp.zeros(7, 1)
    return label, GL, GR


def check():
    label, left, right = exponents()

    def margin(js):
        return 2 * (len(js) - 1) + sum(left[i, j] + right[i, j] for i, j in combinations(js, 2))

    universe = set(range(7))
    by_size = {}
    for n in (2, 3):
        data = Counter()
        for js in combinations(range(7), n):
            v = margin(js)
            assert v == margin(sorted(universe - set(js)))
            data[v] += 1
        by_size[n] = data
    assert by_size[2] == {sp.Rational(2, 3): 3, 1: 8, sp.Rational(4, 3): 3, 2: 7}
    assert by_size[3] == {
        sp.Rational(4, 3): 9,
        sp.Rational(5, 3): 6,
        2: 13,
        sp.Rational(8, 3): 3,
        3: 2,
        4: 2,
    }
    # Fix 42,44,46 at 0,1,infinity. The remaining four points can be
    # restricted to radius 1/8 discs around i,2i,3i,4i. All finite
    # distances are <=5 and the total exponent of their distances is -10.
    finite = sorted(universe - {label.index(46)})
    assert sum(2 * left[i, j] for i, j in combinations(finite, 2)) == -10
    print("off-diagonal left = right; exact boundary margins:", by_size)
    print("positive reduced integral >= pi**4 / (64**4 * 5**10)")


if __name__ == "__main__":
    check()
