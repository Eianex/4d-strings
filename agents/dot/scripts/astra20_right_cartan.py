"""Finite D4 Cartan-momentum screen for the R474 degree-seven sources."""

from itertools import product
from math import lcm

import numpy as np
import sympy as sp
from astra20_flat_seven import CANDIDATES, A, T, full_singlets

from strings4d.leech import _int_row_reduce

D = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
H = sp.Matrix([[0, sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(1, 2)]])
CLASSES = (
    (0, 0, 0, 0),
    (0, 0, sp.Rational(1, 2), sp.Rational(1, 2)),
    (sp.Rational(1, 2), 0, 0, sp.Rational(1, 2)),
    (sp.Rational(1, 2), 0, sp.Rational(1, 2), 0),
)
NORMS = (0, sp.Rational(7, 18), sp.Rational(2, 9))


def projected_reps(m, *, both=False):
    den = lcm(*(int(x.q) for x in m.coords[:, :24]))
    _, u, rank = _int_row_reduce(np.array((m.coords[:, :24] * den).tolist(), dtype=object))
    assert rank == 22
    gens = sp.Matrix(u)[:rank, :] * m.coords
    piv = list(gens[:, :24].rref()[1])
    inverse = gens[:, piv].inv()
    shift, _ = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))

    def glue(w, t):
        p = sp.Matrix([w]) / T.SCALE - t * shift[:, :24] / 6
        a = p[:, piv] * inverse
        assert all(x.is_integer for x in a) and a * gens[:, :24] == p
        r = tuple(x % 1 for x in a * gens[:, 24:])
        return (r[:2], CLASSES.index(r[2:])) if both else CLASSES.index(r[2:])

    return glue


def shell(k, c, shift):
    # For p=(n+c)D+k*shift, each coordinate in the D basis is
    # bounded by Cauchy–Schwarz with the inverse Gram matrix.
    cen = sp.Matrix([c]) + k * shift * D.inv()
    diag = (D * D.T).inv().diagonal()
    ranges = []
    for a, b in zip(cen, diag, strict=True):
        radius = sp.sqrt(NORMS[k] * b)
        ranges.append(range(int(sp.ceiling(-a - radius)), int(sp.floor(-a + radius)) + 1))
    found = []
    for n in product(*ranges):
        p = (sp.Matrix([n]) + cen) * D
        assert p.dot(p) >= NORMS[k]
        if p.dot(p) == NORMS[k]:
            found.append(p)
    (p,) = found
    return p


def check():
    m, *_ = A._model()
    assert D * D.T == m.gn[2:, 2:]
    w = D.inv() * m.theta[2:, 2:] * D
    assert w == sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    x = sp.symbols("x")
    # Real and imaginary parts of the signed permutation on four complex axes.
    assert sp.factor(w.charpoly(x).as_expr() * w.applyfunc(abs).charpoly(x).as_expr()) == (
        (x - 1) ** 2 * (x + 1) ** 2 * (x**2 - x + 1) * (x**2 + x + 1)
    )
    glue = projected_reps(m)
    y, spec = full_singlets()
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    candidates = [tuple((v[i][1], glue(*v[i][:2])) for i in terms) for terms in CANDIDATES]
    assert candidates == [
        ((1, 0), (0, 0), (1, 2), (1, 3), (1, 3), (1, 3), (1, 1)),
        ((1, 3), (0, 0), (0, 0), (1, 3), (1, 3), (1, 3), (2, 0)),
    ]
    roots = [sp.Matrix([r]) for r in product((-1, 0, 1), repeat=4) if sum(a * a for a in r) == 2]
    witnesses = []
    for sign, center in product((-1, 1), CLASSES):
        h = sign * H + sp.Matrix([center]) * D
        currents = [p for p in roots if h.dot(p) % 1 == sp.Rational(1, 2)]
        sums = {}
        for q in product(currents, repeat=3):
            s = tuple(sum(q, sp.zeros(1, 4)))
            sums[s] = sums.get(s, 0) + 1
        counts = []
        for batch in candidates:
            p_tot = sum((shell(k, CLASSES[c], h) for k, c in batch), sp.zeros(1, 4))
            counts.append(sums.get(tuple(-p_tot), 0))
        assert len(currents) == 6 and counts == [0, 6]
        witnesses.append((sign, center, counts))
    print("D4 glue classes by leg:", candidates, flush=True)
    print(
        "overinclusive D4 current triples (first, second), all lift controls:",
        [r[2] for r in witnesses],
    )


if __name__ == "__main__":
    check()
