"""Soft vector on a massless vector leg: exact control for core-review34, B2 (R16422).

p, ps and q0, n are two null pairs; v_i are unit vectors across them. The soft leg has momentum
q = t q0 and polarisation e = z ps + sum g_i v_i + (..) p, so e.p = z. The Yang-Mills vertex is
compared with z times the identity, in bases joined by B = exp(q ^ ps), which takes p to p + q.
One known vertex: a control of the wording, not a proof of the lemma.
"""

import sympy as sp

t, z = sp.symbols("t z")


def check(dim):
    across = dim - 4
    metric = sp.eye(dim)
    metric[:4, :4] = sp.Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]])
    unit = [sp.Matrix([int(i == j) for i in range(dim)]) for j in range(dim)]
    p, ps, q0, _n = unit[:4]
    q = t * q0
    g = sp.symbols(f"g0:{across}")

    def dot(a, b):
        return (a.T * metric * b)[0]

    e = z * ps
    for gi, v in zip(g, unit[4:], strict=True):
        e = e + gi * v
    e = e - dot(e, e) / (2 * z) * p
    assert sp.simplify(dot(e, e)) == 0 and dot(e, q) == 0 and dot(e, p) == z

    turn = q * (ps.T * metric) - ps * (q.T * metric)
    boost = sp.eye(dim) + turn + turn**2 / 2
    assert boost * p == p + q

    def vertex(a, c, e):
        return dot(a, c) * dot(e, p) - dot(e, c) * dot(q, a) + dot(e, a) * dot(q, c)

    pols = unit[2:]
    size = len(pols)
    full = sp.Matrix(size, size, lambda i, j: sp.expand(vertex(pols[j], boost * pols[i], e)))
    gauge = sp.Matrix(size, size, lambda i, j: sp.expand(vertex(pols[j], boost * pols[i], q)))
    one = sp.Matrix(size, size, lambda i, j: z * dot(pols[i], pols[j]))
    assert gauge == sp.zeros(size)
    assert full.subs(t, 0) == one
    assert full.subs(dict.fromkeys(g, 0)) == one
    assert full.diff(t).subs(t, 0) != sp.zeros(size)
    print(f"D = {dim}: constant term z * 1; exact if e is along ps; first order in q otherwise")


for size_of_space in (5, 6, 8):
    check(size_of_space)
