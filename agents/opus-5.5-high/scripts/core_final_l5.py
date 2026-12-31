"""Four small exact checks for core-final, Lemmas 3 and 5 (sympy, p at rest, M = 1).

1. Massive spin 1 in D = 4 and D = 5: a matrix V that solves E V = 0 (gauge), is invariant under
   the rotations that fix q, n, u (E for every transverse direction: they fix e too) and has
   weight m under H = q^n has trace zero for every m > 0.
2. The bivectors q^e (q null, orthogonal to p; e null, orthogonal to q, e.p not 0) span all
   antisymmetric tensors in D = 5; in D = 4 those of one hand span half of them (3 of 6).
3. Crossing at first order, A(q) = N[(e.p)^2 + i (e.p) q^e.Sigma], E(-q) = A(-q*, e*)^dagger:
   E(-q) = A(q) for all q, e gives Sigma hermitian; without the i it gives Sigma antihermitian.
4. Step 4: for r = j - 1 = 2 to 5 the powers x1^r, x2^r, x3^r, (+-x1+-x2+-x3)^r are linearly
   independent and only the last has x1^(r-1) x2; for r = 1 they are dependent (momentum).
"""

import itertools

import sympy as sp

im1 = sp.I


def gen(i, j, d):
    """Generator of rotations in the plane i, j on vectors of C^d."""
    g = sp.zeros(d, d)
    g[i, j], g[j, i] = 1, -1
    return g


def wedge(a, b):
    """a ^ b as a matrix on vectors (no metric needed in p-perp)."""
    return a * b.T - b * a.T


for d in (3, 4):  # d = D - 1
    q = sp.Matrix([1, im1] + [0] * (d - 2))
    n = sp.Matrix([1, -im1] + [0] * (d - 2)) / 2
    us = [sp.Matrix([int(k == j) for k in range(d)]) for j in range(2, d)]
    h = wedge(q, n)
    assert h * q in (q, -q)
    if h * q == -q:
        h = -h
    v = sp.Matrix(d, d, sp.symbols(f"v0:{d * d}"))
    found = {}
    for m in range(-2, 3):
        eqs = list(h * v - v * h - m * v)
        for u in us:
            eqs += list(wedge(q, u) * v - v * wedge(q, u))
        for i, j in itertools.combinations(range(3, d), 2):
            eqs += list(gen(i, j, d) * v - v * gen(i, j, d))
        sol = sp.linsolve([sp.expand(x) for x in eqs], *v)
        w = v.subs(dict(zip(v, next(iter(sol)), strict=True)))
        found[m] = len(w.free_symbols)
        if m:
            assert sp.expand(w.trace()) == 0
    assert found[-1] == found[-2] == 0 and found[1] > 0
    print(f"D = {d + 1}: number of solutions by weight m: {found}; trace 0 for m > 0")


def pairs(d, hand=None):
    """Exact null q in p-perp and null e = (1, u), u unit and orthogonal to q (e.p = -1)."""
    triples = [(3, 4, 5), (5, 12, 13), (8, 15, 17)]
    base = []
    for a, b, c in itertools.permutations(range(d), 3):
        for x, y, r in triples:
            f = [sp.zeros(d, 1) for _ in range(3)]
            f[0][a], f[0][b] = sp.Rational(x, r), sp.Rational(y, r)
            f[1][a], f[1][b] = -sp.Rational(y, r), sp.Rational(x, r)
            f[2][c] = 1
            for k in range(3):
                base.append((f[k], f[(k + 1) % 3], f[(k + 2) % 3]))
    for f0, f1, f2 in base:
        for s1, s2 in itertools.product((1, -1), repeat=2):
            if hand is not None:
                det = sp.Matrix.hstack(f0, s1 * f1, s2 * f2).det()
                if det != hand:
                    continue
            q = sp.Matrix([0, *(f0 + s1 * im1 * f1)])
            yield q, sp.Matrix([1, *(s2 * f2)])


def rows(dim, hand=None):
    idx = list(itertools.combinations(range(dim), 2))
    out = []
    for q, e in itertools.islice(pairs(dim - 1, hand), 0, None, 5):
        assert q[0] == 0 and sp.expand((q.T * q)[0]) == 0
        assert sp.expand((q.T * e)[0]) == 0 and sp.expand((e[1:, :].T * e[1:, :])[0]) == 1
        out.append([q[i] * e[j] - q[j] * e[i] for i, j in idx])
    return sp.Matrix(out)


full, plus, minus = rows(5), rows(4, 1), rows(4, -1)
assert full.rank() == 10 and plus.rank() == 3 and minus.rank() == 3
assert sp.Matrix.vstack(plus, minus).rank() == 6
assert (plus.conjugate().col_join(minus)).rank() == 3  # conjugation exchanges the hands
print("bivectors: 10 of 10 in D = 5; one hand 3 of 6 in D = 4, both 6; conjugation swaps them")

re = sp.symbols("a0:10", real=True)
im = sp.symbols("b0:10", real=True)
sigma = sp.Matrix([x + im1 * y for x, y in zip(re, im, strict=True)])
for factor, zero in ((im1, im), (sp.Integer(1), re)):
    absorb = factor * full * sigma
    emit = (factor * (-full.conjugate()) * sigma).conjugate()  # numbers: dagger = conjugate
    eqs = [part for x in sp.expand(absorb - emit) for part in sp.expand(x).as_real_imag()]
    sol = sp.solve(eqs, [*re, *im], dict=True)[0]
    assert {k for k, val in sol.items() if val == 0} == set(zero)
print("crossing: with i Sigma is hermitian, without i antihermitian")

xs = sp.symbols("x1:4")
for r in range(1, 6):
    for s in itertools.product((1, -1), repeat=3):
        last = sum(a * x for a, x in zip(s, xs, strict=True))
        polys = [sp.Poly(f**r, *xs) for f in (*xs, last)]
        monos = sorted({m for f in polys for m in f.monoms()})
        rank = sp.Matrix([[f.coeff_monomial(m) for m in monos] for f in polys]).rank()
        assert rank == (3 if r == 1 else 4)
        if r > 1:
            mixed = [f.coeff_monomial(xs[0] ** (r - 1) * xs[1]) for f in polys]
            assert mixed[:3] == [0, 0, 0] and mixed[3] != 0
print("four powers: independent for j = 3 to 6, dependent for j = 2")
