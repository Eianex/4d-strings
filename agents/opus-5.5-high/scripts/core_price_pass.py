# ruff: noqa: E501, E741
"""core-price, second pass, point C: the half-spin operator as a weight-one current in the 16 of SO(10) (two outer fermions replaced by ten).

1. Jacobi identity of 16, 16bar, 45 and one singlet J: strength of J.   2. The four-spinor function.   3. The lattice behind it, E6 and its half.
"""
from fractions import Fraction as F
from itertools import combinations, product

import numpy as np
import sympy as sp


def spinor16():
    X, Y, Z, I = np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex), np.eye(2)

    def kron(ms):
        out = np.eye(1)
        for m in ms:
            out = np.kron(out, m)
        return out
    g = [kron([Z] * i + [m] + [I] * (4 - i)) for i in range(5) for m in (X, Y)]
    chi = kron([Z] * 5).real.diagonal() > 0
    return [(-.5j * g[a] @ g[b])[np.ix_(chi, chi)] for a, b in combinations(range(10), 2)]   # roots of length^2 2, level one


def jacobi():
    t = np.array(spinor16())
    cas = sum(x @ x for x in t)
    tt = np.einsum("Aab,Acd->acbd", t, t).reshape(256, 256)                                 # t.t on 16 x 16
    swap = np.eye(256).reshape(16, 16, 16, 16).transpose(1, 0, 2, 3).reshape(256, 256)
    anti = (np.eye(256) - swap) / 2
    val, dim = np.trace(tt @ anti).real / np.trace(anti).real, round(np.trace(anti).real)
    return cas[0, 0].real, val, dim, abs(tt @ anti - val * anti).max(), np.sort(np.unique(np.round(np.linalg.eigvalsh(tt), 9)))


def four_spinors():
    x, c = sp.symbols("x c")
    R = 1 + c * x                                                                           # no poles at 0 and 1, at most a simple one at infinity
    sol = sp.solve(sp.Eq(R.subs(x, 1), 1), c)
    ser = sp.series(((1 - x) ** sp.Rational(-3, 4) * R).subs(c, sol[0]), x, 0, 3)
    return sol, ser


def lattice():
    """vectors (D5 weight; q / sqrt 3). half = what whole charge gives; all = with the spinor of charge 3/2."""
    half, whole = [], []
    for q2 in range(-6, 7):                                                                 # q = q2 / 2
        q = F(q2, 2)
        if q % 3 == 0:
            cls = (q / 3) % 2                                                               # 0: root class, 1: vector class
            pts = [p for p in product((-1, 0, 1), repeat=5) if sum(p) % 2 == cls]
            half += [(p, q) for p in pts]
        if (q - F(3, 2)) % 3 == 0:
            odd = ((q - F(3, 2)) / 3) % 2
            whole += [(p, q) for p in product((F(-1, 2), F(1, 2)), repeat=5) if sum(x < 0 for x in p) % 2 == odd]
    norm = lambda v: sum(x * x for x in v[0]) + v[1] ** 2 / 3                               # noqa: E731
    full = half + whole
    inner = {(sum(x * y for x, y in zip(a[0], b[0], strict=True)) + a[1] * b[1] / 3) % 1 for a in full if norm(a) == 2 for b in full if norm(b) <= 4}
    return sum(norm(v) == 2 for v in half), sum(norm(v) == 2 for v in full), {norm(v) % 2 for v in full}, inner


def shifted():
    """charges (D5 weight; q) of L*, that is local with L: spin of the shifted fields, exchange sign with the ordering factor, and fusion."""
    dot = lambda a, b: sum(x * y for x, y in zip(a[0], b[0], strict=True)) + a[1] * b[1] / 3   # noqa: E731
    add = lambda *v: (tuple(map(sum, zip(*(x[0] for x in v), strict=True))), sum(x[1] for x in v))   # noqa: E731
    h = F(1, 2)
    w = ((h,) * 5, F(3, 2))
    gen = [((1, 1, 0, 0, 0), F(0)), ((0, 0, 0, 1, -1), F(0)), ((1, 0, 0, 0, 0), F(3))]
    dual = [(p, F(q2, 2)) for d in (F(0), h) for p in product((d - 1, d, d + 1), repeat=5) for q2 in range(-6, 7)]
    dual = [v for v in dual if all(dot(v, g) % 1 == 0 for g in gen)]
    ww = {dot(w, v) % 1 for v in dual}
    plus = [v for v in dual if dot(w, v) % 1 == 0]
    rng = np.random.default_rng(0)
    bad = 0
    sh = lambda v, n: add(v, w) if n else v                                                 # noqa: E731
    order = lambda v, n, u, m: (n * dot(w, u)) % 2                                          # noqa: E731    exponent of the factor (-1)^(n_i w.l_j), i before j
    for _ in range(4000):
        a, b, c = (plus[i] for i in rng.integers(len(plus), size=3))
        n, m, k = (int(x) for x in rng.integers(2, size=3))
        e = dot(sh(a, n), sh(b, m)) - dot(a, b)
        bad += e % 1 != 0 or (e + order(a, n, b, m) + order(b, m, a, n)) % 2 != 0           # exchange sign +
        f, r = add(a, b, *([w, w] if n + m == 2 else [])), (n + m) % 2                      # fusion a x b, two shifts go back through 2w
        bad += (order(a, n, c, k) + order(b, m, c, k) - order(f, r, c, k)) % 2 != 0
        bad += (order(c, k, a, n) + order(c, k, b, m) - order(c, k, f, r)) % 2 != 0
    return len(dual), len(plus), sorted(map(str, ww)), dot(w, w), bad


if __name__ == "__main__":
    c, v, d, err, ev = jacobi()
    print("t.t on one 16:", round(c, 9), "(weight 45/4 / 18 = 5/8); values on 16 x 16:", ev)
    print("t.t on the antisymmetric 120:", round(v, 9), "dimension", d, "error", f"{err:.0e}", "-> [J, j] =", round(-v, 9), "j and <JJ> =", round(-v, 9))
    s = -v
    print("scaled so that j has charge 3/2: level", round(s * (1.5 / s) ** 2, 9), "; weight of j carried by J:", round(s / 2, 9))
    sol, ser = four_spinors()
    print("four spinors: R = 1 + c x with R(1) = 1 -> c =", sol, "; channel Sigma Sigma^+:", ser)
    n1, n2, ev, ip = lattice()
    print("lattice: roots of the half", n1, ", with the spinors", n2, "; norms mod 2", ev, "; products mod 1", ip)
    print("weights at level one: 120", F(21, 18), ", 210", F(24, 18), "(both above 1)")
    print("shifted fields: charges, kappa = +, w.charge mod 1, w.w, failures of exchange or fusion:", *shifted())
