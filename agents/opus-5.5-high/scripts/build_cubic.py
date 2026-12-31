"""build-cubic: how many flat directions can one world-sheet current of finite order carry?

G+- = eps+-_i dX^i + s+-, partners eps of weight h = (1 - 1/N)/2 (N = 3: weight 1/3, spin 4/3).
Exact fractions.  Parts: forms | closure | scalars | doubled | norms (default: all).
"""
import sys
from collections import defaultdict
from fractions import Fraction as F

import numpy as np


def gram(d, n):
    """Exponents of the partners: eps+_i eps+_j ~ (z-w)^M_ij."""
    return [[F(int(i == j)) - F(1, n) for j in range(d)] for i in range(d)]


def forms():
    print("== partners along k different directions: weight of the joint field ==")
    for n in (3, 4, 6):
        m = gram(6, n)
        w = [sum(m[i][j] for i in range(k) for j in range(k)) / 2 for k in range(1, 7)]
        assert w == [F(k * (n - k), 2 * n) for k in range(1, 7)]
        print(f"order {n}: spin {1 + w[0]}; k = 1..6:", *map(str, w))
    print("== norm of the Lorentz scalar current sum_i eps+_i eps-_i ==")
    for n in (3, 4, 6):
        # four-point function (x(1-x))^(-2h) [d^2 (1-x) + d x]; order x after removing x^(-2h)
        for d in range(1, 7):
            h = F(n - 1, 2 * n)
            norm = d * d * (2 * h - 1) + d
            assert norm == sum(map(sum, gram(d, n)))
            print(f"order {n}, D = {d}: {norm}", end=" | ")
        print()


def closure():
    """G+ = sum V(l_i) dX_i / sqrt2 + a sum V(-2 l_i), order 3: weight-1 and weight-2 terms of G+G-.

    Quadratic form in the oscillators: T_int has matrix M^(-1)/2 in the basis l_i.a; compare on the
    traceless directions (eigenvalue 1) and on the trace (eigenvalue 1 - D/3).
    """
    print("== order 3, obvious current, does G+G- give the energy and nothing else? ==")
    for d in (3, 4):
        # sum_i (l_i.a)^2 = Q; T_int = Q/2 on traceless part, Q/(2(1-d/3)) on the trace part
        a2_traceless = (F(1, 2) - F(1, 4)) / 2  # 1/4 + 2 a^2 = 1/2
        a2_current = F(1, 4)  # 1/2 - 2 a^2 = 0, needed only if sum l_i != 0
        trace = 1 - F(d, 3)
        ok = trace == 0 or a2_traceless == a2_current
        line = f"D = {d}: a^2 from energy {a2_traceless}, from no spin-1 current "
        line += "free" if trace == 0 else str(a2_current)
        print(line + f"; closes: {ok}")
    c = 5
    assert F(3, 2) + 3 * F(1, 8) == F(3 * c, 8)  # literature value 3c/8, c = 5
    print("D = 3 reproduces 3c/8 with c = 5 (hep-th/9310131)")


def scalars():
    """so(4)_2 content of su(4)_1 = six fermions (3,1)+(1,3): number of singlets per weight."""
    print("== rotation scalars made of the partners' own fields, D = 4 ==")
    maxw = 4  # in halves
    poly = {(0, 0, 0): 1}
    for r in range(1, maxw + 1, 2):
        for m1, m2 in [(1, 0), (0, 0), (-1, 0), (0, 1), (0, 0), (0, -1)]:
            new = defaultdict(int)
            for (w, a, b), c in poly.items():
                new[w, a, b] += c
                if w + r <= maxw:
                    new[w + r, a + m1, b + m2] += c
            poly = new
    for w in range(maxw + 1):
        def g(a, b, w=w):
            return poly.get((w, a, b), 0)
        n = g(0, 0) - g(1, 0) - g(0, 1) + g(1, 1)
        print(f"weight {F(w, 2)}: {n}", end=" | ")
    print("\nroom needed for the scalar 3/2 inside spin 11/8 + d with charge n: d(1-n^2) >= 1/8")
    for n in (3, 4, 6):
        d = (F(1, 4) - F(1, n)) / 2
        print(f"order {n}: d = {d}; n = 2 gives {d * (1 - 4)}:", d * (1 - 4) >= F(1, 8))
    print("share of the partners' energy in G+G- (1 needed): ", F(4, 2) * 2 * F(3, 8) / 3)


def doubled():
    print("== doubled coordinates: G+ = eps+.(dX + i dY), order N ==")
    for n in (3, 4, 6):
        spin = F(3, 2) - F(1, 2 * n)
        c = 3 * n - 1
        # norm of G is n; coefficient of T = 2 spin n / c
        assert 2 * spin * n / c == 1
        print(f"order {n}: spin {spin}, matter content {c}, directions at most {n}, each doubled")


# ---- physical states of the doubled order-4 current (N = 2 matter with its charge removed)
class Fock:
    """Modes a, b of dZ, dZbar: (kind, n, mu); p, q of psi, psibar: (kind, 2r, mu); n, r < 0."""

    def __init__(self, metric, p):
        self.g, self.p, self.d = metric, p, len(metric)

    def act(self, op, state):
        kind, n, mu = op
        out = defaultdict(float)
        conj = {"a": "b", "b": "a", "p": "q", "q": "p"}[kind]
        for basis, c in state.items():
            if kind in "ab":
                if n == 0:
                    out[basis] += c * self.p[mu]
                elif n < 0:
                    bos = tuple(sorted(basis[0] + (op,)))
                    out[bos, basis[1]] += c
                else:
                    t = (conj, -n, mu)
                    k = basis[0].count(t)
                    if k:
                        bos = list(basis[0])
                        bos.remove(t)
                        out[tuple(bos), basis[1]] += c * k * n * self.g[mu]
            elif n < 0:
                if op not in basis[1]:
                    f = basis[1] + (op,)
                    order = sorted(f)
                    pos = order.index(op)
                    sign = (-1) ** pos
                    out[basis[0], tuple(order)] += c * sign
            else:
                t = (conj, -n, mu)
                if t in basis[1]:
                    pos = basis[1].index(t)
                    f = basis[1][:pos] + basis[1][pos + 1:]
                    out[basis[0], f] += c * (-1) ** pos * self.g[mu]
        return out

    def seq(self, ops, state, coef=1.0):
        for op in reversed(ops):
            state = self.act(op, state)
        return {k: coef * v for k, v in state.items()}

    def total(self, terms, state):
        out = defaultdict(float)
        for coef, ops in terms:
            for k, v in self.seq(ops, state, coef).items():
                out[k] += v
        return {k: v for k, v in out.items() if abs(v) > 1e-12}

    def raising(self, name, m, cut):
        """Terms of J_m, L_m (m > 0 integer) or G+_r, G-_r (m = 2r > 0), modes up to cut."""
        t = []
        for mu in range(self.d):
            g = self.g[mu]
            if name == "G+":
                t += [(g, [("p", m - 2 * n, mu), ("b", n, mu)]) if n >= 0 else
                      (g, [("b", n, mu), ("p", m - 2 * n, mu)]) for n in range(-cut, cut + 1)]
            if name == "G-":
                t += [(g, [("q", m - 2 * n, mu), ("a", n, mu)]) if n >= 0 else
                      (g, [("a", n, mu), ("q", m - 2 * n, mu)]) for n in range(-cut, cut + 1)]
            if name in "JL":
                for r in range(-2 * cut - 1, 2 * cut + 2, 2):
                    s = 2 * m - r
                    w = 1.0 if name == "J" else F(s - r, 4)
                    ops = ([("p", r, mu), ("q", s, mu)], 1) if r < s else \
                        ([("q", s, mu), ("p", r, mu)], -1)
                    t.append((float(w) * ops[1] * g, ops[0]))
            if name == "L":
                t += [(g, [("a", min(n, m - n), mu), ("b", max(n, m - n), mu)]) if n <= m - n else
                      (g, [("b", m - n, mu), ("a", n, mu)]) for n in range(-cut, cut + m + 1)]
        return t


def level_basis(d, charge, twice):
    """All states of N = 2 oscillator weight twice/2 and given fermion charge."""
    modes = [(k, -n, mu) for k in "ab" for n in range(1, twice // 2 + 1) for mu in range(d)]
    modes += [(k, -r, mu) for k in "pq" for r in range(1, twice + 1, 2) for mu in range(d)]

    def rec(i, left, q, bos, fer):
        if left == 0:
            if q == charge:
                yield tuple(sorted(bos)), tuple(sorted(fer))
            return
        for j in range(i, len(modes)):
            k, n, mu = modes[j]
            w = -2 * n if k in "ab" else -n
            if w <= left:
                b = k in "ab"
                yield from rec(j if b else j + 1, left - w, q + {"p": 1, "q": -1}.get(k, 0),
                               bos + [modes[j]] * b, fer + [modes[j]] * (not b))
    return list(rec(0, twice, 0, [], []))


def check_algebra(fk, basis, cut):
    """{G+_1/2, G-_1/2} = L_1 and [J_1, G+_1/2] = G+_3/2 on a random state of the level."""
    rng = np.random.default_rng(0)
    st = dict(zip(basis, rng.normal(size=len(basis)), strict=True))
    r = {k: fk.raising(*k, cut + 1) for k in
         [("G+", 1), ("G-", 1), ("G+", 3), ("J", 1), ("L", 1)]}

    def two(x, y, sign, z):
        out = defaultdict(float)
        for coef, u, v in ((1, x, y), (sign, y, x)):
            for k, c in fk.total(r[u], fk.total(r[v], st)).items():
                out[k] += coef * c
        for k, c in fk.total(r[z], st).items():
            out[k] -= c
        return max((abs(c) for c in out.values()), default=0.0)
    assert two(("G+", 1), ("G-", 1), 1, ("L", 1)) < 1e-9
    assert two(("J", 1), ("G+", 1), -1, ("G+", 3)) < 1e-9


def signature(metric, twice, charge=1):
    d = len(metric)
    level = (twice - 1) / 2
    if level:
        p = [np.sqrt(level)] + [0.0] * (d - 1)  # a0 = p/sqrt2 with p^2/2 = -level
    else:
        p = [1.0, 1.0] + [0.0] * (d - 2)
    fk = Fock(metric, p)
    basis = level_basis(d, charge, twice)
    cut = twice // 2 + 1
    rows = []
    cons = [("J", m) for m in range(1, twice // 2 + 1)] + [("L", m) for m in range(1, 3)]
    cons += [(s, r) for s in ("G+", "G-") for r in (1, 3)]
    for name, m in cons:
        terms = fk.raising(name, m, cut)
        images = [fk.total(terms, {b: 1.0}) for b in basis]
        for key in {k for im in images for k in im}:
            rows.append([im.get(key, 0.0) for im in images])
    a = np.array(rows)
    check_algebra(fk, basis, cut)
    _, s, vt = np.linalg.svd(a)
    null = vt[int((s > 1e-9).sum()):]
    # diagonal Gram matrix of the Fock basis (oscillators of one kind pair with their conjugates)
    norm = []
    for bos, fer in basis:
        x = 1.0
        for t in set(bos):
            k = bos.count(t)
            x *= float(np.prod(range(1, k + 1))) * (-t[1] * metric[t[2]]) ** k
        for t in fer:
            x *= metric[t[2]]
        norm.append(x)
    ev = np.linalg.eigvalsh(null @ np.diag(norm) @ null.T)
    if (ev < -1e-8).any():
        print("   negative norms:", *(f"{x:.4f}" for x in ev[ev < -1e-8]))
    return len(basis), len(null), *(int(x) for x in ((ev > 1e-8).sum(), (abs(ev) <= 1e-8).sum(),
                                                   (ev < -1e-8).sum()))


def norms():
    print("== physical states, doubled order-4 current, charge +1: states, physical, +, 0, - ==")
    m4 = [-1, 1, 1, 1]
    # algebra check on random vectors: {G+_1/2, G-_-1/2} = L_0 + J_0/2 seen through norms
    fk = Fock(m4, [1.0, 1.0, 0.0, 0.0])
    st = fk.total(fk.raising("G+", 1, 2), fk.total([(1.0, [("q", -1, 2)])], {((), ()): 1.0}))
    assert not st  # momentum has no component along 2
    st = fk.total(fk.raising("G+", 1, 2), fk.total([(1.0, [("q", -1, 1)])], {((), ()): 1.0}))
    assert st == {((), ()): 1.0}  # transversality condition
    print("control, all signs + :", signature([1, 1, 1, 1], 3))
    print("massless level :", signature(m4, 1))
    print("first massive  :", signature(m4, 3))


if __name__ == "__main__":
    parts = sys.argv[1:] or ["forms", "closure", "scalars", "doubled", "norms"]
    for name in parts:
        globals()[name]()
