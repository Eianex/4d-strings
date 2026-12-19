"""Truncated Taylor gradients of the conditional effective light potential."""

from itertools import combinations, permutations, product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_star_asymmetric import COEFF
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_w5_matched_triangles import EX, EXT, TERMS, exterior
from sympy.polys.rings import ring


class Series:
    def __init__(self, A, B, fs, directions, n, parameters=None, *, modulus=None):
        self.n = n
        self.modulus = modulus
        self.coefficients = K if parameters is None else parameters.to_domain()
        self.R, self.e = ring("e", self.coefficients)
        e = self.e
        cv = self.cv
        self.I = [[cv(int(i == j)) for j in range(4)] for i in range(4)]
        self.A = self.mat(A)
        self.B = self.mat(B)
        self.C = [cv(x) for x in sp.eye(4).row(EX[0, 1, 2])]
        self.fs = [list(map(cv, f)) for f in fs]
        for k, d in enumerate(directions, 1):
            for f, j in product(range(9), range(4)):
                self.fs[f][j] += cv(d[4 * f + j]) * e**k
            for j in range(4):
                self.C[j] += cv(d[36 + j]) * e**k
            for i, j in product(range(4), repeat=2):
                self.A[i][j] += cv(d[40 + 2 * (4 * i + j)]) * e**k
                self.B[i][j] += cv(d[41 + 2 * (4 * i + j)]) * e**k
        self.A3 = self.ext(self.A)
        B3 = self.ext(self.B)
        A30 = self.mat(exterior(tuple(A)))
        Ai0 = self.mat(exterior(tuple(A)).inv())
        dA3 = [
            [x - y for x, y in zip(row, col, strict=True)]
            for row, col in zip(self.A3, A30, strict=True)
        ]
        N = self.mm(dA3, Ai0)
        powr = self.I
        S = self.I
        for k in range(1, n + 1):
            powr = self.mm(powr, N)
            S = [
                [self.tr(x + (-1) ** k * y) for x, y in zip(row, col, strict=True)]
                for row, col in zip(S, powr, strict=True)
            ]
        self.Ai = self.mm(Ai0, S)
        self.M = [[-x for x in row] for row in self.mm(B3, self.Ai)]
        self.Cs = self.mm([self.C], self.M)[0]
        self.mats = (self.A, self.B)
        self.wordcache = {}
        self.diffcache = {}
        self.unit = []
        for i, j in product(range(4), repeat=2):
            D = [[cv(int((a, b) == (i, j))) for b in range(4)] for a in range(4)]
            self.unit.append((D, self.mat(exterior(tuple(sp.eye(4)[:, i] * sp.eye(4)[j, :])))))

    def cv(self, a):
        if self.coefficients == K:
            return self.R.ground_new(K.from_sympy(sp.sympify(a)))
        if self.coefficients.of_type(a):
            return self.R.ground_new(a)
        return self.R.ground_new(self.coefficients.convert(K.from_sympy(sp.sympify(a)), K))

    def tr(self, p):
        return self.R.from_dict({a: c for a, c in p.items() if a[0] <= self.n})

    def mat(self, M):
        return [[self.cv(M[i, j]) for j in range(M.cols)] for i in range(M.rows)]

    def mul(self, a, b):
        if self.coefficients == K:
            return a * b
        out = {}
        z = self.coefficients.zero
        for (i,), x in a.items():
            for (j,), y in b.items():
                if i + j <= self.n:
                    k = (i + j,)
                    out[k] = out.get(k, z) + x * y
        if self.modulus is not None:
            out = {k: v.rem(self.modulus) for k, v in out.items()}
        return self.R.from_dict({k: v for k, v in out.items() if v})

    def dot(self, a, b):
        return self.tr(
            sum((self.mul(x, y) for x, y in zip(a, b, strict=True) if x and y), self.R.zero)
        )

    def mm(self, A, B):
        return [[self.dot(row, col) for col in zip(*B, strict=True)] for row in A]

    def mv(self, A, v):
        return [self.dot(row, v) for row in A]

    def add(self, a, b):
        return [x + y for x, y in zip(a, b, strict=True)]

    def wedge(self, a, b, c):
        rows = [a, b, c]
        out = []
        for t in EXT:
            p = self.R.zero
            for pp in permutations(range(3)):
                x, y, w = (rows[i][t[pp[i]]] for i in range(3))
                if x and y and w:
                    p += (-1) ** sum(
                        pp[i] > pp[j] for i, j in combinations(range(3), 2)
                    ) * self.mul(self.mul(x, y), w)
            out.append(self.tr(p))
        return out

    def ext(self, U):
        cols = []
        for p in EXT:
            v = [[self.cv(int(j == i)) for j in range(4)] for i in p]
            out = [self.R.zero] * 4
            for i in range(3):
                vv = v.copy()
                vv[i] = self.mv(U, v[i])
                out = self.add(out, self.wedge(*vv))
            cols.append(out)
        return list(map(list, zip(*cols, strict=True)))

    def word(self, w):
        M = self.I
        for k in w:
            M = self.mm(M, self.mats[k])
        return M

    def dw(self, w, kind, D):
        out = [[self.R.zero] * 4 for _ in range(4)]
        for j, k in enumerate(w):
            if k != kind:
                continue
            R = self.I
            for i, a in enumerate(w):
                R = self.mm(R, D if i == j else self.mats[a])
            out = [
                [x + y for x, y in zip(row, col, strict=True)]
                for row, col in zip(out, R, strict=True)
            ]
        return out

    def gradient(self, terms):
        # terms=(tri, words, species, scalar)
        R = self.R
        g = [R.zero] * 72
        S = [R.zero] * 4
        T = [R.zero] * 4
        # cache word and derivative matrices
        mats = self.wordcache
        diff = self.diffcache
        for t, words, s, coef in terms:
            c = self.cv(coef)
            for w in words:
                if w not in mats:
                    mats[w] = self.word(w)
            L = [mats[w] for w in words]
            vv = [self.mv(m, self.fs[f]) for m, f in zip(L, t, strict=True)]
            W = self.wedge(*vv)
            if s == "s":
                S = self.add(S, [c * x for x in W])
                C = self.Cs
            else:
                T = self.add(T, [c * x for x in W])
                C = self.C
            for a, f in enumerate(t):
                for j in range(4):
                    v = vv.copy()
                    v[a] = [row[j] for row in L[a]]
                    g[4 * f + j] += c * self.dot(C, self.wedge(*v))
            for a, w in enumerate(words):
                for k in set(w):
                    for i, (D, _E3) in enumerate(self.unit):
                        key = w, k, i
                        if key not in diff:
                            diff[key] = self.dw(w, k, D)
                        v = vv.copy()
                        v[a] = self.mv(diff[key], self.fs[t[a]])
                        g[40 + 2 * i + k] += c * self.dot(C, self.wedge(*v))
        g[36:40] = self.add(T, self.mv(self.M, S))
        # variation of Cs from heavy compensator
        AiS = self.mv(self.Ai, S)
        for i, (_D, E3) in enumerate(self.unit):
            v = self.mv(E3, AiS)
            g[40 + 2 * i] -= self.dot(self.Cs, v)
            g[41 + 2 * i] -= self.dot(self.C, v)
        return [self.tr(x) for x in g]

    def extract(self, g, k):
        return sp.Matrix([K.to_sympy(x.get((k,), K.zero)) for x in g])


def terms5():
    return [
        (t, tuple((0 if g == "t" else 1,) if i == j else () for j in range(3)), g, c)
        for (t, i, g), c in zip(TERMS, COEFF, strict=True)
    ]


def terms7(w, s):
    return [(t, w, s, 1) for t in orders()]
