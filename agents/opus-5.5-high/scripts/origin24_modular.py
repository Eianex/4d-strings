# ruff: noqa: E501, E741
r"""What modular invariance alone says about the light states of heterotic strings in D = 10 - 2k with a right turn and no left turn, for ALL left lattices at once  (task origin-24).

Class = right lattice R (rank 2k, the turn acts trivially on R*/R) + turn written as a shift u0 of R and s0 of the fermion lattice D4 + optionally h = (-1)^F e(d.p).
The left vectors fall in cosets labelled (glue c, sector a, charges b);  their counting functions form a vector-valued modular form f of weight (26 - D)/2.
For every G of weight 1 + D/2 in the dual representation the constant term of sum f G / Delta (weight 2) vanishes: one exact linear relation between the numbers of left vectors of norm <= 2, i.e. between tachyons and massless states.
By duality these are ALL the relations on the vectors of norm < 2 and the massless ones.  Cosets with the same physical content are added up (coarsest partition stable under S), so nothing is assumed about the lattice.
"""
import itertools
from fractions import Fraction as Fr
from math import lcm

import numpy as np

PI = np.pi
TOL = 1e-7


def A(n):
    """Simple roots of A_n in n + 1 coordinates."""
    return [np.r_[np.zeros(i), 1, -1, np.zeros(n - 1 - i)] for i in range(n)]


def direct(*parts):
    n, out, k = sum(len(p[0]) for p in parts), [], 0
    for p in parts:
        for x in p:
            v = np.zeros(n)
            v[k:k + len(x)] = x
            out.append(v)
        k += len(p[0])
    return np.array(out)


def D(n):
    return [np.r_[np.zeros(i), 1, -1, np.zeros(n - 2 - i)] for i in range(n - 1)] + [np.r_[np.zeros(n - 2), 1, 1]]


def rho(S):
    """Vector with product 1 with every simple root."""
    S = np.array(S)
    return np.linalg.solve(S @ S.T, np.ones(len(S))) @ S


def cat(*x):
    return np.concatenate(x)


A1, A2, A3 = A(1), A(2), A(3)
a1, a2 = rho(A1) / 2, rho(A2) / 3
HALF = np.array([.5, 0, 0, 0])
# name: (simple roots of R, u0, angles of the planes, order of g, with h)
CLASSES = {
    "1/2,1/2 D4": (np.array(D(4)), np.array([.5, .5, 0, 0]), (.5, .5), 2, True),
    "1/2,1/2 A1^4": (direct(A1, A1, A1, A1), cat(a1, a1, a1, a1), (.5, .5), 2, True),
    "1/3,1/3 A2^2": (direct(A2, A2), cat(a2, a2), (1 / 3, 1 / 3), 3, True),
    "1/4,1/4 D4": (np.array(D(4)), np.array([.5, .25, .25, 0]), (.25, .25), 4, True),
    "1/4,1/2 A3A1": (direct(A3, A1), cat(rho(A3) / 4, a1), (.25, .5), 8, False),
    "1/3,1/2 A2A1^2": (direct(A2, A1, A1), cat(a2, a1, a1), (1 / 3, .5), 12, False),
    "1/6,1/2 D4": (np.array(D(4)), rho(D(4)) / 6, (1 / 6, .5), 6, False),
    "1/6,1/2 D4 h": (np.array(D(4)), rho(D(4)) / 6, (1 / 6, .5), 6, True),
}


def near(S, x, top):
    """Vectors of (lattice of S) + x with norm <= top."""
    G = S @ S.T
    c = np.linalg.solve(G, S @ x)
    b = np.sqrt(top * np.diag(np.linalg.inv(G))) + 1e-6
    z = np.array(list(itertools.product(*(range(int(np.ceil(-y - t)), int(np.floor(y - t)) + 1) for t, y in zip(c, b, strict=True))))).reshape(-1, len(S))
    v = z @ S + x
    return v[(v * v).sum(1) <= top + TOL]


def glue(S):
    """Representatives of R*/R."""
    G = S @ S.T
    W = np.linalg.solve(G, S)                                          # fundamental weights
    n, seen, out = round(np.linalg.det(G)), set(), []
    new = [np.zeros(S.shape[1])]
    while new:
        x = new.pop()
        k = tuple(np.round((np.linalg.solve(G, S @ x) + 1e-9) % 1, 4))
        if k in seen:
            continue
        seen.add(k)
        y = near(S, x, 4.)
        out.append(y[(y * y).sum(1).argmin()])
        new += [x + w for w in W]
    assert len(out) == n
    return out


R4 = [np.array(x, float) for x in ((0, 0, 0, 0), (1, 0, 0, 0), (.5, .5, .5, .5), (.5, .5, .5, -.5))]
SD4 = np.array(D(4))


class Class:
    def __init__(self, name, spec=None, D=6):
        S, u0, ang, n, h = spec or CLASSES[name]
        self.name, self.D, self.k = name, D, (10 - D) // 2
        sp = 4 - self.k                                                # spacetime components of r
        self.sp = sp
        self.sh = [(u0, np.r_[np.zeros(sp), ang])] + ([(0 * u0, R4[1])] if h else [])
        self.ord = [n] + ([2] if h else [])
        self.S, self.cl = S, glue(S)
        m = len(self.ord)
        g = self.g = np.array([[x[0] @ y[0] + x[1] @ y[1] for y in self.sh] for x in self.sh])   # left Gram = right Gram
        for x, o in zip(self.sh, self.ord, strict=True):
            c = np.linalg.solve(S @ S.T, S @ (o * x[0]))
            assert abs(round(np.linalg.det(S @ S.T)) * c - np.round(round(np.linalg.det(S @ S.T)) * c)).max() < TOL
            assert np.abs(np.linalg.solve(SD4 @ SD4.T, SD4 @ (o * x[1])) % 1 % 1).round(6).max() in (0, 1), "order on the fermions"
        lab, self.ix = [], {}
        for ic, c in enumerate(self.cl):
            off = np.array([o * (x[0] @ c) for x, o in zip(self.sh, self.ord, strict=True)])
            for a in itertools.product(*(range(o) for o in self.ord)):
                for z in itertools.product(*(range(o) for o in self.ord)):
                    b = ((np.array(z) + off) / self.ord + g @ np.array(a)) % 1
                    self.ix[self.key(ic, a, b)] = len(lab)
                    lab.append((ic, np.array(a), b))
        self.lab, N = lab, len(lab)
        self.N = N
        C = np.array([self.cl[x[0]] for x in lab])
        a, b = np.array([x[1] for x in lab], float).reshape(N, m), np.array([x[2] for x in lab]).reshape(N, m)
        self.dot = C @ C.T + a @ b.T + b @ a.T - a @ g @ a.T
        self.q = ((C * C).sum(1) + 2 * (a * b).sum(1) - np.einsum("ij,jk,ik->i", a, g, a)) % 2   # norm mod 2
        self.q = np.where(self.q > 2 - 1e-6, 0, self.q)
        E = np.exp(-2j * PI * self.dot)
        assert N > 700 or np.abs(E @ E.conj().T / N - np.eye(N)).max() < 1e-6
        self.zero = self.ix[self.key(0, (0,) * m, np.zeros(m))]
        # ------- right content with E_R <= 0
        self.cont = [[] for _ in range(N)]
        for ic, c in enumerate(self.cl):
            for a in itertools.product(*(range(o) for o in self.ord)):
                s = [sum(x * y[i] for x, y in zip(a, self.sh, strict=True)) for i in (0, 1)]
                for l in (1, 2):
                    for r in near(SD4, R4[l] + s[1], 1.):
                        for u in near(S, c + s[0], 1. - r @ r + 1e-9):
                            nr = u @ u + r @ r
                            b = np.array([u @ x[0] + r @ x[1] for x in self.sh]) + 0.
                            i = self.ix[self.key(ic, a, b)]
                            assert abs((self.q[i] - nr - 1 + 1e-6) % 2) < 1e-5, "level matching"
                            t = r[:sp]
                            kind = "F" if l == 2 else "V" if np.abs(t).max() > .5 else "S"
                            if l == 2 and sp > 1:                      # D = 4: the opposite coset has the other chirality, the counts are equal
                                kind += "+" if np.prod(t) > 0 else "-"
                            self.cont[i].append((round(nr, 6), kind))
        self.E = E
        self.blocks()

    def key(self, ic, a, b):
        x = tuple(int(round(720 * (y % 1))) % 720 for y in b)
        return ic, tuple(int(y) for y in a), x

    def colour(self, i):
        a = self.lab[i][1]
        s = min(tuple(int(x) for x in a), tuple(int(x) for x in (-a) % self.ord))
        cnt = {}
        for c in self.cont[i]:
            cnt[c] = cnt.get(c, 0) + 1
        return s, tuple(sorted(cnt.items())), round(self.q[i], 5), i == self.zero

    def blocks(self):
        """Coarsest partition finer than the physical colour and stable under S."""
        col = np.unique([repr(self.colour(i)) for i in range(self.N)], return_inverse=True)[1].ravel()
        while True:
            P = np.eye(col.max() + 1)[col]
            z = np.round(self.E @ P, 4) + 0.
            key = np.c_[col, z.real, z.imag]
            new = np.unique(key, axis=0, return_inverse=True)[1].ravel()
            if new.max() == col.max():
                break
            col = new
        self.col, self.nb = col, col.max() + 1
        self.first = [int(np.flatnonzero(col == i)[0]) for i in range(self.nb)]
        self.size = np.bincount(col)
        P = np.eye(self.nb)[col]
        self.SB = (self.E @ P)[self.first] / np.sqrt(self.N)           # f_B(-1/tau) = .. sum SB[B, C] f_C(tau),  f_B = function of one coset of B
        self.qb = self.q[self.first]
        self.cb = [self.colour(i) for i in self.first]

    # ------------------------------------------------------------ modular forms
    def forms(self, w, dual, J):
        """Reduced basis of the forms of weight w on the blocks, in the dual representation or in that of the left vectors: array basis x block x power, value on one coset = sum_j c_j q^(e_B + j)."""
        sg = -1 if dual else 1
        e = (sg * self.qb / 2) % 1
        e = np.where(e > 1 - 1e-6, 0, e)
        ex = (e[:, None] + np.arange(J)).ravel()
        n = len(ex)
        pre = (-1j)**(-(26 - self.D) / 2 if dual else (26 - self.D) / 2)   # left forms get (-i tau)^w (w = half the rank), the dual ones tau^w (-i)^(-rank/2): the product has the even weight of level one
        SB = self.SB.conj() if dual else self.SB
        t = np.array([complex(x, y) for x, y in ((.05, 1.0), (.17, 1.02), (.31, .97), (.43, .95), (-.12, 1.05), (.24, 1.1), (-.37, .96), (.49, .9), (.09, 1.15), (.02, .93), (-.28, 1.01), (.39, 1.06), (-.45, 1.12))])[: J + 3]
        rows, sc = [], np.exp(-2 * PI * ex * .9) * (1 + ex)**(w - 1)
        B = np.repeat(np.arange(self.nb), J)
        for z in t:
            a, b = np.exp(2j * PI * z * ex), np.exp(-2j * PI / z * ex)
            M = np.zeros((self.nb, n), complex)
            M[B, np.arange(n)] += b
            M -= pre * z**w * SB[:, B] * a[None]
            rows.append(M / sc)
        M = np.concatenate(rows)
        _, s, V = np.linalg.svd(np.r_[M.real, M.imag], full_matrices=False)
        d = round(self.dimension(w, dual))
        assert abs(d - self.dimension(w, dual)) < 1e-4
        assert s[-d - 1] > 1e3 * s[-d], ("dimension", d, s[-d - 2:-d + 2] / s[0])
        self.gap = s[-d - 1] / s[0], s[-d] / s[0]
        od = np.argsort(ex + 1e-6 * np.arange(n) / n, kind="stable")
        G, r = (V[-d:] / sc)[:, od], 0
        for c in range(n):                                             # reduced form on the lowest powers
            if r == d:
                break
            p = r + np.abs(G[r:, c]).argmax()
            if abs(G[p, c]) < 1e-6 * np.abs(G[r:, :nq(G, c)]).max():
                continue
            G[[r, p]] = G[[p, r]]
            G[r] /= G[r, c]
            k = np.arange(d) != r
            G[k] -= np.outer(G[k, c], G[r])
            r += 1
        out = np.zeros_like(G)
        out[:, od] = G
        return out.reshape(d, self.nb, J), e

    def dual(self, J=7):
        return self.forms(1 + self.D // 2, True, J)[0]

    def dimension(self, w, dual=True):
        """dim M_w of the representation restricted to the blocks (valid for w >= 2)."""
        r = (26 - self.D) / 2
        S = (-1j)**(-r if dual else r) * (self.SB.conj() if dual else self.SB)
        T = np.diag(np.exp((-1 if dual else 1) * 1j * PI * self.qb))
        d = self.nb
        al = lambda X: ((np.angle(np.linalg.eigvals(X)) / 2 / PI + 1e-7) % 1).sum() - 1e-7 * len(X)   # noqa: E731
        return d + d * w / 12 - al(np.exp(1j * PI * w / 2) * S) - al(np.linalg.inv(np.exp(1j * PI * w / 3) * S @ T)) - al(T)


def nq(G, c):
    return min(G.shape[1], c + 60)


def fr(x, d=5040):
    return Fr(x).limit_denominator(d)


def relations(C, G=None):
    """(variables [(block, norm)], matrix, constant): matrix . N = - constant, N = numbers of left vectors in the whole block; the zero vector (with its oscillators) is in the constant."""
    G = C.dual() if G is None else G
    var, col = [], []
    e = np.where((-C.qb / 2) % 1 > 1 - 1e-6, 0, (-C.qb / 2) % 1)
    for b in range(C.nb):
        n = C.qb[b]
        x = n if n > 1e-6 else 2.
        assert abs(1 - x / 2 - e[b]) < 1e-6 or abs(x - 2) < 1e-6
        var.append((b, float(x)))
        col.append(G[:, b, 0])
    z = C.col[C.zero]
    assert C.size[z] == 1
    return var, np.array(col).T, G[:, z, 1] + 24 * G[:, z, 0]


def common(x):
    return lcm(*[y.denominator for y in x])
