# ruff: noqa: E501, E741
r"""D = 6, two half turns: is a tree-level cubic term forced?  Linear programs on the counting functions refined by the charge under a given massless scalar  (task origin-24).

Given a scalar w (norm 2) of a coset i0, split p = (m/2) w + p', m = w.p.  The parts p' (rank 19) in the classes (coset, m mod 2N) form a vector-valued form of weight 19/2 with coefficients >= 0.
A cubic coupling of w needs a turned massless scalar with |m| = 1 (origin24_review.py cubic).   Question: can all of them be absent, without tachyons?
Run: python FILE
"""
import numpy as np
from origin24_modular import Class
from scipy.optimize import linprog

PI = np.pi


class Refined:
    def __init__(self, C, i0, N=2, den=2, J=8, rank=19):
        self.C, self.i0, self.rank = C, i0, rank
        ch = lambda X: np.round(720 * (X % 1)).astype(int) % 720       # noqa: E731
        look = {row.tobytes(): i for i, row in enumerate(ch(C.dot))}
        plus = np.array([look[row.tobytes()] for row in ch(C.dot + C.dot[i0])])
        m0 = np.round(den * (C.dot[:, i0] % 1)).astype(int) % den / den
        lab = {}
        self.rep = []                                                  # (coset, mu)
        for i in range(C.N):
            for l in range(2 * N):
                mu = m0[i] + l
                if (i, round(mu * den)) in lab:
                    continue
                k = len(self.rep)
                self.rep.append((i, mu))
                a, b = i, mu
                for _ in range(N):
                    lab[a, round(b * den)] = k
                    a, b = plus[a], (b + 2) % (2 * N)
        self.lab, self.n = lab, len(self.rep)
        g, mu = np.array([x[0] for x in self.rep]), np.array([x[1] for x in self.rep])
        dot = C.dot[np.ix_(g, g)] - np.outer(mu, mu) / 2
        self.q = (C.q[g] - mu * mu / 2) % 2
        self.q = np.where(self.q > 2 - 1e-6, 0, self.q)
        self.E = np.exp(-2j * PI * dot) / np.sqrt(self.n)
        assert np.abs(self.E @ self.E.conj().T - np.eye(self.n)).max() < 1e-6
        col = np.unique([repr((C.colour(i), min(round(m % 4, 3), round(-m % 4, 3)), round(q, 4), self.members(k))) for k, ((i, m), q) in enumerate(zip(self.rep, self.q, strict=True))], return_inverse=True)[1].ravel()
        while True:                                                    # coarsest partition stable under S
            P = np.eye(col.max() + 1)[col]
            z = np.round(self.E @ P, 4) + 0.
            new = np.unique(np.c_[col, z.real, z.imag], axis=0, return_inverse=True)[1].ravel()
            if new.max() == col.max():
                break
            col = new
        self.col, self.nb = col, col.max() + 1
        first = [int(np.flatnonzero(col == b)[0]) for b in range(self.nb)]
        self.size = np.bincount(col)
        SB = (self.E @ np.eye(self.nb)[col])[first]
        self.e = self.q[first] / 2
        self.F = self.forms(SB, J)
        self.J = J

    def members(self, k):
        return tuple(sorted((repr(self.C.colour(i)), min(m, 8 - m)) for (i, m), x in self.lab.items() if x == k))

    def forms(self, SB, J):
        w = self.rank / 2
        ex = (self.e[:, None] + np.arange(J)).ravel()
        B, n = np.repeat(np.arange(self.nb), J), len(ex)
        sc, rows = np.exp(-2 * PI * ex * .9) * (1 + ex)**(w - 1), []
        for x, y in ((.05, 1.0), (.17, 1.02), (.31, .97), (.43, .95), (-.12, 1.05), (.24, 1.1), (-.37, .96), (.49, .9), (.09, 1.15), (.02, .93), (-.28, 1.01)):
            z = complex(x, y)
            M = np.zeros((self.nb, n), complex)
            M[B, np.arange(n)] += np.exp(-2j * PI / z * ex)
            M -= (-1j * z)**w * SB[:, B] * np.exp(2j * PI * z * ex)[None]
            rows.append(M / sc)
        M = np.concatenate(rows)
        _, s, V = np.linalg.svd(np.r_[M.real, M.imag], full_matrices=False)
        s = s / s[0]
        d = int((s < 3e-12).sum())
        self.gap = s[-d - 1], s[-d]
        return (V[-d:] / sc).reshape(d, self.nb, J)

    def coef(self, i, m, norm):
        """Row: number of vectors of the coset i with product m and this norm, as a function of the form."""
        p = norm - m * m / 2
        if p < -1e-6:
            return None
        k = self.lab[i, round((m % 4) * 2)]
        b = self.col[k]
        j = round(p / 2 - self.e[b])
        assert abs(p / 2 - self.e[b] - j) < 1e-5
        return self.F[:, b, j], p < 1e-6

    def program(self, no_partner, cost=None, quiet=True):
        C = self.C
        eq, rhs = [], []
        z = self.col[self.lab[C.zero, 0]]
        for b in range(self.nb):
            if self.e[b] < 1e-6:
                eq.append(self.F[:, b, 0])
                rhs.append(float(b == z))
        self.count = {"turned +-1": 0, "scalars h": 0, "turned": 0, "vectors": 0}
        for i in range(C.N):
            for nr, kind in set(C.cont[i]):
                for m in np.arange(-4, 4.5, .5):
                    if abs((m - C.dot[i, self.i0] + .25) % 1 - .25) > 1e-6:
                        continue
                    x = self.coef(i, m, nr + 1)
                    if x is None or x[1]:
                        continue
                    a = tuple(C.lab[i][1])
                    if nr < 1 - 1e-6 or (kind == "S" and a == (0, 0)):
                        eq.append(x[0])
                        rhs.append(0.)
                    elif kind == "S" and a[0] == 1:
                        self.count["turned"] = self.count["turned"] + x[0]
                        if abs(abs(m) - 1) < 1e-6:
                            self.count["turned +-1"] = self.count["turned +-1"] + x[0]
                    elif kind == "V":
                        self.count["vectors"] = self.count["vectors"] + x[0]
                    elif kind == "S":
                        self.count["scalars h"] = self.count["scalars h"] + x[0]
        if no_partner:
            eq.append(self.count["turned +-1"])
            rhs.append(0.)
        A, b = np.array(eq), np.array(rhs)
        R = self.F[:, :, :self.J - 2].reshape(len(self.F), -1).T
        s = np.abs(A).max(1)
        k = s > 1e-9
        c = np.zeros(len(self.F)) if cost is None else cost
        r = linprog(c, A_ub=-R / np.abs(R).max(1, keepdims=True), b_ub=np.zeros(len(R)), A_eq=A[k] / s[k, None], b_eq=b[k] / s[k], bounds=(None, None), method="highs")
        return r


if __name__ == "__main__":
    for name in ("1/2,1/2 D4",):                                    # at A1^4 the products are in quarters: not covered
        C = Class(name)
        types = {}
        for i in range(C.N):
            if any(abs(nr - 1) < 1e-6 and k == "S" for nr, k in C.cont[i]):
                types.setdefault((C.cb[C.col[i]][0], C.col[i]), i)
        for (a, _), i0 in types.items():
            if a == (0, 0):
                continue
            R = Refined(C, i0)
            r0, r1 = R.program(False), R.program(True)
            out = {}
            for key in R.count:
                for sgn in (1, -1):
                    r = R.program(False, sgn * R.count[key])
                    out.setdefault(key, []).append(round(abs(r.fun), 1) if r.status == 0 else r.message[:40])
            print(name, "sector of w", a, "content", set(C.cont[i0]), "| classes", R.n, "blocks", R.nb, "forms", len(R.F), "gap", R.gap, "| solutions without tachyon:", r0.status == 0, "| and without partner of charge +-1:", r1.status == 0, "| ranges", out, flush=True)
