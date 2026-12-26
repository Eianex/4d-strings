# ruff: noqa: E501
r"""Vertex-operator algebra of the a2cubed models: covariant lattice, cocycles, involution, twist fields.

Vectors have 35 entries: P_L (22 block coordinates), P_R (6), lambda (2, space-time spin), r (3, internal
H-momentum), q (ghost), one zero; metric left minus right, with -q^2 on the right. In units of 1/432.
Order-3 rotations are shifts, so all N-even states of the orbifold are exponentials of one odd self-dual
lattice Lam, and the only twist left is the involution N.
  V_P(z) V_Q(w) = eps(P, Q) (z - w)^(P.Q) V_(P+Q) + ...,   N V_P N^-1 = eta(P) V_(NP).
On the double cover z = w^2 around a pair of twist fields T_A(oo), T_B(0) (e, o: N-even and N-odd parts)
  <T_A| V_1(w_1) ... V_n(w_n) |T_B> = kappa(A) c prod 2^(-o_j^2) w_j^(2 e_j.B - o_j^2)
                                   prod_(i<j) (w_i - w_j)^(P_i.P_j) (w_i + w_j)^(P_i.N P_j)
with c_P c_Q = eps(P, Q) c_(P+Q) acting on the twist fields and V_P(-w) = eta(P) V_(NP)(w).
"""

import pickle
from fractions import Fraction as Fr

import numpy as np
from a2cubed_check_left import echelon

DIM, S = 34, 432
SIGNS = (-1) ** np.arange(2)


class Algebra:
    def __init__(self, path):
        d = path if isinstance(path, dict) else pickle.load(open(path, "rb"))
        self.met = np.zeros((DIM, DIM))
        self.met[:22, :22] = d["gram"]
        self.met[22:28, 22:28] = -d["gr"]
        self.met[28:33, 28:33] = -np.eye(5)
        self.met[33, 33] = 1
        self.metl = self.met.copy()
        self.metl[22:] = 0
        self.metr = self.metl - self.met                       # right part, positive for matter
        self.N = np.eye(DIM)
        self.N[:22, :22], self.N[22:28, 22:28] = d["nu"], d["sig"]
        self.fields = []
        for n, ch, od, pr, ro, r, lab in d["f"]:
            e, o = np.zeros(DIM), np.zeros(DIM)
            e[:22], o[:22] = ch, od
            e[22:28], o[22:28] = 36 * np.array(pr), 36 * np.array(ro)
            e[30:33] = -72 * np.array(r)
            e[33] = -S
            self.fields.append((n, n[0] % 2, e, o, lab))
        self.tw = [x[1] for x in self.fields]
        self.pco = []                                         # (plane, vector, moved by N)
        for i, (ev, od) in enumerate(d["s"]):
            for a, b in zip(ev, od, strict=True):
                v = np.zeros(DIM)
                v[22:28] = 36 * (np.array(a) + np.array(b))
                v[30 + i], v[33] = S, S
                self.pco.append((i, v))
        self.fshift = np.zeros(DIM)                            # picture -1 -> -1/2
        self.fshift[30:34] = S / 2
        self.lattice()
        nr = int(round((28 - 22 - np.trace(self.N[22:28, 22:28])) / 2))
        self.nodd = self.rank - self.ns - nr, nr
        self.involution()

    def e(self, p):
        return (p + p @ self.N) / 2

    def ip(self, a, b, met=None):
        return float(a @ (self.met if met is None else met) @ b) / S**2

    def vec(self, i, pic=-1, spin=1, image=0):
        """Momentum of field i in picture -1 or -1/2 (spin +-1: lambda = +-(1/2, 1/2))."""
        _, _, e, o, _ = self.fields[i]
        v = e - o if image else e + o
        if pic != -1:
            v = v + self.fshift
            v[28:30] += spin * S / 2
        return v

    # ------------------------------------------------------------ lattice
    def lattice(self):
        gen = []
        for i, t in enumerate(self.tw):
            if not t:
                gen += [self.vec(i), self.vec(i, image=1), self.vec(i, -0.5, 1), self.vec(i, -0.5, -1)]
        gen += [v for _, v in self.pco] + [v @ self.N for _, v in self.pco]
        for k in (28, 29):
            v = np.zeros(DIM)
            v[k], v[33] = S, -S
            gen.append(v)
        g = np.array(gen)
        x = np.hstack([g + g @ self.N, g - g @ self.N])         # even part first: kernel at the end
        xi = np.round(x).astype(np.int64)
        assert np.abs(x - xi).max() < 1e-6
        b = echelon(xi).astype(float)
        self.b = (b[:, :DIM] + b[:, DIM:]) / 2
        ev = np.abs(b[:, :DIM]).max(1) > 0.5
        self.ns = int(ev.sum())                               # first ns rows: sections; then the kernel
        assert ev[: self.ns].all() and not ev[self.ns:].any()
        g = self.b @ self.met @ self.b.T / S**2
        self.g = np.round(g).astype(np.int64)
        assert np.abs(g - self.g).max() < 1e-6, "lattice not integral"
        self.det = round(float(np.linalg.det(g)))
        self.rank = len(self.b)
        self.dual = self.met @ self.b.T @ np.linalg.inv(g) / S**2
        par = np.diag(self.g) % 2
        c = (self.g + np.outer(par, par)) % 2
        self.M = np.tril(c, -1)
        self.NN = self.coef(self.b @ self.N)

    def coef(self, p):
        x = p @ self.dual
        y = np.round(x)
        assert np.abs(x - y).max() < 1e-6, "not in the lattice"
        assert np.abs(y @ self.b - p).max() < 1e-4, "not in the span"
        return y.astype(np.int64)

    def inside(self, p):
        x = p @ self.dual
        return bool(np.abs(x - np.round(x)).max() < 1e-6 and np.abs(np.round(x) @ self.b - p).max() < 1e-4)

    def eps(self, a, b):
        """eps(P, Q) for coefficient vectors, as 0 or 1 (exponent of -1)."""
        return int(a @ self.M @ b) % 2

    # ------------------------------------------------------------ involution
    def involution(self):
        """eta on the basis, as phases mod 1 (e(phase)); fixed by N^2 = 1, T_F and the physical states."""
        n = self.NN
        self.B = (n @ self.M @ n.T + self.M) % 2                # eps(NP, NQ) / eps(P, Q)
        assert (self.B == self.B.T).all()
        rows, rhs = [], []

        def quad(k):                                         # eta(sum k_i b_i) = sum k_i h_i + this / 2
            q = sum(int(k[i] * k[j] * self.B[i, j]) for i in range(len(k)) for j in range(i))
            q += sum(int(k[i] * (k[i] - 1) // 2 * self.B[i, i]) for i in range(len(k)))
            return Fr(q % 2, 2)

        self.quad = quad
        one = np.eye(self.rank, dtype=np.int64)
        for i in range(self.rank):                           # eta(P) eta(NP) = 1
            rows.append(one[i] + n[i])
            rhs.append(-quad(n[i]))
        for i, t in enumerate(self.tw):                      # physical states fixed by N
            if not t and not self.fields[i][3].any():
                for v in (self.vec(i), self.vec(i, -0.5)):
                    k = self.coef(v)
                    rows.append(k)
                    rhs.append(-quad(k))
        for _, v in self.pco:
            if np.abs(v @ self.N - v).max() < 1e-6:
                k = self.coef(v)
                rows.append(k)
                rhs.append(-quad(k))
        self.eta_eq = rows, rhs
        self.h, self.eta_free = solve_mod1(rows, rhs)

    def eta(self, k):
        return (sum(int(a) * x for a, x in zip(k, self.h, strict=True) if a) + self.quad(k)) % 1

    # ------------------------------------------------------------ twist fields
    def twisted(self, b0):
        """chi on the kernel for the reference momentum b0 (N-even)."""
        self.b0 = b0
        ns, r = self.ns, self.rank
        rows, rhs = [], []
        one = np.eye(r, dtype=np.int64)
        for i in range(r):                                   # c(P) (-1)^(2 e.B - o^2) = eta(P) c(NP)
            p = self.b[i]
            e, o = self.e(p), p - self.e(p)
            x = 2 * self.ip(e, b0) - self.ip(o, o)
            assert abs(x - round(x)) < 1e-6, "twist momentum not allowed"
            a1, k1 = self.split(one[i])
            a2, k2 = self.split(self.NN[i])
            rows.append(k1 - k2)
            rhs.append(self.eta(one[i]) + a2 - a1 - Fr(round(x) % 2, 2) + self.kq(k2) - self.kq(k1))
        for i in range(ns, r):
            for j in range(ns, i):
                assert self.g[i, j] % 2 == 0 and self.g[i, i] % 2 == 0
        self.chi, free = solve_mod1(rows, rhs)
        return free

    def split(self, n):
        """c_n |B0> = e(a) c_(section) chi(kernel part); returns (a, kernel coefficients)."""
        k = n.copy()
        k[: self.ns] = 0
        s = n - k
        return Fr(self.eps(s, k), 2), k[self.ns:]

    def kq(self, k):
        """chi(k) = prod chi_i^k_i * (-1)^this, from chi(a) chi(b) = eps(a, b) chi(a + b)."""
        m = self.M[self.ns:, self.ns:]
        q = sum(int(k[i] * k[j] * m[i, j]) for i in range(len(k)) for j in range(i))
        q += sum(int(k[i] * (k[i] - 1) // 2 * m[i, i]) for i in range(len(k)))
        return Fr(q % 2, 2)

    def sect(self, b):
        """Section vector n with e-part b - b0 (coefficients)."""
        d = b - self.b0
        eb = self.b[: self.ns]
        eb = (eb + eb @ self.N) / 2
        x = np.linalg.lstsq(eb.T, d, rcond=None)[0]
        y = np.round(x)
        assert np.abs(x - y).max() < 1e-5 and np.abs(y @ eb - d).max() < 1e-3, "other coset"
        out = np.zeros(self.rank, np.int64)
        out[: self.ns] = y
        return out

    def c(self, n, b):
        """Phase (mod 1) of c_n on |B>, with |B> = c_(section) |B0>."""
        s = self.sect(b)
        a, k = self.split(n + s)
        ch = sum((int(x) * y for x, y in zip(k, self.chi, strict=True) if x), Fr(0))
        return (Fr(self.eps(n, s), 2) - a + 0 * ch + ch + self.kq(k)) % 1


def solve_mod1(rows, rhs):
    """x with rows.x = rhs mod 1 (integers, fractions): (solution, number of free directions, torsion)."""
    from sympy import ZZ, Matrix
    from sympy.polys.matrices import DomainMatrix

    a = [[int(v) for v in r] for r in rows]
    n = len(a[0])
    b = [Fr(v) for v in rhs]
    # integer row reduction
    piv, r = [], 0
    m = [(x, y) for x, y in zip(a, b, strict=True)]
    for c in range(n):
        while True:
            z = [i for i in range(r, len(m)) if m[i][0][c]]
            if len(z) < 2:
                break
            p = min(z, key=lambda i: abs(m[i][0][c]))
            for i in z:
                if i != p:
                    q = m[i][0][c] // m[p][0][c]
                    m[i] = ([u - q * v for u, v in zip(m[i][0], m[p][0], strict=True)], m[i][1] - q * m[p][1])
        if z:
            m[r], m[z[0]] = m[z[0]], m[r]
            piv.append(c)
            r += 1
    bad = [y for x, y in m[r:] if y % 1]
    assert not bad, ("inconsistent phases", bad[:3])
    x = [Fr(0)] * n
    tors = 1
    for k in reversed(range(r)):
        row, y = m[k]
        c = piv[k]
        x[c] = (y - sum(row[j] * x[j] for j in range(c + 1, n))) / row[c]
        tors *= abs(row[c])
    del Matrix, DomainMatrix, ZZ
    return x, (n - r, tors)


if __name__ == "__main__":
    import sys

    al = Algebra(sys.argv[1])
    print("rank", al.rank, "det", al.det, "kernel", al.rank - al.ns, "eta free (dims, torsion)", al.eta_free)
    b = [al.vec(i, -0.5) for i, t in enumerate(al.tw) if t] + [al.vec(i) for i, t in enumerate(al.tw) if t]
    print("chi free", al.twisted(b[0]))
    for x in b:
        al.sect(x)
    print("all twist fields in one coset", len(b))
