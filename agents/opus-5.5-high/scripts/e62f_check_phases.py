# ruff: noqa: E501
r"""Phases of the half turn S (W -> -W) on every chiral field, from the vertex algebra (task e62f-check). Own code.

Bosonic lattice: P = (P_L; P_R, r) with integral r. Cocycle eps(P, Q) = (-1)^(sum_{i>j} p_i q_j (b_i.b_j + b_i^2 b_j^2)). A lift of an automorphism
A is V_P -> eta(P) V_{AP}, eta(P + Q) = eta(P) eta(Q) eps(AP, AQ) / eps(P, Q). N: eta = psi on fixed momenta. S: commutes with N, keeps the
supercurrent (its nine exponentials) and the generators of the gauge group in the tensor basis; what is left is a gauge phase.
E field: V_P + eta_N(P) V_{NP}. T field: |Q> = U_{P(Q)} |Q0>, U_P U_Q = eps U_{P+Q}, U_{NP} |Q> = eta_N(P)^-1 e(P.Q + P_e^2/2 - P^2/2) U_P |Q>.
All phases are fractions mod 1. The one free sign and square root (S on |Q0>) is fixed by the cubic terms, which are many more than unknowns.
"""

import itertools
from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np
from e62f_check_spectrum import D, hnf, kernel, lll
from e62f_check_wsign import HalfTurn, solve_mod1

H = Fr(1, 2)


class Phases:
    def __init__(self, m):
        self.m, o = m, m.o
        self.o = o
        self.s = HalfTurn(m)
        self.G = np.eye(32, dtype=np.int64)
        self.G[:22, :22] = np.round(self.s.g).astype(int)
        f = np.load("/tmp/e62f-check/halfturn.npy")[1]
        self.G[22:, 22:] = f[22:, 22:]
        assert (self.G @ o.N == o.N @ self.G).all()
        self.turned = [i for i in range(3) if (f[22 + 2 * i : 24 + 2 * i, 22 + 2 * i : 24 + 2 * i] != np.eye(2)).any()]
        # bosonic lattice with both parities
        rows = np.vstack([o.lam, o.p0])
        v = (2 * rows[:, 28:29]) // D  # r_0 integral <=> r integral
        b, _ = kernel(rows.astype(object), v.astype(object), 2)
        self.B = lll(hnf(b), o.pos).astype(np.int64)
        assert len(self.B) == 32
        g = self.B @ o.g @ self.B.T
        assert (g % D**2 == 0).all()
        self.M = g // D**2
        dg = np.diag(self.M) % 2
        self.K = np.tril((self.M + np.outer(dg, dg)) % 2, -1)  # sum_{i>j}
        self.Binv = np.linalg.inv(self.B.astype(float))
        self.eta0 = {}
        for nm, a in (("N", o.N), ("G", self.G)):
            im = self.co(self.B @ a)
            self.eta0[nm] = im
        self.eta = {"N": [Fr(0)] * 32, "G": [Fr(0)] * 32}
        self.mat = {"N": o.N, "G": self.G}
        self.fix_n()
        self.fix_g()
        self.twisted()

    def co(self, p):
        c = np.asarray(p, dtype=float) @ self.Binv
        r = np.round(c).astype(np.int64)
        assert np.abs(c - r).max() < 1e-6, "not in the bosonic lattice"
        return r

    def eps(self, a, b):
        """eps of coordinate vectors, as a fraction 0 or 1/2."""
        return H if int(a @ self.K @ b) % 2 else Fr(0)

    def lift(self, nm, c, y=None):
        """eta(P) for coordinates c, given eta on the basis."""
        im = self.eta0[nm]
        y = self.eta[nm] if y is None else y
        # V_P for P = sum c_i b_i built as an ordered product: collect eps(A x, A b) - eps(x, b)
        tot = Fr(0)
        x = np.zeros(32, dtype=np.int64)
        ax = np.zeros(32, dtype=np.int64)
        for i in np.flatnonzero(c):
            n, u, au = int(c[i]), np.zeros(32, dtype=np.int64), im[i]
            u[i] = 1
            sg = 1 if n > 0 else -1
            if sg < 0:  # eta(-b) from V_b V_-b = eps(b, -b)
                one = -y[i] + (self.eps(au, au) - self.eps(u, u))
            else:
                one = y[i]
            for _ in range(abs(n)):
                tot += one + self.eps(ax, sg * au) - self.eps(x, sg * u)
                x = x + sg * u
                ax = ax + sg * au
        assert (x == c).all()
        return tot % 1

    # ------------------------------------------------------------ N and S on exponentials
    def fix_n(self):
        o = self.o
        f, _ = kernel(self.B.astype(object), (self.B @ (o.N - np.eye(32, dtype=np.int64))).astype(object), 0)
        f = f.astype(np.int64)
        rows, rhs = [], []
        for v in f:
            c = self.co(v)
            odd = int(v @ o.g @ v) // D**2 % 2
            sg = o.psi(v - o.p0) if odd else o.psi(v)
            rows.append(c)
            rhs.append((Fr(0) if sg == 1 else H) - self.lift("N", c))
        x, _ = solve_mod1(rows, rhs, 32)
        self.eta["N"] = x
        for v in f:
            odd = int(v @ o.g @ v) // D**2 % 2
            assert self.lift("N", self.co(v)) == (Fr(0) if (o.psi(v - o.p0) if odd else o.psi(v)) == 1 else H)
        for b in np.eye(32, dtype=np.int64):
            assert (self.lift("N", b) + self.lift("N", self.co(b @ self.B @ o.N))) % 1 == 0, "N^2"

    def fix_g(self):
        o, m = self.o, self.m
        rows, rhs = [], []

        def want(p, val):
            c = self.co(p)
            rows.append(c)
            rhs.append(val - self.lift("G", c))

        for b in np.eye(32, dtype=np.int64):  # S N = N S
            nb = self.co(b @ self.B @ o.N)
            gb = self.co(b @ self.B @ self.G)
            rows.append(b - nb)
            rhs.append(self.lift("N", b) - self.lift("N", gb) - self.lift("G", b) + self.lift("G", nb))
        self.tf = []
        for i in range(3):
            rt = [a for a in ((1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1))]
            for a in rt:
                v = np.zeros(32, dtype=np.int64)
                v[22 + 2 * i : 24 + 2 * i] = np.array(a) * D
                v[29 + i] = D
                if ((o.lam @ o.g @ (v - o.p0)) % D**2 == 0).all():
                    self.tf.append((i, v))
        assert len(self.tf) == 9
        for i, v in self.tf:
            if i in self.turned:
                want(v, self.lift("N", self.co(v)))
            else:
                assert (v @ self.G == v).all()
                want(v, Fr(0))
        # gauge generators
        self.gen = {}
        for k, x in m.simple.items():
            for j, r in enumerate(x):
                self.gen[k, j] = self.root(r)
        for k in ("h3", "s2"):
            for j in range(len(m.simple[k])):
                v = self.gen[k, j]
                w = v @ self.G
                assert (w == v).all() or (w == v @ o.N).all(), (k, j)
                if (w == v).all():
                    want(v, Fr(0))
                else:
                    want(v, self.lift("N", self.co(v)))
        for k, k2 in (("c3", "w3"), ("w3", "c3")):
            for j in range(2):
                v, u = self.gen[k, j], self.gen[k2, j]
                w = v @ self.G
                # S E_v = - E_{-u}, E_{-u} = V_{-u} / eps(u, -u)
                sg = H + self.eps(self.co(u), self.co(-u))
                if (w == -u).all():
                    want(v, sg)
                else:
                    assert (w == -u @ o.N).all()
                    want(v, sg + self.lift("N", self.co(-u)))
        x, free = solve_mod1(rows, [r % 1 for r in rhs], 32)
        self.eta["G"] = x
        self.free = free
        for c, v in zip(rows, rhs, strict=True):
            assert sum(int(a) * b for a, b in zip(c, x, strict=True)) % 1 == v % 1
        rho = np.zeros(32, dtype=np.int64)
        rho[29:] = D
        self.rho = self.lift("G", self.co(rho))

    def root(self, r):
        """A momentum of the lattice, right part zero, whose N-even part is the root r (over 432) and whose norm is 2."""
        for g, p, lev, n in self.m_states():
            if tuple((p + p @ self.o.N)[:22] // 4) == tuple(r) and lev == 0 and abs(p[28]) == D and not p[22:28].any():
                v = p.copy()
                v[28:] = 0
                return v
        raise AssertionError("root")

    def m_states(self):
        if not hasattr(self, "_st"):
            self._st = self.o.states()
        return self._st

    # ------------------------------------------------------------ twisted sector
    def twisted(self):
        o, m = self.o, self.m
        self.P = np.zeros((m.n, 32), dtype=np.int64)
        for i, (_, p, _) in enumerate([(g, p, lev) for g, p, lev, n in self.m_states() if p[28] == -D // 2 and lev >= 0 and not (p[28:] == -D // 2).all()]):
            self.P[i] = p
        self.P[:, 28:] += D // 2 * np.array([1, 1, 1, 1])
        self.P[:, 29:] -= D  # scalar momenta r = -R
        assert (self.P[:, 28] == 0).all()
        assert (-self.P[:, 29:] * 6 // D == m.R).all()
        tw = np.flatnonzero(m.tw)
        self.Q0 = self.P[tw[0]]
        # even part of the bosonic lattice, and a section of its projection
        par = (np.diag(self.M) % 2).reshape(-1, 1)
        ev, _ = kernel(self.B.astype(object), par.astype(object), 2)
        ev = lll(hnf(ev), o.pos).astype(np.int64)
        both = np.hstack([ev + ev @ o.N, ev]).astype(object)
        h = hnf(both)
        self.sec = [(np.array(x[:32], dtype=object), np.array(x[32:], dtype=np.int64)) for x in h if any(x[:32])]
        odd = np.array([x[32:] for x in h if not any(x[:32])], dtype=object)
        # (1 - N) of the even lattice
        dif = np.hstack([ev - ev @ o.N, ev]).astype(object)
        h = hnf(dif)
        self.dif = [(np.array(x[:32], dtype=object), np.array(x[32:], dtype=np.int64)) for x in h if any(x[:32])]
        for v in odd:
            self.half(np.array(v, dtype=np.int64))
        self.lifts = {}

    @staticmethod
    def reduce(rows, v):
        v = np.array(v, dtype=object)
        out = np.zeros(32, dtype=np.int64)
        for b, p in rows:
            c = next(i for i, a in enumerate(b) if a)
            assert v[c] % b[c] == 0, "not in the span"
            q = int(v[c] // b[c])
            v = v - q * b
            out = out + q * p
        assert not any(v)
        return out

    def half(self, x):
        return self.reduce(self.dif, x)

    def of(self, q):
        """P(Q): even lattice vector with N-even part Q - Q0."""
        k = tuple(q)
        if k not in self.lifts:
            self.lifts[k] = self.reduce(self.sec, 2 * (np.array(q) - self.Q0))
        return self.lifts[k]

    def chi(self, x):
        """U_O |Q0> for O with zero N-even part."""
        o = self.o
        p = self.half(x)
        np_ = p @ o.N
        assert (p - np_ == x).all()
        pe2 = Fr(int((p + np_) @ o.g @ (p + np_)), 4 * D**2)
        e = -Fr(int(p @ o.g @ self.Q0), D**2) + pe2 / 2 - Fr(int(p @ o.g @ p), 2 * D**2)
        assert (2 * e).denominator == 1, e
        c, cn = self.co(p), self.co(np_)
        return (-self.eps(c, -cn) - self.lift("N", -c) + e + self.eps(c, -c)) % 1

    def act(self, p, q):
        """Phase of U_P |Q> on |Q + P_e>."""
        o = self.o
        t = np.array(q) + (p + p @ o.N) // 2
        a, b = self.of(q), self.of(t)
        x = p + a - b
        return (self.eps(self.co(p), self.co(a)) - self.eps(self.co(b), self.co(x)) + self.chi(x)) % 1, t

    # ------------------------------------------------------------ fields
    def field(self, i):
        """S on field i in the vertex basis: (image, phase), the phase of T fields up to the common constant."""
        o, m = self.o, self.m
        j = int(self.s.im[i])
        p = self.P[i]
        if not m.tw[i]:
            w = p @ self.G
            e = self.lift("G", self.co(p))
            if (w == self.P[j]).all():
                return j, e
            assert (w == self.P[j] @ o.N).all(), "image"
            return j, (e - self.lift("N", self.co(self.P[j]))) % 1
        assert (p @ self.G == self.P[j]).all()
        a, b = self.of(p), self.of(self.Q0 @ self.G)
        ga = a @ self.G
        x = ga + b
        c = self.of(self.P[j])
        r = x - c
        return j, (self.lift("G", self.co(a)) + self.eps(self.co(ga), self.co(b)) - self.eps(self.co(c), self.co(r)) + self.chi(r)) % 1

    def basis(self):
        """Phase of each field in the tensor basis of its multiplet relative to the vertex basis."""
        o, m = self.o, self.m
        out = [None] * m.n
        look = defaultdict(list)
        for i in range(m.n):
            look[int(m.mult[i]), tuple(m.q[i])].append(i)
        lower = {}
        for (k, j), v in self.gen.items():
            lower[k, j] = (-v, -self.eps(self.co(v), self.co(-v)))
        for i in range(m.n):
            if out[i] is not None or any((m.dyn[k][i] < 0).any() for k in m.dyn):
                continue
            out[i] = Fr(0)
            todo = [i]
            for a in todo:
                for (k, j), (v, ph) in lower.items():
                    if m.dyn[k][a][j] != 1:
                        continue
                    b = look[int(m.mult[a]), tuple(m.q[a] - m.simple[k][j])]
                    assert len(b) == 1
                    b = b[0]
                    if m.tw[a]:
                        e, t = self.act(v, self.P[a])
                        assert (t == self.P[b]).all()
                    else:
                        e = None
                        for vv, pp in ((v, Fr(0)), (v @ o.N, self.lift("N", self.co(v)))):
                            if int(vv @ o.g @ self.P[a]) == -(D**2):
                                x = vv + self.P[a]
                                z = pp + self.eps(self.co(vv), self.co(self.P[a]))
                                if (x == self.P[b]).all():
                                    e = z % 1
                                elif (x == self.P[b] @ o.N).all():
                                    e = (z - self.lift("N", self.co(self.P[b]))) % 1
                                break
                        assert e is not None, "level 2 root"
                    # tensor basis: E_{-a} |i> = |i+1> (fundamental), - |..> (antifundamental)
                    kind = int(m.idx[k][a][0])
                    val = (ph + e + (H if kind == -1 else 0)) % 1
                    # standard state b = val^-1 ... state(b) := E_- state(a)
                    val = (out[a] + val) % 1
                    if out[b] is None:
                        out[b] = val
                        todo.append(b)
                    else:
                        assert out[b] == val, ("basis", a, b)
        return out

    def multiplets(self):
        """One phase per multiplet: S |m; c, w, h> = phase |m'; w, c, h>."""
        m = self.m
        std = self.basis()
        phase = [None] * m.nm
        for i in range(m.n):
            j, e = self.field(i)
            # |std i> = std_i |vertex i>;  S |std i> = std_i e |vertex j> = std_i e / std_j |std j>
            p = (std[i] + e - std[j]) % 1
            a = int(m.mult[i])
            if phase[a] is None:
                phase[a] = p
            assert phase[a] == p, ("phase not constant in the multiplet", a, phase[a], p)
        return phase


if __name__ == "__main__":
    from e62f_check_rules import Model

    m = Model()
    p = Phases(m)
    print("turned plane", p.turned, "S on the flow operator", p.rho, "free gauge phases", [f[0] for f in p.free])
    ph = p.multiplets()
    tw = {int(m.mult[i]): bool(m.tw[i]) for i in range(m.n)}
    rows, tot = p.s.cubic()
    res = defaultdict(int)
    for ms, sg in rows:
        n = sum(tw[a] for a in ms)
        res[n, (sum(ph[a] for a in ms) + (0 if sg == 1 else H)) % 1] += 1
    print("sum of phases of the kept cubic products by number of twist fields", {(k[0], str(k[1])): v for k, v in res.items()})
    assert set(res) == {(0, H), (2, Fr(0))}
    full = [(x + (Fr(1, 4) if tw[a] else 0)) % 1 for a, x in enumerate(ph)]
    np.savez("/tmp/e62f-check/phases.npz", phase=np.array([[x.numerator, x.denominator] for x in full]), image=p.s.im)
