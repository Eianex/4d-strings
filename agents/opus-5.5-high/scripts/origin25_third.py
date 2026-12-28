# ruff: noqa: E501, E741
r"""D = 8, right turn by 1/3 with (-1)^F in the group: is there a point without a tachyon in the sector of h = g^3?  (task origin-25).

Lam = II_(18,2) at the point C + A2(-1);  g = e(v.w) x (turn by 1/3), 6 v in C;  h = g^3 = (-1)^F e(3 v.w).
L = {w in Lam, 3 v.w whole} + {w in Lam + 3 v, w^2 odd}: odd unimodular; a vector of norm 1 of L is a scalar of h of mass^2 ~ w_R^2 - 1.
Flat directions: three roots a, b, c with a + b + c = 0 and phase 1/3 each (h even) give one complex direction; g turns that A2 by 1/3 instead of the shift.  The largest set of orthogonal
such A2 gives all of them.  The right plane is then any negative complex line of C^(a, 1); `climb` looks for the largest value of the least w_R^2 over the vectors of norm 1 with a component along C^(a, 1).
Run: python FILE LEFT.pkl [starts]
"""
import pickle
import sys


import numpy as np
from origin20_room import short
from origin21_quarter import basis
from origin25_frames import action, elements, lefts
from scipy.optimize import linprog

A2 = np.array([[np.sqrt(2), 0], [-np.sqrt(.5), np.sqrt(1.5)]])


def lattice(L, v):
    """Basis of L in 24 + 2 coordinates (the last two negative) and the metric."""
    A, d, g = action(L, np.eye(L.rank, dtype=int))
    z = elements(d)
    u = np.linalg.inv(A2).T[0]                                          # norm 2/3
    x = next(z[i] @ g for i in range(len(z)) if z[i].any())            # class of norm 4/3 mod 2, glued to norm 2/3 mod 2 of the right side
    assert abs((x @ x - u @ u) % 2 - round((x @ x - u @ u) % 2)) < 1e-6
    k = round(x @ x - u @ u)
    assert k % 2 == 0, "glue"
    B = np.r_[np.c_[L.C, np.zeros((L.rank, 2))], np.c_[np.zeros((2, L.C.shape[1])), A2], [np.r_[x, u]]]
    B = basis(B)
    assert len(B) == L.rank + 2
    eta = np.diag([1.] * L.C.shape[1] + [-1.] * 2)
    s = np.r_[3 * v, 0, 0]
    f = np.round(2 * (B @ eta @ s)).astype(int) % 2
    if not f.any():
        return None, eta                                               # h = (-1)^F: the supersymmetric string again
    o = np.flatnonzero(f)
    E = np.array([B[i] if not f[i] else (2 * B[i] if i == o[0] else B[i] - B[o[0]]) for i in range(len(B))])
    for w in [np.zeros(len(s)), B[o[0]], *B, *(B[o[0]] + B)]:
        t = s + w
        if abs((t @ eta @ t) % 2 - 1) < 1e-6:
            break
    else:
        raise ValueError("no odd vector")
    B = basis(np.r_[E, [t]])
    G = B @ eta @ B.T
    assert np.abs(G - np.round(G)).max() < 1e-6 and abs(abs(np.linalg.det(G)) - 1) < 1e-3, np.linalg.det(G)
    return B, eta


def planes(L, v):
    """Largest set of orthogonal A2 of roots with phase 1/3, h even."""
    R = L.R
    p = np.round(6 * (R @ v)).astype(int) % 6
    S = R[p == 2]
    ip = np.round(S @ S.T).astype(int)
    T = {}
    for i, j in zip(*np.nonzero(np.triu(ip == -1)), strict=True):
        c = -S[i] - S[j]
        if np.abs(S - c).max(1).min() < 1e-6:
            q = S[i], S[j]
            P = np.linalg.pinv(np.array(q)) @ np.array(q)
            T.setdefault(tuple(np.round(P, 4).ravel() + 0.), np.array(q))
    T = list(T.values())
    ort = np.array([[np.abs(a @ b.T).max() < 1e-6 for b in T] for a in T]).reshape(len(T), len(T))
    best = []

    def go(cur, cand):
        nonlocal best
        if len(cur) > len(best):
            best = cur
        if len(best) >= 9 or len(cur) + len(cand) <= len(best):
            return
        for k, i in enumerate(cand[:12]):
            go([*cur, i], [j for j in cand[k + 1:] if ort[i, j]])
    go([], list(range(len(T))))
    return [T[i] for i in best]


class Ball:
    """Vectors of L as (complex coordinates along the turned left planes, the rest, right complex coordinate)."""

    def __init__(self, B, eta, P):
        n = B.shape[1] - 2
        cols = []
        for a, b in P:
            e1 = a / np.sqrt(2)
            e2 = (b + a / 2) / np.sqrt(1.5)
            cols.append(B[:, :n] @ (e1 + 1j * e2))
        self.a = len(P)
        self.Z = np.array(cols).T.reshape(len(B), -1)
        Q = np.linalg.pinv(B[:, :n]) @ B[:, :n]
        if self.a:
            F = np.concatenate(P)
            Q = Q - np.linalg.pinv(F) @ F
        w, u = np.linalg.eigh((Q + Q.T) / 2)
        self.fix = B[:, :n] @ u[:, w > .5]
        self.r = B[:, n] + 1j * B[:, n + 1]

    def vectors(self, Z, r, cut):
        """Vectors of norm 1 with |w_R|^2 <= cut and a component along C^(a, 1)."""
        M = np.c_[Z.real, Z.imag, self.fix, r.real, r.imag]
        w = short(M @ M.T, 1 + 2 * cut + 1e-6)
        z, f, q = w @ Z, w @ self.fix, w @ r
        n = (np.abs(z)**2).sum(1) + (f * f).sum(1) - np.abs(q)**2
        k = (np.abs(n - 1) < .1) & (np.abs(q)**2 < cut + 1e-6)
        k &= (np.abs(q)**2 + (np.abs(z)**2).sum(1)) > 1e-9
        return z[k], q[k]

    def boost(self, Z, r, x):
        """Move the plane by the complex vector x (length = rapidity)."""
        s = np.linalg.norm(x)
        if s < 1e-14:
            return Z, r
        u = x / s
        p = Z @ u.conj()
        return Z + np.outer((np.cosh(s) - 1) * p + np.sinh(s) * r, u), np.cosh(s) * r + np.sinh(s) * p

    def room(self, Z, r, cut=1.3):
        z, q = self.vectors(Z, r, cut)
        return (np.abs(q)**2).min() if len(q) else cut

    def climb(self, rng, steps=60, cap=1.3):
        Z, r = self.Z, self.r
        if not self.a:
            return self.room(Z, r, cap), Z, r
        x = rng.normal(size=self.a) + 1j * rng.normal(size=self.a)
        Z, r = self.boost(Z, r, x / np.linalg.norm(x) * rng.random() * 1.2)
        best, h = self.room(Z, r), .2
        for _ in range(steps):
            z, q = self.vectors(Z, r, min(cap, best + .3 + 2 * h))
            d = 2 * q.conj()[:, None] * z                               # d|q|^2 = 2 Re(conj q  z.conj u)
            D = np.c_[d.real, d.imag]
            f, m = np.abs(q)**2, 2 * self.a
            while h > 1e-6:
                R = linprog(np.r_[np.zeros(m), -1], A_ub=np.c_[-D, np.ones(len(q))], b_ub=f, bounds=[(-h, h)] * m + [(None, cap)], method="highs")
                y = R.x[:self.a] + 1j * R.x[self.a:m]
                Z1, r1 = self.boost(Z, r, y)
                new = self.room(Z1, r1, cap)
                if new > best + 1e-7:
                    break
                h /= 3
            else:
                break
            Z, r, best, h = Z1, r1, new, min(.3, 2 * h)
            if best > cap - 1e-6:
                break
        return best, Z, r


def main():
    fam = {(L.name, L.label()): L for L in lefts(["E6"])}
    starts = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    for i, x in enumerate(pickle.load(open(sys.argv[1], "rb"))):
        L, v = fam[x[1], x[2]], x[6]
        B, eta = lattice(L, v)
        if B is None:
            continue
        P = planes(L, v)
        S = Ball(B, eta, P)
        rng = np.random.default_rng(i)
        val = sorted((S.climb(rng)[0] for _ in range(starts if P else 1)), reverse=True)
        R = L.R[np.round(6 * L.R @ v).astype(int) % 6 == 0]
        print(i, x[2], x[7], "norm-1 vectors of L with w_R = 0:", x[8], "| flat complex directions", len(P), "| roots kept by g", len(R), "| least w_R^2, best points:", np.round(val, 4).tolist(), flush=True)


if __name__ == "__main__":
    main()
