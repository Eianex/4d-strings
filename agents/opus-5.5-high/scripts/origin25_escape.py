# ruff: noqa: E501, E741
r"""D = 8, the string that escapes the sectors of all the turns: E8 x SO(16) string, right turn by 1/3, the 16 tachyons with phases +-1/3  (task origin-25).

L = Z^8 + K, K = II_(10,2) = E8 + H + H;  the turn is a shift u = (+-1/3)^8 on Z^8 and an order 3 turn of K with no vector kept (rank 6 over the Eisenstein numbers), so the right plane is a negative
complex line of C^(5,1): 10 real directions, flat at tree level, neutral under U(8).
No tachyon: w_R^2 >= 1 for the null vectors w of K (state e_i + w).
One loop: only the part without g depends on the point:  V = V_L/3 + const,  Z_L = Theta_K [ V8 O16 + O8 V16 - S8 (S16 + C16) ] / (eta^24 conj(eta)^12):  one function phi_n(w_R^2) for each norm n of K.
Run: python FILE LEFT.pkl [index] [starts]
"""
import pickle
import sys

import numpy as np
import origin20_energy as en
from origin20_energy import MASS, Phi, lll
from origin20_room import enum
from origin25_frames import lefts
from origin25_third import Ball, lattice, planes


def series():
    M = 2 * en.NQ
    t3, t4, t2 = np.zeros(M), np.zeros(M), np.zeros(M)
    for n in range(-6, 7):
        if n * n < M:
            t3[n * n] += 1
            t4[n * n] += (-1)**n
        if n * (n + 1) < M:
            t2[n * (n + 1)] += 1
    mul = lambda a, b: np.convolve(a, b)[:M]                          # noqa: E731
    p = lambda a, n: a if n == 1 else mul(a, p(a, n - 1))             # noqa: E731
    inv = np.zeros(M)
    inv[0] = 1
    for n in range(1, en.NQ):
        for k in range(2 * n, M):
            inv[k] += inv[k - 2 * n]
    e12 = p(inv, 12)
    e24 = mul(e12, e12)
    V8, O8, S8 = (p(t3, 4) - p(t4, 4)) / 2, (p(t3, 4) + p(t4, 4)) / 2, p(t2, 4) / 2
    O16, V16, S16 = (p(t3, 8) + p(t4, 8)) / 2, (p(t3, 8) - p(t4, 8)) / 2, p(t2, 8)
    s, l = np.zeros(M), np.zeros(M)
    s[1:] = mul(S8, e12)[:-1]                                          # S8 = q^(1/2) ..
    l[2:] = mul(S16, e24)[:-2]                                         # theta_2^8 = q ..
    return [(mul(O16, e24), mul(V8, e12)), (mul(V16, e24), mul(O8, e12)), (-l, s)]


en.SER["x"] = series()
FUN = {}


def fun(n, x, cut):
    if (n, cut) not in FUN:
        FUN[n, cut] = Phi("x", n, (cut - n) / 2 + .01)
    f = FUN[n, cut]
    if n == 0 and x.min() < .98:
        raise ValueError("tachyon")
    return f.f(np.maximum(x, f.lo)).T / 3


class Point:
    """K with complex coordinates Z (n, 5) and r (n,)."""

    def __init__(self, S):
        w = self.kernel(S.fix)
        self.Z, self.r = w @ S.Z, w @ S.r

    @staticmethod
    def kernel(f):
        """Whole combinations of the rows with f = 0."""
        n = len(f)
        G = np.eye(n) * 1e-3 + 1e6 * f @ f.T                           # short vectors for this form are the ones with f = 0
        T = lll(G)
        k = np.abs(T @ f).max(1) < 1e-6
        assert k.sum() == n - np.linalg.matrix_rank(f, 1e-6)
        return T[k]

    def gram(self):
        return np.round((self.Z @ self.Z.conj().T).real - np.outer(self.r, self.r.conj()).real).astype(int)

    def vectors(self, cut):
        M = np.c_[self.Z.real, self.Z.imag, self.r.real, self.r.imag]
        G = M @ M.T
        T = lll(G)
        w = enum(T @ G @ T.T, cut) @ T
        z, q = w @ self.Z, w @ self.r
        x = np.abs(q)**2
        return z, q, x, np.round((np.abs(z)**2).sum(1) - x).astype(int)

    def room(self, cut=1.4):
        _, _, x, n = self.vectors(2 * cut)
        return min(x[n == 0], default=cut)

    def moved(self, y):
        P = object.__new__(Point)
        P.Z, P.r = Ball.boost(None, self.Z, self.r, y)
        return P

    def value(self, cut=5.):
        """(energy, slope, second derivative) for the boosts y = (Re, Im) in R^10."""
        z, q, x, n = self.vectors(cut)
        a = z.shape[1]
        d = 2 * q.conj()[:, None] * z                                   # |q'|^2 = |cosh q + sinh z.u*|^2
        D = np.c_[d.real, d.imag]
        V, s, h = 0., np.zeros(2 * a), np.zeros((2 * a,) * 2)
        zz = np.c_[z.real, z.imag], np.c_[z.imag, -z.real]              # Re and Im of z.conj(y)
        for m in np.unique(n):
            k = n == m
            f = 2 * fun(int(m), x[k], cut)                              # the two signs of w
            V += f[0].sum()
            s += f[1] @ D[k]
            h += (D[k] * f[2][:, None]).T @ D[k] + 2 * (f[1] @ x[k]) * np.eye(2 * a)
            for c in zz:
                h += 2 * (c[k] * f[1][:, None]).T @ c[k]
        return V, s, h


def climb(P, rng, cap=1.3, steps=80):
    from scipy.optimize import linprog
    x = rng.normal(size=5) + 1j * rng.normal(size=5)
    P = P.moved(x / np.linalg.norm(x) * rng.random() * 1.5)
    best, h = P.room(), .2
    for _ in range(steps):
        z, q, x, n = P.vectors(2 * min(cap, best + .3 + 2 * h))
        k = n == 0
        d = 2 * q[k].conj()[:, None] * z[k]
        D = np.c_[d.real, d.imag]
        while h > 1e-6:
            R = linprog(np.r_[np.zeros(10), -1], A_ub=np.c_[-D, np.ones(k.sum())], b_ub=x[k], bounds=[(-h, h)] * 10 + [(None, cap)], method="highs")
            M = P.moved(R.x[:5] + 1j * R.x[5:10])
            if M.room() > best + 1e-7:
                break
            h /= 3
        else:
            break
        P, best, h = M, M.room(), min(.3, 2 * h)
    return P, best


def descend(P, cut=5., steps=80, rad=.2):
    """Newton with a trust radius, inside the region without tachyons."""
    v, s, h = P.value(cut)
    for _ in range(steps):
        w, u = np.linalg.eigh(h)
        c = u.T @ s
        while True:
            mu = max(0, -1.2 * w[0] + 1e-3)
            while np.linalg.norm(c / (w + mu)) > rad:
                mu = 1.6 * mu + 1e-2
            y = -(u @ (c / (w + mu)))
            M = P.moved(y[:5] + 1j * y[5:])
            ok = M.room() >= 1 - 1e-6
            if ok:
                v2, s2, h2 = M.value(cut)
                if v2 < v + 1e-9:
                    break
            rad = np.linalg.norm(y) / 3
            if rad < 1e-4:
                return P, "edge" if not ok else "stuck", v, np.abs(s).max(), w
        done = np.linalg.norm(y) < 1e-6
        P, v, s, h, rad = M, v2, s2, h2, min(.4, 2 * rad)
        if done:
            return P, "rest", v, np.abs(s).max(), np.linalg.eigvalsh(h)
    return P, "steps", v, np.abs(s).max(), np.linalg.eigvalsh(h)


def main():
    data = pickle.load(open(sys.argv[1], "rb"))
    x = data[int(sys.argv[2]) if len(sys.argv) > 2 else 12]
    L = next(y for y in lefts(["E6"]) if (y.name, y.label()) == (x[1], x[2]))
    B, eta = lattice(L, x[6])
    P = Point(Ball(B, eta, planes(L, x[6])))
    G = P.gram()
    print("K: rank", len(G), "det", round(np.linalg.det(G)), "even", (np.diag(G) % 2 == 0).all(), "room at the start", round(P.room(), 4), flush=True)
    for k in range(int(sys.argv[3]) if len(sys.argv) > 3 else 6):
        Q, b = climb(P, np.random.default_rng(k))
        z, q, y, n = Q.vectors(4)
        roots = 2 * int(((n == 2) & (y < 1e-6)).sum())
        if b < 1:
            print(k, "room", round(b, 4))
            continue
        out = f"{k} room {b:.4f} roots {roots}"
        for cut in (4., 5., 6.):
            v, s, h = Q.value(cut)
            out += f" | cut {cut}: V {v:.3f} slope {np.abs(s).max():.3f} trace of masses^2 {np.trace(h) * MASS:.2f} [{np.linalg.eigvalsh(h)[0] * MASS:.2f}, {np.linalg.eigvalsh(h)[-1] * MASS:.2f}]"
        print(out, flush=True)
        R, st, v, s, w = descend(Q)
        z, q, y, n = R.vectors(4)
        print("     down:", st, "V", round(v, 4), "slope", round(s, 5), "room", round(R.room(), 4), "roots", 2 * int(((n == 2) & (y < 1e-6)).sum()), "masses^2", np.round(w * MASS, 2).tolist(), flush=True)


if __name__ == "__main__":
    main()
