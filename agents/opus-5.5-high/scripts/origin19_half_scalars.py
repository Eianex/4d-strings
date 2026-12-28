# ruff: noqa: E501, E741
r"""One-loop masses of the untwisted massless scalars of the tachyon-free half-turn strings in D = 8, at a point of the torus  (task origin-19).

Massless scalars: untwisted J_Q psi (Q^2 = 2, Q.V = 1/2, Q.A integer) and the four of the torus; none in the sector of g (levels -1/4, +1/4 on the right, 0 on the left), those of h need p_R^2 = 1 (origin19_half_fall.py: at the best torus there are some, not computed here).
The mass is the mean over the two real parts of the field; the scalars with a cubic term to those of h have two different ones.
  m^2 = FAC int d^2 tau/tau_2^2 ( pi^2 D(tau) - 4 pi^3 cur(tau) ),   FAC = -3/(4 pi^4), units of origin-18.
D: second derivative of the pairs of h under a boost that mixes the unit direction Q/sqrt2 with the right plane,
     D = 16 pi^2 tau_2^2 [ <x y> - <x + y>/(4 pi tau_2) ],  x = (Q.P)^2/2,  y = p_R^2/2;
the pairs that turn the plane give a total derivative whose rest is the odd part of the twisted propagator, zero for a half turn.
cur = tau_2 <(Q.P) conj(s)>, s = charge of the plane fermion, from the turned pairs: s = 4 (1/2)(theta_1'/theta_1)(1/4)/(2 pi i) for (0, g).  Both signs of s occur (Q and -Q).
Run: python FILE
"""
import sys

import numpy as np
from nosusy_z3_masses import FAC, e8
from origin19_half_energy import String, energy, nodes, winner
from origin19_half_spectrum import EPS, frac, pairs

PI = np.pi


class Insert(String):
    """String with (Q.P)^n inserted in the left sums: derivative with respect to the phase along Q."""
    Q, n, h = None, 0, .004

    def lam(self, sh, ph, t):
        if not self.n:
            return super().lam(sh, ph, t)
        k = (t, *np.round(sh.ravel(), 6), *np.round(ph.ravel(), 6))
        if k not in self.keep:
            s = np.array([-2, -1, 0, 1, 2]) * self.h
            v = 1
            for i in (0, 1):
                v = v * e8(s[:, None] * self.Q[i] + 0j, t, sh[i], ph[i])
            if self.n == 1:
                r = (v[0] - 8 * v[1] + 8 * v[3] - v[4]) / (12 * self.h) / (2j * PI)
            else:
                r = (-v[0] + 16 * v[1] - 30 * v[2] + 16 * v[3] - v[4]) / (12 * self.h**2) / (2j * PI)**2
            self.keep[k] = r
        return self.keep[k]


def fermion_charge(t):
    """s for the pair (0, g)."""
    n = np.arange(12)
    q = np.exp(1j * PI * t * (n + .5)**2) * (-1.)**n
    a = PI * (2 * n + 1) / 4
    return 2 * (q * np.cos(a) * PI * (2 * n + 1)).sum() / (q * np.sin(a)).sum() / (2j * PI)


def untwisted(V, A):
    """(charges of the massless scalars J_Q psi, roots of the gauge group)."""
    v, a = V.ravel(), np.array([x.ravel() for x in A])
    Q = pairs(0 * V, 2.)
    Q = Q[(np.abs(Q @ a.T - np.round(Q @ a.T)) < EPS).all(1)]
    ph = frac(Q @ v)
    return Q[np.abs(ph - .5) < EPS], Q[ph < EPS]


class Scalars:
    def __init__(self, k):
        self.V, self.A, self.top, self.R = winner(k)
        self.S = String(self.V, self.A)
        self.nd = nodes()                                              # weights d^2 tau/tau_2^5
        self.x = np.array(self.top[1])
        self.zero = None

    def moments(self, S, t):
        """[sum, sum with y = p_R^2/2] of the pairs of h (S fixes what is inserted on the left)."""
        x = self.x
        c = S.coefficients(t)
        T, U = x[1] + 1j * np.exp(x[0]), x[3] + 1j * np.exp(x[2])
        if S.grid is None:
            String.zh(S, x, t)
        g = S.grid
        z = np.abs(g @ np.array([U, 1, -T, T * U]))**2 / (2 * T.imag * U.imag)
        n = 2 * (g[..., 0] * g[..., 2] + g[..., 1] * g[..., 3])
        k = z + n / 2 < 18 / t.imag
        v = np.zeros(z.shape, complex)
        v[k] = np.exp(1j * PI * t * (z + n)[k] - 1j * PI * np.conj(t) * z[k])
        return np.array([v.sum(1) @ c, (v * z / 2).sum(1) @ c]) / 4

    def mass(self, Q):
        """(smooth part, U(1) part) of J_Q psi, and the integrand at the top."""
        Q = Q.reshape(2, 8)
        S2, S1 = Insert(self.V, self.A), Insert(self.V, self.A)
        S2.Q, S2.n, S1.Q, S1.n = Q, 2, Q, 1
        S2.grid = self.S.grid
        if self.zero is None:
            self.zero = [self.moments(self.S, t) for t, _ in self.nd]
        D, C = [], []
        for (t, _), m0 in zip(self.nd, self.zero, strict=True):
            m2 = self.moments(S2, t) / 2                               # x = (Q.P)^2/2
            y = t.imag
            D.append((16 * PI**2 * y**2 * (m2[1] - (m2[0] + m0[1]) / (4 * PI * y))).real)
            W = lambda s: S1.gterm(s) * np.conj(fermion_charge(s)) / s.imag**2                   # noqa: E731
            C.append((2 * (W(t) + sum(W(-1 / (t + k)) for k in range(4)) + W(t / (2 * t + 1))) * y**3 / 4).real)
            S1.keep = {}
        w = np.array([a for _, a in self.nd])
        D, C = np.array(D), np.array(C)
        top = 4.
        # massless loops: D and C grow as tau_2 and the weight is tau_2^-5
        tail = D[-6:].mean() / (3 * top**4)
        return FAC * PI**2 * (w @ D + tail), -4 * PI**3 * FAC * (w @ C + C[-6:].mean() / (3 * top**4)), D[-6:].mean()


def hessian(S, x, h=.04):
    """Second derivatives of the energy in the normal coordinates (d log T2, dT1/T2, d log U2, dU1/U2)."""
    s = np.array([1, np.exp(x[0]), 1, np.exp(x[2])]) * h
    f0, H, G = energy(S, x), np.zeros((4, 4)), np.zeros(4)
    f = {}
    for i in range(4):
        for a in (1, -1):
            f[i, a] = energy(S, x + a * s * np.eye(4)[i])
        H[i, i] = (f[i, 1] + f[i, -1] - 2 * f0) / h**2
        G[i] = (f[i, 1] - f[i, -1]) / 2 / h
    for i in range(4):
        for j in range(i):
            p = energy(S, x + s * (np.eye(4)[i] + np.eye(4)[j])) + energy(S, x - s * (np.eye(4)[i] + np.eye(4)[j]))
            H[i, j] = H[j, i] = (p - 2 * f0 - (f[i, 1] + f[i, -1] - 2 * f0) - (f[j, 1] + f[j, -1] - 2 * f0)) / (2 * h * h)
    return f0, G, H


if __name__ == "__main__":
    for k in (1, 0) if len(sys.argv) < 2 else map(int, sys.argv[1]):
        X = Scalars(k)
        f0, G, H = hessian(X.S, X.x)
        print("string", k, "torus", X.top, "V", f0, "\n  gradient", G, "\n  Hessian eigenvalues", np.linalg.eigvalsh(H), flush=True)
        print("  in the units of the masses (3/(2 pi^2) (2 pi)^8 times 2 V'': a unit boost is d log T2 = sqrt2)", (np.linalg.eigvalsh(H) * 3 / PI**2 * (2 * PI)**8).round(2))
        S, roots = untwisted(X.V, X.A)
        seen = {}
        for q in S:                                                    # one of each type: products with the gauge roots and E8
            c = (tuple(np.unique(np.abs(roots @ q).round(2), return_counts=True)[1].tolist()), bool(np.abs(q[:8]).max() > 1e-6))
            seen.setdefault(c, []).append(q)
        for l in seen.values():
            for q in (l[0],) if len(l) > 8 else l:
                print("  scalars", len(l), "Q", q, "smooth, U(1), D at the top", np.round(X.mass(q), 3), flush=True)
