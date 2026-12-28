# ruff: noqa: E501, E741
r"""One-loop energy of the D = 8 strings with a half turn (origin19_half_spectrum.py) as a function of the four parameters of the torus  (task origin-19).

Z = Z_g + Z_h(T, U).  Z_g: the twelve pairs that turn the plane, one orbit of
    (0, g):  Theta(Q in Lambda, Q.A integer, phase Q.V)/eta^22 . (2 eta/theta_2) . conj( 4 [16 sin^4(pi/4)-type trace] ),   no torus in it.
Z_h: the pairs of h = (-1)^F e(P.2V): conj(theta_2^4, theta_4^4, -theta_3^4)/eta^12 times the sum over the lattice (18, 2).  V = -(1/2) M^8 int d^2 tau/tau_2^2 tau_2^-3 Z/4 (as origin11_v8).
Run: python FILE [check | min]
"""
import itertools
import sys

import numpy as np
from nosusy_z3_masses import e8
from origin11_v8 import eta
from origin19_half import SHIFT, best, pr2, vectors

PI = np.pi
Z = np.zeros(8)
B2 = list(itertools.product((0, 1), repeat=2))


def e(x):
    return np.exp(2j * PI * np.asarray(x))


def th(k, t):
    n = np.arange(-12, 13)
    q = {2: (n + .5)**2, 3: n**2, 4: n**2}[k]
    return ((-1.)**(n if k == 4 else 0 * n) * np.exp(1j * PI * t * q)).sum()


class String:
    def __init__(self, V, A):
        self.V, self.A = V, A
        self.beta = np.array([(a * a).sum() % 1 for a in A])
        self.gram = np.array([[(a * b).sum() for b in A] for a in A])
        self.av = np.array([(a * V).sum() for a in A])
        self.keep, self.co, self.grid = {}, {}, None

    def lam(self, sh, ph, t):
        """Sum over Q in E8 + E8 of q^((Q + sh)^2/2) e((Q + sh).ph)."""
        out = 1
        for i in (0, 1):
            k = (t, *np.round(sh[i], 6), *np.round(ph[i], 6))
            if k not in self.keep:
                self.keep[k] = complex(e8(Z[None], t, sh[i], ph[i])[0])
            out = out * self.keep[k]
        return out

    def gterm(self, t):
        """tau_2^3 x the pair (0, g)."""
        th0 = sum(self.lam(0 * self.V, self.V + s[0] * self.A[0] + s[1] * self.A[1], t) for s in B2) / 4
        q = e(t)
        n = np.arange(1, 60)
        right = 4 * q**0 * np.prod((1 + q**(2 * n))**4 / (1 - q**n)**6 / (1 + q**n)**2)       # vectors 6 - 2, spinors 0: k_v^4/k_2v at v = (0, 1/4)
        return th0 / eta(t)**22 * 2 * eta(t) / th(2, t) * np.conj(right)

    def zg(self, t):
        """The twelve pairs (each with its inverse) at tau = t, normalised with tau_2^-3."""
        W = lambda x: self.gterm(x) / x.imag**3                                              # noqa: E731
        s = W(t) + sum(W(-1 / (t + k)) for k in range(4)) + W(t / (2 * t + 1))
        return 2 * s * t.imag**3

    def coefficients(self, t, box=5):
        """Coefficient of the torus sum of each class (h-shift, w, j) for the three pairs of h; the torus is not in them."""
        if t in self.co:
            return self.co[t]
        V2, E = 2 * self.V, eta(t)
        r = [np.conj(th(2, t)**4 / E**12), np.conj(th(4, t)**4 / E**12), -np.conj(th(3, t)**4 / E**12)]
        out = []
        for ep, w, j in self.classes(box):
            sh = ep * V2 + w[0] * self.A[0] + w[1] * self.A[1]
            sr = ep * V2 + w[0] % 2 * self.A[0] + w[1] % 2 * self.A[1]                       # the same class: 2 A_i is in E8 + E8
            f = np.array(j) / 2 - self.gram @ np.array(w) / 2 + self.beta
            c = 0
            for s_ in B2:                                                                    # projector on Q.A_i = -j_i/2: 1/4 sum e(s.(Q.A + j/2)), Q = P - sh
                ph = s_[0] * self.A[0] + s_[1] * self.A[1]
                g = e(np.dot(s_, j) / 2 - (ph * sh).sum()) / 4
                if ep == 0:                                                                  # e(p.delta) = e(P.2V + w.beta)
                    c += g * self.lam(sr, ph + V2, t) * e(np.dot(w, self.beta)) * r[0]
                else:                                                                        # and the same with e(p^2/2)
                    c += g * (self.lam(sr, ph, t) * r[1] + self.lam(sr, ph, t + 1) * e(np.dot(f, w)) * r[2])
            out.append(c)
        self.co[t] = np.array(out) / E**24
        self.keep = {}
        return self.co[t]

    def classes(self, box=5):
        return [(ep, w, j) for ep in (0, 1) for w in itertools.product(range(-box, box + 1), repeat=2) for j in B2]

    def zh(self, x, t, box=5):
        """Sum over the momenta (mt, w) of q^(p_L^2/2) conj(q)^(p_R^2/2) with those coefficients."""
        c = self.coefficients(t, box)
        T, U = x[1] + 1j * np.exp(x[0]), x[3] + 1j * np.exp(x[2])
        if self.grid is None:
            m = np.arange(-box, box + 1)
            g = []
            for ep, w, j in self.classes(box):
                f = (np.array(j) / 2 - self.gram @ np.array(w) / 2 + ep * self.beta) % 1
                a, b = (y.ravel() for y in np.meshgrid(m + f[0], m + f[1], indexing="ij"))
                g.append(np.stack([a, b, 0 * a + w[0], 0 * a + w[1]], 1))
            self.grid = np.array(g)
        g = self.grid
        z = np.abs(g @ np.array([U, 1, -T, T * U]))**2 / (2 * T.imag * U.imag)               # p_R^2
        n = 2 * (g[..., 0] * g[..., 2] + g[..., 1] * g[..., 3])                              # p_L^2 - p_R^2
        k = z + n / 2 < 18 / t.imag
        v = np.zeros(z.shape, complex)
        v[k] = np.exp(1j * PI * t * (z + n)[k] - 1j * PI * np.conj(t) * z[k])
        return v.sum(1) @ c

    def total(self, x, t):
        return (self.zg(t) + self.zh(x, t)) / 4


def nodes(n=6, top=4.):
    """Half of the fundamental domain (the integrand at -conj(tau) is the conjugate): (tau, weight d^2 tau/tau_2^5); above 1 six points of tau_1."""
    g, w = np.polynomial.legendre.leggauss(n)
    out = []
    for a, wa in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - a * a)
        for b, wb in zip(lo + (1 - lo) * (g + 1) / 2, (1 - lo) / 2 * w, strict=True):
            out.append((complex(a, b), 2 * wa * wb / b**5))
    g, w = np.polynomial.legendre.leggauss(9)
    for b, wb in zip(1 + (top - 1) * (g + 1) / 2, (top - 1) / 2 * w, strict=True):
        out += [(complex(a, b), wb / 6 / b**5) for a in np.array([.5, 1.5, 2.5, 3.5, 4.5, 5.5]) / 12]
    return out


def energy(S, x, top=4., parts=False):
    """V / M_s^8 (tail: the mean at tau_2 = top as a constant, a bound of its error is the change with top)."""
    nd = nodes(top=top)
    if not hasattr(S, "fix"):
        S.fix = np.array([S.zg(t) for t, _ in nd])
    z = (S.fix + np.array([S.zh(x, t) for t, _ in nd])).real / 4
    i = z @ np.array([w for _, w in nd]) + z[-6:].mean() / (4 * top**4)
    return (-i / 2 / (2 * PI)**8, z[-6:].mean()) if parts else -i / 2 / (2 * PI)**8


def winner(k=0):
    """The strings with room without tachyons: (V, A, best torus)."""
    V = np.array([SHIFT["7/8"]] * 2)
    want = [([[0] * 8, [0, 0, 0, 0, 0, 0, 0, -2]], [[0] * 8, [0, 0, 0, 1, -1, 0, -1, -1]]), ([[0] * 8, [0, 0, 0, 0, 0, 0, 0, -2]], [[0, 0, 0, 0, 0, 0, -1, -1]] * 2)][k]
    A = [np.array(a) / 2 for a in want]
    R, zero = vectors(V, A, 5)
    return V, A, best(R, 3), R


def walk(k):
    """Energy along the four directions from the best torus, and its minimum inside the region without tachyons."""
    V, A, top, R = winner(k)
    S = String(V, A)
    x0 = np.array(top[1])
    print("string", k, "V / M_s^8 at the best torus", energy(S, x0, parts=True), flush=True)
    for i in range(4):
        for h in (-.15, -.05, .05, .15):
            x = x0 + h * np.eye(4)[i]
            print("   direction", ("log T2", "T1", "log U2", "U1")[i], h, "least p_R^2", round(float(pr2(x, R).min()), 4), "V", energy(S, x), flush=True)


if __name__ == "__main__" and sys.argv[1:] == ["walk"]:
    for k in (0, 1):
        walk(k)
elif __name__ == "__main__":
    for k in (0, 1):
        V, A, top, R = winner(k)
        S = String(V, A)
        x = np.array(top[1])
        t = .13 + 1.07j
        print("string", k, "best torus", top)
        for n, f in (("turned", S.zg), ("h", lambda y, S=S, x=x: S.zh(x, y))):
            print("  ", n, "Z", np.round(f(t), 6), "tau + 1", np.round(f(t + 1), 6), "-1/tau", np.round(f(-1 / t) / abs(t)**-6, 6))
        for y in (1.5, 2.2, 3.):
            print("   tau_2", y, "mean of Z over tau_1:", np.round(np.mean([S.total(x, (i + .5) / 12 + 1j * y) for i in range(12)]), 4), flush=True)
