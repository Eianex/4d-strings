# ruff: noqa: E501, E741
r"""D = 8, half turn: the one-loop energy when a charged scalar J_Q psi (with its partner -Q, D = 0) is turned on  (task origin-19).

In the frame where J_Q is a Cartan direction the pairs of h see a boost that mixes u = q/|q| (q integer combination of orthogonal scalars) with the right plane:
the momentum (P.u; p_R) moves, p^2 and the pairs that turn the plane do not change.  Left sums split by n = P.q with a Fourier sum over a phase along q.
Massless scalars of h: norm 1, P^2 = 2, momentum of the torus purely right with p_R^2 = 1.  They have a tree-level cubic term with J_Q psi when P.Q is not zero (`massless_h`):
p_R^2 then changes at first order in the boost, with both signs.
A tachyon of h appears where a vector of norm 1 has p_R^2 < 1 (left energy -1/2): `least` gives the smallest one.
Run: python FILE [k] (0 or 1; without k only the count of cubics)
"""
import itertools
import sys

import numpy as np
from nosusy_z3_masses import e8
from origin11_v8 import eta
from origin19_half import low
from origin19_half_energy import B2, String, e, nodes, th, winner
from origin19_half_scalars import untwisted

PI = np.pi


class Line(String):
    """Coefficients for each class and each n = P.q (n in Z/2, |n| < 8)."""
    F = 32

    def __init__(self, V, A, q, box=4):
        super().__init__(V, A)
        self.q, self.box = np.asarray(q, float).reshape(2, 8), box
        self.n = np.fft.fftfreq(self.F, 1 / self.F) / 2
        self.nd = nodes()
        self.fix = np.array([self.zg(t) for t, _ in self.nd])
        self.set = self.classes(box)
        m = np.arange(-box, box + 1)
        g = []
        for ep, w, j in self.set:
            f = (np.array(j) / 2 - self.gram @ np.array(w) / 2 + ep * self.beta) % 1
            a, b = (y.ravel() for y in np.meshgrid(m + f[0], m + f[1], indexing="ij"))
            g.append(np.stack([a, b, 0 * a + w[0], 0 * a + w[1]], 1))
        self.g = np.array(g)
        self.c = [self.split(t) for t, _ in self.nd]

    def left(self, sh, ph, t):
        k = (t, *np.round(sh.ravel(), 6), *np.round(ph.ravel(), 6))
        if k not in self.keep:
            s = 2 * np.arange(self.F) / self.F                          # e(s n), n = P.q in Z/2: period 2
            v = 1
            for i in (0, 1):
                v = v * e8(s[:, None] * self.q[i] + 0j, t, sh[i], ph[i])
            self.keep[k] = np.fft.fft(v) / self.F
        return self.keep[k]

    def split(self, t):
        V2, E = 2 * self.V, eta(t)
        r = [np.conj(th(2, t)**4 / E**12), np.conj(th(4, t)**4 / E**12), -np.conj(th(3, t)**4 / E**12)]
        out, self.keep = [], {}
        for ep, w, j in self.set:
            sh = ep * V2 + w[0] * self.A[0] + w[1] * self.A[1]
            sr = ep * V2 + w[0] % 2 * self.A[0] + w[1] % 2 * self.A[1]
            f = np.array(j) / 2 - self.gram @ np.array(w) / 2 + self.beta
            c = 0
            for s_ in B2:
                ph = s_[0] * self.A[0] + s_[1] * self.A[1]
                g = e(np.dot(s_, j) / 2 - (ph * sh).sum()) / 4
                if ep == 0:
                    c = c + g * self.left(sr, ph + V2, t) * e(np.dot(w, self.beta)) * r[0]
                else:
                    c = c + g * (self.left(sr, ph, t) * r[1] + self.left(sr, ph, t + 1) * e(np.dot(f, w)) * r[2])
            out.append(c)
        return np.array(out) / E**24

    def momenta(self, x):
        """p_R (complex, normalised) and p_L^2 - p_R^2 of the rows (class, row)."""
        T, U = x[1] + 1j * np.exp(x[0]), x[3] + 1j * np.exp(x[2])
        z = (self.g @ np.array([U, 1, -T, T * U])) / np.sqrt(2 * T.imag * U.imag)
        return z, 2 * (self.g[..., 0] * self.g[..., 2] + self.g[..., 1] * self.g[..., 3])

    def boosted(self, x):
        """p_R^2 after the boost x[4] in the direction x[5] of the right plane: (class, row, n), and the same before."""
        z, d = self.momenta(x)
        u = self.n / np.sqrt((self.q**2).sum())
        z = z * np.exp(-1j * x[5])
        a = np.cosh(x[4]) * z.real[..., None] + np.sinh(x[4]) * u
        return a * a + (z.imag**2)[..., None], d

    def energy(self, x):
        y, d = self.boosted(x)
        out = []
        for (t, _), c in zip(self.nd, self.c, strict=True):
            keep = y + d[..., None] / 2 < 18 / t.imag
            v = np.zeros(y.shape, complex)
            k = np.nonzero(keep)
            v[k] = np.exp(-2 * PI * t.imag * y[k] + 1j * PI * t * d[k[0], k[1]])
            out.append((v.sum(1) * c).sum())
        z = (self.fix + np.array(out)).real / 4
        return -(z @ np.array([w for _, w in self.nd]) + z[-6:].mean() / (4 * 4.**4)) / 2 / (2 * PI)**8

    def least(self, x, rows):
        """Least p_R^2 of the norm 1 vectors of the h sector; rows from `norm_one`."""
        y, _ = self.boosted(x)
        return y[rows].min()

    def norm_one(self):
        """Indices (class, row, n) of the h sector that contain vectors with p^2 = 1, not counting those without any momentum along the plane."""
        out = []
        for i, (ep, w, _) in enumerate(self.set):
            if not ep:
                continue
            sh = 2 * self.V + w[0] % 2 * self.A[0] + w[1] % 2 * self.A[1]
            P = shifted(sh)
            Pw = P - 2 * self.V - (w[0] % 2) * self.A[0] - (w[1] % 2) * self.A[1]
            Q = Pw + 0.                                                   # lattice part for the reduced shift; the true one differs by 2 k.A
            k = np.array([(w[0] - w[0] % 2) / 2, (w[1] - w[1] % 2) / 2])
            Q = Q - 2 * (k[0] * self.A[0] + k[1] * self.A[1])
            par = np.round(-2 * np.stack([(Q * a).sum((1, 2)) for a in self.A], 1)).astype(int) % 2
            n2, nq = (P * P).sum((1, 2)), np.round(2 * (P * self.q).sum((1, 2))).astype(int) % self.F
            j = np.array(self.set[i][2])
            ok = (par == j).all(1)
            d = 2 * (self.g[i, :, 0] * self.g[i, :, 2] + self.g[i, :, 1] * self.g[i, :, 3])
            for a, b in {(round(float(x), 4), int(y)) for x, y in zip(n2[ok], nq[ok], strict=True)}:
                for r in np.flatnonzero(np.abs(a + d - 1) < 1e-6):
                    if b or np.abs(self.g[i, r]).max() > 1e-6:
                        out.append((i, r, b))
        return tuple(np.array(out).T)


def shifted(sh, cap=4.01):
    x, y = low(sh[0], cap), low(sh[1], cap)
    n = (x * x).sum(1)[:, None] + (y * y).sum(1)[None]
    i, j = np.nonzero(n < cap)
    return np.stack([x[i], y[j]], 1)


def massless_h(V, A, x, box=4):
    """P (rows of 16) of the massless scalars of the h sector at the torus x; g keeps half of them."""
    T, U = x[1] + 1j * np.exp(x[0]), x[3] + 1j * np.exp(x[2])
    beta, m, out = np.array([(a * a).sum() % 1 for a in A]), np.arange(-box, box + 1), []
    for w in itertools.product(range(-3, 4), repeat=2):
        wA = w[0] * A[0] + w[1] * A[1]
        P = shifted(2 * V + w[0] % 2 * A[0] + w[1] % 2 * A[1], 2.001)
        P = P[np.abs((P * P).sum((1, 2)) - 2) < 1e-6]
        fr = np.round(np.stack([-((P - 2 * V - wA) * a).sum((1, 2)) - (wA * a).sum() / 2 + b for a, b in zip(A, beta, strict=True)], 1) % 1, 4) % 1
        for f in np.unique(fr, axis=0):
            for a, b in itertools.product(m, repeat=2):
                r = np.array([a + f[0], b + f[1], *w])
                if abs(2 * (r[0] * r[2] + r[1] * r[3]) + 1) < 1e-6 and abs(r @ np.array([U, 1, -T, T * U]))**2 / (2 * T.imag * U.imag) < 1.001:
                    out.append(P[(np.abs(fr - f) < 1e-6).all(1)].reshape(-1, 16))
    return np.concatenate(out)


def cubics(V, A, x):
    """(massless scalars of h kept by g, untwisted charged scalars with a cubic term to them, all of these)."""
    P, S = massless_h(V, A, x), untwisted(V, A)[0]
    return len(P) // 2, int((np.abs(S @ P.T).max(1) > .5).sum()), len(S)


if __name__ == "__main__" and len(sys.argv) < 2:
    for k in (0, 1):
        V, A, top, _ = winner(k)
        print("string", k, "massless scalars of h, charged scalars with a cubic, charged scalars", cubics(V, A, top[1]))
elif __name__ == "__main__":
    k = int(sys.argv[1])
    V, A, top, _ = winner(k)
    q = np.zeros(16)
    q[[11, 12]] = 1
    S = Line(V, A, q)
    x0 = np.r_[top[1], 0., 0.]
    rows = S.norm_one()
    print("string", k, "V at the point", S.energy(x0), "least p_R^2", S.least(x0, rows), flush=True)
    h = .04
    for ang in (0., PI / 4, PI / 2):
        x = x0.copy()
        x[4:] = h, ang
        print("  angle", round(ang, 3), "m^2 from the second derivative", (S.energy(x) - S.energy(x0)) * 2 / h**2 * 3 / (2 * PI**2) * (2 * PI)**8, flush=True)
    for ang in (0., PI / 4, PI / 2):
        for t in (.1, .2, .3, .4, .5, .6, .8, 1.):
            x = x0.copy()
            x[4:] = t, ang
            print("  angle", round(ang, 3), "boost", t, "V", S.energy(x), "least p_R^2", round(float(S.least(x, rows)), 4), flush=True)
