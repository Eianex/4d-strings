r"""S5c, point 3: curvature zeta_ss of the metric of a theta field, second method.

e6_s5c_kahler.py gets the right-moving blocks of the twisted D4 from products of exponentials. Here
each right-moving plane has its own twist field and its own nome: for a plane rotated by 2 pi k,
     block(P) = [y (1 - y)]^(-k (1 - k)) / F_k(y) exp(i pi tau_k P^2 / 2),
     F_k(y) = 2F1(k, 1 - k; 1; y),   tau_k = i F_k(1 - y) / (sin(pi k) F_k(y)),
with k = 1/6, 1/3, 1/2 for theta, for sigma(0) sigmabar(y) sigma(1) sigmabar(infinity). In f fbar
of the same field every momentum of N + A2 + D4 enters with a positive weight, so there are no
phases to fix. Planes 1 and 3 share the momenta of D4, and the torus modulus is a boost of
(N, plane 3).  Control at z = 0: the sum over A2 + D4 must be F_(1/6) F_(1/3) F_(1/2) at every y.
e6_s5c_kahler has fbar at 1 and f at infinity, x = y / (y - 1). The finite part changes by pi for
each of the two poles (|x|^(2a) = |y|^(2a) |1 - y|^(-2a) meets y^-2 / ybar), so
     zeta_ss / kappa^2 = 2 + C_x / pi = C_y / pi,   C_y = 2 x (part Re y < 1/2), by y -> 1 - y.
theta^3 (sector=3, the field 40): planes 1 and 3 turn by pi (k = 1/2) and plane 2 does not. The D4
ground state is a doublet; a momentum of D4 has a diagonal element, 1, only in one of its three
sublattices sqrt(2) Z^4 (at z = 0 their sum is F_(1/2)^2). w permutes the three, so any will do.
Only raw data is taken from the caches: the lattice N, its frame, and the point z.
Run: python FILE TORUS.pkl
"""

import itertools
import json
import math
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.special import hyp2f1

PI = math.pi
DATA = Path(__file__).resolve().parents[1] / "data"
CARTAN = np.array([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2.]])


def nome(k, y):
    f, g = hyp2f1(k, 1 - k, 1, y), hyp2f1(k, 1 - k, 1, 1 - y)
    return 1j * g / (math.sin(PI * k) * f), f


def short(g, bound):
    """Integer vectors with n g n <= bound: Fincke-Pohst on an LLL-reduced form."""
    from strings4d import front_a3 as fa
    u = np.array(fa._lll(g).tolist(), float)
    r = np.linalg.cholesky(u @ g @ u.T).T
    d, m = len(g), np.zeros((1, 0))
    for i in range(d - 1, -1, -1):
        rest = (m @ r[i + 1:, i + 1:].T if m.shape[1] else np.zeros((1, 0)))
        left = bound - (rest**2).sum(1)
        c = -(m @ r[i, i + 1:]) / r[i, i] if m.shape[1] else np.zeros(1)
        w = np.sqrt(np.maximum(left, 0)) / r[i, i]
        lo, hi = np.ceil(c - w - 1e-9).astype(int), np.floor(c + w + 1e-9).astype(int)
        num = np.maximum(hi - lo + 1, 0)
        at = np.repeat(np.arange(len(m)), num)
        val = np.arange(num.sum()) - np.repeat(np.cumsum(num) - num, num) + lo[at]
        m = np.c_[val, m[at]]
    return m @ u


def planes():
    """Orthonormal frames (rows, in the basis of simple roots) of planes 1 and 3 of D4."""
    def refl(i):
        m = np.eye(4)
        m[:, i] -= CARTAN[:, i]
        return m
    w = refl(0) @ refl(1) @ refl(2) @ refl(3)
    p3 = (np.eye(4) - w + w @ w) / 3
    return w, p3


class Self:
    def __init__(self, torus, sector=1):
        self.sector = sector
        self.left = np.array(torus.left)                    # basis of N, orthonormal frame
        l3 = np.array([[1, 0, 1, 0], [1, 0, 0, 1.]])        # ker(w + 1), as in the caches
        self.a3 = np.linalg.cholesky(l3 @ CARTAN @ l3.T)
        w, p3 = planes()
        assert abs(l3 @ w + l3).max() < 1e-12
        self.flat = p3 @ CARTAN @ l3.T @ np.linalg.inv(l3 @ CARTAN @ l3.T) @ self.a3   # 4 x 2
        self.p1 = np.eye(4) - p3

    def at(self, z, bound=7.):
        """States (pL^2 - p3^2 boosted, P1^2), bound on the boosted length^2 of (n, P3) + P1^2."""
        b = np.stack([z.real, -z.imag], 1) * math.sqrt(2)
        m = expm(np.block([[np.zeros((8, 8)), b], [b.T, np.zeros((2, 2))]]))
        g8 = np.block([[self.left, np.zeros((8, 2))], [np.zeros((4, 8)), self.flat]]) @ m
        g1 = self.p1 @ CARTAN @ self.p1.T
        full = g8 @ g8.T
        full[8:, 8:] += g1
        up = np.eye(12)
        if self.sector == 3:                                # four orthogonal roots of D4
            up[8:, 8:] = [[1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 2, 1, 1]]
        full = up @ full @ up.T
        n = short((full + full.T) / 2, bound) @ up
        y = n @ g8
        self.states = np.c_[(y[:, :8]**2).sum(1), (y[:, 8:]**2).sum(1),
                            np.einsum("ni,ij,nj->n", n[:, 8:], g1, n[:, 8:])]
        a2 = np.array(list(itertools.product(range(-6, 7), repeat=2)))
        a2 = 2 * (a2**2).sum(1) - 2 * a2[:, 0] * a2[:, 1]
        self.a2 = np.unique(a2[a2 <= 3 * bound], return_counts=True)
        return self

    def sums(self, y):
        (t2, f2), (t3, f3), (t6, f6) = (nome(k, y) for k in (1 / 2, 1 / 3, 1 / 6))
        if self.sector == 3:
            t6, f3, f6 = t2, f2, 1.
        s, out, q = self.states, np.zeros(y.shape, complex), 1j * PI / 2
        for i in np.ndindex(y.shape):
            out[i] = np.exp(q * t2[i] * s[:, 0] + (q * t2[i]).conjugate() * s[:, 1]
                            + (q * t6[i]).conjugate() * s[:, 2]).sum()
            if self.sector == 3:
                continue
            out[i] *= np.exp((q * t3[i]).conjugate() * self.a2[0]) @ self.a2[1]
        return out, f2, f3, f6

    def integrand(self, y):
        out, f2, f3, f6 = self.sums(np.asarray(y, complex))
        return -out / (y**2 * (1 - y)**2 * f2**4 * (y * (1 - y) * f2 * f3 * f6).conj())

    def value(self, n=(14, 32), cuts=(-2.6, -1.7, -.9, 0., .69314718, 1.5, 4., 7.),
              fit=(4.5, 8., 16)):
        """(C_y, misfit of the tail with the pole at -1, exponents). y = exp(-t + i phi)."""
        gx, gw = np.polynomial.legendre.leggauss(n[0])
        hx, hw = np.polynomial.legendre.leggauss(n[1])

        def mean(t):
            """Angular integral of r^2 I over Re y < 1/2 (half circle: I(ybar) = conj I)."""
            lo = np.arccos(np.minimum(np.exp(t) / 2, 1.))
            th = (PI - lo)[:, None] / 2 * hx + (PI + lo)[:, None] / 2
            y = np.exp(-t[:, None] + 1j * th)
            v = (self.integrand(y) * np.exp(-2 * t)[:, None]).real + np.exp(t)[:, None] * np.cos(th)
            v = (PI - lo) * (v @ hw)                                     # both halves
            return v + 2 * np.exp(t) * np.sin(lo)                        # y^-2 / ybar put back
        ts = np.linspace(*fit)
        s = self.states
        # y^-2 ybar^-1 y^(pL^2/2 + a) ybar^(pR^2/2 + b): the angular mean goes as r^(pR^2 + 2 b)
        right = s[:, 1] + s[:, 2]
        e = np.unique(np.round(right[s[:, 0] - right < 2.001], 3))
        e = np.r_[e[(e > 1e-3) & (e < 1.9)], 2.]
        e = e[np.r_[True, np.diff(e) > .04]]
        m = mean(ts) / 2 / PI + 1                                        # the pole is -q.q = -1
        a = np.linalg.lstsq(np.exp(-np.outer(ts, e)), m, rcond=1e-9)[0]
        miss = abs(np.exp(-np.outer(ts, e)) @ a - m).max()
        total = 0.
        for lo, hi in itertools.pairwise(cuts):
            t = (hi - lo) / 2 * gx + (hi + lo) / 2
            total += (hi - lo) / 2 * gw @ (mean(t) - (t > 0) * -2 * PI)
        total += 2 * PI * (a * np.exp(-e * cuts[-1]) / e).sum()
        far = mean(np.array([cuts[0]]))[0] / 2                           # I ~ |y|^-4 beyond
        return 2 * (total + far), miss, e[:4]


def main(path):
    torus = pickle.loads(Path(path).read_bytes())
    row = json.loads((DATA / "e6_s5c_joint.json").read_text())["candidate 3"]
    z = np.array(row["z"][0]) + 1j * np.array(row["z"][1])
    for sector in (1, 3):
        s = Self(torus, sector).at(0 * z, 12.)
        y = np.array([.1 + .2j, -.4 + .3j, .5 + .5j, .3 - .7j])
        out, f2, f3, f6 = s.sums(y)
        n = short(s.left @ s.left.T, 16.)
        left = [np.exp(1j * PI / 2 * t * ((n @ s.left)**2).sum(1)).sum() for t in nome(.5, y)[0]]
        print(f"theta^{sector}, z = 0, right-moving sum: largest difference", abs(
            out / left / (f2 * f3 * f6).conj() - 1).max())
        for t in (.4, .8, 1.):
            c, miss, e = s.at(t * z, 11.).value()
            print(f"t = {t}: zeta_ss / kappa^2 = {c / PI:.4f}, tail misfit {miss:.1e}, exponents",
                  e, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
