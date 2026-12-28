# ruff: noqa: E501, E741
r"""One-loop slope of an untwisted flat direction from theta functions only: second method, independent of nosusy_fall_lattice  (task nosusy-htypes).

Parent string: left lattice L (rank 22, L*/L = Z3), right E6, h = (-1)^F e(p.delta).  With p in L* + a delta of class j, q in E6* of class j and th_i = Jacobi:
    Z = (1/2) [ conj(th2^4) S(0, 1) + conj(th4^4) S(1, 0) - conj(th3^4) S(1, 1) ] / (eta^24 conj(eta)^12),
    S(0, 1) = sum (-1)^(2 p.delta) x, S(1, 0) = sum x, S(1, 1) = sum (-1)^(p^2 - q^2) x  over a = 0, 1, 1,   x = q^(p^2/2) conj q^(q^2/2).
So in the h sector p^2 - q^2 = 2 are massless fermions and p^2 - q^2 = 1 scalars.
The boost that mixes a left plane (complex z, |z|^2 = part of p^2) with a right plane w changes the weight exp(-2 pi tau_2 n), n = |z|^2 + .., so
    P'' = int d^2tau / tau_2^3 < s^2 2 |z|^2 |w|^2 - s 2 (|z|^2 + |w|^2) >,  s = 2 pi tau_2,   slope = -P'' / (8 pi^2)    (units of nosusy_fall_table).
Left sums: products of A2 theta functions (component = planes with glue words), |z|^2 inserted in one plane; |w|^2 = q^2 / 3 by symmetry.
tau_2 > top: q-series of both sides, level matching done exactly.
"""
import itertools

import numpy as np
from scipy.special import expn

PI = np.pi
AL = np.array([[1., -1, 0], [0, 1, -1]])
WL = (2 * AL[0] + AL[1]) / 3
TETRA = [t for t in itertools.product(range(3), repeat=4) if (t[0] + t[1] + t[2]) % 3 == 0 and (t[1] + 2 * t[2] + t[3]) % 3 == 0]
N = np.stack(np.meshgrid(*[np.arange(-7, 8)] * 2, indexing="ij"), -1).reshape(-1, 2)


def planar(tau, sh, ph, B=AL, W=WL):
    """[(theta, theta with |x|^2)] of the classes 0, 1, 2 of A2 + sh, phase e(x.ph)."""
    out = []
    for c in range(3):
        x = N @ B + c * W + sh
        n = (x * x).sum(1)
        y = np.exp(1j * PI * tau * n + 2j * PI * (x @ ph))
        out.append((y.sum(), (n * y).sum()))
    return np.array(out)


def comp(kind, tau, sh, ph, mark=None):
    """Theta functions of the classes 0, 1, 2 of A2, E6 (words k, k + g, k + 2g) or E8 (tetracode); |z|^2 inserted in plane `mark` if given."""
    n = len(sh) // 3
    T = [planar(tau, sh[3 * k:3 * k + 3], ph[3 * k:3 * k + 3])[:, int(mark == k)] for k in range(n)]
    if kind == "A2":
        return T[0]
    if kind == "E6":
        return np.array([sum(T[0][k] * T[1][(k + g) % 3] * T[2][(k + 2 * g) % 3] for k in range(3)) for g in range(3)])
    return np.array([sum(T[0][t[0]] * T[1][t[1]] * T[2][t[2]] * T[3][t[3]] for t in TETRA), 0, 0])


def eta(tau):
    q = np.exp(2j * PI * tau)
    return np.exp(2j * PI * tau / 24) * np.prod(1 - q**np.arange(1, 60))


def jac(tau):
    q = np.exp(1j * PI * tau)
    n = np.arange(-9, 10)
    return (q**((n + .5)**2)).sum()**4, (q**(n * n)).sum()**4, ((-1.)**n * q**(n * n)).sum()**4


class Parent:
    """types, star = [(word, class j)] of L*, d = delta, (c, k) = component and plane with the three charges."""

    def __init__(self, types, star, d, c, k=0):
        self.t, self.star, self.d, self.c, self.k = types, star, np.array(d, float), c, k
        self.off = np.cumsum([0, *({"A2": 3, "E6": 9, "E8": 12}[t] for t in types)])
        self.o = np.zeros(3)

    def left(self, tau, a, b):
        """[S_j, S_j with |z|^2] / eta^24, without the phase of the right side: for (1, 1) the factor is (-1)^(p^2)."""
        t = tau + 1 if (a, b) == (1, 1) else tau
        out = np.zeros((2, 3), complex)
        T = []
        for i, k in enumerate(self.t):
            s = slice(self.off[i], self.off[i + 1])
            z = np.zeros(self.off[i + 1] - self.off[i])
            x = a * self.d[s], (self.d[s] if (a, b) == (0, 1) else z)
            u = comp(k, t, *x)
            T.append((u, comp(k, t, *x, mark=self.k) if i == self.c else u))
        for w, j in self.star:
            out[0, j] += np.prod([T[i][0][g] for i, g in enumerate(w)])
            out[1, j] += np.prod([T[i][1][g] for i, g in enumerate(w)])
        return out / eta(tau)**24

    def right(self, tau, a, b):
        """Same for the right side (to be conjugated); |w|^2 = q^2 / 3."""
        t = tau + 1 if (a, b) == (1, 1) else tau
        T = [planar(t, self.o, self.o) for _ in range(1)][0]
        u = np.array([sum(T[k, 0] * T[(k + g) % 3, 0] * T[(k + 2 * g) % 3, 0] for k in range(3)) for g in range(3)])
        v = np.array([sum(T[k, 1] * T[(k + g) % 3, 0] * T[(k + 2 * g) % 3, 0] for k in range(3)) for g in range(3)])
        t2, t3, t4 = jac(tau)
        return np.array([u, v]) * {(0, 1): t2, (1, 0): t4, (1, 1): -t3}[a, b] / eta(tau)**12

    def integrand(self, tau):
        s, p2, z = 2 * PI * tau.imag, 0, 0
        for ab in ((0, 1), (1, 0), (1, 1)):
            (l, lz), (r, rw) = self.left(tau, *ab), np.conj(self.right(tau, *ab))
            z += (l * r).sum() / 2
            p2 += (s * s * 2 * lz * rw - 2 * s * (lz * r + l * rw)).sum() / 2
        return np.array([z, p2])

    def series(self, f, y, m=12, M=24):
        """f(x + i y) = sum c_k q^(k/12), k from -12: coefficients (period 12 in x, 12 M points)."""
        n = m * M
        v = np.array([f(complex(m * i / n, y)) for i in range(n)])
        k = np.arange(-12, 48)
        e = np.exp(-2j * PI * np.outer(k, np.arange(n)) / n)
        return k / 12, (np.tensordot(e, v, 1) / n) * np.exp(2 * PI * y * k / 12).reshape(-1, *[1] * (v.ndim - 1))

    def slope(self, top=1.3, n=12):
        """(P, slope)."""
        xs, wx = np.polynomial.legendre.leggauss(n)
        out = np.zeros(2)
        for x, w in zip(xs / 2, wx / 2, strict=True):
            lo = np.sqrt(1 - x * x)
            for y, v in zip(lo + (top - lo) * (xs + 1) / 2, wx * (top - lo) / 2, strict=True):
                out += w * v / y**3 * self.integrand(complex(x, y)).real
        for ab in ((0, 1), (1, 0), (1, 1)):
            k, l = self.series(lambda t, ab=ab: self.left(t, *ab), .6)
            _, r = self.series(lambda t, ab=ab: self.right(t, *ab), .6)
            for i, h in enumerate(k):                                    # left level = right level
                if h < -1e-9:
                    continue
                m = 4 * PI * h * top                                      # exp(-4 pi h tau_2)
                e = [expn(j, m) if m else 1 / (j - 1) if j > 1 else 0 for j in (1, 2, 3)]
                a, b, c, d = (np.sum(l[i, u] * np.conj(r[i, v])).real / 2 for u, v in ((0, 0), (1, 1), (1, 0), (0, 1)))
                out[0] += a * e[2] / top**2
                if not m and abs(b) > 1e-6:
                    raise ValueError("massless state with both momenta")
                out[1] += 2 * (2 * PI)**2 * b * e[0] - 4 * PI * (c + d) * e[1] / top
        return out[0], -out[1] / 8 / PI**2


E6E6E6A2A2 = ("E6", "E6", "E6", "A2", "A2"), [((*t[:3], (t[3] + k) % 3, (2 * t[3] + k) % 3), k) for t in TETRA for k in range(3)]
E8E8E6 = ("E8", "E8", "E6"), [((0, 0, j), j) for j in range(3)]

if __name__ == "__main__":
    import nosusy_fall_lattice as nf
    import nosusy_fall_table as ft
    E0 = nf.eight(12.)
    for kinds, a2, c in ((("E6", "E6", "D5"), (1, 1), 0), (("E6", "E6", "D5"), (1, 1), 2), (("D5", "D5", "D5"), (1, 1), 0), (("A5", "A5", "A5"), (1, 0), 0), (("A5", "A5", "D5"), (1, 1), 0), (("E6", "A5", "A5"), (1, 1), 0)):
        t = ft.Type(kinds, a2, c)
        for n in (10, 14):
            print(kinds, a2, c, "theta:", np.round(Parent(*E6E6E6A2A2, t.d, c).slope(n=n), 4), end="  ")
        print("old:", round(float(-t.second(E0) / 8 / PI**2), 4), flush=True)
