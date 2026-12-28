# ruff: noqa: E501, E741
r"""One-loop energy, slope and masses at any point of the space of the D = 8 half-turn strings  (task origin-20; space in origin20_room.py).

    Z_h = (1/2) [ V8 Theta_even + O8 Theta_odd - S8 (Theta_s + Theta_c) ] / (eta^24 conj(eta)^12),   lattice Z^2 (lambda) + K,
so V(P) = const + sum over w in K of phi_(w^2)(w_R^2) + sum over the characteristic coset K + c/2 of phi^s_(s^2)(s_R^2):  one function of one variable per norm.
V = -(1/2) int d^2 tau / tau_2^5 Z, in units M_s^8/(2 pi)^8 (as origin19_half_energy.energy).  Vectors with w^2 + 2 w_R^2 <= CUT; the rest is almost constant (checked by moving CUT).
Slope and second derivative along N -> exp(X):   w_R^2 changes by  2 r.X l + |X l|^2 + |X^T r|^2   (l, r = left and right parts).
Run: python FILE            (controls: strings A and B of origin-19)
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from origin20_room import Space, enum, pari
from scipy.interpolate import CubicSpline
from scipy.special import expn

PI = np.pi
NQ = 14                                                                # powers of q kept


def series():
    """Coefficients in powers of q^(1/2) (theta_3, theta_4: q^(n^2/2)), and q^(1/8) taken out of theta_2."""
    M = 2 * NQ
    t3, t4, t2 = np.zeros(M), np.zeros(M), np.zeros(M)
    for n in range(-6, 7):
        if n * n < M:
            t3[n * n] += 1
            t4[n * n] += (-1)**n
        k = n * (n + 1)                                                # (n + 1/2)^2/2 = k/2 + 1/8
        if k < M:
            t2[k] += 1
    mul = lambda a, b: np.convolve(a, b)[:M]                          # noqa: E731
    inv = np.zeros(M)
    inv[0] = 1
    for n in range(1, NQ):                                             # 1/prod (1 - q^n)
        for k in range(2 * n, M):
            inv[k] += inv[k - 2 * n]
    e12 = inv
    for _ in range(11):
        e12 = mul(e12, inv)
    p = lambda a, n: a if n == 1 else mul(a, p(a, n - 1))             # noqa: E731
    V8, O8, S8 = (p(t3, 4) - p(t4, 4)) / 2, (p(t3, 4) + p(t4, 4)) / 2, p(t2, 4) / 2
    le, lo = (p(t3, 2) + p(t4, 2)) / 2, (p(t3, 2) - p(t4, 2)) / 2
    e24 = mul(e12, e12)
    # left (from q^-1) and right (from q^-1/2); theta_2^2 = q^(1/4) .., theta_2^4 = q^(1/2) ..
    s = np.zeros(M)
    s[1:] = mul(S8, e12)[:-1]
    return {"e": [(mul(le, e24), mul(V8, e12)), (mul(lo, e24), mul(O8, e12))], "o": [(mul(lo, e24), mul(V8, e12)), (mul(le, e24), mul(O8, e12))], "s": [(-mul(p(t2, 2), e24), s)]}


SER = series()


class Phi:
    """phi_n(x) and its derivatives; kind 'e', 'o' (n = w^2) or 's' (n = s^2, left energy + 1/8 + 1/8)."""

    def __init__(self, kind, n, xmax, tach=False):
        lo = 1. if (n in (0, 1) and kind != "s") else max(0., -n)
        self.lo, self.ok = lo, xmax > lo
        if not self.ok:
            return
        x = lo + (xmax - lo) * np.linspace(0, 1, 500)**1.5
        g, w = leggauss(8)
        out = np.zeros((3, len(x)))
        sh = .25 if kind == "s" else 0.
        for L, R in SER[kind]:
            L = L if kind != "s" else L
            for i in np.flatnonzero(L):                                # tau_2 > 1: equal energies
                el = -1 + sh + i / 2                                   # + (n + x)/2 = -1/2 + j/2 + x/2
                j = 2 * (el + n / 2) + 1
                if abs(j - round(j)) < 1e-9 and 0 <= round(j) < len(R) and R[round(j)]:
                    a = 4 * PI * (-.5 + round(j) / 2 + x / 2)
                    c = L[i] * R[round(j)]
                    a = np.maximum(a, 0)
                    d = 2 * PI
                    out += c * np.array([expn(5, a), -d * expn(4, a), d * d * expn(3, a)])
        for a, wa in zip((g + 1) / 4, w / 4, strict=True):             # the rest of the domain, tau_1 in (0, 1/2), doubled
            b0 = np.sqrt(1 - a * a)
            for b, wb in zip(b0 + (1 - b0) * (g + 1) / 2, (1 - b0) / 2 * w, strict=True):
                qh = np.exp(1j * PI * complex(a, b))
                pw = qh**np.arange(len(L))
                f = sum((pw @ L) * np.conj(pw @ R) for L, R in SER[kind]) * qh**(-2 + 2 * sh + n) / np.conj(qh)
                v = 2 * wa * wb / b**5 * f.real * np.exp(-2 * PI * b * x)
                out += np.array([v, -2 * PI * b * v, (2 * PI * b)**2 * v])
        self.f = CubicSpline(x, -.5 * .5 * out.T)                      # 1/2 of the projector on h

    def __call__(self, x):
        if x.min() < self.lo - 2e-4:
            raise ValueError("tachyon")
        return self.f(np.maximum(x, self.lo)).T


class Psi(Phi):
    """The same for the sum of the second derivatives over all 2 n_L directions: psi_n(x) = 4 x (n + x) phi'' + 2 (2 (n + x) + n_L x) phi'."""
    left = 16

    def __init__(self, kind, n, xmax):
        super().__init__(kind, n, xmax)
        if self.ok:
            x = self.f.x
            v = self.f(x).T
            d3 = self.f(x, 1).T[2]
            p = 4 * x * (n + x) * v[2] + 2 * (2 * (n + x) + self.left * x) * v[1]
            q = 4 * (n + 2 * x) * v[2] + 4 * x * (n + x) * d3 + 2 * (2 + self.left) * v[1] + 2 * (2 * (n + x) + self.left * x) * v[2]
            f = CubicSpline(x, q)
            self.f = CubicSpline(x, np.array([p, q, f(x, 1)]).T)


TABLE = {}


def phi(kind, n, x, cut, cls=Phi):
    k = (kind, round(4 * n), cut, cls)
    if k not in TABLE:
        TABLE[k] = cls(kind, n, (cut - n) / 2 + .01)
    return TABLE[k](x)


def lll(G):
    return np.array([[int(y) for y in r] for r in pari.qflllgram(pari.matrix(len(G), len(G), [float(x) for x in ((G + G.T) / 2).ravel()]))])


def coset(G, c, bound):
    """Vectors v = c + integers with v G v <= bound."""
    T = lll(G)
    B = T.astype(float) @ G @ T.T.astype(float)
    c = np.linalg.solve(T.T.astype(float), c)
    n = len(B)
    L = np.linalg.cholesky(B)
    X, R = np.zeros((1, 0)), np.array([float(bound)])
    for j in range(n - 1, -1, -1):
        m = X @ L[j + 1:, j][::-1] / L[j, j] if j < n - 1 else np.zeros(1)
        r = np.sqrt(np.maximum(R, 0)) / L[j, j]
        lo, hi = np.ceil(-m - r - c[j] - 1e-9), np.floor(-m + r - c[j] + 1e-9)
        k = np.maximum(hi - lo + 1, 0).astype(int)
        i = np.repeat(np.arange(len(X)), k)
        x = lo[i] + np.arange(len(i)) - np.repeat(np.cumsum(k) - k, k) + c[j]
        X, R = np.c_[X[i], x], R[i] - ((x + m[i]) * L[j, j])**2
    return X[:, ::-1] @ T


class Energy(Space):
    def __init__(self, g, roots=(), char=None, cut=5.):
        super().__init__(g, roots)
        self.char, self.cut = np.asarray(char, float), cut             # characteristic vector (coordinates)

    def terms(self, N, cut=None):
        """List of (class, l, r, multiplicity, norm)."""
        cut = cut or self.cut
        G = self.g + 2 * (self.g @ N.T) @ (N @ self.g)
        T = lll(G)
        w = enum(T.astype(float) @ G @ T.T.astype(float), cut) @ T
        s = coset(G, self.char / 2, cut - .5)
        s = s[s @ self.g @ N[0] * 1. + 1e-3 * (s @ np.sqrt(np.arange(2, 2 + len(self.g)))) > 0]
        return w, s

    cls, sign = Phi, 1

    def value(self, N, order=2, cut=None, E=None):
        """(energy, slope, second derivative) in the frame E of left directions; X is (2, len(E))."""
        cut = cut or self.cut
        E = self.left(N) if E is None else E
        out = [0., np.zeros(2 * len(E)), np.zeros((2 * len(E),) * 2)]
        for v, kinds in zip(self.terms(N, cut), ("w", "s"), strict=True):
            n = np.einsum("ij,ij->i", v @ self.g, v)
            r, l = -(v @ self.g) @ N.T, v @ self.g @ E.T
            x = (r * r).sum(1)
            for m in np.unique(np.round(4 * n)):
                k = np.abs(4 * n - m) < .1
                kd = "s" if kinds == "s" else "e" if m % 8 == 0 else "o"
                f = 2 * self.sign * phi(kd, m / 4, x[k], cut, self.cls)
                out[0] += f[0].sum()
                if order:
                    A = np.einsum("ai,aj->aij", r[k], l[k]).reshape(k.sum(), -1)
                    out[1] += 2 * f[1] @ A
                    if order > 1:
                        out[2] += 4 * (A * f[2][:, None]).T @ A
                        out[2] += 2 * np.kron(np.eye(2), (l[k] * f[1][:, None]).T @ l[k]) + 2 * np.kron((r[k] * f[1][:, None]).T @ r[k], np.eye(len(E)))
        return out

    def move(self, N, X, E):
        """exp of the boost X (2, len(E))."""
        u, s, vt = np.linalg.svd(X, full_matrices=False)
        return (u * np.cosh(s)) @ u.T @ N - (u * np.sinh(s)) @ vt @ E


# mass^2 in the units of origin-18/19: M^2 = FAC * V'' with V in M_s^8/(2 pi)^8
MASS = 3 / (2 * PI**2)
