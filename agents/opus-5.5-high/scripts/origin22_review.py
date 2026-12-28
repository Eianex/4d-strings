# ruff: noqa: E501, E741
r"""Independent check of the bound of origin-21 for the D = 8 half turn that violates C (R9423, R9424)  (task origin-22).

Nothing of origin21_* is used to evaluate:  the integrand is written with theta functions and one lattice sum,
    Z = [V conj-part] ...  even w: V8, odd w: O8, characteristic coset: -S8, left (theta3^2 +- theta4^2)/2, theta2^2;   E(X) by Gauss points in tau.
Two real lattice points (one with three roots, one with seven): every second derivative, the mean over the 2 d chiral directions and over the rest.
`dual`: the inequality of the certificate at random points off its grid, with the stored dual solution (origin21_chiral.solve) and the integrals done here by adaptive quadrature.
Run: python FILE points | python FILE dual d FILE.pkl
"""
import pickle
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad

PI = np.pi
MASS = 3 / (2 * PI**2)


def th(k, t, n=14):
    m = np.arange(-n, n + 1) + (.5 if k == 2 else 0)
    return ((-1.)**np.round(m) if k == 4 else np.ones(len(m))) @ np.exp(1j * PI * t * m * m)


def eta(t):
    return np.exp(1j * PI * t / 12) * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 70)))


def coef(t):
    """Coefficient of a vector: even, odd, characteristic coset (1/2 of the projector included)."""
    t2, t3, t4 = (th(k, t) for k in (2, 3, 4))
    V, O, S = (t3**4 - t4**4) / 2, (t3**4 + t4**4) / 2, t2**4 / 2
    e, o, s = (t3**2 + t4**2) / 2, (t3**2 - t4**2) / 2, t2**2
    h = eta(t)**24 * np.conj(eta(t))**12
    V, O, S = np.conj(V), np.conj(O), np.conj(S)
    return np.array([(e * V + o * O), (o * V + e * O), -s * S]) / h / 2


def nodes(top=5., n=16):
    g, w = leggauss(n)
    out = []
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        out += [(complex(u, lo + (1 - lo) * (x + 1) / 2), 2 * wu * v * (1 - lo) / 2) for x, v in zip(g, w, strict=True)]
    for r0, r1 in ((1, 1.6), (1.6, 2.6), (2.6, top)):
        for x, v in zip(g, w, strict=True):
            out += [(complex(u, r0 + (r1 - r0) * (x + 1) / 2), v * (r1 - r0) / 2 / 20) for u in (np.arange(20) + .5) / 40]
    return out


def matrix(S, N, cut, top=3.6):
    """Second derivatives in the full left frame (16 x 2 directions) by direct integration, and the frame."""
    from origin20_energy import coset
    from origin20_room import enum, pari
    g = S.g
    w, v = np.linalg.eigh(g + 2 * (g @ N.T) @ (N @ g))
    B = np.eye(len(g))
    A = B + (B @ g @ N.T) @ N
    ev, U = np.linalg.eigh(A @ g @ A.T)
    k = ev > 1e-9
    E = (U[:, k] / np.sqrt(ev[k])).T @ A
    G = g + 2 * (g @ N.T) @ (N @ g)
    T = np.array([[int(y) for y in r] for r in pari.qflllgram(pari.matrix(len(G), len(G), [float(x) for x in ((G + G.T) / 2).ravel()]))])
    W = enum(T.astype(float) @ G @ T.T.astype(float), cut) @ T
    Z = coset(G, S.char / 2, cut)
    vec = [np.r_[W, -W], Z]
    H = np.zeros((2 * len(E),) * 2)
    data = []
    for j, x in enumerate(vec):
        n = np.einsum("ij,jk,ik->i", x, g, x)
        r, l = -x @ g @ N.T, x @ g @ E.T
        kind = np.full(len(x), 2) if j else np.round(n).astype(int) % 2
        data.append((kind, n, (r * r).sum(1), r, l))
    kind, n, x, r, l = (np.concatenate([d[i] for d in data]) for i in range(5))
    a1, a2 = np.zeros(len(n)), np.zeros(len(n))
    for t, wt in nodes(top):
        y = t.imag
        f = (coef(t)[kind] * np.exp(1j * PI * t * n - 2 * PI * y * x)).real * wt / y**5
        a1 += f * y
        a2 += f * y * y
    # tail y > top: level matched part, by weights of the lowest right energies (massless and light): done by a second value of top in the caller
    R = np.einsum("ai,aj->aij", r, l).reshape(len(n), -1)
    H = 16 * PI**2 * (R * a2[:, None]).T @ R
    H -= 4 * PI * (np.kron(np.eye(2), (l * a1[:, None]).T @ l) + np.kron((r * a1[:, None]).T @ r, np.eye(len(E))))
    return -.5 * H * MASS, E, (n, x)


def points():
    from origin20_minima import seven, three
    from origin20_test import point
    for S, name in ((three(), 3), (seven(), 7)):
        N, room = point(S, cap=1.05)
        for cut, top in ((4.5, 3.), (5., 3.), (5., 4.)):
            H, E, _ = matrix(S, N, cut, top)
            q = S.roots @ S.g @ E.T / np.sqrt(2)                       # chiral left directions
            m = np.array([[np.kron(np.eye(2)[i], a) @ H @ np.kron(np.eye(2)[i], a) for a in q] for i in (0, 1)])
            rest = (np.trace(H) - m.sum()) / (32 - m.size)
            ev = np.linalg.eigvalsh(H)
            print("roots", name, "room", round(room, 4), "cut", cut, "top", top, "mean chiral", round(m.mean(), 2), "mean rest", round(rest, 2), "lowest", round(ev[0], 1), "highest", round(ev[-1], 1), flush=True)


def psi_direct(d, j, n, x, s=5., k=2):
    """(mean over the 2 d chiral directions, mean over the rest) of one vector u of class j: sum over the vectors of A1^d included, adaptive in y, 40 points in tau_1."""
    a, b = 16 - d, 2
    m = np.arange(-12, 13)

    def cc(t):
        """Left sums over the m_i with j odd (or shifted), with 1 and P = sum m^2/2 inserted."""
        ev, od = m[m % 2 == 0], m[m % 2 == 1]
        q = np.exp(1j * PI * t)
        A = {0: (q**(ev * ev / 2)).sum(), 1: (q**(od * od / 2)).sum()}
        B = {0: (ev * ev / 2 * q**(ev * ev / 2)).sum(), 1: (od * od / 2 * q**(od * od / 2)).sum()}

        def pr(c):
            f = A[1]**c * A[0]**(d - c)
            p = (c * A[1]**(c - 1) * B[1] * A[0]**(d - c) if c else 0) + ((d - c) * A[0]**(d - c - 1) * B[0] * A[1]**c if c < d else 0)
            return f, p
        return pr(j), pr(d - j)
    u2 = n + x

    def line(y, lo):
        tot = np.zeros(2)
        us = (np.arange(40) + .5) / 80 if lo is None else lo
        for u, wu in ([(u, 1 / 40) for u in us] if lo is None else us):
            t = complex(u, y)
            (f, p), (f2, p2) = cc(t)
            c = coef(t)
            e = np.exp(1j * PI * t * n - 2 * PI * y * x)
            par = j % 2
            for val, ins, cf in ((f, p, c[par]), (f2, p2, c[2])):
                w = cf * e
                tot += wu * np.array([((16 * PI**2 * y * y * ins * x - 4 * PI * y * (b * ins + d * x * val)) * w).real / (b * d),
                                      ((16 * PI**2 * y * y * u2 * x - 4 * PI * y * (b * u2 + a * x)) * val * w).real / (b * a)])
        return tot / y**s
    g, w = leggauss(24)
    out = np.zeros(2)
    for i in (0, 1):
        out[i] = quad(lambda y, i=i: line(y, None)[i], 1, 3.2, epsabs=1e-9, epsrel=1e-8, limit=60)[0]
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        for z, v in zip(g, w, strict=True):
            y = lo + (1 - lo) * (z + 1) / 2
            out += v * (1 - lo) / 2 * line(y, [(u, 2 * wu)])
    return -.5 * MASS * out


def dual(d, path):
    from origin21_chiral import Chiral
    d, T, sol, b, _z8, _z4, total = pickle.loads(open(path, "rb").read())
    C = Chiral(d)
    c, k, wt = sol
    rng = np.random.default_rng(22)
    print("d", d, "bound on the grid", b, "corrected", total, "weights", wt)
    print(" class, u^2, u_R^2 | psi of origin-21 | direct (up to y = 3.2)")
    for j, n, x in ((d, d / 2, .6), (2, 1., .8), (1, .5, 1.3), (0, 2., .4), (3, 1.5, .9), (1, -1.5, 1.9)):
        if j <= d:
            p = C.psi(j, n, np.array([x]))[1:, 0]
            print("  ", j, n, x, np.round(p, 5), np.round(psi_direct(d, j, n, x), 5))
    worst = {}
    for lo, hi, num in ((0, 6, 6000), (6, 16, 6000), (16, 40, 4000), (40, 120, 4000), (120, 400, 2000)):
        w = -np.inf
        for _ in range(60):
            j = int(rng.integers(d + 1))
            m = int(rng.integers(-hi // 2, hi // 2 + 1))
            n = j / 2 + 2 * m
            r = [q for q in C.points(hi, dx=.5) if q[0] == j and abs(q[1] - n) < 1e-9]
            if not r:
                continue
            a0, a1 = r[0][2][0], r[0][2][-1]
            x = a0 + (a1 - a0) * rng.random(num // 60)
            x = x[(n + 2 * x >= lo) & (n + 2 * x <= hi)]
            if len(x):
                v = c @ C.functionals(j, n, x, T)[k] + wt @ C.psi(j, n, x)[[1, 2]]
                w = max(w, v.max())
        worst[lo, hi] = w
    print(" largest left side of the inequality at random points off the grid, by u^2 + 2 u_R^2:", {k: float(f"{v:.3g}") for k, v in worst.items()})


if __name__ == "__main__":
    points() if sys.argv[1] == "points" else dual(int(sys.argv[2]), sys.argv[3])
