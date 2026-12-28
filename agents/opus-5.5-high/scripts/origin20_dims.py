# ruff: noqa: E501, E741
r"""The same string without supersymmetry in every dimension: E8 x E8 with h = (-1)^F e(p.delta) on a torus with left = right lattice M of rank n = 10 - D  (task origin-20).

One-loop mass^2 of a scalar J_a psi_i (J_a in a simple factor of the group, or a direction of the torus):
    m^2 ~ -(1/2) int d^2 tau tau_2^(-(D+2)/2) [16 pi^2 tau_2^2 <x_a x_i> - 4 pi tau_2 <x_a + x_i>],   x_a = (left momentum along a)^2, x_i = (right momentum along i)^2.
The scalars kept by a turn of the right side are some of these; the pairs that turn the plane of psi give nothing (origin-18).  Units of origin-18 for a quotient of order 2 k: factor 1/k.
`w_R^2`: least right momentum of a scalar of h; below 1 a tachyon, equal to 1 massless.
Control: strings 1005 and 1114 (D = 4, k = 3, M = E6): +40.6 and +62.4 (nosusy-z3).
Run: python FILE
"""
import itertools
import sys

import numpy as np
from nosusy_z3_model import e8
from numpy.polynomial.legendre import leggauss

PI = np.pi
MASS = 3 / (2 * PI**2)
ROOT = np.array([1., 1, 0, 0, 0, 0, 0, 0])
DELTA = {"1": 0 * ROOT, "E7": ROOT / 2, "D8": np.array([1., 0, 0, 0, 0, 0, 0, 0])}
E8 = e8(8)
CAP = 8.01                                                             # largest norm kept in each block


def cartan(t):
    n = int(t[1:])
    a = 2 * np.eye(n)
    ed = [(i, i + 1) for i in range(n - 1)] if t[0] == "A" else [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)] if t[0] == "D" else [(i, i + 1) for i in range(n - 2)] + [(2, n - 1)]
    for i, j in ed:
        a[i, j] = a[j, i] = -1
    return a


def dual_vectors(t, cap):
    """Vectors of the dual lattice (coordinates with v.v the norm) and their class."""
    a = np.eye(1) * 2
    names = t.split("+")
    a = np.zeros((0, 0))
    for x in names:
        c = cartan(x) if x != "A1" else np.array([[2.]])
        a = np.block([[a, np.zeros((len(a), len(c)))], [np.zeros((len(c), len(a))), c]])
    from origin20_room import enum
    b = np.linalg.inv(a)
    v = enum(b, cap)
    v = np.r_[np.zeros((1, len(a)), int), v, -v]                       # Dynkin labels
    # class: labels mod the rows of a
    inv = np.round(np.linalg.inv(a) @ np.eye(len(a)) * round(np.linalg.det(a))).astype(int)
    cl = (v @ inv) % round(np.linalg.det(a))
    keys, idx = np.unique(cl, axis=0, return_inverse=True)
    return v @ np.linalg.cholesky(b), idx.ravel(), len(keys)


class Series:
    """Sum of weight x q^(norm/2)."""

    def __init__(self, norm, *w):
        u, i = np.unique(np.round(norm, 5), return_inverse=True)
        self.n, self.w = u, np.array([np.bincount(i.ravel(), x, len(u)) for x in w])

    def __call__(self, t):
        return self.w @ np.exp(1j * PI * t * self.n)


def split(roots, dim):
    """{name: (projector, rank)} of the simple factors of a set of roots, and of the rest of the space."""
    out, left, used = {}, list(range(len(roots))), np.zeros((dim, dim))
    G = np.abs(roots @ roots.T) > .1 if len(roots) else None
    while left:
        comp = new = {left[0]}
        while new:
            new = {int(j) for i in new for j in np.flatnonzero(G[i])} - comp
            comp = comp | new
        left = [i for i in left if i not in comp]
        x = roots[sorted(comp)]
        p = np.linalg.pinv(x) @ x
        r, m = round(np.trace(p)), len(x)
        name = f"A{r}" if m == r * (r + 1) else f"E{r}" if (r, m) in ((6, 72), (7, 126), (8, 240)) else f"D{r}"
        while name in out:
            name += "'"
        out[name] = (p, r)
        used = used + p
    r = round(dim - np.trace(used))
    if r:
        out["U1"] = (np.eye(dim) - used, r)
    return out


def shifted_series(x, cl, nc, d, cap=CAP):
    """Vectors x (classes cl) and x + d: ({(shift, phase): [Series(count, x_a for each factor) for each class]}, factors)."""
    x0 = x[np.abs((x * x).sum(1) - 2) < 1e-6]
    zero = cl[np.flatnonzero((x * x).sum(1) < 1e-9)[0]]
    x0 = x0[cl[np.abs((x * x).sum(1) - 2) < 1e-6] == zero]
    f = split(x0[np.abs(x0 @ d - np.round(x0 @ d)) < 1e-6], x.shape[1])
    out = {}
    for s in (0, 1):
        y = x + s * d
        n = (y * y).sum(1)
        k = n < cap
        g = [((y[k] @ p) * y[k]).sum(1) / r for p, r in f.values()]
        for ph in (0, 1):
            e = np.cos(2 * PI * x[k] @ d) if ph else np.ones(k.sum())
            out[s, ph] = [Series(n[k][cl[k] == c], *[z[cl[k] == c] for z in [e] + [e * z for z in g]]) for c in range(nc)]
    return out, f


def eta(t):
    q = np.exp(2j * PI * t)
    return np.exp(1j * PI * t / 12) * np.prod(1 - q**np.arange(1, 60))


def th(k, t):
    n = np.arange(-9, 10)
    m = n + .5 if k == 2 else n
    return ((-1.)**n if k == 4 else 1 + 0 * n) @ np.exp(1j * PI * t * m * m)


def nodes(D, n=8, top=9.):
    """(tau, weight); the tail above top with the power tau_2^(1 - (D + 2)/2) of massless states."""
    g, w = leggauss(n)
    out = []
    for a, wa in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - a * a)
        for b, wb in zip(lo + (1 - lo) * (g + 1) / 2, (1 - lo) / 2 * w, strict=True):
            out.append((complex(a, b), 2 * wa * wb))
    g, w = leggauss(14)
    for u, wu in zip((g + 1) / 2 * (1 - 1 / top) + 1 / top, w / 2 * (1 - 1 / top), strict=True):  # u = 1/tau_2
        out += [(complex((j + .5) / 12, 1 / u), wu / u**2 / 6) for j in range(6)]
    if D > 2:
        out += [(complex((j + .5) / 12, top), top / ((D + 2) / 2 - 2) / 6) for j in range(6)]
    return out


def shifts(M):
    """Order 2 shifts of the left lattice M: one of each (norm, group)."""
    v, cl, _ = dual_vectors(M, 8.01)
    n = (v * v).sum(1)
    zero = cl[n < 1e-9][0]
    r = v[(cl == zero) & (np.abs(n - 2) < 1e-6)]
    out = {}
    for x in v[cl == zero]:
        m = (x @ x) / 4
        if any(((x + 2 * y) @ (x + 2 * y)) / 4 < m - 1e-6 for y in np.r_[r, -r]):
            continue
        g = " ".join(sorted(split(r[np.abs((r @ x / 2) % 1) < 1e-6], v.shape[1])))
        out.setdefault((round(m, 3), g), x / 2)
    return out


def masses(d1, d2, M, D, dM=None):
    """({factor: mass^2 of the whole string}, parts, least w_R^2 of the scalars of h, is there a scalar of h of energy -1/2 without momentum)."""
    v, cl, nc = dual_vectors(M, CAP)
    assert v.shape[1] == 10 - D
    dM = np.zeros(10 - D) if dM is None else dM
    one = np.zeros(len(E8), int)
    (s1, f1), (s2, f2), (s3, f3) = shifted_series(E8, one, 1, DELTA[d1]), shifted_series(E8, one, 1, DELTA[d2]), shifted_series(v, cl, nc, dM)
    n = (v * v).sum(1)
    tor = [Series(n[cl == c], np.ones((cl == c).sum()), n[cl == c] / (10 - D)) for c in range(nc)]
    names = [x + " (1)" for x in f1] + [x + " (2)" for x in f2] + [x + " (M)" for x in f3]
    res = np.zeros((4, len(names)))
    dd = DELTA[d1] @ DELTA[d1] + DELTA[d2] @ DELTA[d2] + dM @ dM
    assert abs(dd - round(dd)) < 1e-6

    def inserted(s, ph, t):
        """Rows (sum x_a, sum x_i, sum x_a x_i) over the lattice."""
        a, b = s1[s, ph][0](t), s2[s, ph][0](t)
        L, R = [x(t) for x in s3[s, ph]], [np.conj(x(t)) for x in tor]
        g, gi = (np.array([sum(x[j] * y[k] for x, y in zip(L, R, strict=True)) for j in range(len(f3) + 1)]) for k in (0, 1))
        xa = [(x * b[0] * g[0], x * b[0] * gi[0]) for x in a[1:]] + [(a[0] * x * g[0], a[0] * x * gi[0]) for x in b[1:]] + [(a[0] * b[0] * x, a[0] * b[0] * y) for x, y in zip(g[1:], gi[1:], strict=True)]
        return np.array([[x, a[0] * b[0] * gi[0], y] for x, y in xa])
    for t, w in nodes(D):                                               # sums at tau + 1: each vector times e(p^2/2)
        E = 1 / (eta(t)**24 * np.conj(eta(t))**12)
        S8 = np.conj(th(2, t)**4 / 2)
        O8 = np.conj((th(3, t)**4 + th(4, t)**4) / 2)                  # V8 = S8 (Jacobi)
        u0, u1, h0, h1 = inserted(0, 0, t), inserted(0, 1, t), inserted(1, 0, t), inserted(1, 0, t + 1)
        y = t.imag
        for k, (c, z) in enumerate(((S8, (u0 + u1) / 2), (-S8, (u0 - u1) / 2), (O8, (h0 - h1) / 2), (-S8, (h0 + h1) / 2))):
            res[k] += -.5 * w * y**(-(D + 2) / 2) * (c * E * (16 * PI**2 * y * y * z[:, 2] - 4 * PI * y * (z[:, 0] + z[:, 1]))).real
    res *= MASS
    lo, free = 9., False
    for c in range(nc):
        for x, y, l in itertools.product(s1[1, 0][0].n, s2[1, 0][0].n, s3[1, 0][c].n):
            rr = x + y + l - 1
            if rr > -1e-6 and np.abs(tor[c].n - rr).min() < 1e-4:
                if rr < 1e-6:
                    free = True
                else:
                    lo = min(lo, rr)
    return dict(zip(names, res.sum(0), strict=True)), dict(zip(names, res.T, strict=True)), lo, free


if __name__ == "__main__" and sys.argv[1:] == ["check"]:                # strings 1005 and 1114 of nosusy-z3: +40.63 +- 1.16 and +62.4 +- 1.2 for their scalars, all in the E7 factors
    sh = shifts("E6")
    for (m, g), dM in sh.items():
        d2 = "E7" if abs(m - 1) < 1e-6 else "D8"
        if m:
            r, parts, lo, _ = masses("E7", d2, "E6", 4, dM)
            print("E6 shift", m, g, "with E7 and", d2, {k: round(v / 3, 2) for k, v in r.items()}, "least w_R^2", lo)
elif __name__ == "__main__":
    print("masses^2 of the whole string (factor 1/k for a quotient of order 2k); [parts: V8, S8, O8 = scalars of h, C8]")
    for M, D in (("A2", 8), ("A1+A1", 8), ("D4", 6), ("A2+A2", 6), ("E6", 4), ("A2+A2+A2", 4), ("D6", 4)):
        sh = shifts(M)
        for d1, d2 in (("1", "1"), ("1", "E7"), ("1", "D8"), ("E7", "E7"), ("E7", "D8"), ("D8", "D8")):
            for (m, g), dM in sh.items():
                dd = DELTA[d1] @ DELTA[d1] + DELTA[d2] @ DELTA[d2] + m
                if abs(dd - round(dd)) > 1e-6 or dd == 0:
                    continue
                r, parts, lo, free = masses(d1, d2, M, D, dM)
                head = f"D = {D} M = {M:9s} delta ({d1}, {d2}, {g}) norm {dd:.0f}: least w_R^2 of h {lo:.3f}" + (", 1/2-tachyon without momentum" if free else "")
                if lo < 1 - 1e-6:
                    print(head, "TACHYON", flush=True)
                    continue
                print(head, "\n      ", {k: f"{v:.0f} [{' '.join(f'{x:.0f}' for x in parts[k])}]" if abs(v) < 1e6 else "charged tachyon" for k, v in r.items()}, flush=True)
