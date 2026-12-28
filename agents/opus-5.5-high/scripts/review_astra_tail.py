# ruff: noqa: E501, E731, E741
"""Independent quadruple precision value of the tail y v(y) of the D = 8 curvature kernel (review of R2427-R2430, candidate limit -512/3).

Kernel (3) of notes/astra-double-cusp.md, coded again: the period is found by Newton in the nome after moving the cubic ratio to the
chart where it is smallest, with the vector (X, Y), (P, R) turned by the same constant matrix.  The integrable singularity at the lattice
points is removed by r = s^4.  Needs a machine where numpy longdouble is IEEE quadruple (aarch64).
Run: PYTHONPATH=agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/review_astra_tail.py [heights]
"""
import sys

import numpy as np

R, C = np.longdouble, np.clongdouble
PI = R("3.14159265358979323846264338327950288419716939937510")
I2PI = C(2j) * PI
W = C(-R(1) / 2 + 1j * np.sqrt(R(3)) / 2)
S3 = np.sqrt(R(3))
BOX = 8


def e(x):
    return np.exp(I2PI * x)


def hexagon(m, c, u, tau):
    """sum over (i, j) in Z^2 + c (2, 1)/3 of q^(i^2 - i j + j^2) e(m u (i + j))."""
    rows = {}
    for i in range(-BOX, BOX + 1):
        for j in range(-BOX, BOX + 1):
            a, b = 3 * i + 2 * c, 3 * j + c
            key = (a * a - a * b + b * b) // 3, (a + b) // 3
            rows[key] = rows.get(key, 0) + 1
    out = np.zeros(u.shape, C)
    for (n3, k), mult in rows.items():
        if n3 <= 3 * BOX * BOX // 2:
            out += mult * e(tau * R(n3) / 3 + k * m * u)
    return out


def theta1(z, tau):
    return sum((-1)**n * e(tau * R((2 * n + 1)**2) / 8 + z * R(2 * n + 1) / 2) for n in range(-9, 9)) * C(-1j)


def eta(tau):
    return e(tau / 24) * np.prod([1 - e(tau * n) for n in range(1, 40)])


def shells(k, top):
    """Number of points of A2 + k w with 3 x (half norm) = n."""
    v = np.zeros(top + 1, dtype=object)
    for i in range(-top - 2, top + 3):
        for j in range(-top - 2, top + 3):
            a, b = 3 * i + 2 * k, 3 * j + k
            n = (a * a - a * b + b * b) // 3
            if n <= top:
                v[n] += 1
    return v


class Lattice:
    """Layers of N at SU(3)^9: 3 A, 3 B and multiplicity."""

    def __init__(self, cap=14):
        top = 3 * cap
        t, c = shells(0, top), shells(1, top)

        def mul(*x):
            o = x[0]
            for y in x[1:]:
                o = np.convolve(o, y)[:top + 1]
            return o
        e0, e1 = mul(t, t, t) + 2 * mul(c, c, c), 3 * mul(t, c, c)
        left = mul(e0, e0, e0) + 2 * mul(e1, e1, e1), 6 * mul(e0, e1, e1)
        m = np.outer(left[0], t) + np.outer(left[1], c)
        i, j = np.indices(m.shape)
        m = np.where((i + j <= top) & (i + j > 0), m, 0)
        a, b = i.astype(R) / 3, j.astype(R) / 3
        m = m.astype(R)
        self.top, self.t, self.c = top, t.astype(R), c.astype(R)
        # polynomial in d of the boosted layer: h (p' + d p) + w (p'' + 2 d p' + d^2 p), p = c0 + 2 b c1 + 4 b^2 c2
        h, w = a / 9 + b, a * b / 9
        self.k = [[m * x for x in y] for y in (
            (0 * b, h, w),
            (2 * h, 2 * b * h + 4 * w, 2 * b * w),
            (8 * b * h + 8 * w, 4 * b * b * h + 16 * b * w, 4 * b * b * w))]


def kernel(z, tau, lat):
    """Curvature kernel at the points z (any image)."""
    u = z.astype(C) / 3
    X, Y, P, Q = hexagon(1, 0, u, tau), hexagon(1, 1, u, tau), hexagon(2, 0, u, tau), hexagon(2, 1, u, tau)
    for _ in range(12):                                                                  # chart with the least |Y/X|
        best, pick = abs(Y / X), np.full(u.shape, -1)
        for n in range(3):
            y = Y * W**n
            v = abs((X - y) / (X + 2 * y))
            pick, best = np.where(v < best * (1 - R(1e-12)), n, pick), np.minimum(best, v)
        if (pick < 0).all():
            break
        ph = W**np.maximum(pick, 0)
        go = pick >= 0
        X, Y = np.where(go, (X + 2 * ph * Y) / S3, X), np.where(go, (X - ph * Y) / S3, Y)
        P, Q = np.where(go, (P + 2 * ph * Q) / S3, P), np.where(go, (P - ph * Q) / S3, Q)
    s = Y / X
    n = np.arange(lat.top + 1)
    pw = lambda x: x[:, None]**n                                                          # noqa: E731
    v = s / 3
    for _ in range(9):                                                                   # Newton for B(v)/A(v) = s, v = e(T/3)
        p = pw(v)
        a, b = p @ lat.t, p @ lat.c
        da, db = p @ (lat.t * n) / v, p @ (lat.c * n) / v
        v = v - (b - s * a) / (db - s * da)
    p = pw(v)
    A, B = p @ lat.t, p @ lat.c
    kernel.err = max(getattr(kernel, "err", 0), float((abs(B / A - s) / abs(s)).max()))
    DA, DB = p @ (lat.t * n) * R(2) / 3, p @ (lat.c * n) * R(2) / 3
    H = X / A
    det = A * DB - B * DA
    g, w = (P * DB - Q * DA) / det, (Q * A - P * B) / det
    odd = theta1(z, tau) / (2 * PI * eta(tau)**3)
    f = 1 / (3 * odd**2 * eta(tau)**12)
    U = H**9 / (odd**2 * eta(tau)**24)
    t2, t1 = f * theta1(2 * u, tau)**4 * H, f * theta1(u, tau)**4 / H
    co = [np.conj(x) for x in (t2 + 2 * t1 * g * g, 4 * t1 * g * w, t1 * w * w)]
    d = 6 * np.log(abs(v))                                                                # -4 pi Im T
    out, left = np.zeros(u.shape, C), np.ones(u.shape, bool)
    for size, cap in ((R(".02"), 6), (R(".07"), 9), (R(1), 99)):                          # small nome: few layers are enough
        go = left & (abs(v) < size)
        left &= ~go
        if not go.any():
            continue
        m = min(3 * cap, lat.top) + 1
        pp = p[go, :m]
        for c, ks in zip(co, lat.k, strict=True):
            for i, k in enumerate(ks):
                out[go] += c[go] * d[go]**i * ((pp @ k[:m, :m]) * np.conj(pp)).sum(1)
    return U * out


def gauss(n):
    """Gauss-Legendre in quadruple precision."""
    x = np.polynomial.legendre.leggauss(n)[0].astype(R)
    for _ in range(3):
        a, b = np.ones_like(x), x
        for k in range(2, n + 1):
            a, b = b, ((2 * k - 1) * x * b - (k - 1) * a) / k
        d = n * (a - x * b) / (1 - x * x)
        x = x - b / d
    return x, 2 / ((1 - x * x) * d * d)


def nodes(y, nr, nt, nx, ny):
    """Half of the cell (z -> -z): square around 0 by triangles with r = s^4, strip up to the middle height."""
    g, wg = gauss(nr)
    s, ws = (g + 1) / 2, wg / 2
    t, wt = gauss(nt)
    z, w = [], []
    for a, b in ((.5, .5 + .5j), (.5 + .5j, .5j), (.5j, -.5 + .5j), (-.5 + .5j, -.5)):
        a, b = C(a), C(b)
        side = (a + b) / 2 + t * (b - a) / 2
        z.append((s[:, None]**4 * side).ravel())
        w.append((ws[:, None] * 4 * s[:, None]**7 * wt / 8).ravel())                     # each triangle has area 1/8, density 2 r dr
    h = (y - 1) / 2
    v, wv = gauss(ny)
    x = (np.arange(nx) + R(1) / 2) / nx
    z.append((x + 1j * (R(1) / 2 + h * (v[:, None] + 1) / 2)).ravel())
    w.append(np.repeat(wv * h / 2 / nx, nx))
    z, w = np.concatenate(z), np.concatenate(w) * 2 / y
    return z, w


def tail(y, nr=28, nt=14, nx=24, ny=None, outer=2, cap=20, lat=None):
    """y v(y): average over Re tau of FAC/3 times the cell average of the nine images."""
    y = R(y)
    lat = lat or Lattice(cap)
    z, w = nodes(y, nr, nt, nx, ny or int(14 + 4 * y))
    assert abs(w.sum() - 1) < 1e-25
    tot = R(0)
    for k in range(outer):
        tau = C((k + R(1) / 2) / (2 * outer) + 1j * y)
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                zz = z + a * tau + b
                for i in range(0, len(z), 1500):
                    tot += (kernel(zz[i:i + 1500], tau, lat).real * w[i:i + 1500]).sum()
    return tot / outer * (-R(3) / (4 * PI**4)) / 3


if __name__ == "__main__":
    for y in map(R, sys.argv[1:] or ("12", "16")):
        print(y, tail(y), "period error", kernel.err, flush=True)
