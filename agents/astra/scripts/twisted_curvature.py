"""R2421–22. Coefficient of t² in the twisted scalar mass squared."""

from functools import lru_cache
from math import pi

import numpy as np


@lru_cache(None)
def layers(cap):
    """Shell counts without the stationary origin, in units of half squared length."""
    if not 1 <= cap <= 14:
        raise ValueError("supported cutoffs: 1 to 14")
    n = 3 * cap
    t, c = np.zeros((2, n + 1), dtype=np.int64)
    for k, v in enumerate((t, c)):
        for a in range(-n, n + 1):
            for b in range(-n, n + 1):
                x = 3 * (a * a - a * b + b * b + a * k) + k * k
                if x <= n:
                    v[x] += 1

    def mul(a, b):
        return np.convolve(a, b)[: n + 1]

    e = mul(t, mul(t, t)) + 2 * mul(c, mul(c, c))
    h = 3 * mul(t, mul(c, c))
    m = np.outer(mul(e, mul(e, e)) + 2 * mul(h, mul(h, h)), t) + 6 * np.outer(mul(e, mul(h, h)), c)
    i, j = np.nonzero(m)
    ok = (i + j <= n) & (i + j > 0)
    return i[ok] / 3, j[ok] / 3, m[i[ok], j[ok]]


def curvature(q, cap=6):
    """Differentiate the contracted kernel at fixed reduced modulus."""
    x, U, C = q
    a, b, m = layers(cap)
    z = 2 * b
    h = a / 9 + b
    w = a * b / 9
    d = -4 * pi * x.imag[:, None]
    p = sum(u.conj()[:, None] * z**i for i, u in enumerate(C))
    p1 = 2 * C[1].conj()[:, None] + 4 * C[2].conj()[:, None] * z
    p2 = 8 * C[2].conj()[:, None]
    return U * (
        (
            np.exp(2j * pi * (x[:, None] * a - x.conj()[:, None] * b))
            * (h * (p1 + d * p) + w * (p2 + 2 * d * p1 + d * d * p))
        )
        @ m
    )


def cell_nodes(tau, n, *, centered=False):
    """Build normalized nodes using radial triangles and a strip."""

    g, w = np.polynomial.legendre.leggauss(n)
    h = min(1.0, tau.imag)
    corners = np.array([1 + 1j * h, -1 + 1j * h, -1 - 1j * h, 1 - 1j * h]) / 2
    z = []
    ws = []
    for a, b in zip(corners, np.roll(corners, -1), strict=True):
        side = (a + b) / 2 + g * (b - a) / 2
        rad = (g + 1) / 2
        z.extend((rad[:, None] * side).ravel())
        ws.extend((w[:, None] * w * rad[:, None] * h / tau.imag / 8).ravel())
    if tau.imag > 1:
        H = tau.imag - 1
        u, v = np.polynomial.legendre.leggauss((2 * int(n * H / 2) if centered else int(n * H)) + 4)
        m = 2 * n
        z.extend(((np.arange(m) + 0.5) / m + 1j * (0.5 + H * (u[:, None] + 1) / 2)).ravel())
        ws.extend(np.repeat(v * H / (2 * tau.imag * m), m))
    assert abs(sum(ws) - 1) < 1e-10
    z = np.array(z)
    if centered:
        # Relabel the nine images modulo three to keep their arguments small.
        z = np.where(z.imag > tau.imag / 2, z - tau, z)
        z -= np.round(z.real)
    return z, np.array(ws)


def polar(tau, n, cap=6, *, centered=False):
    import astra_ref19 as r

    z, ws = cell_nodes(tau, n, centered=centered)
    v = sum(
        np.dot(curvature(r.reduced(z + a * tau + b, tau), cap).real, ws)
        for a in (-1, 0, 1)
        for b in (-1, 0, 1)
    )
    return v * r.FAC / (3 * tau.imag)


def integrate(n, outer, top, cap, *, centered=False):
    g, w = np.polynomial.legendre.leggauss(outer)
    low = 0
    for a, wa in zip((g + 1) / 4, w / 2, strict=True):
        b = np.sqrt(1 - a * a)
        for y, wy in zip(b + (g + 1) * (1 - b) / 2, w * (1 - b) / 2, strict=True):
            low += wa * wy * polar(a + 1j * y, n, cap, centered=centered) / y**2
    print("low", low, flush=True)
    g, w = np.polynomial.legendre.leggauss(outer + 2)
    total = low
    for y, wy in zip(1 + (g + 1) * (top - 1) / 2, w * (top - 1) / 2, strict=True):
        v = np.mean(
            [polar(a + 1j * y, n, cap, centered=centered) for a in (1 / 12, 3 / 12, 5 / 12)]
        )
        total += wy * v / y**2
        print(y, v, v * y * y, total, flush=True)
    return total, total + v * y * y / (3 * top**3)


if __name__ == "__main__":
    for grid in [(6, 3, 2.4, 6), (10, 4, 2.4, 8), (8, 4, 3.2, 7)]:
        print(grid, integrate(*grid))
