"""Numerical D4 torus trace at zero sources, conventions of nosusy_z3_model @ 258a0b7f."""

from functools import lru_cache
from itertools import product
from types import SimpleNamespace

import numpy as np
from scipy.special import expn

AL = np.array([[1, -1, 0], [0, 1, -1]])
AR = np.array([[2, -1, -1], [-1, 2, -1]]) / np.sqrt(3)
WL, WR = ((2 * a[0] + a[1]) / 3 for a in (AL, AR))
MASSLESS = {1005: -240, 1114: 84}


def model(index):
    """Integer numerators of 3v. For these two points delta = 3v/4."""
    a = [6, -6, 2, -2, -2, 0, -6, 0]
    if index == 1005:
        v = a + a + [4, -2, -2, 0, 0, 0, -4, 2, 2]
    elif index == 1114:
        v = a + [6, -6, 0, -6, 0, 0, -6, 0] + [6, -6, 0, 0, 0, 0, 0, 0, 0]
    else:
        raise ValueError(index)
    V = np.array([np.array(v) / 3, np.array(v) / 4])
    r = np.array([[0, 1 / 3, 1 / 3, -2 / 3], [1, 0, 0, 0]])
    s = np.array([np.tile(-AR.sum(0) / 3, 3), np.zeros(9)])
    glue = [
        (tuple((j + k) % 3 for j in c), c)
        for c in product(range(3), repeat=3)
        if sum(c) % 3 == 0
        for k in range(3)
    ]
    return SimpleNamespace(
        V=V,
        r=r,
        s=s,
        g=V @ V.T - r @ r.T - s @ s.T,
        glue=glue,
        sec=list(product(range(3), range(2))),
    )


def trace(M, tau, cut=4):
    t = np.array(tau).reshape(-1, 1) * 1j * np.pi
    m = np.arange(-cut, cut + 1)
    grid = np.stack(np.meshgrid(m, m), -1).reshape(-1, 2)

    @lru_cache(None)
    def single(half, sign, a, b):
        k = m - np.rint(a + half)
        v = k + half + a
        return np.exp(t * v**2) @ ((sign ** abs(k)) * np.exp(2j * np.pi * b * v))

    def theta(a, b, spin):
        out = 0
        for half in (0.0, 0.5):
            for sign in (-1.0, 1.0):
                c = -1 if spin and (half or sign < 0) else 1
                out += (
                    c
                    * np.prod([single(half, sign, x, y) for x, y in zip(a, b, strict=True)], axis=0)
                    / 2
                )
        return out

    @lru_cache(None)
    def plane(right, a, b):
        A, w = (AR, WR) if right else (AL, WL)
        values = []
        for k in range(3):
            off = (k * w + a) @ np.linalg.pinv(A)
            v = (grid + off - np.rint(off)) @ A
            norm = np.sum(v * v, axis=1)
            ok = norm <= 18
            values.append(np.exp(t * norm[ok]) @ np.exp(2j * np.pi * (v[ok] @ b)))
        return values

    total = 0
    for a in M.sec:
        for b in M.sec:
            x, y = a @ M.V, b @ M.V
            L = [plane(False, tuple(x[j : j + 3]), tuple(y[j : j + 3])) for j in (16, 19, 22)]
            R = plane(True, tuple((a @ M.s)[:3]), tuple((b @ M.s)[:3]))
            z = sum(
                L[0][i] * L[1][j] * L[2][k] * np.conj(R[first] * R[m1] * R[n])
                for (i, j, k), (first, m1, n) in M.glue
            )
            z *= (
                theta(x[:8], y[:8], False)
                * theta(x[8:16], y[8:16], False)
                * np.conj(theta(a @ M.r, b @ M.r, True))
            )
            total += z * np.exp(-1j * np.pi * (b @ M.g @ a))
    eta = np.exp(t[:, 0] / 12) * np.prod(1 - np.exp(2 * t * np.arange(1, 18)), axis=1)
    return (total / (6 * eta**24 * eta.conj() ** 12)).real


def decompose(index, n=16, top=2.7, cut=5):
    M, n0 = model(index), MASSLESS[index]
    u, w = np.polynomial.legendre.leggauss(n)
    t = (1 + u) / 4
    y = np.sqrt(1 - t * t)
    x = np.arange(n) / n - 0.5
    yy = 1 + 2 * t * (top - 1)
    xx = t[:, None] + (0.5 - t[:, None]) * (u + 1) / 2
    vals = trace(
        M, np.vstack([x + 1j * y[:, None], xx + 1j * y[:, None], x + 1j * yy[:, None]]), cut
    ).reshape(3, n, n)
    dlow, full, dhigh = vals
    full = full @ w * (0.5 - t)
    dlow = dlow.mean(1) * (1 - 2 * t)
    wh = w * t / (4 * y**4)
    diag = wh @ dlow + (w @ ((dhigh.mean(1) - n0) / yy**3)) * (top - 1) / 2 + n0 / 2
    off = wh @ (full - dlow)
    ytail = top - np.arange(4) * 0.2
    q = np.exp(-2 * np.pi * ytail / 3)
    vals = trace(M, x + 1j * ytail[:, None], cut).reshape(4, n).mean(1)
    c = np.linalg.solve(q[:, None] ** np.arange(1, 5), vals - n0)
    tail = c @ expn(3, np.arange(1, 5) * 2 * np.pi * top / 3) / top**2
    diag += tail
    massless = n0 * np.log(3) / 2
    return dict(
        massless=massless,
        massive=diag - massless,
        off=off,
        total=diag + off,
        energy=-(diag + off) / (2 * (2 * np.pi) ** 4),
        tail=tail,
    )


if __name__ == "__main__":
    for point in MASSLESS:
        for nodes, height, radius in [(12, 2.4, 4), (16, 2.7, 5), (20, 2.9, 6)]:
            print(
                point,
                nodes,
                {k: float(x) for k, x in decompose(point, nodes, height, radius).items()},
            )
