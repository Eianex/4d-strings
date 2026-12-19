"""Finite-radius Cauchy table, computed in O(N) per projection after FFTs."""

import time
from math import pi

import numpy as np


def table(branch, ra, rc, N=256, *, check_direct=False):
    b = np.asarray(branch, float)
    mid = (b[-1] + b[0]) / 2
    ell = (b[-1] - b[0]) / 2
    assert len(b) == 12 and N >= 32 and N % 2 == 0
    assert 0 < ra < rc < 1 and np.all(np.diff(b) > 0)
    xi = np.exp(1j * np.arccos(np.clip((b - mid) / ell, -1, 1)))
    eta = np.exp(2j * pi * np.arange(N) / N)
    ta = ra * eta
    tc = rc * eta

    def series(t, n, g):
        z0 = mid * t + ell / 2 * (t * t + 1)
        log = np.log(1 - t[:, None] * xi[None, :]) + np.log(1 - t[:, None] * xi.conj()[None, :])
        u = (ell / 2) ** (1 - 2 * g) * (t * t - 1) * np.exp(-g / 6 * log.sum(axis=1))
        d = np.arange(n)[:, None]
        return u[None, :] * z0[None, :] ** d * t[None, :] ** (2 * g - 2 - d)

    A = series(ta, 6, 3)
    Ca = series(ta, 10, 5)
    Cc = series(tc, 10, 5)
    grid = np.arange(N) + 1

    def prim(F, t):
        vals = np.fft.fft(F, axis=-1) / N
        return t * np.fft.ifft(vals / grid, axis=-1) * N

    def gram(F, r):
        H = np.fft.fft(F, axis=-1) / N
        return pi * r * r * (H / grid) @ H.conj().T

    Ua = prim(A[:5], ta)
    Va = prim(Ca[:9], ta)
    Vc = prim(Cc[:9], tc)
    Wa = prim(Ua[:, None, :] * Ca[None, :9, :], ta)
    dza = ell / 2 * (1 - ta**-2)
    # For |t_a|<|t_c| the Cauchy kernel is 2 t_a / ell divided by
    # (1-t_a/t_c)(1-t_a*t_c). This recurrence sums the inner projection.
    coefficients = np.fft.fft(Cc[:, None, :] * Vc[None, :, :].conj(), axis=-1) / N
    T = np.zeros_like(coefficients)
    T[..., 1] = ra * rc * coefficients[..., -1]
    for k in range(1, N // 2 - 2):
        T[..., k + 1] = ra**2 * T[..., k - 1] + ra * rc * (
            (ra / rc) ** k * coefficients[..., k - 1] + (ra * rc) ** k * coefficients[..., -k - 1]
        )
    ca = (4j * pi / ell) * np.fft.ifft(T, axis=-1) * N
    # The other inner term is its Cauchy residue at c=a.
    ub = -(pi * 1j / 2) * np.einsum("mt,pt,nqt,t->mnpq", A, Ua.conj(), ca, ta, optimize=True) / N
    vb = (
        -pi
        * pi
        * np.einsum(
            "mt,nt,pqt,t->mnpq",
            A,
            Ca,
            (Wa - Ua[:, None, :] * Va[None, :, :]).conj(),
            ta / dza,
            optimize=True,
        )
        / N
    )
    if check_direct:
        # Independent two-contour contraction at one nonzero entry.
        kernel = (
            (2 / ell)
            * ta[:, None]
            / ((1 - ta[:, None] / tc[None, :]) * (1 - ta[:, None] * tc[None, :]))
        )
        p, q = 2, 2
        W = (
            Ua[p, :, None].conj() * (Vc[q, None, :] - Va[q, :, None]).conj()
            - (Wa[p, q, None, :] - Wa[p, q, :, None]).conj()
        )
        direct = pi * pi * np.mean((ta * A[2])[:, None] * (tc * Cc[3])[None, :] * kernel * W)
        fast = (ub + vb)[2, 3, p, q]
        assert abs(fast - direct) < 1e-10 * (1 + abs(direct)), (fast, direct)
    return ub + vb, gram(A[:5], ra), gram(Cc[:9], rc)


if __name__ == "__main__":
    b = np.linspace(-0.55, 0.55, 12)
    for ra, rc, N in (
        (0.72, 0.86, 256),
        (0.88, 0.96, 512),
        (0.94, 0.985, 1024),
        (0.985, 0.995, 4096),
    ):
        t = time.monotonic()
        B, AA, CC = table(b, ra, rc, N, check_direct=(N == 256))
        R = np.einsum("mp,nq->mnpq", AA, CC)
        D = B[1:, :9] - B[:5, 1:]
        error = np.linalg.norm(D - R) / np.linalg.norm(R)
        print(
            ra,
            rc,
            N,
            "time",
            time.monotonic() - t,
            "relative recurrence error",
            error,
            "B1000",
            B[1, 0, 0, 0],
            flush=True,
        )
        assert error < 1e-10
