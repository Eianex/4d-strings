"""Finite-tube Cauchy pairings on a complex monotone branch cut.

Floating-point contour quadrature. Convergence of the finite contour tests
does not certify the limit when the two tubes collapse onto the cut.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import pi

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander


@lru_cache(maxsize=16)
def rule(order):
    x, w = leggauss(order)
    w = w / 2
    P = legvander(x, order + 1)
    Q = ((2 * np.arange(order) + 1) * w[:, None] * P[:, :order]).T
    B = np.empty((order, order))
    B[:, 0] = (1 + x) / 2
    for j in range(1, order):
        B[:, j] = (P[:, j + 1] - P[:, j - 1]) / (2 * (2 * j + 1))
    return (x + 1) / 2, w, B @ Q


@dataclass(frozen=True)
class Segment:
    curve: object
    straight: bool = False
    scale: float = 0.0

    def __call__(self, t):
        return self.curve(t)


def line(a, b, scale=0.0):
    return Segment(lambda t: (a + (b - a) * t, np.full_like(t, b - a, dtype=complex)), True, scale)


def arc(center, radius, theta0, theta1):
    def curve(t):
        theta = theta0 + (theta1 - theta0) * t
        q = radius * np.exp(1j * theta)
        return center + q, 1j * (theta1 - theta0) * q

    return Segment(curve)


def ellipse(mid, ell, r):
    # z=mid+(ell/2)(t+1/t), t on a CCW circle: z goes clockwise.
    def quarter(k):
        def curve(s):
            t = r * np.exp(0.5j * pi * (k + s))
            return mid + ell / 2 * (t + 1 / t), pi * 1j * ell / 4 * (t - 1 / t)

        return Segment(curve)

    return [quarter(k) for k in range(4)]


def tube(b, eps):
    upper = b + 1j * eps
    lower = b - 1j * eps
    return [
        arc(b[-1], eps, 0, -pi / 2),
        *[line(a, c, eps) for a, c in zip(lower[:0:-1], lower[-2::-1], strict=True)],
        arc(b[0], eps, -pi / 2, -pi),
        arc(b[0], eps, -pi, -3 * pi / 2),
        *[line(a, c, eps) for a, c in zip(upper[:-1], upper[1:], strict=True)],
        arc(b[-1], eps, pi / 2, 0),
    ]


def _breakpoints(seg, n):
    grid = set(np.linspace(0, 1, n + 1))
    if seg.straight and seg.scale:
        z = seg(np.array([0.0, 1.0]))[0]
        dz = z[1] - z[0]
        # Vertical collars: the minimum distance to an endpoint branch is
        # proportional to the horizontal projection of this segment.
        h = seg.scale * abs(dz.real) / abs(dz) ** 2 if dz else 1
        for _ in range(64):
            if h >= 1 / n or h <= 2e-15:
                break
            grid.update((h, 1 - h))
            h *= 2
    return sorted(grid)


def product_weights(zeta, order):
    """Integrate each Lagrange basis against 1/(zeta-s) on [0,1]."""
    x, w, _ = rule(order)
    lag = (-1.0) ** np.arange(order) * np.sqrt(x * (1 - x) * w)
    zeta = np.asarray(zeta, complex)
    d = zeta[:, None] - x
    ratio = lag / d
    weight = w / d
    L = np.log1p(1 / (zeta - 1))
    correction = (L - weight.sum(axis=1)) / ratio.sum(axis=1)
    W = weight + ratio * correction[:, None]
    # Avoid subtracting two large nearly equal terms at the closest node.
    ii = np.arange(len(d))
    jj = np.argmin(np.abs(d), axis=1)
    ratio[ii, jj] = weight[ii, jj] = 0
    a = lag[jj]
    R, Q = ratio.sum(axis=1), weight.sum(axis=1)
    W[ii, jj] = (w[jj] * R + a * (L - Q)) / (a + d[ii, jj] * R)
    return W


def _sample_path(b, ref, curves, order, panels):
    """Continue each log(z-b) from the same reference on both contours."""
    x, weights, prefix = rule(order)
    start = curves[0](np.array([0.0]))[0][0]
    segments = [line(ref, start, start.real - b.real.max()), *curves]
    previous = ref
    phases = np.angle(ref - b)
    U0 = np.zeros(5, complex)
    V0 = np.zeros(9, complex)
    W0 = np.zeros((5, 9), complex)
    out = [[] for _ in range(7)]
    sums = np.zeros(3)
    lines = []
    count = 0
    for iseg, curve in enumerate(segments):
        grid = _breakpoints(curve, panels)
        for k, (t0, t1) in enumerate(zip(grid[:-1], grid[1:], strict=True)):
            dt = t1 - t0
            ts = t0 + dt * np.concatenate(([0.0], x, [1.0]))
            z, dz = curve(ts)
            if not np.allclose(z[0], previous, atol=1e-12, rtol=1e-13):
                raise ValueError("contour panels do not meet")
            u = z[:, None] - b[None, :]
            # On the admitted segments the change relative to the panel
            # start is strictly between -pi and pi: line segment or cap.
            angles = phases + np.angle(u / u[0])
            phases = angles[-1]
            previous = z[-1]
            logP = (np.log(np.abs(u[1:-1])) + 1j * angles[1:-1]).sum(axis=1)
            zmid = z[1:-1]
            dzmid = dz[1:-1] * dt
            A = np.exp(-0.5 * logP)[None, :] * zmid[None, :] ** np.arange(6)[:, None]
            C = np.exp(-5 / 6 * logP)[None, :] * zmid[None, :] ** np.arange(10)[:, None]
            Au = A[:5] * dzmid
            Cu = C[:9] * dzmid
            U = U0[:, None] + Au @ prefix.T
            V = V0[:, None] + Cu @ prefix.T
            Wu = U[:, None, :] * Cu[None, :, :]
            W = W0[:, :, None] + Wu @ prefix.T
            U0 += Au @ weights
            V0 += Cu @ weights
            W0 += Wu @ weights
            sums += [
                np.sum(np.abs(Au) * weights),
                np.sum(np.abs(Cu) * weights),
                np.sum(np.abs(Wu) * weights),
            ]
            if iseg == 0 and k == len(grid) - 2:
                initial = U0.copy(), V0.copy(), W0.copy()
                phase0 = phases.copy()
            if iseg > 0:
                if curve.straight:
                    lines.append((slice(count, count + order), z[0], z[-1] - z[0]))
                count += order
                for a, v in zip(out, (zmid, dzmid * weights, A, C, U, V, W), strict=True):
                    a.append(v)
    # Each contour winds around each marked branch point exactly once clockwise.
    if not np.allclose((phases - phase0) / (2 * pi), -1, atol=2e-10):
        raise ValueError("phase continuation missed a winding; refine panels")
    closure = np.array([np.linalg.norm(a - b) for a, b in zip((U0, V0, W0), initial, strict=True)])
    return (*[np.concatenate(a, axis=-1) for a in out], closure / (1 + sums), lines)


def pairing(b, curves_a, curves_c, order=24, panels=4, *, regularize=True):
    b = np.asarray(b, complex)
    start_a = curves_a[0](np.array([0.0]))[0][0]
    start_c = curves_c[0](np.array([0.0]))[0][0]
    if abs(start_a.imag - start_c.imag) > 1e-13 or min(start_a.real, start_c.real) <= b.real.max():
        raise ValueError("start the two contours on the same rightward ray")
    ref = max(start_a.real, start_c.real) + max(1.0, np.ptp(b.real)) + 1j * start_a.imag
    za, wa, A, Ca, Ua, Va, Wa, da, _ = _sample_path(b, ref, curves_a, order, panels)
    zc, wc, _, Cc, _, Vc, _, dc, lines = _sample_path(b, ref, curves_c, order, panels)
    J = np.empty((10, 9, len(za)), complex)
    inner = (Cc[:, None, :] * Vc[None, :, :].conj()).reshape(90, -1)
    for k in range(0, len(za), 128):
        r = slice(k, k + 128)
        K = wc / (za[r, None] - zc[None, :])
        if regularize:
            for dest, start, step in lines:
                zeta = (za[r] - start) / step
                ix = np.flatnonzero(abs(zeta - np.clip(zeta.real, 0, 1)) < 0.26)
                if len(ix):
                    K[ix, dest] = product_weights(zeta[ix], order)
        J[:, :, r] = (inner @ K.T).reshape(10, 9, -1)
    B = -0.25 * np.einsum("ma,pa,nqa,a->mnpq", A, Ua.conj(), J, wa, optimize=True) + (
        pi * 1j / 2
    ) * np.einsum(
        "ma,na,pqa,a->mnpq", A, Ca, (Wa - Ua[:, None, :] * Va[None, :, :]).conj(), wa, optimize=True
    )
    AA = 0.5j * (Ua * wa.conj()) @ A[:5].conj().T
    CC = 0.5j * (Vc * wc.conj()) @ Cc[:9].conj().T
    return B, AA, CC, np.maximum(da, dc)


def table(b, ea, ec, order=24, panels=4, *, regularize=True):
    b = np.asarray(b, complex)
    b = b[np.argsort(b.real)]
    if not (len(b) == 12 and np.all(np.diff(b.real) > 0) and ea > ec > 0):
        raise ValueError("need 12 distinct real projections and nested positive tube widths")
    return pairing(b, tube(b, ea), tube(b, ec), order, panels, regularize=regularize)


def chart_angle(b):
    """Choose the center of the largest gap between forbidden projections."""
    b = np.asarray(b, complex)
    if len(b) != 12 or len(set(b)) != len(b):
        raise ValueError("the curve needs twelve distinct branch points")
    i, j = np.triu_indices(len(b), 1)
    cuts = np.sort((np.angle(b[i] - b[j]) + pi / 2) % pi)
    stops = np.r_[cuts[1:], cuts[0] + pi]
    k = np.argmax(stops - cuts)
    return ((cuts[k] + stops[k]) / 2) % pi


def rotated_table(b, ea, ec, order=24, panels=4, *, angle=None):
    """Pull back a monotone chart and transform the moments to the given z."""
    theta = chart_angle(b) if angle is None else angle
    K, A, C, d = table(np.asarray(b) * np.exp(-1j * theta), ea, ec, order, panels)
    m, n, p, q = np.ogrid[:6, :10, :5, :9]
    K *= np.exp(1j * theta * (m + n - p - q - 1))
    i = np.arange(5)
    A *= np.exp(1j * theta * (i[:, None] - i[None, :]))
    i = np.arange(9)
    C *= np.exp(1j * theta * (i[:, None] - i[None, :]))
    return K, A, C, d, theta


def _check_weights():
    # Include an artificial near-node pole, without ever putting it on the path.
    order = 22
    x, _, _ = rule(order)
    z = np.array([x[6] + 1e-14j, 0.502 - 0.0007j, -0.003 + 1e-8j, 1.04 + 0.02j])
    W = product_weights(z, order)
    answer = np.log1p(1 / (z - 1))
    for k in range(order):
        assert np.allclose(W @ x**k, answer, rtol=2e-10, atol=2e-10), k
        answer = z * answer - 1 / (k + 1)


def check(B, AA, CC):
    R = np.einsum("mp,nq->mnpq", AA, CC)
    return (
        np.linalg.norm(B[1:, :9] - B[:5, 1:] - R) / np.linalg.norm(R),
        np.linalg.norm(AA - AA.conj().T) / np.linalg.norm(AA),
        np.linalg.norm(CC - CC.conj().T) / np.linalg.norm(CC),
    )


if __name__ == "__main__":
    from opus_b46_su9_neutral_g5_cauchy_fft import table as fft_table

    _check_weights()
    real = np.linspace(-0.55, 0.55, 12)
    B, A, C, d = pairing(real, ellipse(0, 0.55, 0.72), ellipse(0, 0.55, 0.86), 32, 12)
    K, E, F = fft_table(real, 0.72, 0.86, 1024, check_direct=True)
    print(
        "ellipse vs FFT",
        np.linalg.norm(B - K) / np.linalg.norm(K),
        "closure",
        d,
        "checks",
        check(B, A, C),
    )
    assert np.linalg.norm(B - K) < 1e-9 * np.linalg.norm(K)
    assert np.linalg.norm(A - E) < 1e-9 * np.linalg.norm(E)
    assert np.linalg.norm(C - F) < 1e-9 * np.linalg.norm(F)
    branch = real + 0.12j * np.sin(1.4 * np.arange(12))
    B, A, C, d = table(branch, 0.11, 0.055, 22, 3)
    K, E, F, e = table(branch, 0.11, 0.055, 26, 5)
    print(
        "complex", np.linalg.norm(B - K) / np.linalg.norm(K), "closure", e, "checks", check(K, E, F)
    )
    assert np.linalg.norm(B - K) < 1e-8 * np.linalg.norm(K)
    assert max(check(K, E, F)) < 1e-9
    assert max(e) < 1e-11
    # Hold the tube fixed and rotate the complete chart, not only its roots.
    theta = 0.71
    T, G, H, e, _ = rotated_table(branch * np.exp(1j * theta), 0.11, 0.055, 26, 5, angle=theta)
    m, n, p, q = np.ogrid[:6, :10, :5, :9]
    err = np.linalg.norm(T * np.exp(-1j * theta * (m + n - p - q - 1)) - K) / np.linalg.norm(K)
    print("rotation", err, "checks", check(T, G, H))
    assert err < 1e-10
    thin, a0, c0, d0 = table(branch, 0.0016, 0.0008, 18, 3)
    thicker, a1, c1, d1 = table(branch, 0.0016, 0.0008, 22, 4)
    err = np.linalg.norm(thin - thicker) / np.linalg.norm(thicker)
    print("thin complex tube", err, "checks", check(thicker, a1, c1), "closure", d1)
    assert err < 1e-7 and max(check(thicker, a1, c1)) < 1e-9 and max(d1) < 1e-11
    # Distinct but vertical projections are recovered by automatic charting.
    _, g0, h0, e, th = rotated_table(1j * real, 0.12, 0.06, 18, 3)
    assert max(e) < 1e-11 and np.linalg.norm(g0 - g0.conj().T) < 1e-9 * np.linalg.norm(g0)
    assert abs(th - pi / 2) < 1e-12
