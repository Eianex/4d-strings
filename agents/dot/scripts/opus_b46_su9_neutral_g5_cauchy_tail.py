"""Leading Cauchy cutoff counterterms for real branches and extended ellipses.

Arb encloses the coefficients, reciprocal-curve benchmarks and beta periods.
The optional finite-ellipse FFT is illustrative: its remaining O(eps)
constant is not certified.
"""

import argparse
from fractions import Fraction as F
from math import pi

import numpy as np
from flint import acb, acb_poly, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import rat


def _quad(func):
    # Subdivide before interval evaluation: thin branch gaps should not
    # force acb.integral to start from a single wide complex box.
    grid = [arb(j) / 12 for j in range(13)]
    out = sum(
        (
            acb.integral(func, a, b, deg_limit=64, rel_tol=arb("1e-24"), abs_tol=arb("1e-24"))
            for a, b in zip(grid[:-1], grid[1:], strict=True)
        ),
        acb(0),
    )
    if not out.is_finite() or not out.imag.contains(0):
        raise ArithmeticError("real interval integral was not enclosed; refine")
    return out.real


def _reg_interval(branch, j, lam, degree, pole=None):
    """I_degree,j, with optional off-interval Cauchy denominator."""
    d = lam.denominator
    assert d * lam == d - 1
    a, b = branch[j : j + 2]
    mods = tuple(
        (a - w, b - w) if i < j else (w - a, w - b)
        for i, w in enumerate(branch)
        if i not in (j, j + 1)
    )
    L = b - a
    const = d * L ** rat(1 - 2 * lam)

    def integrand(t, analytic):
        v, w = t**d, (1 - t) ** d
        D = v + w
        z = (a * w + b * v) / D
        logs = sum(((lo * w + hi * v).log(analytic=analytic) for lo, hi in mods), acb(0))
        out = const * z**degree * D ** int(len(branch) * lam - 2) * (-rat(lam) * logs).exp()
        return out if pole is None else out / (z - pole)

    return _quad(integrand)


def _one_finite_part(branch, j, side, lam, degree):
    """Adjacent interval part, including the sign of z-b_j in the denominator."""
    d = lam.denominator
    n = d - 1
    a = branch[j]
    k = j + side
    L = abs(branch[k] - a)
    slope = side * L
    Qrest = acb_poly([1])
    factors = []
    for i, w in enumerate(branch):
        if i in (j, k):
            continue
        b, c = a - w, branch[k] - w
        if b < 0:
            b, c = -b, -c
        assert b > 0 and c > 0
        Qrest *= acb_poly([b, c - b])
        factors.append((b, c))
    Q = Qrest * acb_poly([L, -L])
    Q0 = Q[0].real
    root0 = Q0 ** (arb(1) / d)
    Qdiff = acb_poly([-Q[i] for i in range(1, len(Q))])
    zm = acb_poly([a, slope]) ** degree
    pdiff = acb_poly([zm[i] for i in range(1, len(zm))])
    const = d * L ** (-rat(lam))

    def integrand(t, analytic):
        x, y = t**d, (1 - t) ** d
        D = x + y
        v = x / D
        lg = (
            L.log()
            + sum(((lo * y + hi * x).log(analytic=analytic) for lo, hi in factors), acb(0))
            - (len(factors)) * D.log(analytic=analytic)
        )
        LQpower = (rat(lam) * lg).exp()
        root = ((lg - D.log(analytic=analytic)) / d).exp() * (1 - t)
        S1 = sum((root0 ** (n - 1 - i) * root**i for i in range(n)), acb(0))
        S2 = sum((root0 ** (d - 1 - i) * root**i for i in range(d)), acb(0))
        return (
            const
            * (-2 * D.log(analytic=analytic) / d).exp()
            / LQpower
            * (pdiff(v) + a**degree * Qdiff(v) * S1 / (root0**n * S2))
        )

    return side * (_quad(integrand) - a**degree / Q0 ** rat(lam) / L ** rat(lam) / rat(lam))


def branch_finite_parts(branch, lam, m, p):
    b = tuple(x if isinstance(x, arb) else rat(x) for x in branch)
    assert lam in (F(1, 2), F(5, 6)) and all(x < y for x, y in zip(b[:-1], b[1:], strict=True))
    periods = [_reg_interval(b, j, lam, p) for j in range(len(b) - 1)]
    S = [
        sum((arb.pi() * rat(lam * (k - j))).sin() * periods[k] for k in range(j + 1, len(periods)))
        for j in range(len(periods))
    ]
    ans = []
    for i, bi in enumerate(b):
        J = arb(0)
        for j, s in enumerate(S):
            if i == j:
                v = _one_finite_part(b, i, 1, lam, m)
            elif i == j + 1:
                v = _one_finite_part(b, i, -1, lam, m)
            else:
                v = _reg_interval(b, j, lam, m, pole=bi)
            J += s * v
        ans.append(J)
    return tuple(ans)


def coefficients(branch, mid, ell, degrees):
    """Return C1,C2, where full B-cut B=C1 eps_c^(1/3)+C2 eps_a log(1/eps_a)+O(eps)."""
    m, n, p, q = degrees
    HA = branch_finite_parts(branch, F(1, 2), m, p)
    HC = branch_finite_parts(branch, F(5, 6), n, q)
    b = tuple(x if isinstance(x, arb) else rat(x) for x in branch)
    mid, ell = rat(mid), rat(ell)
    assert all(abs(z - mid) < ell for z in b)
    C1, C2 = arb(0), arb(0)
    for j, z in enumerate(b):
        D = arb(1)
        for i, w in enumerate(b):
            if i != j:
                D *= abs(z - w)
        h = (ell * ell - (z - mid) ** 2).sqrt()
        C1 += HA[j] * z ** (n + q) * D ** (-arb(5) / 3) * h ** (arb(1) / 3)
        C2 -= 4 * HC[j] * z ** (m + p) * h / D
    C1 *= 6 * arb.pi().sqrt() * (arb(1) / 3).gamma() / (arb(5) / 6).gamma()
    return C1, C2, HA, HC


def real_gram(branch, lam, m, p):
    b = tuple(x if isinstance(x, arb) else rat(x) for x in branch)
    Ip = [_reg_interval(b, j, lam, p) for j in range(len(b) - 1)]
    Im = Ip if m == p else [_reg_interval(b, j, lam, m) for j in range(len(b) - 1)]
    return sum(
        Im[k] * Ip[j] * (arb.pi() * rat(lam * (k - j))).sin()
        for j in range(len(b) - 1)
        for k in range(j + 1, len(b) - 1)
    )


def polygon_gram(lam, degree):
    # P = z^12 + 1, and the factor 1/12 includes all 12 preimages.
    a, b = rat(F(degree + 1, 12)), rat(1 - lam)
    assert a > 0 and b > 0 and a + b < 1
    return (
        arb.pi()
        * a.gamma()
        * b.gamma()
        * (1 - a - b).gamma()
        / (12 * (1 - a).gamma() * (1 - b).gamma() * (a + b).gamma())
    )


def reciprocal_slice(moment_a, moment_c):
    """m=0..5 of B[m, 7-m; 2,4] for reciprocal, conjugate-symmetric P."""
    out = [None] * 6
    out[3] = moment_a(2, 2) * moment_c(4, 4) / 2
    for m in (3, 4):
        out[m + 1] = out[m] + moment_a(m, 2) * moment_c(6 - m, 4)
    for m in range(3):
        out[m] = -out[5 - m]
    for m in range(5):
        e = out[m + 1] - out[m] - moment_a(m, 2) * moment_c(6 - m, 4)
        assert e.contains(0), (m, e)
    return tuple(out)


def fft_entry(branch, ell, degrees, ra, rc, count, mid=0.0):
    """One finite-ellipse entry for numerical checks, not interval arithmetic."""
    m, n, p, q = degrees
    b = np.asarray(branch, float)
    xi = np.exp(1j * np.arccos((b - mid) / ell))
    eta = np.exp(2j * pi * np.arange(count) / count)
    ta, tc = ra * eta, rc * eta
    freq = np.arange(count) + 1

    def series(t, d, g):
        z0 = mid * t + ell / 2 * (t * t + 1)
        logs = np.log(1 - t[:, None] * xi) + np.log(1 - t[:, None] * xi.conj())
        prod = np.exp(-g / 6 * logs.sum(axis=1))
        return (ell / 2) ** (1 - 2 * g) * (t * t - 1) * prod * z0**d * t ** (2 * g - 2 - d)

    def primitive(H, t):
        return t * np.fft.ifft(np.fft.fft(H) / freq)

    A, Ca, Cc = series(ta, m, 3), series(ta, n, 5), series(tc, n, 5)
    Ua, Va, Vc = (
        primitive(series(ta, p, 3), ta),
        primitive(series(ta, q, 5), ta),
        primitive(series(tc, q, 5), tc),
    )
    Wa = primitive(Ua * series(ta, q, 5), ta)
    coeff = np.fft.fft(Cc * Vc.conj()) / count
    T = np.zeros_like(coeff)
    T[1] = ra * rc * coeff[-1]
    for k in range(1, count // 2 - 2):
        T[k + 1] = ra**2 * T[k - 1] + ra * rc * (
            (ra / rc) ** k * coeff[k - 1] + (ra * rc) ** k * coeff[-k - 1]
        )
    kernel = (4j * pi / ell) * np.fft.ifft(T) * count
    dza = ell / 2 * (1 - ta**-2)
    return -(pi * 1j / 2) * np.mean(A * Ua.conj() * kernel * ta) - pi**2 * np.mean(
        A * Ca * (Wa - Ua * Va).conj() * ta / dza
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fft", action="store_true", help="compare finite ellipses with reciprocal benchmark"
    )
    opts = parser.parse_args()
    ctx.prec = 96
    A, C = F(1, 2), F(5, 6)
    circle = reciprocal_slice(
        lambda m, p: polygon_gram(A, p) if m == p else arb(0),
        lambda n, q: polygon_gram(C, q) if n == q else arb(0),
    )
    print("B polygon", circle[3], flush=True)
    b = [F(2 * j - 11, 20) for j in range(12)]
    C1, C2, HA, HC = coefficients(b, 0, F(4, 5), (1, 0, 0, 0))
    print("C1", C1, "C2", C2, flush=True)
    print("finite part A at first branch", HA[0], flush=True)
    print("finite part C at first branch", HC[0], flush=True)
    assert C1 > 0 and C2 > 0
    if not opts.fft:
        return
    from functools import lru_cache

    u = [F(1, 2), F(2, 3), F(3, 4), F(4, 3), F(3, 2), F(2)]
    b = tuple(sorted(u + [-x for x in u]))
    moment = lru_cache(None)(real_gram)
    s = reciprocal_slice(lambda m, p: moment(b, A, m, p), lambda n, q: moment(b, C, n, q))
    d = (3, 4, 2, 4)
    exact = float(s[3])
    print("B full benchmark real reciprocal", s[3], flush=True)
    C1, C2, *_ = coefficients(b, 0, F(5, 2), d)
    print("benchmark cutoff coefficients", C1, C2, flush=True)
    errors = []
    for eps, N in (
        (0.02, 4096),
        (0.01, 8192),
        (0.005, 16384),
        (0.002, 32768),
        (0.001, 65536),
        (0.0005, 131072),
    ):
        val = fft_entry(b, 2.5, d, 1 - 2 * eps, 1 - eps, N)
        corr = val + float(C1) * eps ** (1 / 3) + float(C2) * 2 * eps * np.log(1 / (2 * eps))
        raw_error, corrected_error = abs(val - exact) / exact, abs(corr - exact) / exact
        print(eps, val, corr, raw_error, corrected_error, flush=True)
        assert abs(val.imag) < 1e-10
        errors.append((raw_error, corrected_error))
    assert errors[-1][1] < errors[-1][0] / 10


if __name__ == "__main__":
    main()
