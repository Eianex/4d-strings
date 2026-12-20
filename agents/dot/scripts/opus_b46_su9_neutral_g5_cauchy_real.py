"""Unregulated real-branch Cauchy kernels via compact interval integrals.

The boundary identity is exact. The default CLI is a floating-point
regression against independent Arb Gram and reciprocal-curve controls.
"""

import argparse
from fractions import Fraction
from functools import lru_cache
from math import pi

import numpy as np
from flint import ctx, fmpq, fmpq_poly
from numpy.polynomial import Polynomial
from opus_b46_su9_neutral_g5_cauchy_complex import rule
from opus_b46_su9_neutral_g5_cauchy_tail import real_gram


def _hermite(branch, d, center=0):
    """S,P,R with z^d=(S' + R)P-S P'/3; work exactly over Q."""
    b = tuple(fmpq(Fraction(z).numerator, Fraction(z).denominator) for z in branch)
    c = fmpq(Fraction(center).numerator, Fraction(center).denominator)
    b = tuple(r - c for r in b)
    monomial = fmpq_poly([c, 1]) ** d
    factors = tuple(fmpq_poly([-r, 1]) for r in b)
    P = fmpq_poly([1])
    for fac in factors:
        P *= fac
    S = fmpq_poly([])
    for a, fac in zip(b, factors, strict=True):
        base, rem = divmod(P, fac)
        assert not rem
        S += (-3 * monomial(a) / (base(a) ** 2)) * base
    R, rem = divmod(monomial + S * P.derivative() / 3 - S.derivative() * P, P)
    assert not rem

    def double(poly):
        return Polynomial(
            [float(Fraction(int(c.numerator), int(c.denominator))) for c in poly.coeffs()]
        )

    return double(S), double(R)


@lru_cache(maxsize=32)
def _gauss_grid(order, panels):
    x, w, B = rule(order)
    s = (np.arange(panels)[:, None] + x[None, :]) / panels
    return s, w / panels, B / panels


def _param(branch, j, s):
    a, d = branch[j : j + 2]
    s6, t6 = s**6, (1 - s) ** 6
    D = s6 + t6
    u, v = s6 / D, t6 / D
    z = a * v + d * u
    diff = v[..., None] * (a - branch) + u[..., None] * (d - branch)
    other = np.arange(len(branch))
    other = np.logical_and(other != j, other != j + 1)
    K = np.prod(
        np.abs(t6[..., None] * (a - branch[other]) + s6[..., None] * (d - branch[other])), axis=-1
    )
    return z, diff, (s * (1 - s), D, K, d - a)


def _weight(params, lam):
    s, D, Q, L = params
    # For 1/2, 5/6, 1/3, and 5/6=1/2+1/3 the exponents here are integers.
    return 6 * L ** (1 - 2 * lam) * s ** round(5 - 6 * lam) * D ** round(12 * lam - 2) / Q**lam


def _prefix(values, w, B):
    prev = np.cumsum(values @ w)
    return values @ B.T + np.r_[0, prev[:-1]][:, None]


def _difference(x, y, m, others):
    """Divided difference of z^m/sqrt(prod |z-b|) on common real side."""
    if len(others) == 0:
        return sum(x**j * y ** (m - 1 - j) for j in range(m))
    X = np.abs(x[..., None] - others)
    Y = np.abs(y[..., None] - others)
    X, Y = np.broadcast_arrays(X, Y)
    Qx, Qy = np.sqrt(np.prod(X, axis=-1)), np.sqrt(np.prod(Y, axis=-1))
    first = np.concatenate([np.ones_like(X[..., :1]), np.cumprod(X[..., :-1], axis=-1)], axis=-1)
    last = np.concatenate(
        [np.cumprod(Y[..., :0:-1], axis=-1)[..., ::-1], np.ones_like(Y[..., :1])], axis=-1
    )
    dq = np.sum(np.sign(x[..., None] - others) * first * last, axis=-1)
    dmon = sum(x**j * y ** (m - 1 - j) for j in range(m))
    return dmon / Qx - y**m * dq / ((Qx + Qy) * Qx * Qy)


def _cheb(branch, k, order):
    t, w, _ = rule(order)
    s = np.sin(pi * t / 2) ** 2
    a, b = branch[k : k + 2]
    x = a + (b - a) * s
    return x, w * pi


def _trans_a(branch, i, s, p, m, sine, inner):
    z, diff, par = _param(branch, i, s)
    z = z.ravel()
    diff = diff.reshape((len(z), -1))
    sl = s.ravel()
    res = np.zeros_like(z)
    for k, (x, w, other) in enumerate(inner):
        if k == i:
            J = _difference(x[None, :], z[:, None], m, other) @ w
        elif k in (i - 1, i + 1):
            at = max(i, k)
            far = min(i, k) if k < i else k + 1
            e = branch[at]
            delta = (x - e)[None, :]
            den = delta - diff[:, at, None]
            leading = m * e ** (m - 1) if m else 0
            slope = (leading - e**m * np.sum(1 / (e - other)) / 2) / np.sqrt(
                np.prod(abs(e - other))
            )
            J = (_difference(x, e * np.ones_like(x), m, other) - slope) * delta / den @ w
            J += pi * slope * (1 - np.sqrt(abs(diff[:, at] / diff[:, far])))
        else:
            den = x[None, :] - z[:, None]
            J = (x**m / np.sqrt(np.prod(abs(x[:, None] - other), axis=-1)) / den) @ w
        res += sine[k] * J

    # Pole subtraction: near each endpoint, combine the explicit Chebyshev
    # term of its neighbor with the boundary projection of U.
    t, w, _ = rule(24)
    near_left = sl <= 0.5
    for side in (-1, 1):
        ok = near_left if side == -1 else ~near_left
        c = z[ok]
        if len(c) == 0:
            continue
        dl = diff[ok]
        e = i + (side == 1)
        de = dl[:, e]
        sign = side
        neighbor = i + side
        if 0 <= neighbor < len(inner):
            far = e + side
            exclude = np.delete(branch, sorted((e, far)))
            smooth = _difference(c, np.full_like(c, branch[e]), m, exclude)
            res[ok] += -sign * pi * sine[neighbor] * de * smooth / np.sqrt(abs(dl[:, far] * de))
        if 0 <= i - side < len(inner):
            far_other = i + 2 if side == -1 else i - 1
            near_other = i + (side == -1)
            vv = branch[near_other]
            idx = np.arange(len(branch))
            excl = branch[(idx != near_other) & (idx != far_other)]
            num = vv**m / np.sqrt(np.prod(abs(vv - excl)))
            res[ok] += (
                -sign
                * pi
                * sine[i - side]
                * num
                / np.sqrt(abs(dl[:, near_other] * dl[:, far_other]))
            )
        dist = np.where(ok)[0]
        sp = sl[dist]
        width = sp if side == -1 else 1 - sp
        ss = width[:, None] * t if side == -1 else 1 - width[:, None] * t
        zp, _, wp = _param(branch, i, ss)
        u = width * ((zp**p * _weight(wp, 0.5)) @ w)
        bare = c**m / np.sqrt(np.prod(abs(dl), axis=1))
        res[ok] += sign * pi * bare * u
    return res.reshape(s.shape)


def evaluate(branch, degrees, order=16, panels=4, cheb=64, debug=False):
    m, n, p, q = degrees
    S, R = _hermite(tuple(branch), m + n)
    b = np.asarray(branch, float)
    assert len(b) == 12 and np.all(np.diff(b) > 0)
    s, w, B = _gauss_grid(order, panels)
    J = []
    inner = []
    for i in range(len(b) - 1):
        z, _, par = _param(b, i, s)
        A = _weight(par, 0.5)
        C = _weight(par, 5 / 6)
        root = R(z) * _weight(par, 1 / 3)
        ia = (z**p * A) @ w
        ic = (z**q * C) @ w
        ig = root @ w
        J.append((z, par, A, C, root, ia.sum(), ic.sum(), ig.sum()))
        x, wc = _cheb(b, i, cheb)
        inner.append((x, wc, np.delete(b, [i, i + 1])))

    indices = np.arange(len(J))
    sinA = np.array([0, 1, 0, -1])
    IA = np.array([j[-3] for j in J])
    IC = np.array([j[-2] for j in J])
    phaseA = (1j) ** (-(len(J) - indices))
    phaseC = np.exp(-5j * pi * (len(J) - indices) / 6)
    phaseG = np.exp(-1j * pi * (len(J) - indices) / 3)
    v0, g0 = 0j, 0j
    val, correction = 0.0, 0.0
    ka = (
        np.array([sinA[(k - j) % 4] if k > j else 0 for j in indices for k in indices]).reshape(
            len(J), len(J)
        )
        @ IA
    )
    kc = (
        np.array(
            [np.sin(5 * pi * (k - j) / 6) if k > j else 0 for j in indices for k in indices]
        ).reshape(len(J), len(J))
        @ IC
    )
    for i in reversed(range(len(J))):
        z, par, A, C, root, _, ic, ig = J[i]
        TA = _trans_a(b, i, s, p, m, ka, inner)
        tmp = kc[i] * np.sum((TA * z**n * C) @ w)
        val += tmp
        V = v0 + phaseC[i] * (_prefix(z**q * C, w, B) - ic)
        G = g0 + phaseG[i] * (_prefix(root, w, B) - ig)
        # Singular part S*P^-1/3 multiplied by the 1/2 measure, hence the 5/6 weight.
        product = G * z**p * A + phaseG[i] * S(z) * z**p * _weight(par, 5 / 6)
        ell = -pi * np.sum((product * np.conj(V * phaseA[i])).imag @ w)
        correction += ell
        if debug:
            print("interval", i, "T ends", TA.ravel()[[0, -1]], "main", tmp, "correction", ell)
        v0 -= phaseC[i] * ic
        g0 -= phaseG[i] * ig
    return val + correction, val, correction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    u = [
        Fraction(1, 2),
        Fraction(2, 3),
        Fraction(3, 4),
        Fraction(4, 3),
        Fraction(3, 2),
        Fraction(2),
    ]
    branch = tuple(sorted(u + [-z for z in u]))
    reference = 66.37002690109753387833
    grids = [(16, 5, 96), (24, 8, 160)]
    if args.refine:
        grids += [(32, 12, 256), (40, 16, 384)]
    for sign, d in ((1, (3, 4, 2, 4)), (-1, (2, 5, 2, 4))):
        for grid in grids:
            found, *split = evaluate(branch, d, *grid)
            print("reciprocal", d, grid, float(found), list(map(float, split)), flush=True)
        assert abs(found - reference * sign) < 1e-8
    branch = tuple(Fraction(2 * j - 11, 20) for j in range(12))
    for grid in grids:
        a, *sa = evaluate(branch, (1, 0, 0, 0), *grid)
        c, *sc = evaluate(branch, (0, 1, 0, 0), *grid)
        print("uniform unregulated B1000 B0100", grid, float(a), float(c), flush=True)
    ctx.prec = 96
    product = real_gram(branch, Fraction(1, 2), 0, 0) * real_gram(branch, Fraction(5, 6), 0, 0)
    error = abs(a - c - float(product)) / float(product)
    print("relative recurrence error", error, "full Gram product", product, flush=True)
    assert error < 1e-8


if __name__ == "__main__":
    main()
