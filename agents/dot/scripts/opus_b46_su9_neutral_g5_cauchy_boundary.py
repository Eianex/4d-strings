"""Cut-free Cauchy kernels via boundary traces on a monotone complex cut.

All tolerances here are numerical regression checks, not interval bounds.
The exact boundary identity and the two-bank phase choices are documented
in OPUS-B46-SU9-ESTRELLA-F19-BORDE-COMPLEJO-CAUCHY-G5.md.
"""

from fractions import Fraction
from functools import lru_cache
from math import pi

import mpmath as mp
import numpy as np
from numpy.polynomial import Polynomial
from opus_b46_su9_neutral_g5_cauchy_complex import chart_angle, rule
from opus_b46_su9_neutral_g5_cauchy_real import _gauss_grid, _prefix
from opus_b46_su9_neutral_g5_cauchy_tail import polygon_gram


@lru_cache(maxsize=32)
def hermite(branch, degree):
    # High-precision Hermite reduction before evaluating the resulting polynomials.
    with mp.workdps(90):
        b = tuple(mp.mpc(z) for z in branch)

        def roots(rr):
            poly = [mp.mpf(1)]
            for r in rr:
                poly = [
                    -r * poly[0],
                    *(x - r * y for x, y in zip(poly[:-1], poly[1:], strict=True)),
                    poly[-1],
                ]
            return poly

        P = roots(b)
        S = [mp.mpc(0)] * 12
        for i, r in enumerate(b):
            other = b[:i] + b[i + 1 :]
            R0 = roots(other)
            c = -3 * r**degree / mp.fprod(r - z for z in other) ** 2
            S = [y + c * x for x, y in zip(R0, S, strict=True)]
        dS = [j * S[j] for j in range(1, len(S))]
        dP = [j * P[j] for j in range(1, len(P))]
        Q = [mp.mpc(0)] * (len(P) + len(dS) - 1)
        Q[degree] = 1
        for i, s in enumerate(S):
            for j, d in enumerate(dP):
                Q[i + j] += s * d / 3
        for i, s in enumerate(dS):
            for j, v in enumerate(P):
                Q[i + j] -= s * v
        R = [mp.mpc(0)] * (len(Q) - len(P) + 1)
        for k in reversed(range(len(R))):
            R[k] = Q[k + len(P) - 1]
            for j, c in enumerate(P):
                Q[k + j] -= R[k] * c
        assert max(map(abs, Q)) < mp.mpf("1e-65") * (1 + max(map(abs, S)))
        return Polynomial(np.array(S, complex)), Polynomial(np.array(R, complex))


def _phase(j, lam):
    return np.exp(-1j * pi * lam * (11 - j))


def _parts(b, i):
    a, d = b[i : i + 2]
    v = d - a
    signed = np.r_[np.ones(i), -np.ones(len(b) - i - 2)]
    rest = np.delete(b, [i, i + 1])
    return a, v, signed, rest


def _logq(parts, u, v):
    a, h, sign, rest = parts
    return np.log(v[..., None] * ((a - rest) * sign) + u[..., None] * ((a + h - rest) * sign)).sum(
        axis=-1
    )


def _node_data(parts, s):
    a, h, *_ = parts
    P, Q = s**6, (1 - s) ** 6
    D = P + Q
    u, v = P / D, Q / D
    z = a + h * u
    lq = _logq(parts, P, Q)
    return z, u, v, D, lq, s * (1 - s)


def _weight(h, data, lam):
    *_, D, lq, prod = data
    return (
        6
        * h ** (1 - 2 * lam)
        * prod ** round(5 - 6 * lam)
        * D ** round(12 * lam - 2)
        * np.exp(-lam * lq)
    )


def _cjump(mu, rup, rlo):
    return -mu * np.conj(rlo - mu * rup) / (2j)


def _samples(parts, i, m, cjump, degree):
    u = (1 + np.cos(pi * np.arange(degree + 1) / degree)) / 2
    z = parts[0] + parts[1] * u
    lq = _logq(parts, u, 1 - u)
    f = cjump * _phase(i, 0.5) * z**m * np.exp(-lq / 2)
    allv = np.r_[f, f[-2:0:-1]]
    coeff = np.fft.fft(allv)[: degree + 1] / degree
    coeff[[0, -1]] /= 2
    return coeff


def _Uk(coeff, t):
    v = np.zeros_like(t, dtype=complex)
    old = v.copy()
    for c in coeff[:0:-1]:
        v, old = c + 2 * t * v - old, v
    return v


def _root(w):
    out = np.empty_like(w)
    left = w.real < 0.5
    out[left] = -np.sqrt(-w[left]) * np.sqrt(1 - w[left])
    out[~left] = np.sqrt(w[~left] - 1) * np.sqrt(w[~left])
    return out


def _near_regular(coeff, sign, d, h):
    # Analytic Chebyshev transform after removing its endpoint value.
    R = np.sqrt(d) * np.sqrt(1 + d)
    r = sign / (1 + 2 * d + 2 * R)
    # Stable division of Q(r)-Q(sign) by r-sign in the power basis.
    poly = np.polynomial.polynomial.polydiv(coeff, [-sign, 1])[0]
    return (
        (2 * pi / h) * (1 - np.sqrt(d) / np.sqrt(1 + d)) * np.polynomial.polynomial.polyval(r, poly)
    )


def _ta(parts, allc, i, d, ua, error):
    """Boundary T_A: two banks, Plemelj mean, and shared endpoint cancellation."""
    m, p = d
    a, h, sgn, brest = parts[i]
    z, u, v, *_ = ua[0]
    zz = z.ravel()
    us, vs = u.ravel(), v.ravel()
    coeff = allc[i]
    out = (2 * pi / h) * _Uk(coeff, 2 * us - 1)
    left = us < 0.5
    for k, cc in enumerate(allc):
        if k == i:
            continue
        ak, hk, *_ = parts[k]
        other = np.ones_like(left)
        if k == i - 1:
            other = ~left
        if k == i + 1:
            other = left
        w = (zz[other] - ak) / hk
        R = _root(w)
        r = 1 / (2 * w - 1 + 2 * R)
        out[other] -= (pi / hk) * np.polynomial.polynomial.polyval(r, cc) / R

    phase, mu, rup, rlo, lup, llo = ua[1:]
    g, q, _ = rule(36)
    for side in (-1, 1):
        inside = left if side == -1 else ~left
        t = us[inside] if side == -1 else vs[inside]
        e = a if side == -1 else a + h
        step = -side * h
        e0a, e0b = (lup, llo) if side == -1 else (rup, rlo)
        # Bank mean at the endpoint in the + chart.
        mean = (np.conj(e0a) + mu * np.conj(e0b)) / 2
        zh = zz[inside]
        base = phase / h * np.exp(-np.log((e - brest) * sgn).sum() / 2)

        def local_log(s, step=step, e=e):
            return -(np.log1p(-s) + np.log1p((step / (e - brest)) * s[..., None]).sum(axis=-1)) / 2

        log = local_log(t)
        k = i + side
        if 0 <= k < len(parts):
            hk = parts[k][1]
            alpha = h / hk
            polarity = -side
            nearcoef = allc[k]
            out[inside] += _near_regular(nearcoef, polarity, alpha * t, hk)
            # Divergent coefficients cancel analytically by boundedness of T_A.
            E = np.polynomial.polynomial.polyval(polarity, nearcoef)
            c0 = pi * mean * base * e**m
            j0 = -pi * E / (hk * polarity * np.sqrt(alpha))
            error.append(abs(j0 - c0) / (1 + abs(j0) + abs(c0)))
            L = -np.log1p(alpha * t) / 2
            mon = step * t * sum(zh**j * e ** (m - 1 - j) for j in range(m))
            diff = mon * np.exp(log) + e**m * np.exp(L) * np.expm1(log - L)
            out[inside] -= pi * mean * base * diff / np.sqrt(t)
        else:
            error.append(abs(mean) / (1 + abs(e0a) + abs(e0b)))
        ts = t[:, None] * g * g
        W = e + step * ts
        Udiff = (W**p * np.exp(local_log(ts))) @ q
        out[inside] -= 2 * pi * base * zh**m * np.exp(log) * np.conj(base * step * Udiff)
    return out.reshape(z.shape)


def evaluate(branch, degrees, order=20, panels=6, cheb=64, *, angle=None, return_detail=False):
    m, n, p, q = degrees
    b = np.asarray(branch, complex)
    assert len(b) == 12
    theta = chart_angle(b) if angle is None else angle
    rot = np.exp(-1j * theta)
    b = b * rot
    b = b[np.argsort(b.real)]
    assert np.all(np.diff(b.real) > 0)
    S, R = hermite(tuple(b), m + n)
    parts = [_parts(b, j) for j in range(len(b) - 1)]
    s, w, prefix = _gauss_grid(order, panels)
    au, cc, J, offset, err = [], [], [], [], []
    Ua = np.zeros(2, dtype=complex)
    Vc = np.zeros(2, dtype=complex)
    Gr = np.zeros(2, dtype=complex)
    pg = 1 / 3
    for i, part in reversed(list(enumerate(parts))):
        _, h, *_ = part
        data = _node_data(part, s)
        z, _, _, D, lq, _ = data
        A = _weight(h, data, 0.5)
        C = _weight(h, data, 5 / 6)
        H = R(z) * _weight(h, data, pg)
        ia = (z**p * A) @ w
        ic = (z**q * C) @ w
        ig = H @ w
        phases = [np.array([_phase(i, lam), 1 / _phase(i, lam)]) for lam in (0.5, 5 / 6, pg)]
        AP, CP, GP = phases
        a0 = Ua - AP * ia.sum()
        au.append((data, AP[0], AP[1] / AP[0], *Ua, *a0))
        cc.append(_samples(part, i, m, _cjump(AP[1] / AP[0], *Ua), cheb))
        J.append(_cjump(CP[1] / CP[0], *Vc) * CP[0] * z**n * C)
        V = Vc[:, None, None] + CP[:, None, None] * (_prefix(z**q * C, w, prefix) - ic.sum())
        G = Gr[:, None, None] + GP[:, None, None] * (_prefix(H, w, prefix) - ig.sum())
        mixed = 6 * h ** (-2 / 3) * D**8 * np.exp(-lq / 3 - np.conj(lq) / 2)
        mixed_bank = (
            G * np.conj(AP[:, None, None] * z**p * A)
            + GP[:, None, None] * np.conj(AP[:, None, None] * z**p) * S(z) * mixed
        )
        terms = ((mixed_bank * np.conj(V)) @ w).sum(axis=-1)
        offset.append(-pi * (terms[0] - terms[1]) / (2j))
        Ua = a0
        Vc -= CP * ic.sum()
        Gr -= GP * ig.sum()
    au.reverse()
    cc.reverse()
    out = []
    for i, jump in enumerate(reversed(J)):
        ta = _ta(parts, cc, i, (m, p), au[i], err)
        out.append(np.sum((jump * ta) @ w))
    result = rot ** (-(m + n - p - q - 1)) * (sum(out) + sum(offset))
    if return_detail:
        return result, max(err), sum(out), sum(offset), theta
    return result


def gram(branch, lam, m, p, order=24, panels=8, *, angle=None):
    """Uncoupled cut period: integrate the bank jump of F_m times the primitive."""
    b = np.asarray(branch, complex)
    theta = chart_angle(b) if angle is None else angle
    rot = np.exp(-1j * theta)
    b = b * rot
    b = b[np.argsort(b.real)]
    s, w, _ = _gauss_grid(order, panels)
    U = np.zeros(2, dtype=complex)
    res = 0j
    for i in reversed(range(len(b) - 1)):
        part = _parts(b, i)
        h = part[1]
        data = _node_data(part, s)
        z = data[0]
        weight = _weight(h, data, lam)
        phase = _phase(i, lam)
        res += _cjump(1 / phase**2, *U) * phase * ((z**m * weight) @ w).sum()
        U -= np.array([phase, 1 / phase]) * ((z**p * weight) @ w).sum()
    return res * rot ** (p - m)


def main():
    real = np.linspace(-0.55, 0.55, 12)
    box = real + 1j * np.array([0, *[((3 * j + 1) % 7 - 3) / 125 for j in range(1, 11)], 0])
    polygon = np.exp(2j * pi * np.arange(12) / 12)
    m1, m2, mid = (1, 0, 0, 0), (0, 1, 0, 0), (3, 4, 2, 4)
    for name, b in (("real", real), ("complex", box), ("polygon", polygon)):
        values, worst, convergence = [], 0.0, 0.0
        for powers in (m1, m2, mid):
            coarse = evaluate(b, powers, 20, 6, 64)
            full, endpoint_error, *_ = evaluate(b, powers, 28, 8, 96, return_detail=True)
            print(name, powers, complex(full), "endpoint identity", endpoint_error, flush=True)
            convergence = max(convergence, abs(full - coarse) / (1 + abs(full)))
            worst = max(worst, endpoint_error)
            values.append(full)
        A, C = gram(b, 0.5, 0, 0), gram(b, 5 / 6, 0, 0)
        difference = values[0] - values[1]
        recurrence = abs(difference - A * C) / abs(A * C)
        assert recurrence < 1e-8 and worst < 1e-8 and convergence < 1e-7
        print(name, "full recurrence, refinement", recurrence, convergence, flush=True)
        if name == "real":
            assert abs(values[0] / 5.303030869409158e17 - 1) < 1e-9
        if name == "complex":
            alt, _, _, _, theta = evaluate(b, m1, 40, 24, 256, angle=1.42, return_detail=True)
            rot0 = np.exp(-1j * chart_angle(b))
            rot1 = np.exp(-1j * theta)
            i0 = np.argsort((b * rot0).real)
            i1 = np.argsort((b * rot1).real)
            assert not (np.array_equal(i0, i1) or np.array_equal(i0, i1[::-1]))
            alt_error = abs(alt - values[0]) / abs(values[0])
            assert alt_error < 1e-8
            print(name, "alternate ordering relative difference", alt_error, flush=True)
        if name == "polygon":
            Fa, Fc = Fraction(1, 2), Fraction(5, 6)
            beta0 = polygon_gram(Fa, 0) * polygon_gram(Fc, 0)
            beta1 = polygon_gram(Fa, 2) * polygon_gram(Fc, 4) / 2
            assert abs(values[2] - float(beta1)) < 1e-8
            assert abs(difference - float(beta0)) < 1e-8
            forbidden = evaluate(b, (0, 0, 0, 0), 28, 8, 96)
            inv = evaluate(b, (4, 9, 4, 8), 28, 8, 96)
            assert abs(forbidden) < 1e-8 and abs(inv + values[0]) < 1e-8
            print(
                name,
                "rotation-forbidden",
                complex(forbidden),
                "inverted sum",
                complex(inv + values[0]),
                "Gram beta error",
                abs(difference - float(beta0)),
                "central beta error",
                abs(values[2] - float(beta1)),
                flush=True,
            )


if __name__ == "__main__":
    main()
