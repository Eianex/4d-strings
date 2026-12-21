"""Independent Arb enclosure of the even CC shape moment in the rational collar."""

from multiprocessing import Pool

import opus_b46_su9_neutral_g5_crossed_shape_norms as src
from flint import acb, arb
from opus_b46_su9_neutral_g5_shape_certificate import (
    HALF,
    IMAG,
    KR,
    KS,
    ONE,
    PI,
    THIRD,
    powr,
    signed_periods,
)


def density(which, u, v):
    rmax, dang, ang, t, c = src.chart(which, u, v)
    w = powr(rmax, THIRD) * u
    p = signed_periods(t, w * (IMAG * ang / 3).exp())
    q = signed_periods(c, w * (-IMAG * ang / 3).exp())
    g = KS * p[0] * q[0] + KR * p[2] * q[2]
    k = KS * p[1] * q[1] + KR * p[3] * q[3]
    R = KS * p[0] * q[1] + KR * p[2] * q[3]
    U = KS * p[1] * q[0] + KR * p[3] * q[2]
    rr = (R + U) / 2
    nn = (R - U) / (2 * IMAG)
    x, y, s = (t + c) / 2, (t - c) / (2 * IMAG), t * c
    a = s * g + (s - x + 1) * k - (s + x) * rr + y * nn
    b = y * (k - rr) + (s - x) * nn
    norm = THIRD * 2 * (a * a + 3 * b * b)
    S = 1 + s + (1 - t) * (1 - c)
    jac = (
        6 * dang * powr(rmax, THIRD) * powr((1 - t) * (1 - c), -5 * ONE / 6) / S.sqrt(analytic=True)
    )
    return norm * jac, acb(0)


def major(T, m, b):
    f = b ** (-5 * ONE / 6)
    fp = 5 * ONE / 12 * b ** (-11 * ONE / 6)
    R = b ** (-3 * HALF)
    Rp = 3 * ONE / 4 * b ** (-5 * HALF)
    u = m ** (-2 * THIRD) * f
    d = T**THIRD * (f / 3 + 2 * (1 + T) * fp)
    D = (4 + 5 * T) * R / 3 + 2 * T * (1 + T) * Rp
    return KS * u * u + KR * R * R, KS * d * d + KR * D * D, KS * d * u + KR * R * D


def majorant(which, u, v):
    rmax, dang, ang, t, c = src.chart(which, u, v)
    q = max(arb(0), t.real.upper(), c.real.upper())
    if not q < 1 or not rmax.real > 0:
        return None
    if not all(z.real.lower() + z.imag.abs_lower() > 0 for z in (t, c)):
        return None
    S = 1 + t * c + (1 - t) * (1 - c)
    if not S.real.lower() > 0:
        return None
    T = max(abs(t).upper(), abs(c).upper())
    m = min(abs(t).lower(), abs(c).lower())
    if not m > 0:
        return None
    b = 1 - q
    g, k, H = major(T, m, b)
    a = T * T * g + (T * T + T + 1) * k + (T * T + 2 * T) * H
    c = T * (k + H) + (T * T + T) * H
    j = 2 * THIRD * (a * a + 3 * c * c)
    return (
        6 * dang * abs(rmax).upper() ** THIRD * b ** (-5 * THIRD) * j / S.real.lower().sqrt()
    ).upper()


def tail(n):
    T = ONE / 2**15
    # scale the singular entries by r^(4/3), r^(1/3).
    b = 1 - T
    f = b ** (-5 * ONE / 6)
    fp = 5 * ONE / 12 * b ** (-11 * ONE / 6)
    R = b ** (-3 * HALF)
    Rp = 3 * ONE / 4 * b ** (-5 * HALF)
    d = f / 3 + 2 * (1 + T) * fp
    D = (4 + 5 * T) * R / 3 + 2 * T * (1 + T) * Rp
    g = KS * f * f + KR * R * R * T ** (4 * THIRD)
    k = KS * d * d * T ** (2 * THIRD) + KR * D * D
    H = KS * d * f + KR * D * R * T**THIRD
    a = T ** (2 * THIRD) * g + (T * T + T + 1) * k + T ** (2 * THIRD) * (T + 2) * H
    c = T * k + T ** (2 * THIRD) * (T + 2) * H
    j = 2 * THIRD * (a * a + 3 * c * c)
    wedge = PI / (3 * 2**16)
    assert 2 * (wedge / 2).sin() < T
    return (j * b ** (-5 * THIRD) * 3 * (2 * PI / 2**n + wedge * T**THIRD)).upper()


def worker(job):
    n = 16
    src.density = density
    src.majorant = majorant
    old = src.shells

    def shell(k, d):
        return old(n, 3) if k == 12 else old(k, d)

    src.shells = shell
    try:
        return src.tile(job)
    finally:
        src.shells = old


def check_density():
    from opus_b46_su9_neutral_g5_shape_periods import c_gram

    for which in (0, 1):
        for u, v in ((ONE / 2, ONE / 3), (3 * ONE / 4, 2 * ONE / 3), (ONE, ONE)):
            rm, da, _, t, _ = src.chart(which, acb(u), acb(v))
            H = c_gram(t)
            g, k = H[0][0].real, H[1][1].real
            rr, nn = H[0][1].real, H[0][1].imag
            x, y, s = t.real, t.imag, abs(t) ** 2
            a = s * g + (s - x + 1) * k - (s + x) * rr + y * nn
            b = y * (k - rr) + (s - x) * nn
            N = 2 * THIRD * (a * a + 3 * b * b)
            S = 1 + s + abs(1 - t) ** 2
            jac = 6 * da * rm.real**THIRD * abs(1 - t) ** (-5 * THIRD) / S.sqrt()
            got, _ = density(which, acb(u), acb(v))
            assert got.real.overlaps(N * jac) and got.imag.contains(0)


def integrate():
    check_density()
    er = tail(16)
    print("CC I_K tail", er, flush=True)
    Q = arb(0)
    count = 0
    with Pool(5) as pool:
        for i, (cell_count, (q, _)) in enumerate(
            pool.imap_unordered(worker, ((w, k) for k in range(48) for w in (0, 1))), 1
        ):
            count += cell_count
            m, r, e = q
            Q += arb(m, r) * arb(10) ** e
            if i % 12 == 0:
                print(i, count, Q, flush=True)
    box = Q + arb(0).union(er)
    assert count == 47392 and 6264 < box < 6267
    print("CC -I_K", box, flush=True)
    return box


if __name__ == "__main__":
    integrate()
