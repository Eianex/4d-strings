"""Arb enclosures of the only two complete-shape norms in the crossed jet."""

import os
from multiprocessing import Pool

from flint import acb, arb
from opus_b46_su9_neutral_g5_shape_certificate import (
    HALF,
    IMAG,
    KR,
    KS,
    ONE,
    PI,
    THIRD,
    gauss,
    linear,
    powr,
    shells,
    signed_periods,
)


def chart(which, u, v):
    if which == 0:
        ang = PI * v / 3
        rmax = 1 / (2 * ang.cos())
        dang = PI / 3
    else:
        ang = PI / 2 - PI * v / 6
        rmax = 2 * (PI * v / 6).sin()
        dang = PI / 6
    ud, cd = (IMAG * ang).exp(), (-IMAG * ang).exp()
    r = rmax * u**3
    return rmax, dang, ang, r * ud, r * cd


def density(which, u, v):
    rmax, dang, ang, t, c = chart(which, u, v)
    s0 = powr(rmax, THIRD)
    p = signed_periods(t, s0 * u * (IMAG * ang / 3).exp())
    q = signed_periods(c, s0 * u * (-IMAG * ang / 3).exp())
    p0, p1 = -t * (1 + t) / 2, 1 - t + t * t
    q0, q1 = -c * (1 + c) / 2, 1 - c + c * c
    E = KS * (p0 * p[0] + p1 * p[1]) * (q0 * q[0] + q1 * q[1])
    E += KR * (p0 * p[2] + p1 * p[3]) * (q0 * q[2] + q1 * q[3])
    odd = (KS * p[0] * q[0] + KR * p[2] * q[2]) * t * (1 - t) * c * (1 - c)
    a = 4 * (t.elliptic_k() * (1 - c).elliptic_k() + c.elliptic_k() * (1 - t).elliptic_k())
    s = 1 + t * c + (1 - t) * (1 - c)
    jac = 6 * dang * s0 * powr((1 - t) * (1 - c), -5 * ONE / 6) * a / s.sqrt(analytic=True)
    return E * jac, odd * jac


def majorant(which, u, v):
    rmax, dang, _, t, c = chart(which, u, v)
    q = max(arb(0), t.real.upper(), c.real.upper())
    if not q < 1 or not rmax.real > 0:
        return None
    if not all(z.real.lower() + z.imag.abs_lower() > 0 for z in (t, c)):
        return None
    s = 1 + t * c + (1 - t) * (1 - c)
    if not s.real.lower() > 0:
        return None
    T = max(abs(t).upper(), abs(c).upper())
    m = min(abs(t).lower(), abs(c).lower())
    if not m > 0:
        return None
    b = 1 - q
    f = b ** (-5 * ONE / 6)
    fp = 5 * ONE / 12 * b ** (-11 * ONE / 6)
    R = b ** (-3 * HALF)
    Rp = 3 * ONE / 4 * b ** (-5 * HALF)
    a = m ** (-2 * THIRD) * f
    d = T**THIRD * (f / 3 + 2 * (1 + T) * fp)
    D = (4 + 5 * T) * R / 3 + 2 * T * (1 + T) * Rp
    b0 = T * (1 + T) / 2
    b1 = 1 + T + T * T
    e = KS * (b0 * a + b1 * d) ** 2 + KR * (b0 * R + b1 * D) ** 2
    o = (KS * a * a + KR * R * R) * (T * (1 + T)) ** 2
    G = 4 * PI**2 * b ** (-HALF) * (5 + max(arb(0), -m.log().lower()))
    return (
        6
        * dang
        * abs(rmax).upper() ** THIRD
        * b ** (-5 * THIRD)
        * G
        * max(e, o)
        / s.real.lower().sqrt()
    ).upper()


def enclosure(which, uc, uh, vc, vh, rules):
    U = acb(arb(uc, 2 * uh), arb(0, 2 * uh))
    V = acb(arb(vc, 2 * vh), arb(0, 2 * vh))
    M = majorant(which, U, V)
    if M is None:
        return None
    rho = 2 + arb(3).sqrt()
    n = next((k for k in rules if 8 * M * rho ** (-2 * k) / (1 - 1 / rho) < arb("0.3")), max(rules))
    error = 32 * M * rho ** (-2 * n) / (1 - 1 / rho) * uh * vh
    S = [arb(0), arb(0)]
    for u, w in rules[n]:
        for v, s in rules[n]:
            f = density(which, acb(uc + uh * u), acb(vc + vh * v))
            for i, z in enumerate(f):
                assert z.imag.contains(0)
                S[i] += w * s * z.real
    return [v * uh * vh + arb(0, error) for v in S]


def tile(task):
    which, index = task
    uc, uh = list(shells(12, 4))[index]
    rules = {n: gauss(n) for n in range(5, 15)}
    angular = linear(4) if not which else shells(16, 4)
    todo = [(uc, uh, vc, vh, 0) for vc, vh in angular]
    out = [arb(0), arb(0)]
    count = 0
    while todo:
        u, du, v, dv, depth = todo.pop()
        assert depth < 24
        a = enclosure(which, u, du, v, dv, rules)
        if a is None:
            if depth % 2:
                todo.extend((u, du, v + i * dv / 2, dv / 2, depth + 1) for i in (-1, 1))
            else:
                todo.extend((u + i * du / 2, du / 2, v, dv, depth + 1) for i in (-1, 1))
        else:
            assert all(x.is_finite() for x in a)
            out = [x + y for x, y in zip(out, a, strict=True)]
            count += 1
    return count, [tuple(map(int, x.mid_rad_10exp(45))) for x in out]


def tail():
    q = ONE / 2**15
    a = acb(q)
    f = a.hypgeom_2f1(5 * ONE / 6, ONE / 6, THIRD).real
    fp = 5 * ONE / 12 * a.hypgeom_2f1(11 * ONE / 6, 7 * ONE / 6, 4 * THIRD).real
    R = a.hypgeom_2f1(3 * HALF, 5 * ONE / 6, 5 * THIRD).real
    Rp = 3 * ONE / 4 * a.hypgeom_2f1(5 * HALF, 11 * ONE / 6, 8 * THIRD).real
    U = f / 3 + 2 * (1 + q) * fp
    D = (4 + 5 * q) * R / 3 + 2 * q * (1 + q) * Rp
    assert KS * f * f + KR * R * R * q ** (4 * THIRD) < 41
    assert KS * f * U + KR * D * R * q**THIRD < 81
    assert KS * U * U * q ** (2 * THIRD) + KR * D * D < 41
    B = 41 * q ** (2 * THIRD) * (1 + q) ** 2
    E = B / 4 + 81 * q ** (2 * THIRD) * (1 + q) * (1 + q + q * q) + 41 * (1 + q + q * q) ** 2
    assert 4 * PI * 2 ** (ONE / 4) / (1 - q).sqrt() < 16
    # S >= 1, and W's other factor is at most (1-q)^(-5/3).
    norms = [16 * E * (1 - q) ** (-5 * THIRD), 16 * B * (1 - q) ** (-5 * THIRD)]
    eps = ONE / 2**36
    wedge = PI / (3 * 2**16)
    assert 2 * (wedge / 2).sin() < q
    h = 6 * PI * eps**THIRD * (8 - eps.log()) + 3 * wedge * q**THIRD * (8 - q.log())
    return [(v * h).upper() for v in norms]


def check_density():
    from opus_b46_su9_neutral_g5_shape_periods import c_gram, legendre

    for which in (0, 1):
        for u, v in ((ONE / 2, ONE / 3), (3 * ONE / 4, 2 * ONE / 3), (ONE, ONE)):
            rm, da, _, t, _ = chart(which, acb(u), acb(v))
            H = c_gram(t)
            c0, c1 = -t * (1 + t) / 2, 1 - t + t * t
            poly = (c0, c1)
            E = sum(H[i][j] * poly[i] * poly[j].conjugate() for i in range(2) for j in range(2))
            odd = H[0][0] * abs(t * (1 - t)) ** 2
            # Explicit reflected polar Jacobian times the real shape weight.
            s = 1 + abs(t) ** 2 + abs(1 - t) ** 2
            fac = 6 * da * rm.real**THIRD * legendre(t) * abs(1 - t) ** (-5 * THIRD) / s.sqrt()
            got = density(which, acb(u), acb(v))
            assert all(a.overlaps(b * fac) for a, b in zip(got, (E, odd), strict=True))
    t = acb(ONE / 2, arb(3).sqrt() / 2)
    assert (1 - t + t * t).contains(0)
    assert (abs(-t * (1 + t) / 2) ** 2 / (abs(t * (1 - t)) ** 2)).overlaps(3 * ONE / 4)


def main():
    check_density()
    err = tail()
    print("Omitted-domain bounds", *err, flush=True)
    jobs = [(i, index) for index in range(48) for i in (0, 1)]
    count = 0
    sums = [arb(0), arb(0)]
    with Pool(int(os.environ.get("W18_WORKERS", "8"))) as pool:
        for j, (n, bb) in enumerate(pool.imap_unordered(tile, jobs), 1):
            count += n
            for k, (m, r, e) in enumerate(bb):
                sums[k] += arb(m, r) * arb(10) ** e
            if j % 12 == 0:
                print(j, "/", len(jobs), count, *sums, flush=True)
    box = [s + arb(0, e) for s, e in zip(sums, err, strict=True)]
    assert 7082 < box[0] < 7284 and 1815 < box[1] < 1817
    print("certified A, B:", *box, "ratio", box[0] / box[1], flush=True)
    for v in box:
        print("outward bounds", v.lower(), v.upper(), flush=True)


if __name__ == "__main__":
    main()
