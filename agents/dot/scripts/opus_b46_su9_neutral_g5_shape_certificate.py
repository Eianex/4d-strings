"""Certified complex shape integrals of the B46 W18 local factor (#690)."""

import os
from itertools import permutations
from multiprocessing import Pool

from flint import acb, arb, ctx, fmpz_poly

ctx.prec = 100
ONE = arb(1)
HALF = ONE / 2
THIRD = ONE / 3
PI = arb.pi()
IMAG = acb(0, 1)
S = IMAG * arb(3).sqrt()
PERMS = tuple(permutations(range(3)))


def beta(a, b):
    return (
        PI
        * a.gamma()
        * b.gamma()
        * (1 - a - b).gamma()
        / ((1 - a).gamma() * (1 - b).gamma() * (a + b).gamma())
    )


KS = beta(ONE / 6, ONE / 6)
KR = 9 * beta(THIRD, ONE / 6) / 16


def powr(z, p):
    return (p * z.log(analytic=True)).exp()


def signed_periods(t, v):
    if (1 - t).imag.contains(0) and not (1 - t).real > 0:
        raise ValueError("cut t")
    if t.imag.contains(0) and not t.real > 0:
        raise ValueError("cut 1-t")
    f = t.hypgeom_2f1(5 * ONE / 6, ONE / 6, THIRD)
    fp = (5 * ONE / 12) * t.hypgeom_2f1(11 * ONE / 6, 7 * ONE / 6, 4 * THIRD)
    rf = t.hypgeom_2f1(3 * HALF, 5 * ONE / 6, 5 * THIRD)
    rp = 3 * ONE / 4 * t.hypgeom_2f1(5 * HALF, 11 * ONE / 6, 8 * THIRD)
    return (
        f / (v * v),
        v * (-f / 3 - 2 * (t - 1) * fp),
        rf,
        (4 - 5 * t) * rf / 3 - 2 * t * (t - 1) * rp,
    )


def profile(t, ct, unit, g00, g10, g01, g11, h):
    # h = analytically continued |1-t|.
    b = (acb(0), acb(1), t)
    p1 = 1 - ct + ct * ct
    p0 = -ct * (1 + ct) / 2
    odd = -3 * S * ct * (1 - ct) / 2
    xx = yy = acb(0)
    for i, j, k in PERMS:
        parity = 1 if (j - i) % 3 == 1 else -1
        d = b[j] - b[i]
        hdir = unit if (i, j) == (0, 2) else -unit if (i, j) == (2, 0) else d if k == 2 else d / h
        if i < j:
            xx += 2 * d * hdir * (p0 * (g10 - b[k] * g00) + p1 * (g11 - b[k] * g01))
        w = hdir * (b[k] - b[j])
        yy += w * ((p0 + odd * parity) * (g10 - b[i] * g00) + p1 * (g11 - b[i] * g01))
    return xx, yy


def density(which, u, v):
    if which == 0:
        ang = PI * v / 3
        rmax = 1 / (2 * ang.cos())
        dang = PI / 3
    else:
        ang = PI / 2 - PI * v / 6
        rmax = 2 * (PI * v / 6).sin()
        dang = PI / 6
    ud = (IMAG * ang).exp()
    cd = (-IMAG * ang).exp()
    r = rmax * u**3
    t, ct = r * ud, r * cd
    s0 = powr(rmax, THIRD)
    p = signed_periods(t, s0 * u * (IMAG * ang / 3).exp())
    q = signed_periods(ct, s0 * u * (-IMAG * ang / 3).exp())
    g00 = KS * p[0] * q[0] + KR * p[2] * q[2]
    g11 = KS * p[1] * q[1] + KR * p[3] * q[3]
    g10 = KS * p[1] * q[0] + KR * p[3] * q[2]
    g01 = KS * p[0] * q[1] + KR * p[2] * q[3]
    h = ((1 - t) * (1 - ct)).sqrt(analytic=True)
    x, y = profile(t, ct, ud, g00, g10, g01, g11, h)
    xx, yy = profile(ct, t, cd, g00, g01, g10, g11, h)
    # A=8 Re K(t)conj(K(1-t)). Sum of reflected angular densities.
    a = 4 * (t.elliptic_k() * (1 - ct).elliptic_k() + ct.elliptic_k() * (1 - t).elliptic_k())
    j = -(1 - S) / 72 * 3 * dang * s0 * powr(h, -5 * THIRD) * a
    return (x + xx) * j, (y + yy) * j


def gauss(n):
    from math import comb

    coeff = [0] * (n + 1)
    for k in range(n // 2 + 1):
        coeff[n - 2 * k] = (-1) ** k * comb(n, k) * comb(2 * n - 2 * k, n)
    P = fmpz_poly(coeff)
    vals = P.complex_roots()
    assert len(vals) == n and all(
        z.imag.contains(0) and m == 1 and abs(z.real) < 1 for z, m in vals
    )
    return [
        (z.real, 2 * (2**n) ** 2 / ((1 - z.real * z.real) * P.derivative()(z.real) ** 2))
        for z, m in vals
    ]


def majorant(which, u, v):
    if which == 0:
        ang = PI * v / 3
        rmax = 1 / (2 * ang.cos())
        dang = PI / 3
    else:
        ang = PI / 2 - PI * v / 6
        rmax = 2 * (PI * v / 6).sin()
        dang = PI / 6
    ud = (IMAG * ang).exp()
    cd = (-IMAG * ang).exp()
    r = rmax * u**3
    t, c = r * ud, r * cd
    q = max(arb(0), t.real.upper(), c.real.upper())
    if not q < 1 or not rmax.real > 0:
        return None
    if not all(z.real.lower() + z.imag.abs_lower() > 0 for z in (t, c)):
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
    g00 = KS * a * a + KR * R * R
    g10 = KS * d * a + KR * D * R
    g11 = KS * d * d + KR * D * D
    W = max(ONE, abs(ud).upper(), abs(cd).upper(), ((1 + T) / b).upper())
    p0 = 4 * T * (1 + T)
    p1 = 1 + T + T * T
    pol = 6 * W * (1 + T) * (p0 * (g10 + T * g00) + p1 * (g11 + T * g10))
    A = 4 * PI**2 * b ** (-HALF) * (5 + max(arb(0), -m.log().lower()))
    return (2 * pol / 36 * 3 * dang * abs(rmax).upper() ** THIRD * b ** (-5 * THIRD) * A).upper()


def enclosure(which, uc, uh, vc, vh, rules):
    U = acb(arb(uc, 2 * uh), arb(0, 2 * uh))
    V = acb(arb(vc, 2 * vh), arb(0, 2 * vh))
    M = majorant(which, U, V)
    if M is None:
        return None
    rho = 2 + arb(3).sqrt()
    n = next((k for k in rules if 8 * M * rho ** (-2 * k) / (1 - 1 / rho) < arb(2)), max(rules))
    # Each one-dimensional error is at most 4 times the Chebyshev
    # tail on [-1,1]. Sequential errors introduce another factor
    # 4, then scale by uh*vh. Each coefficient is <=2M/rho^k.
    e = 32 * M * rho ** (-2 * n) / (1 - 1 / rho) * uh * vh
    out = [acb(0), acb(0)]
    for u, w in rules[n]:
        for v, s in rules[n]:
            f = density(which, acb(uc + uh * u), acb(vc + vh * v))
            for i in range(2):
                out[i] += w * s * f[i]
    return [v * uh * vh + acb(arb(0, e), arb(0, e)) for v in out]


def shells(maxn, div):
    for j in range(maxn):
        u = ONE / 2 ** (j + 1)
        for k in range(div):
            yield u * (1 + (2 * k + 1) * HALF / div), u * HALF / div


def linear(div):
    for j in range(div):
        yield (j + HALF) / div, HALF / div


def tile(task):
    which, k = task
    rules = {n: gauss(n) for n in range(5, 15)}
    uc, uh = list(shells(12, 4))[k]
    angular = linear(4) if which == 0 else shells(16, 4)
    todo = [(uc, uh, vc, vh, 0) for vc, vh in angular]
    out = [acb(0), acb(0)]
    accepted = 0
    while todo:
        u, du, v, dv, depth = todo.pop()
        assert depth < 20
        a = enclosure(which, u, du, v, dv, rules)
        if a is None:
            if depth % 2:
                todo.extend((u, du, v + i * dv / 2, dv / 2, depth + 1) for i in (-1, 1))
            else:
                todo.extend((u + i * du / 2, du / 2, v, dv, depth + 1) for i in (-1, 1))
        else:
            assert all(x.is_finite() for x in a)
            out = [x + y for x, y in zip(out, a, strict=True)]
            accepted += 1
    # Return exact outward rounded endpoints, not float centers or radii.
    bounds = [x.mid_rad_10exp(45) for z in out for x in (z.real, z.imag)]
    return which, k, accepted, [(int(m), int(r), int(e)) for m, r, e in bounds]


def tail():
    q = acb(ONE / 2**15)
    f = q.hypgeom_2f1(5 * ONE / 6, ONE / 6, THIRD).real
    fp = (5 * ONE / 12 * q.hypgeom_2f1(11 * ONE / 6, 7 * ONE / 6, 4 * THIRD)).real
    R = q.hypgeom_2f1(3 * HALF, 5 * ONE / 6, 5 * THIRD).real
    Rp = (3 * ONE / 4 * q.hypgeom_2f1(5 * HALF, 11 * ONE / 6, 8 * THIRD)).real
    U = f / 3 + 2 * (1 + q.real) * fp
    V = (4 + 5 * q.real) * R / 3 + 2 * q.real * (1 + q.real) * Rp
    r = q.real
    # Bounds for r^(4/3)g00, r^(1/3)|g10|, and g11 as r -> 0.
    assert KS * f * f + KR * R * R * r ** (4 * THIRD) < 41
    assert KS * f * U + KR * V * R * r**THIRD < 81
    assert KS * U * U * r ** (2 * THIRD) + KR * V * V < 41
    norm = (
        arb("4.01")
        / 36
        * (4 * (81 + 41) * r ** (2 * THIRD) + (1 + r + r * r) * (41 + 81 * r ** (2 * THIRD)))
    )
    # Bound |G_A| by 8(5+log(1/r)); use |t|<=2^-15
    # and cos(arg t / 2)>=1/sqrt(2) in the Euler integral.
    a = 4 * PI * 2 ** (ONE / 4) / (1 - r).sqrt()
    assert a < 16
    assert 8 * norm * (1 - r) ** (-5 * THIRD) < 41
    eps = ONE / 2**36
    wedge = PI / (3 * 2**16)
    assert 2 * (wedge / 2).sin() < r
    err = 6 * PI * 41 * eps**THIRD * (8 - eps.log()) + 3 * 41 * wedge * r**THIRD * (8 - r.log())
    assert err < 7
    return err


def check_fold():
    from opus_b46_su9_neutral_g5_shape_periods import shape_density

    for which in (0, 1):
        for u, v in ((ONE / 2, ONE / 3), (3 * ONE / 4, 2 * ONE / 3)):
            if which == 0:
                ang = PI * v / 3
                rmax = 1 / (2 * ang.cos())
                dang = PI / 3
            else:
                ang = PI / 2 - PI * v / 6
                rmax = 2 * (PI * v / 6).sin()
                dang = PI / 6
            r = rmax * u**3
            t = r * (IMAG * ang).exp()
            x = y = acb(0)
            for z in (t, t.conjugate()):
                b = (0, 1, z)
                for i, j, k in PERMS:
                    d = b[j] - b[i]
                    dx, dy = shape_density((b[k] - b[i]) / d)
                    # Jacobian in t alone, applied after ordinary integrals.
                    jac = abs(d) ** (-4)
                    x += jac * dx
                    y += jac * dy
            jac = 3 * dang * rmax * r * u * u
            X, Y = density(which, acb(u), acb(v))
            assert X.overlaps(x * jac) and Y.overlaps(y * jac)


def main():
    check_fold()
    radius = tail()
    total = [acb(0), acb(0)]
    count = 0
    tasks = [(i, k) for k in range(48) for i in range(2)]
    with Pool(int(os.environ.get("W18_WORKERS", "4"))) as pool:
        for i, k, n, b in pool.imap_unordered(tile, tasks):
            balls = [arb(m, rad) * arb(10) ** e for m, rad, e in b]
            total[0] += acb(*balls[:2])
            total[1] += acb(*balls[2:])
            count += n
            if k % 12 == 0:
                print(i, k, n, *balls, flush=True)
    total = [z + acb(arb(0, radius), arb(0, radius)) for z in total]
    print("cells", count, "tail", radius, "certified", *total, flush=True)
    brackets = ((-590, -570, 995, 1017), (-286, -267, -840, -820))
    for z, (a, b, c, d) in zip(total, brackets, strict=True):
        print(
            tuple(str(x) for x in (z.real.lower(), z.real.upper(), z.imag.lower(), z.imag.upper())),
            flush=True,
        )
        assert a < z.real and z.real < b and c < z.imag and z.imag < d
    assert all(not z.real.contains(0) for z in total)


if __name__ == "__main__":
    main()
