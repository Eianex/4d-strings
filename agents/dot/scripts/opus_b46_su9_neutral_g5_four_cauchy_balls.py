"""Certified singular pieces of the CCAA Cauchy moments, using python-flint."""

from flint import acb, arb, ctx, fmpq

PI = arb.pi


def mul(a, b):
    return [sum((a[k] * b[j - k] for k in range(j + 1)), acb(0)) for j in range(len(a))]


def product_power(factors, e, n):
    """Power of product(1 + factor*z), with constant term one."""
    out = [acb(1)] + [acb(0)] * (n - 1)
    for f in factors:
        a = [acb(1)]
        for j in range(1, n):
            a.append(a[-1] * f * (e - j + 1) / j)
        out = mul(out, a)
    return out


def series(factors, s0, n):
    return tuple(
        [x * s0**e for x in product_power(factors, e, n)]
        for e in (fmpq(-1, 2), fmpq(-1, 3), fmpq(-5, 6))
    )


def inflate(z, error):
    return z + acb(arb(0, error.upper()), arb(0, error.upper()))


def powers_bound(low):
    if not low > 0:
        raise ValueError("Cauchy circle not separated from roots")
    return tuple(low**e for e in (fmpq(-1, 2), fmpq(-1, 3), fmpq(-5, 6)))


def disk(b, others, g, moment, rho, radius, m, n=32):
    """Ball for integral on |z-b|<rho. rho and radius must be positive exact data."""
    if not (0 < rho < radius and m in (0, 1) and n > 0):
        raise ValueError("invalid branch disk parameters")
    u, v = (b - c for c in others)
    if not (abs(u) > radius and abs(v) > radius):
        raise ValueError("branch disk contains a second branch")
    s0 = u * v
    # Select one log of S(0), including on the negative real ray; all three
    # powers share it. The resulting AH*conj(C) and A*conj(CL) are sheet-free.
    shift = acb(0)
    if s0.real < 0:
        s0 = -s0
        shift = acb(0, PI())
    log = s0.log() + shift
    if not log.is_finite():
        raise ValueError("split or rotate S(0) chart to avoid a straddled log cut")
    h, a, c = tuple(
        [x * (e * log).exp() for x in product_power((1 / u, 1 / v), e, n + 1)]
        for e in (fmpq(-1, 2), fmpq(-1, 3), fmpq(-5, 6))
    )
    if m:
        c = [b * x + y for x, y in zip(c, [acb(0)] + c[:-1], strict=True)]
    l0 = [x * 2 / (2 * j + 1) for j, x in enumerate(h)]
    l1 = [x * 2 / (2 * j + 3) for j, x in enumerate(h)]
    ah = mul(
        a, [((moment - b * g) * x - g * y) / 2 for x, y in zip(l0, [acb(0)] + l1[:-1], strict=True)]
    )
    cl = mul(c, l0)
    x, y = fmpq(7, 3), fmpq(4, 3)
    p = PI()
    value = (
        2
        * p
        * sum(
            (
                ah[j] * c[j + 1].conjugate() * rho ** (2 * j + x) / (2 * j + x)
                - p * a[j] * cl[j].conjugate() * rho ** (2 * j + y) / (2 * j + y)
                for j in range(n)
            ),
            acb(0),
        )
    )
    mh, ma, mc = powers_bound((abs(u) - radius) * (abs(v) - radius))
    mc *= (abs(b) + radius) ** m
    mhh = (abs(moment - b * g) + abs(g) * radius / 3) * mh
    q = rho / radius
    error = (
        2
        * p
        * rho**y
        * q ** (2 * n)
        / (1 - q * q)
        * (q * ma * mhh * mc / (2 * n + x) + 2 * p * ma * mc * mh / (2 * n + y))
    )
    return inflate(value, error)


def exterior(branches, g, moment, rho, radius, m, n=32):
    """Ball for the origin-centred circular prescription |z|>1/rho."""
    if not (0 < rho < radius and m in (0, 1) and n > 0):
        raise ValueError("invalid exterior disk parameters")
    low = arb(1)
    derivative = arb(0)
    for b in branches:
        margin = 1 - abs(b) * radius
        if not margin > 0:
            raise ValueError("outer Cauchy circle reaches a branch")
        low *= margin
        derivative += abs(b) / margin
    d = 2 - m
    size = n + d
    h, a, c = series([-b for b in branches], acb(1), size)
    u = [
        (g * x - moment * y) / (2 * j - 1)
        for j, (x, y) in enumerate(zip(h, [acb(0)] + h[:-1], strict=True))
    ]
    l0 = [x * 2 / (2 * j + 1) for j, x in enumerate(h)]
    au, cl = mul(a, u), mul(c, l0)
    x = 3 - 2 * m
    p = PI()
    value = (
        2
        * p
        * sum(
            (
                au[j + d] * c[j].conjugate() * rho ** (2 * j + x) / (2 * j + x)
                + p * a[j + d] * cl[j].conjugate() * rho ** (2 * j + x + 1) / (2 * j + x + 1)
                for j in range(n)
            ),
            acb(0),
        )
    )
    mh, ma, mc = powers_bound(low)
    mu = abs(g) + radius * mh * (abs(g) * derivative / 2 + abs(moment))
    q = rho / radius
    error = (
        2
        * p
        * rho**x
        / radius**d
        * q ** (2 * n)
        / (1 - q * q)
        * (ma * mu * mc / (2 * n + x) + 2 * p * rho * ma * mc * mh / (2 * n + x + 1))
    )
    return inflate(value, error)


def beta_symmetric():
    """G_A for P=z(z^2-1); shift of branches leaves it unchanged."""
    return PI() / 2 * (arb(fmpq(1, 4)).gamma() / arb(fmpq(3, 4)).gamma()) ** 2


def check():
    ctx.prec = 144
    g, zero = beta_symmetric(), acb(0)
    z = [acb(-1), zero, acb(1)]
    shift = arb(fmpq(1, 3))
    zz = [b + shift for b in z]
    rho, radius = arb("0.4"), arb("0.7")
    for m in (0, 1):
        a = disk(z[2], z[:2], g, zero, rho, arb("0.8"), m, 24)
        aa = disk(z[2], z[:2], g, zero, rho, arb("0.8"), m, 52)
        e = exterior(z, g, zero, rho, radius, m)
        ee = exterior(z, g, zero, rho, radius, m, 56)
        f = exterior(zz, g, shift * g, rho, radius, m)
        ff = exterior(zz, g, shift * g, rho, radius, m, 56)
        assert a.overlaps(aa) and e.overlaps(ee) and f.overlaps(ff)
        # Exact left/right reflection of the branch disks.
        neg = disk(z[0], z[1:], g, zero, rho, arb("0.8"), m, 24)
        assert neg.overlaps((-1) ** m * a)
        if m == 1:
            assert e.contains(0) and f.real < 0
        print(f"m={m}: branch={a}; exterior={ee}; shifted exterior={ff}")
    tiny = arb("0.00001")
    e0 = exterior(z, g, zero, tiny, radius, 0)
    f1 = exterior(zz, g, shift * g, tiny, radius, 1)
    assert abs(e0 / (-PI() * g * tiny**3 / 9) - 1) < arb("0.00001")
    assert abs(f1 / (-PI() * shift * g * tiny) - 1) < arb("0.00001")


def a_periods(t):
    """Use the Legendre chart away from its cuts (or split before evaluation)."""
    k, e = t.elliptic_k(), t.elliptic_e()
    kp, ep = (1 - t).elliptic_k(), (1 - t).elliptic_e()
    p = k * kp.conjugate()
    g = 8 * p.real
    mm = 4 * ((k - e) * kp.conjugate() + ep * k.conjugate())
    if not (g.is_finite() and mm.is_finite()):
        raise ValueError("nonfinite period ball")
    return g, mm


def bounded_kernel(z, b, others, g, moment):
    """Carlson ball with no artificial cuts in a branch's Voronoi cell.

    A rectangular ball may stick outside the cell, but it is enough that
    both Carlson arguments remain in the open right half-plane.
    """
    u = z - b
    d, e = (c - b for c in others)
    v, w = 1 - u / d, 1 - u / e
    if not (v.real > 0 and w.real > 0 and abs(u) > 0):
        raise ValueError("split or reanchor a box that crosses the safe chart")
    f = acb.elliptic_rf(v, w, acb(1))
    rd = acb.elliptic_rd(v, w, acb(1))
    s0 = d * e
    phase = (s0 / abs(s0)) * (u.conjugate() / abs(u))
    return ((moment - b * g) * f - g * u * rd / 3 - 2 * PI() * phase * f.conjugate()) / (
        s0 * v.sqrt() * w.sqrt()
    )


def crosscheck():
    """Independent, floating-point, Gauss--Legendre check of the geometry/signs."""
    import numpy as np
    from opus_b46_su9_neutral_g5_four_cauchy import cauchy
    from scipy.special import roots_legendre

    def direct(t, shift, g, mm, lo, hi, centre, n, invert):
        x, weights = roots_legendre(n)
        ang = np.pi * (x + 1)
        u = (x + 1) / 2
        radial = lo + (hi - lo) * (u if invert else u**3)
        stretch = 1 if invert else 3 * u**2
        w = np.exp(1j * ang[:, None]) * radial
        z = 1 / w if invert else centre + w
        y = z - shift
        P = y * (y - 1) * (y - t)
        v = P / abs(P) ** (5 / 3) * cauchy(y, t, g, mm)
        jac = radial ** (-3) if invert else radial
        wt = np.pi * (hi - lo) / 2 * weights[:, None] * weights * jac * stretch
        # The leading harmonic integrates to zero on every circle at infinity.
        if invert:
            v += g * z**2 / abs(z) ** 5
        return np.array([np.sum(wt * v), np.sum(wt * v * z.conj())])

    rho, R = arb("0.4"), arb("0.7")
    radius = arb("0.8")
    shift = arb(fmpq(1, 3)) - 1
    g = beta_symmetric()
    target = np.array(
        [
            complex(exterior([acb(x) + shift for x in (0, 1, 2)], g, (1 + shift) * g, rho, R, m))
            for m in (0, 1)
        ]
    )
    observed = direct(2, float(shift), float(g), float(g), 0, 0.4, 0, 128, True)
    print("translated exterior difference:", observed - target)
    assert np.max(abs(observed - target)) < 1e-10

    t = acb(arb(fmpq(1, 3)), arb(fmpq(1, 4)))
    g, mm = a_periods(t)
    branches = [acb(0), acb(1), t]
    for re, im in (
        ("0.16", "0.01"),
        ("0.1", "0.48"),
        ("0.8", "0.05"),
        ("0.66666", "0.125"),
        ("-1.42", "-0.64"),
    ):
        z = acb(arb(re), arb(im))
        b = min(branches, key=lambda a: abs(complex(a - z)))
        others = [c for c in branches if c is not b]
        got = bounded_kernel(z, b, others, g, mm)
        expect = cauchy(complex(z), complex(t), float(g), complex(mm))
        assert abs(complex(got) - expect) < 1e-10
        box = acb(arb(z.real, arb("0.000001")), arb(z.imag, arb("0.000001")))
        assert bounded_kernel(box, b, others, g, mm).contains(got)
    r = arb("0.13")
    for j, b in enumerate(branches):
        others = [c for k, c in enumerate(branches) if k != j]
        expected = np.array([complex(disk(b, others, g, mm, r, arb("0.3"), m)) for m in (0, 1)])
        got = direct(complex(t), 0, float(g), complex(mm), 0, 0.13, complex(b), 192, False)
        print(f"complex branch {j}:", expected, "difference:", got - expected)
        assert np.max(abs(got - expected)) < 1e-6
    expected = np.array([complex(exterior(branches, g, mm, rho, radius, m)) for m in (0, 1)])
    got = direct(complex(t), 0, float(g), complex(mm), 0, 0.4, 0, 128, True)
    print("complex exterior:", expected, "difference:", got - expected)
    assert np.max(abs(got - expected)) < 1e-10


if __name__ == "__main__":
    import sys

    check()
    if "--quadrature" in sys.argv:
        crosscheck()
