"""Taylor propagation for the inner Stokes periods; no nested Gauss rule."""

from flint import acb, acb_poly, acb_series, arb, ctx, fmpq
from opus_b46_su9_neutral_g5_four_cauchy_balls import inflate
from opus_b46_su9_neutral_g5_four_cauchy_compact import slit_ok

A = arb
Q = fmpq
HALF = Q(1, 2)
P0 = Q(1, 6)
P1 = Q(2, 3)


def factors(slope0, slope1, power):
    return acb_series([1, -slope0]) ** power * acb_series([1, -slope1]) ** power


def integrate_jet(g, q, h, p, sup, n):
    """Integral x^(p-1) g(x/h0) over [0,h], where q=h/h0."""
    if p == 1:
        out = acb_poly(g.coeffs()[:n]).integral()(q) / q
        fac = h
    else:
        out = acb(0)
        for k in reversed(range(n)):
            out = q * out + g[k] / (k + p)
        fac = h**p
    err = fac * sup * q**n / ((n + p) * (1 - q))
    return inflate(fac * out, err)


def radial_periods(u, b, d, e, n=22, *, slopes=None):
    """Return pairs of T0 and T1 for m=0,1. Continuation uses the slit plane."""
    aa, bb = (u / d, u / e) if slopes is None else slopes
    if not (slit_ok(1 - aa) and slit_ok(1 - bb)):
        raise ValueError("radial path reaches the principal cut")
    # ctx.cap truncates Acb series, not the proof's Cauchy remainder.
    old = ctx.cap
    ctx.cap = n
    try:
        return _radial(u, b, aa, bb, n)
    finally:
        ctx.cap = old


def _radial(u, b, aa, bb, n):
    def margins(c, R):
        return abs(1 - aa * c) - abs(aa) * R, abs(1 - bb * c) - abs(bb) * R

    R = A(1)
    while not (abs(aa) * R < A(1) / 2 and abs(bb) * R < A(1) / 2):
        R /= 2
    h = R / 2
    q = A(1) / 2
    f = factors(aa * R, bb * R, -HALF)
    g = factors(aa * R, bb * R, -5 * P0)
    ll = acb_series([f[k] / (k + HALF) for k in range(n)])
    sm, tm = margins(A(0), R)
    den = sm * tm
    hf = den ** (-HALF)
    gm = den ** (-5 * P0)
    uval = integrate_jet(f, q, h, HALF, hf, n)
    z = acb_series([b, u * R])
    zm = abs(b) + abs(u) * R
    t0 = [integrate_jet(v, q, h, P0, gm * mf, n) for v, mf in [(g, A(1)), (g * z, zm)]]
    gg = g * ll
    t1 = [integrate_jet(v, q, h, P1, 2 * gm * hf * mf, n) for v, mf in [(gg, A(1)), (gg * z, zm)]]
    c = h
    while c < A(1):
        a, bv = 1 - aa * c, 1 - bb * c
        # All sizes are dyadic; enforce separation on the larger Cauchy disk.
        R = c / 2
        sm, tm = margins(c, R)
        while not (sm > 0 and tm > 0):
            R /= 2
            sm, tm = margins(c, R)
        h = min(R / 2, 1 - c)
        q = h / R
        den = (c - R) * sm * tm
        hf = den ** (-HALF)
        gm = den ** (-5 * P0)
        s = acb_series([1, R / c])
        f = (
            c ** (-HALF)
            * a ** (-HALF)
            * bv ** (-HALF)
            * s ** (-HALF)
            * factors(aa * R / a, bb * R / bv, -HALF)
        )
        g = (
            c ** (-5 * P0)
            * a ** (-5 * P0)
            * bv ** (-5 * P0)
            * s ** (-5 * P0)
            * factors(aa * R / a, bb * R / bv, -5 * P0)
        )
        up = acb_series([uval]) + R * f.integral()
        um = abs(uval) + R * hf
        gm1 = g * up
        z = acb_series([b + u * c, u * R])
        zm = abs(b + u * c) + abs(u) * R
        for m, mf in ((0, A(1)), (1, zm)):
            gg0 = g if m == 0 else g * z
            gg1 = gm1 if m == 0 else gm1 * z
            t0[m] += integrate_jet(gg0, q, h, 1, gm * mf, n)
            t1[m] += integrate_jet(gg1, q, h, 1, gm * um * mf, n)
        uval += integrate_jet(f, q, h, 1, hf, n)
        c += h
    return t0, t1


def check():
    from scipy.special import elliprf, roots_legendre

    ctx.prec = 100
    x, w = roots_legendre(144)
    x, w = (1 + x) / 2, w / 2
    for u, b, d, e in (
        (0j, 0.4j, 1 + 0j, 1j),
        (0.53j, 0j, 1 + 0j, -0.2j),
        (0.14 + 0.6j, 0.35j, 1 + 0j, -0.0006 + 0.00014j),
    ):
        z, c, a, f = map(acb, (u, b, d, e))
        t0, t1 = radial_periods(z, c, a, f, 24)
        s = x**6
        gg = 6 * (1 - u * s / d) ** (-5 / 6) * (1 - u * s / e) ** (-5 / 6)
        k = x**3
        v0, v1 = 1 - u * k / d, 1 - u * k / e
        hh = 6 * x * elliprf(v0, v1, 1 + 0j) * v0 ** (-5 / 6) * v1 ** (-5 / 6)
        for m in (0, 1):
            v = sum(w * gg * (b + u * s) ** m)
            vv = sum(w * hh * (b + u * k) ** m)
            assert abs(v - complex(t0[m])) < 1e-8
            assert abs(vv - complex(t1[m])) < 1e-8
        print(u, t0, t1)


if __name__ == "__main__":
    check()
