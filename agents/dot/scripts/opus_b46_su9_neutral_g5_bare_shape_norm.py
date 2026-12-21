"""Smooth two-chart polynomial quadrature for the bare T shape norm."""

from functools import cache
from itertools import product

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_shape_certificate import gauss

IMAG = acb(0, 1)
ONE = arb(1)
P = arb.pi()
THIRD = ONE / 3


def pospower(z, n):
    assert z.real > 0
    return (n * z.log(analytic=True)).exp()


def coords(which, u, v, k):
    if not which:
        angle = P * v / 3
        rmax = 1 / (2 * angle.cos())
        if not rmax.real > 0:
            return None
        radial = 6 * P / 3 * pospower(rmax, THIRD)
    else:
        z = P * v**k / 6
        angle = P / 2 - z
        f = z.sinc()
        if not f.real > 0:
            return None
        rmax = 2 * z.sin()
        radial = k * P * (P / 3) ** THIRD * v ** (4 * k // 3 - 1) * pospower(f, THIRD)
    r = rmax * u**3
    t, c = r * (IMAG * angle).exp(), r * (-IMAG * angle).exp()
    S = 1 + t * c + (1 - t) * (1 - c)
    if not (S.real > 0 and (1 - t).real > 0 and (1 - c).real > 0):
        return None
    d = radial * pospower(1 - t, -5 * ONE / 6) * pospower(1 - c, -5 * ONE / 6)
    return d * S.sqrt(analytic=True), d * S


def bounds(which, U, V, k):
    a = coords(which, U, V, k)
    return None if a is None else tuple(abs(q).upper() for q in a)


@cache
def nodes(n):
    return tuple(gauss(n))


def panel(which, u, du, v, dv, k, n, depth):
    U = acb(arb(u, 2 * du), arb(0, 2 * du))
    V = acb(arb(v, 2 * dv), arb(0, 2 * dv))
    M = bounds(which, U, V, k)
    if M is None:
        assert depth < 20
        if depth % 2:
            args = [(u, du, v + j * dv / 2, dv / 2) for j in (-1, 1)]
        else:
            args = [(u + j * du / 2, du / 2, v, dv) for j in (-1, 1)]
        panels = [panel(which, *args0, k, n, depth + 1) for args0 in args]
        return tuple(sum(a) for a in zip(*panels, strict=True))
    out = [arb(0), arb(0)]
    for a, w in nodes(n):
        for b, z in nodes(n):
            pair = coords(which, acb(u + du * a), acb(v + dv * b), k)
            assert pair is not None
            for i, val in enumerate(pair):
                assert val.imag.contains(0)
                out[i] += w * z * val.real
    rho = 2 + arb(3).sqrt()
    err = 32 * rho ** (-2 * n) / (1 - 1 / rho) * du * dv
    return tuple(a * du * dv + arb(0, err * M[i]) for i, a in enumerate(out))


def integrate(k, n=14):
    assert k in (3, 6)
    d = 16
    h = ONE / (2 * d)
    S = [arb(0), arb(0)]
    for w, i, j in product((0, 1), range(d), range(d)):
        a = panel(w, (2 * i + 1) * h, h, (2 * j + 1) * h, h, k, n, 0)
        for t in range(2):
            S[t] += a[t]
    return S


def certify():
    ctx.dps = 55
    assert acb(arb.pi() / 2).sinc().real.overlaps(2 / arb.pi())
    a = integrate(3)
    b = integrate(6)
    assert all(x.overlaps(y) for x, y in zip(a, b, strict=True))
    assert arb("12.73781644053") < a[0] < arb("12.73781644054")
    assert arb("17.50266630491") < a[1] < arb("17.50266630492")
    print("rational and diameter shape norm", *a, flush=True)
    print("independent angular chart", *b, flush=True)
    return a


if __name__ == "__main__":
    certify()
