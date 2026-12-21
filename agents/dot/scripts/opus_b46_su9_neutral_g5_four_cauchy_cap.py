"""Explicit uniformly valid majorants for the degenerate CCAA shape cap."""

from flint import arb, ctx, fmpq

Q = fmpq
A = arb


def beta(a, b):
    return (
        A.pi()
        * a.gamma()
        * b.gamma()
        * (1 - a - b).gamma()
        / ((1 - a).gamma() * (1 - b).gamma() * (a + b).gamma())
    )


def radial(power, radius):
    return 2 * A.pi() * radius ** (2 - power) / (2 - power)


def lograd(power, radius):
    return radial(power, radius) * (-radius.log() + 1 / (2 - power))


def errors():
    """Returns E1 constant and E0 affine-log constants, after r^-1/3."""

    def log(x):
        return A(x).log()

    pi = A.pi()
    p = Q(2, 3)
    fac = A(Q(32, 15)) ** p
    near1 = fac * ((114 + 26 * log(Q(8, 5))) * radial(p, A(1) / 4) + 26 * lograd(p, A(1) / 4))
    far = pi * fac * (90 + 24 * (1 + log(2)))
    rest = A(4) ** p * ((114 + 26 * log(4)) * radial(2 * p, A(17) / 8) + 26 * 9 * pi / 2)
    e1 = near1 + far + rest
    local0 = A(2) ** p * radial(Q(5, 3), A(2))
    localt = A(2) ** Q(5, 3) * radial(p, A(1) / 2)
    localfac = A(Q(4, 3)) ** p
    local = localfac * (
        local0 * (114 + 26 * log(Q(8, 3)))
        + localt * (114 + 26 * log(Q(4, 3)) + 26 * (log(2) + 1 / (2 - p)))
    )
    span = A(4) ** p * A(2) ** p * 6 * pi / A(2) ** Q(1, 3)
    e0_a = local + span * (114 + 26 * log(4)) + Q(4, 3) * near1 + far / 2
    e0_b = 26 * (localfac * (local0 + localt) + span)
    return e1, e0_a, e0_b


def coefficients(delta, *, include_lower=False):
    """Bounds with positive coefficients; order H00,H10,H11 scaling."""
    d = delta
    s = A(1) / 6
    cs = beta(s, s).sqrt()
    hh = beta(2 * s, s)
    cr = 3 * hh.sqrt() / 4
    fs = (1 - d) ** (-5 * s)
    ds = (5 * s / 2) * (1 - d) ** (-11 * s)
    fr = (1 - d) ** (-9 * s)
    dr = (9 * s / 2) * (1 - d) ** (-15 * s)
    s0 = cs * fs
    s1 = cs * (fs / 3 + 2 * (1 + d) * ds)
    r0 = cr * fr
    # |p_r^1 - sqrt(h)| <= delta*ell
    ell = cr * (Q(4, 3) * dr + Q(5, 3) * fr + 2 * (1 + d) * dr)
    r1 = hh.sqrt() + d * ell
    c00 = s0**2 + d ** Q(4, 3) * r0**2
    c10 = s0 * s1 + d ** Q(1, 3) * r0 * r1
    c11 = d ** Q(2, 3) * s1**2 + r1**2
    hdiff = d ** Q(2, 3) * s1**2 + d * ell * (r1 + hh.sqrt())
    w00 = (1 + d) / 4
    w01 = (1 + 4 * d + d * d) / 4
    w11d = (3 + 3 * d + 2 * d * d) / 4
    w11 = A(1) / 2 + d * w11d
    D = 1 + d + d * d
    f0 = (1 + d) / 2 * c00 + D * c10
    f1 = d ** Q(2, 3) * (1 + d) / 2 * c10 + D * c11
    q0 = 2 * (d ** Q(2, 3) * f0 * w00 + f1 * w01)
    q1 = 2 * (d ** Q(2, 3) * f0 * w01 + f1 * w11)
    i0 = (w00 * c00 * d ** Q(2, 3) + 2 * w01 * (c00 * c11).sqrt() * d ** Q(1, 3) + w11 * c11) ** 2
    b0 = d ** Q(1, 3) * c11 + (1 + d) * c10 + c00
    b1 = ((1 + d) * c11 + 2 * d ** Q(2, 3) * c10) / 3
    f1diff = (d + d * d) * c11 + hdiff + d ** Q(2, 3) * (1 + d) / 2 * c10
    qdiff = d ** Q(2, 3) * f0 * w01 + f1diff * w11 + hh * d * w11d
    bdiff = (hdiff + d * c11 + 2 * d ** Q(2, 3) * c10) / 3
    out = hh, q0, q1, i0, b0, b1, qdiff, bdiff
    if include_lower:
        if not (A(1) / 2 > d * w11d and hh > hdiff):
            return (*out, A(0))
        low = (
            (A(1) / 2 - d * w11d) * (hh - hdiff)
            - w00 * c00 * d ** Q(2, 3)
            - 2 * w01 * (c00 * c11).sqrt() * d ** Q(1, 3)
        )
        return (*out, low**2 if low > 0 else A(0))
    return out


def cap(delta):
    if not 0 < delta <= A(1) / 8:
        raise ValueError("outside the certified cusp chart")
    d = delta
    hh, q0, q1, i0, b0, b1, qdiff, bdiff = coefficients(d)
    e1, e0_a, e0_b = errors()
    gg = [A(36), A(10)]
    ell = -d.log()

    def integrate(c):
        return (
            2
            * A.pi()
            / (1 - d) ** Q(5, 3)
            * 3
            * d ** Q(1, 3)
            * (c[0] + c[1] * (ell + 3) + c[2] * (ell * ell + 6 * ell + 18))
        )

    gg2 = [gg[0] ** 2, 2 * gg[0] * gg[1], gg[1] ** 2]
    h = d ** Q(2, 3)
    jeq = q0 * h * b0 + q1 * b1
    el = [q0 * h * e0_a + q1 * e1, q0 * h * e0_b]
    jc = [
        jeq * x + y
        for x, y in zip(
            gg2, [gg[0] * el[0], gg[0] * el[1] + gg[1] * el[0], gg[1] * el[1]], strict=True
        )
    ]
    iupper = integrate([i0 * x for x in gg2])
    jupper = integrate(jc)
    # Sign bound on whole cap uses lower annular bound for G and monotonic
    # r^(2/3) (a+b*ell) on ell >= -log(delta); here a,b>0.
    gl = 2 * A.pi() * (ell - 2)
    lower = None
    if gl > 0 and ell > Q(3, 2):
        eb1 = bdiff + e1 / gl
        lower = (
            hh**2 / 3
            - 2 * (hh / 2 * eb1 + hh / 3 * qdiff + qdiff * eb1)
            - q0 * h * (b0 + (e0_a + e0_b * ell) / gl)
        )
    return iupper, jupper, (2 * iupper / 9 + jupper / 6), lower


def check_geometric_constants():
    pi = A.pi()
    z = (A(2) / 3).sqrt()
    k = (z + (1 + z * z).sqrt()).log()
    split = (2 + A(3).sqrt()).log()
    # Complex triangle shape bound from the real Legendre integral.
    uniform = 8 * pi / A(2).sqrt()
    assert uniform * (2 * k / A(3).sqrt() + split) < 70
    assert 2 * uniform / A(3).sqrt() < 22
    tight = 8 * pi / (2 * (A(7) / 8).sqrt()) * A(2) ** Q(1, 4)
    assert tight * (2 * k / A(3).sqrt() + split) < 36
    assert tight / A(3).sqrt() < 10
    assert (70 + 22 * (A(3).log() + (A(8) / 7).log())) * 8 / 7 < 114
    assert 22 * A(8) / 7 < 26
    assert (70 + 22 * (A(12) / 7).log()) * 16 / 15 < 90
    assert 22 * A(16) / 15 < 24


def main():
    ctx.prec = 160
    check_geometric_constants()
    print("error constants", errors())
    for k in (6, 9, 10, 11, 12, 15, 20, 30, 50, 55, 60, 65, 80, 85, 90, 100):
        i, j, even, lower = cap(A(10) ** (-k))
        print(k, float(i), float(j), float(even), float(lower))
    assert cap(A(10) ** (-12))[2] < A(48677)
    assert cap(A(10) ** (-20))[2] < A(203)
    assert cap(A(10) ** (-55))[3] > 11


if __name__ == "__main__":
    main()
