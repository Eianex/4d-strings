"""Signed CCAA cusp limit and finite-radius positivity bounds."""

from flint import arb, ctx, fmpq
from opus_b46_su9_neutral_g5_four_cauchy_cap import beta, coefficients, errors, lograd, radial

Q = fmpq
A = arb


def limit_ball(n=3000):
    """E1(0) via a positive telescopically bounded coefficient series."""
    pref = 2 ** (A(10) / 3) * A.pi() ** 2
    coeff = A(1)
    term = A(1)
    total = A(0)
    for k in range(n):
        first = A(2 * k) + A(2) / 3
        diff = first ** (-2) - (first + 2) ** (-2)
        total += coeff**2 * diff
        term *= Q(-3 * k - 2, 3 * k + 3)
        coeff += term
    tail = (A(2 * n) + A(2) / 3) ** (-2)
    return -pref * (total + tail / 9).union(total + tail)


def variation(delta):
    """Bound |E1(t)-E1(0)| for all r <= delta. Uniform in reduced angle."""
    d = delta
    if not 0 < d <= A(1) / 8:
        raise ValueError("outside the certified cusp region")
    ell = -d.log()

    def ln(u):
        return A(u).log()

    p = Q(2, 3)
    pi = A.pi()
    local = (
        2
        * A(Q(4, 3)) ** p
        * ((114 + 26 * (ell + ln(Q(4, 3)))) * radial(2 * p, A(2)) + 26 * 9 * pi / 2)
    )
    # Derivative v|v|^(-5/3) has tangential norm |v|^(-5/3) and smaller radial
    # norm. Integrating along the perturbation with |t/z|<=1/2 improves
    # the Lipschitz coefficient to <9/5.
    lip = A(9) / 5
    mid = 6 * pi * A(4) ** p / A(2) ** Q(1, 3) * (114 + 26 * (ell + ln(4)))
    near1 = A(Q(4, 3)) ** Q(7, 3) * (
        (114 + 26 * ln(Q(8, 5))) * radial(p, A(1) / 4) + 26 * lograd(p, A(1) / 4)
    )
    far = pi * A(2) ** p / 4 * (90 + 24 * (ln(2) + A(1) / 2))
    geometry = d**p * (local + lip * mid) + lip * d * (near1 + far)
    # J0(a) <= ja |a|^(-1/3) + jb, by the complex beta integral and
    # rearrangement on the half-disk about 1.
    cbeta = beta(A(1) / 3, A(1) / 2)
    ja = A(2) ** p * cbeta
    jb = A(2) ** Q(4, 3) * radial(Q(5, 3), A(1) / 2)
    wc = A(2) ** Q(4, 3) * A(8) / 3 * pi
    convolution = ja * (2 * cbeta * d**p + wc * d) + jb * d * (36 + 10 * ell)
    return geometry + convolution


def lower_j(delta, base):
    """Lower bound on j/G_A^2 throughout the punctured cap."""
    d = delta
    ell = -d.log()
    gl = 2 * A.pi() * (ell - 2)
    if not gl > 0:
        raise ValueError("no positive lower bound for G_A")
    h, q0, _, _, b0, _, qdiff, bdiff = coefficients(d)
    _, e0_a, e0_b = errors()
    variation_normalized = variation(d) / gl
    eb1 = bdiff + abs(base).upper() / gl + variation_normalized
    leading = (h / 2 - qdiff) * (h / 3 - eb1)
    if h / 2 > qdiff and h / 3 > eb1:
        lower = 2 * (leading - qdiff * (bdiff + variation_normalized))
    else:
        lower = h**2 / 3 - 2 * (h / 2 * eb1 + h / 3 * qdiff + qdiff * eb1)
    return lower - q0 * d ** Q(2, 3) * (b0 + (e0_a + e0_b * ell) / gl)


def lower_even(delta, base):
    ilower = coefficients(delta, include_lower=True)[-1]
    even = 2 * ilower / 9 + lower_j(delta, base) / 6
    if not even > 0:
        return even, None
    # The reflected chart has angular width 2 acos(r/2), bounded below by
    # its value at delta, and the factor |1-t|^-5/3 is at least (1+delta)^-5/3.
    integrated = even * lower_shape_weight(delta)
    return even, integrated


def lower_shape_weight(delta, inner=None):
    def integral(r):
        yy = -r.log() - 2
        return 3 * r ** Q(1, 3) * (yy * yy + 6 * yy + 18)

    difference = integral(delta) if inner is None else integral(delta) - integral(inner)
    return 2 * (delta / 2).acos() * (1 + delta) ** (-Q(5, 3)) * (2 * A.pi()) ** 2 * difference


def segmented(base):
    total = A(0)
    inner = None
    for value in (
        "1e-12",
        "1e-10",
        "1e-8",
        "1e-7",
        "5e-7",
        "1e-6",
        "3e-6",
        "1e-5",
        "3e-5",
        "1e-4",
        "2e-4",
        "3e-4",
        "4e-4",
        "5e-4",
    ):
        delta = A(value)
        even, _ = lower_even(delta, base)
        assert even > 0
        total += even * lower_shape_weight(delta, inner)
        inner = delta
    return total


def main():
    ctx.prec = 160
    base = limit_ball()
    print("E1(0)", base, "endpoints", base.lower(), base.upper())
    for delta in (
        "0.01",
        "0.003",
        "0.001",
        "0.0005",
        "0.0004",
        "0.0003",
        "0.0002",
        "0.0001",
        "0.00003",
        "0.00001",
        "0.000001",
        "1e-8",
    ):
        d = A(delta)
        even, integral = lower_even(d, base)
        print(
            delta,
            float(variation(d)),
            float(lower_j(d, base)),
            float(even),
            float(integral) if integral is not None else "-",
            flush=True,
        )
    print("segmented cap lower bound", segmented(base))
    assert A("-213.527248") < base < A("-213.527244")
    assert lower_j(A("0.0001"), base) > 64
    assert lower_even(A("0.0005"), base)[0] > A("1.4")
    assert segmented(base) > A(170592)


if __name__ == "__main__":
    main()
