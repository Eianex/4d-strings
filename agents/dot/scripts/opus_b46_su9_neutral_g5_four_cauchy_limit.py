"""Signed CCAA cusp limit and finite-radius positivity bounds."""

from flint import arb, ctx, fmpq
from opus_b46_su9_neutral_g5_four_cauchy_cap import beta, coefficients, lograd, radial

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


def period_lines(delta):
    """Affine lower/upper for G_A on the reduced cap; order constant, slope.

    DLMF 19.12.1 and 19.12.3, with t the complementary modulus squared.
    The log-series and ordinary series share weights ((1/2)_n/n!)^2.
    """
    if not 0 < delta <= A(1) / 2:
        raise ValueError("outside the period chart")
    c = delta / (4 * (1 - delta))
    e = 2 * c + c * c
    twopi = 2 * A.pi()
    log16 = 4 * A(2).log()
    angle = A.pi() / 2
    return (
        (twopi * ((1 - e) * log16 - e * angle), twopi * (1 - e)),
        (twopi * ((1 + e) * log16 + e * angle), twopi * (1 + e)),
    )


def log_square_primitive(r, line):
    """Primitive of (constant+slope*log(1/r))² r^(-2/3)."""
    if r is None:
        return A(0)
    a, b = line
    ell = -r.log()
    return 3 * r ** Q(1, 3) * (a * a + 2 * a * b * (ell + 3) + b * b * (ell * ell + 6 * ell + 18))


def nearby_triangle_lines(a, delta):
    """G(t,1,z) <= c0+c1*log_+(1/|z-t|) for |z|<=a=1/5."""
    # Take the diameter D as the unit baseline, placing the endpoint
    # incident to the shortest side at zero. The normalized third point
    # s then has |s|=|z-t|/D and |1-s|<=1, hence Re(s)>=0.
    h, k = period_lines((a + delta) / (1 - delta))[1]
    return (h + k * (1 + a).log()) / (1 - delta), k / (1 - delta)


def check_triangle_constants():
    # |s|<=1/2: elliptic logarithmic series. Larger |s|: bound K(s)
    # by pi/sqrt(2) and K(1-s) by 2^(1/4) K(1/2).
    gc, gm = period_lines(A(1) / 2)[1]
    assert gc < 42 and gm < 10
    assert 5 * A.pi() ** 2 / A(2) ** Q(1, 4) < 42
    # |t|<=1/10. For |z|<=2 use 9/10<=D<=3. At |z|>=2 use
    # (19/20)|z|<=D<=(3/2)|z| and epsilon>=9/10.
    assert (42 + 10 * A(Q(10, 3)).log()) / Q(9, 10) < 61
    assert 10 / A(Q(9, 10)) < 12
    assert (42 + 10 * A(Q(5, 3)).log()) / Q(19, 20) < 50
    assert 10 / A(Q(19, 20)) < 11


def variation(delta):
    """Bound |E1(t)-E1(0)| for all r <= delta. Uniform in reduced angle."""
    d = delta
    a = A(1) / 5
    if not 0 < d <= a / 2:
        raise ValueError("outside the sharpened cusp chart")
    ell = -d.log()

    def ln(u):
        return A(u).log()

    p, q = Q(2, 3), Q(1, 3)
    pi = A.pi()
    # |z|<=1/5: |z-t| is the short side. For |z|>=2r it is >=r.
    # In the scaled disk |z|<=2r the extra log is centered at t/r.
    tr_a, tr_b = nearby_triangle_lines(a, d)
    local_triangle = tr_a + tr_b * ell
    local = 2 * (1 - a) ** (-p) * (local_triangle * radial(2 * p, A(2)) + tr_b * 9 * pi / 2)
    # Derivative v|v|^(-5/3) has tangential norm |v|^(-5/3) and smaller radial
    # norm. Integrating along the perturbation with |t/z|<=1/2 improves
    # the Lipschitz coefficient to <9/5.
    lip = A(9) / 5
    mid = 6 * pi * (1 - a) ** (-p) / A(2) ** q * local_triangle
    # 1/5 <= |z| <= 2, outside the 1/4 disk about 1.
    radial_mass, radial_log = outer_radials(a)
    middle = A(4) ** p * ((61 + 12 * (ln(4) - ln(1 - d / a))) * radial_mass + 12 * radial_log)
    near1 = A(Q(4, 3)) ** Q(7, 3) * (
        (61 + 12 * ln(Q(8, 5))) * radial(p, A(1) / 4) + 12 * lograd(p, A(1) / 4)
    )
    far = pi * A(2) ** p / 4 * (50 + 11 * (ln(2) + A(1) / 2))
    geometry = d**p * (local + lip * mid) + lip * d * (near1 + far + middle)
    # J0(a) <= ja |a|^(-1/3) + jb, by the complex beta integral and
    # rearrangement on the half-disk about 1.
    cbeta = beta(A(1) / 3, A(1) / 2)
    ja = A(2) ** p * cbeta
    jb = A(2) ** Q(4, 3) * radial(Q(5, 3), A(1) / 2)
    wc = A(2) ** Q(4, 3) * A(8) / 3 * pi
    a_hi, b_hi = period_lines(d)[1]
    # r times the upper affine period bound increases up to d in this chart.
    convolution = ja * (2 * cbeta * d**p + wc * d) + jb * d * (a_hi + b_hi * ell)
    return geometry + convolution


def outer_radials(a):
    """Integrals of |z|^(-7/3) and its positive-log multiple on a<=|z|<=2."""
    pi, q = A.pi(), Q(1, 3)
    return 2 * pi * (a ** (-q) - A(2) ** (-q)) / q, 2 * pi * ((-3 * a.log() - 9) * a ** (-q) + 9)


def improved_e0(delta):
    """Affine-log constants for |E0| r^(1/3) on 0 < r <= delta."""
    a = A(1) / 5
    if not 0 < delta <= a / 2:
        raise ValueError("outside the sharpened E0 chart")
    p, q = Q(2, 3), Q(1, 3)
    pi = A.pi()
    h = 1 - delta / a
    mass = beta(A(1) / 6, A(2) / 3)
    logmass = A(2) ** Q(5, 3) * lograd(p, A(1) / 2) + A(2).log() * mass
    tr_a, tr_b = nearby_triangle_lines(a, delta)
    fac = (1 - a) ** (-p)
    local_a = fac * (tr_a * mass + tr_b * logmass)
    local_b = fac * tr_b * mass

    # Integrate |z|^(-7/3) on a<=|z|<=2 and the log term up to |z|=1.
    radial_mass, radial_log = outer_radials(a)
    outer = (
        A(4) ** p
        * h ** (-p)
        * ((61 - 12 * h.log() + 12 * A(4).log()) * radial_mass + 12 * radial_log)
    )
    fac = A(Q(32, 15)) ** p
    near1 = fac * ((61 + 12 * A(Q(8, 5)).log()) * radial(p, A(1) / 4) + 12 * lograd(p, A(1) / 4))
    far = pi * fac * (50 + 11 * (1 + A(2).log()))
    return local_a + delta**q * (outer + Q(4, 3) * near1 + far / 2), local_b


def regular_i_lower(delta, h):
    """Keep only the regular-regular square in the exact positive norm."""
    s = A(1) / 6
    cr = 3 * h.sqrt() / 4
    fr, dr = (1 - delta) ** (-9 * s), (9 * s / 2) * (1 - delta) ** (-15 * s)
    slope = cr * (Q(4, 3) * dr + Q(5, 3) * fr + 2 * (1 + delta) * dr)
    p0 = cr * fr
    p1_lo, p1_hi = h.sqrt() - delta * slope, h.sqrt() + delta * slope
    w00 = (1 + delta) / 4
    w01 = (1 + 4 * delta + delta * delta) / 4
    w11 = A(1) / 2 - delta * (3 + 3 * delta + 2 * delta * delta) / 4
    if not (p1_lo > 0 and w11 > 0):
        return A(0)
    lower = w11 * p1_lo**2 - 2 * delta * w01 * p0 * p1_hi - delta**2 * w00 * p0**2
    return lower**2 if lower > 0 else A(0)


def lower_j(delta, base):
    """Lower bound on j/G_A^2 throughout the punctured cap."""
    d = delta
    ell = -d.log()
    a_lo, b_lo = period_lines(d)[0]
    gl = a_lo + b_lo * ell
    if not gl > 0:
        raise ValueError("no positive lower bound for G_A")
    h, q0, _, _, b0, _, qdiff, bdiff = coefficients(d)
    e0_a, e0_b = improved_e0(d)
    variation_normalized = variation(d) / gl
    eb1 = bdiff + abs(base).upper() / gl + variation_normalized
    leading = (h / 2 - qdiff) * (h / 3 - eb1)
    if h / 2 > qdiff and h / 3 > eb1:
        lower = 2 * (leading - qdiff * (bdiff + variation_normalized))
    else:
        lower = h**2 / 3 - 2 * (h / 2 * eb1 + h / 3 * qdiff + qdiff * eb1)
    e0_normalized = max(((e0_a + e0_b * ell) / gl).upper(), (e0_b / b_lo).upper())
    return lower - q0 * d ** Q(2, 3) * (b0 + e0_normalized)


def lower_even(delta, base):
    h = coefficients(delta)[0]
    ilower = max(
        coefficients(delta, include_lower=True)[-1].lower(), regular_i_lower(delta, h).lower()
    )
    even = 2 * ilower / 9 + lower_j(delta, base) / 6
    if not even > 0:
        return even, None
    # The reflected chart has angular width 2 acos(r/2), bounded below by
    # its value at delta, and the factor |1-t|^-5/3 is at least (1+delta)^-5/3.
    integrated = even * lower_shape_weight(delta)
    return even, integrated


def lower_shape_weight(delta, inner=None):
    line = period_lines(delta)[0]
    difference = log_square_primitive(delta, line) - log_square_primitive(inner, line)
    return 2 * (delta / 2).acos() * (1 + delta) ** (-Q(5, 3)) * difference


def signed_annulus(inner, outer, base):
    """Upper reduced half-chart only, allowing a negative lower bound."""
    if not 0 < inner < outer:
        raise ValueError("expected a nonempty annulus")
    even = lower_even(outer, base)[0].lower()
    if even >= 0:
        return even * lower_shape_weight(outer, inner) / 2
    line = period_lines(outer)[1]
    weight = (
        (A.pi() / 2)
        * (1 - outer) ** (-Q(5, 3))
        * (log_square_primitive(outer, line) - log_square_primitive(inner, line))
    )
    return even * weight


def signed_bridge(lo, hi, n, base):
    """Fixed rational partition; never assumes the annulus has either sign."""
    a, b = Q(lo), Q(hi)
    return sum(
        signed_annulus(A(a + (b - a) * k / n), A(a + (b - a) * (k + 1) / n), base) for k in range(n)
    )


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
        "6e-4",
        "7e-4",
        "7.5e-4",
        "7.9e-4",
        "9e-4",
        "1e-3",
        "1.1e-3",
        "1.2e-3",
        "1.22e-3",
        "1.24e-3",
        "1.25e-3",
        "1.26e-3",
        "1.5e-3",
        "1.8e-3",
        "2e-3",
        "2.2e-3",
        "2.4e-3",
        "2.6e-3",
        "2.8e-3",
        "3e-3",
        "3.2e-3",
        "3.3e-3",
        "3.5e-3",
        "3.75e-3",
        "4e-3",
        "4.25e-3",
        "4.5e-3",
        "4.75e-3",
        "5e-3",
        "5.2e-3",
        "5.35e-3",
        "5.55e-3",
        "5.7e-3",
        "5.77e-3",
    ):
        delta = A(value)
        left = inner if inner is not None else A(0)
        for k in range(1, 17):
            edge = left + (delta - left) * k / 16
            even, _ = lower_even(edge, base)
            assert even > 0
            total += even * lower_shape_weight(edge, inner)
            inner = edge
    return total


def main():
    ctx.prec = 160
    base = limit_ball()
    check_triangle_constants()
    print("E1(0)", base, "endpoints", base.lower(), base.upper())
    for delta in (
        "0.01",
        "0.003",
        "0.001",
        "0.00577",
        "0.00535",
        "0.0033",
        "0.00126",
        "0.00079",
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
    cap = segmented(base)
    bridge = signed_bridge("577/100000", "1/100", 1024, base)
    print("segmented cap lower bound (both halves)", cap)
    print("signed annulus lower bound (upper chart)", bridge)
    print("upper chart combined lower bound through 0.01", cap / 2 + bridge)
    assert A("-213.527248") < base < A("-213.527244")
    assert lower_j(A("0.0001"), base) > 64
    assert lower_even(A("0.0005"), base)[0] > A("1.4")
    assert lower_even(A("0.00577"), base)[0] > A("0.063")
    assert cap > A(647660) and bridge > -A(10627)
    chart_area = A.pi() / 6 - A(3).sqrt() / 8
    for radius, debit, floor in (
        ("1/100", bridge, 1000000),
        ("3/200", signed_bridge("577/100000", "3/200", 1024, base), 885000),
        ("1/50", signed_bridge("577/100000", "1/50", 1024, base), 740000),
        ("1/40", signed_bridge("577/100000", "1/40", 1024, base), 620000),
        ("3/100", signed_bridge("577/100000", "3/100", 1024, base), 460000),
    ):
        full_lower = cap / 2 + debit
        if radius == "1/50":
            assert full_lower > A(249892)
        conditional_margin = full_lower - floor * chart_area
        assert conditional_margin > A(2000)
        print(
            radius,
            "partial lower",
            full_lower,
            "conditional floor",
            -floor,
            "conditional margin",
            conditional_margin,
        )


if __name__ == "__main__":
    main()
