"""Certified Chebyshev projection error for the cut-free Cauchy formula.

This controls replacing the smooth A-bank jump on each segment by its
Lobatto interpolant. It does not certify the other numerical operations in
the floating-point boundary evaluator or give an enclosure of full B.
"""

from fractions import Fraction as F

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball, rat


def _edge(branch, j):
    a, d = branch[j : j + 2]
    h = d - a
    # After extracting the two endpoint factors all remaining terms have
    # positive real part on the segment. This specifies their logs.
    ends = tuple(
        ((a - w, d - w) if k < j else (w - a, w - d))
        for k, w in enumerate(branch)
        if k not in (j, j + 1)
    )
    return a, h, ends


def _phase(j, lam, n=12):
    return acb(0, -arb.pi() * rat(lam * (n - 1 - j))).exp()


def _smooth(edge, s, d, lam, *, analytic=False):
    a, h, ends = edge
    z = a + h * s
    log = sum(((x * (1 - s) + y * s).log(analytic=analytic) for x, y in ends), acb(0))
    return z**d * (rat(1 - 2 * lam) * h.log() - rat(lam) * log).exp()


def _period(edge, d, lam, *, poly=None):
    a, h, ends = edge
    q = rat(lam)
    const = 6 * (rat(1 - 2 * lam) * h.log()).exp()

    def f(t, analytic):
        X, Y = t**6, (1 - t) ** 6
        D = X + Y
        z = a + h * X / D
        logs = sum(((x * Y + y * X).log(analytic=analytic) for x, y in ends), acb(0))
        return (
            const
            * (z**d if poly is None else poly(z))
            * (t * (1 - t)) ** int(5 - 6 * lam)
            * D ** int((len(ends) + 2) * lam - 2)
            * (-q * logs).exp()
        )

    mesh = [arb(j) / 16 for j in range(17)]
    val = sum(
        acb.integral(f, a, b, deg_limit=64, abs_tol=arb("1e-22"), rel_tol=arb("1e-22"))
        for a, b in zip(mesh[:-1], mesh[1:], strict=True)
    )
    assert val.is_finite()
    return val


def _coefficients(values, N):
    angles = [(arb.pi() * k / N).cos() for k in range(2 * N)]
    out = []
    for j in range(N + 1):
        col = (
            sum(
                val * angles[(k * j) % (2 * N)] * (1 if k in (0, N) else 2)
                for k, val in enumerate(values)
            )
            / N
        )
        out.append(col / 2 if j in (0, N) else col)
    return tuple(out)


def _jump_constants(edges, d, lam, *, poly=None):
    plus, minus = acb(0), acb(0)
    out = []
    for j in reversed(range(len(edges))):
        phase = _phase(j, lam, len(edges) + 1)
        mu = 1 / phase**2
        out.append(-mu * (minus - mu * plus).conjugate() / acb(0, 2))
        period = _period(edges[j], d, lam, poly=poly)
        plus -= phase * period
        minus -= period / phase
    return tuple(reversed(out))


def _smooth_bound(edge, d, lam, rho):
    a, h, ends = edge
    major = (rho + 1 / rho) / 2
    R = (1 + major) / 2
    bound = (a.abs_upper() + h.abs_upper() * R) ** d
    dist = []
    for x, y in ends:
        # (|s-r|+|s| etc.) the focal-distance sum is 2-Lipschitz.
        # r=-x/(y-x), with |y-x|=|h|.
        D = (x.abs_lower() + y.abs_lower() - h.abs_upper() * major) / 2
        if not D > 0:
            return None
        dist.append(D.lower())
    factor = arb(1)
    for D in dist:
        factor *= D ** (-rat(lam))
    # |h^real| = |h|^real; the exponent here is never positive.
    return (h.abs_lower() ** rat(1 - 2 * lam) * bound * factor).upper()


def _deriv_tail(bound, rho, degree):
    q = 1 / rho
    j = degree + 1
    return (
        4
        * bound
        * q**j
        * (
            (j * j + degree * degree) / (1 - q)
            + 2 * j * q / (1 - q) ** 2
            + q * (1 + q) / (1 - q) ** 3
        )
    ).upper()


def project(branch, degrees, N=64, *, coefficients=False, c_bar_poly=None):
    """Return rigorous jump bounds and induced errors with exact remaining operations.

    branch uses exact complex pairs (or acb intervals). Its projection must
    already be monotonically ordered; changing the direction is optional.
    """
    branch = tuple(z if isinstance(z, acb) else as_ball(z) for z in branch)
    assert len(branch) == 12 and all(
        a.real < b.real for a, b in zip(branch[:-1], branch[1:], strict=True)
    )
    m, n, p, q = degrees
    edges = tuple(_edge(branch, j) for j in range(11))
    A, C = F(1, 2), F(5, 6)
    KA = _jump_constants(edges, p, A)
    KC = _jump_constants(edges, q, C, poly=c_bar_poly)
    beta = (rat(1 - C).gamma()) ** 2 / rat(2 - 2 * C).gamma()
    scale = arb(0)
    polynomials = []
    errors = []
    rhos = []
    for j, (edge, ka, kc) in enumerate(zip(edges, KA, KC, strict=True)):
        options = []
        for k in range(5, 33):
            rho = arb(k) / 4
            bound = _smooth_bound(edge, m, A, rho)
            if bound is not None:
                options.append((_deriv_tail(ka.abs_upper() * bound, rho, N), rho))
        if not options:
            raise ValueError(f"Edge {j} needs a finer ellipse sequence")
        err, rho = min(options, key=lambda a: float(a[0].upper()))
        errors.append(err)
        rhos.append(rho)
        Cbound = _smooth_bound(edge, n, C, arb(1))
        assert Cbound is not None
        scale += kc.abs_upper() * Cbound * beta
        if coefficients:
            values = [
                ka * _phase(j, A) * _smooth(edge, (1 + (arb.pi() * k / N).cos()) / 2, m, A)
                for k in range(N + 1)
            ]
            polynomials.append(_coefficients(values, N))
    TAerr = sum(arb.pi() * e / edge[1].real.lower() for e, edge in zip(errors, edges, strict=True))
    return tuple(polynomials), tuple(rhos), TAerr.upper(), (TAerr * scale).upper()


if __name__ == "__main__":
    ctx.prec = 120
    branch = [
        (F(2 * j - 11, 20), F(((3 * j + 1) % 7) - 3, 125) if 0 < j < 11 else F(0))
        for j in range(12)
    ]
    poly, radii, ta, b = project(branch, (1, 0, 0, 0), N=64, coefficients=True)
    print("radii", [float(x) for x in radii])
    print("first Chebyshev coefficient", poly[0][0])
    print("uniform projection error in T_A", ta)
    print("projection-only error in B", b)
    assert b < arb("1e5")
