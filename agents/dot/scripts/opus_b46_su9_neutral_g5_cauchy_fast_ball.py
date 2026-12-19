"""Equivalent Arb polynomial evaluations for the proved boundary quadrature."""

import argparse
from fractions import Fraction as F
from time import perf_counter

from flint import acb, acb_poly, arb, arb_poly, ctx
from opus_b46_su9_neutral_g5_cauchy_ball_tube import radius
from opus_b46_su9_neutral_g5_cauchy_projection import _edge, _period, _phase


class Evaluation:
    """Local caches; conversion of the Chebyshev polynomial uses exact recurrences."""

    def __init__(self, horner):
        self.plain = horner
        self.monomial = {}
        self.chebyshev = {}

    def horner(self, coeffs, x):
        if not isinstance(x, acb) or not isinstance(coeffs, tuple):
            return self.plain(coeffs, x)
        ident = id(coeffs)
        if ident not in self.monomial:
            self.monomial[ident] = (coeffs, acb_poly(list(coeffs)))
        return self.monomial[ident][1](x)

    def uval(self, coeffs, x, bound=False):
        ident = id(coeffs)
        if ident not in self.chebyshev:
            center = tuple(acb(c.real.mid(), c.imag.mid()) for c in coeffs)
            polynomial = acb_poly()
            U, prev = acb_poly([1]), acb_poly()
            double_x = acb_poly([0, 2])
            for c in center[1:]:
                polynomial += U * c
                U, prev = double_x * U - prev, U
            majorant = arb_poly([j * c.abs_upper() for j, c in enumerate(coeffs) if j])
            radius_coeff = arb_poly(
                [
                    j * (a - c).abs_upper()
                    for j, (a, c) in enumerate(zip(coeffs, center, strict=True))
                    if j
                ]
            )
            deriv = arb_poly([j**3 * c.abs_upper() for j, c in enumerate(center)])
            self.chebyshev[ident] = (coeffs, polynomial, majorant, radius_coeff, deriv)
        _, polynomial, majorant, radius_coeff, deriv = self.chebyshev[ident]
        mu = (((x - 1).abs_upper() + (x + 1).abs_upper()) / 2).max(arb(1)).upper()
        R = (mu + (mu * mu - 1).nonnegative_part().sqrt()).upper()
        if bound:
            return radius(majorant(R).abs_upper())
        # Keep uncertainty in the Chebyshev basis. Converting nonzero
        # coefficient radii to independent monomial balls loses many digits.
        xc = acb(x.real.mid(), x.imag.mid())
        err = radius_coeff(R).abs_upper() + (x - xc).abs_upper() * deriv(R).abs_upper()
        return polynomial(xc) + radius(err)


def fast_certify(branch, degrees, **kwargs):
    """Same integrals, tails and covers, with cached polynomial evaluation."""
    import opus_b46_su9_neutral_g5_cauchy_boundary_ball as b

    h, u = b._horner, b._uval
    runner = Evaluation(h)
    try:
        b._horner = runner.horner
        b._uval = runner.uval
        return b.certify(branch, degrees, **kwargs)
    finally:
        b._horner, b._uval = h, u


def gram_matrix(branch, lam, n):
    """Share the exact period bank between all entries of the Hermitian Gram."""
    from opus_b46_su9_neutral_g5_cauchy_ball import as_ball

    b = tuple(map(as_ball, branch))
    edges = [_edge(b, j) for j in range(len(b) - 1)]
    phase = [_phase(j, lam) for j in range(len(edges))]
    P = [[_period(edge, d, lam) for edge in edges] for d in range(n)]
    jump = []
    for row in P:
        p, m = acb(0), acb(0)
        J = []
        for t, x in reversed(list(zip(phase, row, strict=True))):
            mu = 1 / t**2
            J.append(-mu * (m - mu * p).conjugate() / acb(0, 2))
            p -= t * x
            m -= x / t
        jump.append(J[::-1])
    g = [
        [sum(t * x * k for t, x, k in zip(phase, P[i], jump[j], strict=True)) for j in range(n)]
        for i in range(n)
    ]
    coords = tuple(tuple(z) if isinstance(z, (tuple, list)) else (z, 0) for z in branch)
    symmetric = all(
        a == -z and y == w == 0 for (a, y), (z, w) in zip(coords, coords[::-1], strict=True)
    )
    for i in range(n):
        assert g[i][i].real > 0
        for j in range(n):
            assert g[i][j].overlaps(g[j][i].conjugate())
    if symmetric:
        for i in range(n):
            for j in range(n):
                z = g[i][j]
                assert z.imag.contains(0)
                if (i + j) % 2:
                    assert z.contains(0)
                    g[i][j] = acb(0)
                else:
                    g[i][j] = acb(z.real)
    return g


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, nargs=4, default=(0, 0, 1, 0))
    parser.add_argument("--bits", type=int, default=256)
    parser.add_argument("--panels", type=int, default=32)
    parser.add_argument("--taylor", type=int, default=104)
    parser.add_argument("--projection", type=int, default=96)
    parser.add_argument("--quad", type=int, default=112)
    args = parser.parse_args()
    ctx.prec = args.bits
    ctx.cap = args.taylor + 12
    b = [F(2 * j - 11, 20) for j in range(12)]
    t = perf_counter()
    x = fast_certify(
        b, args.degree, count=args.panels, K=args.taylor, N=args.projection, nquad=args.quad
    )
    print("Bounds", x, "seconds", perf_counter() - t)


if __name__ == "__main__":
    main()
