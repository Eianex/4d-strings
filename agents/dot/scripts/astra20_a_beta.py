"""Exact algebra checks for the complex-beta evaluation of the R474 period."""

import mpmath as mp
import sympy as sp
from astra20_a_regularization import margins


def check():
    w, u, v = sp.symbols("w u v")
    z = 1 - w**2
    p, q = 1 + w, 1 - w

    def dz(f):
        return -sp.diff(f, w) / (2 * w)

    for branch in (p, q):
        f = branch ** sp.Rational(2, 3) / w
        # Gauss equation with a=2/3, b=1/6, c=1/3.
        ode = z * (1 - z) * dz(dz(f)) + (sp.Rational(1, 3) - sp.Rational(11, 6) * z) * dz(f) - f / 9
        g = -f / 2 - 3 * (z - 1) * dz(f)
        assert sp.simplify(ode / f) == 0
        assert sp.simplify(g / f - 1 / branch) == 0

    # Check the moment identity as a twisted total derivative.
    dlog = (
        -sp.Rational(5, 6) / u + sp.Rational(5, 6) / (1 - u) + sp.Rational(2, 3) * z / (1 - z * u)
    )
    poly = u * (1 - u)
    dr = sp.diff(poly, u) + dlog * poly
    assert sp.cancel(dr - (sp.Rational(1, 6) + u / 3 + 2 * (z - 1) * u / (3 * (1 - z * u)))) == 0

    P = sp.Rational(3, 4) - (z + 2) * (u + v) / 8
    S = 1 - u - v + z * u * v
    for a, b in ((p, p), (q, q), (p, q), (q, p)):
        d = {u: 1 / a, v: 1 / b}
        assert sp.cancel(S.subs(d) - (0 if a == b else 2 * (z - 1) / z)) == 0
        if a != b:
            assert sp.cancel(P.subs(d) - (z - 1) / (2 * z)) == 0

    # Diagonal normalization is shared by the two forms and the two
    # periods. Check the beta duplication relation numerically as a control.
    with mp.workdps(55):

        def beta_c(k):
            return (
                mp.pi
                * mp.gamma(k) ** 2
                * mp.gamma(1 - 2 * k)
                / (mp.gamma(1 - k) ** 2 * mp.gamma(2 * k))
            )

        b1, b2 = beta_c(mp.mpf(1) / 6), beta_c(mp.mpf(1) / 3)
        diagonal = b1 / mp.power(2, mp.mpf(4) / 3)
        assert mp.almosteq(b2, b1 / mp.power(2, mp.mpf(2) / 3))
        result = 2 * diagonal**2 * b2
        assert mp.almosteq(result, b1 * b2**2 / 2)
        assert abs(result - mp.mpf("11425.1682643")) < mp.mpf("1e-6")
        print("Reduced exact expression:", mp.nstr(result, 28))
    assert margins()[1] == sp.Rational(1, 3)


if __name__ == "__main__":
    check()
