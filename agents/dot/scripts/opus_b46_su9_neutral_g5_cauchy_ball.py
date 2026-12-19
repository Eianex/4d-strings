"""One-entry ball certificate on nested, possibly complex, finite ellipses.

This certifies the regulated pairing only. It deliberately does not use a
floating-point convergence criterion as a bound for the omitted cut region.
"""

from fractions import Fraction as F
from functools import cache

from flint import acb, acb_poly, arb, ctx


def rat(z):
    a = F(z)
    return arb(a.numerator) / a.denominator


def as_ball(z):
    if isinstance(z, (tuple, list)):
        return acb(rat(z[0]), rat(z[1]))
    return acb(rat(z))


def _upper(x):
    return x.abs_upper() if isinstance(x, acb) else x.upper()


class Ellipses:
    """Common chart z=mid+(ell/2)(t+1/t), with exact rational input."""

    def __init__(self, branch, mid=0, ell=1, terms=480):
        if len(branch) != 12 or terms < 10:
            raise ValueError("need twelve branch points and a Taylor cutoff")
        self.mid = as_ball(mid)
        self.ell = rat(ell)
        self.K = terms
        self._factor = cache(self._factor)
        self.form = cache(self.form)
        assert self.ell > 0
        self.kappa = []
        for b in map(as_ball, branch):
            w = (b - self.mid) / self.ell
            h = (w * w - 1).sqrt()
            # The two choices of sign are exchanged by the root convention.
            self.kappa.extend((w + h, w - h))
        assert all(z.is_finite() for z in self.kappa)
        self.z0 = acb_poly([self.ell / 2, self.mid, self.ell / 2])

    def _factor(self, g):
        out = acb_poly([1])
        lam = arb(g) / 6
        for k in self.kappa:
            a = acb(1)
            coeff = [a]
            for j in range(1, self.K + 1):
                a = a * k * (lam + j - 1) / j
                coeff.append(a)
            out = (out * acb_poly(coeff)).truncate(self.K + 1)
        return out

    def form(self, g, m, weighted=False):
        # The unweighted form is d z/d t times z^m/P(z)^(g/6).
        # A weighted form is t times that form, holomorphic also at
        # the largest numerator degree m=2*g-1.
        s = 2 * g - 2 - m + int(weighted)
        assert s >= 0
        mon = acb_poly([0] * s + [-1, 0, 1])
        return (mon * (self.z0**m) * self._factor(g) * (self.ell / 2) ** (1 - 2 * g)).truncate(
            self.K + 1
        )

    def form_bound(self, g, m, r, weighted=False):
        low = arb(1)
        for k in self.kappa:
            f = 1 - r * k.abs_upper()
            if not f > 0:
                raise ValueError("majorant radius exceeds the common holomorphic disk")
            low *= f
        q = self.ell / 2
        zb = self.mid.abs_upper() * r + q * (1 + r * r)
        s = 2 * g - 2 - m + int(weighted)
        return (q ** (1 - 2 * g) * r**s * (1 + r * r) * zb**m / low ** (arb(g) / 6)).upper()

    def tail(self, r, R, bound):
        x = r / R
        assert 0 < x < 1
        return (bound * x ** (self.K + 1) / (1 - x)).upper()

    def norm(self, g, degree, r, R):
        """Certified L2 square in a disk of radius r (positive tail)."""
        r, R = rat(r), rat(R)
        f = self.form(g, degree)
        u = r * r
        w = u
        out = arb(0)
        for j in range(self.K + 1):
            t = f[j]
            out += (t.real**2 + t.imag**2) * w / (j + 1)
            w *= u
        tail = arb.pi() * u * self.tail(r, R, self.form_bound(g, degree, R)) ** 2
        # The omitted Taylor degrees are orthogonal to the retained ones.
        return arb.pi() * out + arb(0, tail.upper())

    def _projection(self, D, ra, rc, stop):
        # D is a polynomial with exponents shifted by K; coefficient K+d
        # represents the Laurent coefficient at d on the c circle.
        proj = [acb(0), (2 * ra / self.ell) * D[self.K]]
        front = ra / rc
        back = ra * rc
        a, b = front, back
        for n in range(1, stop):
            v = proj[n - 1] * ra**2 + (2 * ra / self.ell) * (a * D[self.K + n] + b * D[self.K - n])
            proj.append(v)
            a *= front
            b *= back
        return acb_poly(proj)

    def evaluate(self, powers, radii, majorants):
        m, n, p, q = powers
        assert 0 <= m <= 5 and 0 <= n <= 9 and 0 <= p <= 4 and 0 <= q <= 8
        ra, rc = map(rat, radii)
        Ra, Rc = map(rat, majorants)
        assert 0 < ra < rc and ra < Ra and rc < Rc
        k = self.K

        def scale(poly, r):
            a = arb(1)
            terms = []
            for j in range(k + 1):
                terms.append(poly[j] * a)
                a *= r
            return acb_poly(terms)

        def inner(a, b):
            return sum((a[j] * b[j].conjugate() for j in range(len(b))), acb(0))

        A = self.form(3, m, weighted=True)
        C = self.form(5, n, weighted=True)
        F0 = self.form(3, p)
        G0 = self.form(5, q)
        U = F0.integral()
        V = G0.integral()
        W = (U * G0).truncate(k).integral()
        av, cv = scale(A, ra), scale(C, rc)
        ua, va, vc, wa = scale(U, ra), scale(V, ra), scale(V, rc), scale(W, ra)
        rev = acb_poly([vc[j].conjugate() for j in range(k, -1, -1)])
        proj = self._projection(cv * rev, ra, rc, k)
        J = self._projection(cv * acb_poly([0] * k + [1]), ra, rc, 2 * k)
        center = arb.pi() ** 2 * (inner(av * proj, ua) + inner(av * J, wa - ua * va))

        def M(r):
            u = r * self.form_bound(3, p, r)
            v = r * self.form_bound(5, q, r)
            return self.form_bound(3, m, r, True), self.form_bound(5, n, r, True), u, v, u * v

        A0, _, U0, V0, W0 = M(ra)
        _, C0, _, V1, _ = M(rc)
        AR, _, UR, VR, WR = M(Ra)
        _, CR, _, VCR, WCR = M(Rc)
        eA, eC = self.tail(ra, Ra, AR), self.tail(rc, Rc, CR)
        eU, eV, eW = self.tail(ra, Ra, UR), self.tail(ra, Ra, VR), self.tail(ra, Ra, WR)
        eV1, eW1 = self.tail(rc, Rc, VCR), self.tail(rc, Rc, WCR)
        # No W(c) term survives the exact a-contour integral, either before
        # or after truncation. Keeping its error in this bound is harmless.
        bracket = U0 * (V0 + V1) + W0 + M(rc)[4]
        delta = eU * (V0 + V1 + eV + eV1) + U0 * (eV + eV1) + eW + eW1
        K0 = (2 * ra / self.ell) / ((1 - ra / rc) * (1 - ra * rc))
        err = (
            arb.pi() ** 2
            * K0
            * (eA * (C0 + eC) * (bracket + delta) + A0 * eC * (bracket + delta) + A0 * C0 * delta)
        ).upper()
        return center + acb(arb(0, err), arb(0, err)), err


if __name__ == "__main__":
    ctx.prec = 224
    branches = [
        (F(2 * j - 11, 20), F(((3 * j + 1) % 7) - 3, 125) if j not in (0, 11) else 0)
        for j in range(12)
    ]
    calc = Ellipses(branches, ell=F(11, 20), terms=704)
    result, tail = calc.evaluate((1, 0, 0, 0), (F(9, 20), F(13, 20)), (F(3, 5), F(39, 50)))
    print("B_1000, complex branch set, finite ellipses", result, "series tail", tail)
    assert not result.contains(0)
    other, _ = calc.evaluate((0, 1, 0, 0), (F(9, 20), F(13, 20)), (F(3, 5), F(39, 50)))
    MA = calc.norm(3, 0, F(9, 20), F(3, 5))
    MC = calc.norm(5, 0, F(13, 20), F(39, 50))
    assert (result - other - MA * MC).contains(0)
    print("B_0100", other, "independent Gram product", MA * MC)

    # A separate panel-quadrature algorithm in its overlapping ellipse chart.
    from opus_b46_su9_neutral_g5_cauchy_complex import ellipse, pairing

    exact_b = [complex(*map(float, z)) for z in branches]
    ans, *_ = pairing(exact_b, ellipse(0, 0.55, 0.45), ellipse(0, 0.55, 0.65), 28, 8)
    compare = ans[1, 0, 0, 0]
    assert abs(compare - complex(float(result.real.mid()), float(result.imag.mid()))) < 1e-5
