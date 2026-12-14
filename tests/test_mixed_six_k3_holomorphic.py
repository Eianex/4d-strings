"""Exact low-degree certificates for the equivariant Mukai K3 map."""

import unittest

import sympy as sp

from test_mixed_six_k3_geometry import I, mul, order, power, projective_key

A = ((1, 0), (0, 0), (2, 0))
T = ((0, 2), (1, 4), (2, 0))
Z = ((0, 0), (1, 0), (2, 2))


def weight_basis(k, t_weight, z_weight):
    """Exponents of X,Y,Z after reducing Z**3 to -X**3-Y**3."""
    j = z_weight
    return {(p, k-j-p, j) for p in range(k-j+1) if (2*p-k+j) % 3 == t_weight}


class TestK3Holomorphic(unittest.TestCase):
    def test_fermat_cover_and_small_section_weights(self):
        # The imported power helper is for five coordinates; pad by
        # two trivial axes to check linear relations, but take
        # projective scalars on the three coordinates of the cubic.
        def pad(m):
            return m + I[3:]
        b = mul(pad(T), pad(Z))
        r = power(mul(b, pad(A)), 5)
        self.assertEqual(tuple(map(order, (r, b, pad(A)))), (6, 3, 2))
        self.assertEqual(power(r, 2), pad(Z))
        self.assertEqual(len({
            projective_key(mul(power(pad(T), i), mul(power(pad(Z), j), power(pad(A), k))))[:3]
            for i in range(3) for j in range(3) for k in range(2)
        }), 18)
        # Three distinct phases in t, and each coordinate axis is
        # off the Fermat cubic. Thus t and t^2 have no fixed points.
        self.assertEqual({phase for _, phase in T}, {0, 2, 4})
        self.assertFalse(weight_basis(1, 0, 0))
        self.assertFalse(weight_basis(2, 0, 1))
        self.assertEqual(weight_basis(4, 0, 0), {(2, 2, 0)})
        self.assertEqual(weight_basis(4, 0, 2), {(1, 1, 2)})
        self.assertEqual(weight_basis(5, 0, 1), {(2, 2, 1)})

    def test_degree_15_coefficients(self):
        v, a, b, d3, e3 = sp.symbols("v a b d3 e3")
        p = sp.Poly(
            v**2*(a*v+b)**3+(a+b*v)**3-d3*(1+v)*v**2+e3*(1+v)**5, v,
        )
        self.assertEqual(p.nth(0), a**3+e3)
        lower = {e3: -a**3, b: 5*a/3}
        self.assertEqual(sp.expand(p.nth(1).subs(lower)), 0)
        self.assertEqual(sp.expand(p.nth(2).subs(lower)), 80*a**3/27-d3)
        from_q = ((a+5*a/3)**2/4)**3
        self.assertNotEqual(sp.expand(from_q), -80*a**6/27)

    def test_degree_21_elimination_and_degree_preservation(self):
        v, b, c, g, j = sp.symbols("v b c g j")
        f = 1+b*v+c*v**2
        f_rev = c+b*v+v**2
        g_form = 1+g*v+v**2
        p = sp.Poly(
            f**3+v*f_rev**3-(1+v)*g_form**3+c**3*v*(1+v)**5, v,
        )
        q = sp.Poly(f*f_rev-c*(1+v)**2*g_form+j*v*(1-v)**2, v)
        g0, = sp.solve(p.nth(1), g)
        j0, = sp.solve(q.nth(1).subs(g, g0), j)
        a = sp.Poly(q.nth(2).subs({g: g0, j: j0}), b)
        d = sp.Poly(p.nth(2).subs(g, g0), b)
        e = sp.Poly(p.nth(3).subs(g, g0), b)
        self.assertEqual(a.nth(2), 1)
        self.assertEqual(d.degree(), 1)
        l, m = d.nth(1), d.nth(0)  # noqa: E741
        r = sp.Poly(m**2-a.nth(1)*l*m+a.nth(0)*l**2, c)
        s = sp.Poly(e.nth(2)*m**2-e.nth(1)*l*m+e.nth(0)*l**2, c)
        self.assertEqual((r.degree(), r.LC()), (12, sp.Rational(16, 9)))
        self.assertEqual((s.degree(), s.LC()), (15, -sp.Rational(32, 27)))
        r5 = sp.Poly(r.clear_denoms()[1], c, modulus=5)
        s5 = sp.Poly(s.clear_denoms()[1], c, modulus=5)
        self.assertEqual((r5.degree(), s5.degree()), (12, 15))
        remainder_degrees = []
        while r5:
            s5, r5 = r5, s5.rem(r5)
            if r5:
                remainder_degrees.append(r5.degree())
        self.assertEqual(remainder_degrees, [9, 8, 6, 5, 4, 2, 1, 0])
        self.assertEqual(s5.monic().as_expr(), 1)

    def test_degree_24_no_solution_over_characteristic_zero(self):
        v, a, b, h, g, i, j = sp.symbols("v a b h g i j")
        f = a+b*v+v**2
        f_rev = 1+b*v+a*v**2
        for eps in (1, -1):
            g_form = g*(1+eps*v)
            if eps == 1:
                h_form = -1+h*v-v**2
                i_form = i*(1-v**2)
                variables = (g, h, i, a, b)
            else:
                h_form = 1-v**2
                i_form = i*(1+v**2)+j*v
                variables = (g, i, j, a, b)
            p = sp.Poly(
                v**2*f**3+eps*f_rev**3-(1+v)*v**2*g_form**3+(1+v)**2*h_form**3,
                v,
            )
            q = sp.Poly(eps*f*f_rev-(1+v)*g_form*h_form+i_form**2, v)
            equations = p.all_coeffs()+q.all_coeffs()
            basis = sp.groebner(equations, *variables, order="grevlex", domain=sp.QQ)
            self.assertEqual(list(basis), [1])
