"""Eisenstein degree controls and exact degree-30 polynomial exclusion."""

import unittest

import sympy as sp


def section_system(k, sign):
    """Normalized coefficient equations on Y=1, with Z^3=-1-X^3."""
    x = sp.Symbol("x")
    # k=1 mod 3: x2 and x3 are the only sections nonzero at X=0.
    # k=2 mod 3: x1 and x4 are the only sections nonzero there.
    anchor = k if k % 3 == 1 else 0
    pairs = [
        (p, 1 if p == anchor else sp.Symbol(f"a_{p}"))
        for p in range(k + 1)
        if (2*p-k) % 3 == 1
    ]
    first = sum(c*x**p for p, c in pairs)
    second = sign*sum(c*x**(k-p) for p, c in pairs)

    def parity_section(j, parity):
        n = k-j
        total = 0
        for p in range(n//2 + 1):
            if (2*p-n) % 3 or (2*p == n and parity == -1):
                continue
            c = sp.Symbol(f"b_{j}_{p}")
            if p == 0 and j == 1 and k % 3 == 1:
                c = sign
            if p == 0 and j == 2 and k % 3 == 2:
                c = -1
            total += c*(x**p if 2*p == n else x**p + parity*x**(n-p))
        return total

    third = parity_section(1, sign)
    fourth = parity_section(2, sign)
    fifth = parity_section(0, -sign)
    z3 = -(1 + x**3)
    p = sp.Poly(first**3 + second**3 + z3*third**3 + z3**2*fourth**3, x)
    q = sp.Poly(first*second + z3*third*fourth + fifth**2, x)
    equations = {
        -c if c.could_extract_minus_sign() else c
        for c in p.all_coeffs() + q.all_coeffs() if c
    }
    equations = sorted(equations, key=str)
    variables = sorted(set().union(*(c.free_symbols for c in equations)), key=str)
    return equations, variables


class TestK3Factorization(unittest.TestCase):
    def test_degree_30_exact_both_signs(self):
        for sign, equation_count in ((1, 9), (-1, 8)):
            eq, variables = section_system(10, sign)
            self.assertEqual((len(eq), len(variables)), (equation_count, 7))
            gb = sp.groebner(eq, *variables, order="grevlex", domain=sp.QQ)
            self.assertEqual(list(gb), [1])

    def test_low_eisenstein_norms_and_smallest_multiple_candidate(self):
        # N(a+b*w)=a^2-ab+b^2 >= (a^2+b^2)/2, so the box
        # [-20,20]^2 suffices for every norm <=200.
        norms = {
            a*a-a*b+b*b for a in range(-20, 21) for b in range(-20, 21)
            if (a+b) % 3 == 1
        }
        self.assertEqual(sorted(norms & set(range(1, 21))), [1, 4, 7, 13, 16, 19])
        image_degrees = [d for d in range(33, 200) if d % 18 in {3, 6, 12, 15}]
        multiples = {n*d for n in norms if n > 1 for d in image_degrees}
        self.assertEqual(min(multiples), 132)
