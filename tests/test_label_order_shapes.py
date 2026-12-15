"""R096. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R089 needed one identification (S1): the N of the divisor rule R001, D = 2 + 24/sigma(N), is the
order of the twist. Here: the left twists of all completions built so far have *uniform* frame
shapes prod_{d | N} d^m (every divisor of N with the same multiplicity m; frame_shapes.rule_shape).
For a uniform shape on the 24 left bosons:

  * the number of bosons is m sigma(N) = 24, so m = 24/sigma(N);
  * its order is N (the largest cycle) and its twisted vacuum energy is exactly -1/N, so the
    "1/N" of R001 is the smallest twisted mode, 1/order (a physical reading of S1);
  * its fixed strands (1-cycles) number m = D - 2: the transverse spacetime bosons are fixed
    strands, and R001 holds with equality iff no internal left boson is a fixed strand.

With the primes 2 and 3, N in {1, 2, 3, 6}; only N = 6 (6A) gives D = 4 on the left, matching the
Z6-II right movers, and only N = 6 has no power g^k (0 < k < 6) trivial on the left, i.e. no
massless twisted norm-two shell (R085 bound). So S1 for the left twist is the R083 reading.
"""

from fractions import Fraction

import sympy as sp
from sympy import divisor_sigma as sigma

from strings4d.frame_shapes import fixed_points, order, rule_shape, strands, twisted_vacuum
from strings4d.niemeier_e6 import cyclotomic_profile, element
from test_a11d7e6_completion import build


def frame_shape(profile):
    """Frame shape {d: m_d} with charpoly prod_d (x^d - 1)^m_d from the cyclotomic profile
    {n: e_n} (e_n = sum of m_d over the multiples d of n)."""
    m = {}
    for d in sorted(profile, reverse=True):
        m[d] = profile[d]-sum(v for e, v in m.items() if e % d == 0 and e != d)
    for n in profile:
        assert profile[n] == sum(v for d, v in m.items() if d % n == 0)
    return {d: v for d, v in m.items() if v}


def test_uniform_shapes_realise_the_divisor_rule():
    """For every N with sigma(N) | 24: the uniform shape uses 24 bosons, has order N, vacuum
    energy -1/N and 24/sigma(N) = D - 2 fixed strands."""
    cases = [n for n in range(1, 24) if 24 % sigma(n) == 0]
    assert cases == [1, 2, 3, 5, 6, 7, 11, 14, 15, 23]
    for n in cases:
        m = 24//sigma(n)
        shape = rule_shape(n, m)
        assert strands(shape) == 24 and order(shape) == n
        assert twisted_vacuum(shape) == Fraction(-1, n)
        assert fixed_points(shape) == m == (2+Fraction(24, sigma(n)))-2


def test_completion_left_twists_are_uniform():
    """Left frame shapes (on the 24 lattice directions) of the completions: IV and V 6A =
    rule_shape(6, 2); IV^2 and A11D7E6 order 3 rule_shape(3, 6); IV^3 and A11D7E6 order 2
    rule_shape(2, 8); the left-untwisted completion rule_shape(1, 24). R001 on the left gives
    D = 4, 8, 10, 26; only the order-six twists agree with the Z6-II right movers (D = 4)."""
    shapes = {
        "IV": frame_shape(cyclotomic_profile(element("IV"))),
        "V": frame_shape(cyclotomic_profile(element("V"))),
        "IV^2": frame_shape(cyclotomic_profile(element("IV")**2)),
        "IV^3": frame_shape(cyclotomic_profile(element("IV")**3)),
        "A11D7E6/3": frame_shape(cyclotomic_profile(build(3).element)),
        "A11D7E6/2": frame_shape(cyclotomic_profile(build(2).element)),
        "untwisted": frame_shape(cyclotomic_profile(sp.eye(24))),
    }
    want = {"IV": (6, 2), "V": (6, 2), "IV^2": (3, 6), "IV^3": (2, 8), "A11D7E6/3": (3, 6),
            "A11D7E6/2": (2, 8), "untwisted": (1, 24)}
    for name, (n, m) in want.items():
        assert shapes[name] == rule_shape(n, m)
        d_left = 2+Fraction(24, sigma(n))
        assert d_left == 2+fixed_points(shapes[name])
        # Observed (R083/R085 for IV, V; R090, R094, R085c for the others): massless twisted
        # norm-two shells appear iff the left R001 dimension is not the right one.
        physical_norm_two = name not in ("IV", "V")
        assert physical_norm_two == (d_left != 4)


def test_left_trivial_sectors_exist_iff_order_below_six():
    """For uniform shapes with primes 2 and 3 (N | 6): g^k is trivial on the left for some
    0 < k < 6 iff N < 6, iff the fixed strands exceed the two transverse spacetime bosons;
    the R085 bound p_vis^2 <= -2 E_L(k) reaches 2 exactly in those sectors."""
    for n in (1, 2, 3, 6):
        shape = rule_shape(n, 24//sigma(n))
        trivial = [k for k in range(1, 6) if k % n == 0]
        assert bool(trivial) == (n < 6) == (fixed_points(shape) > 2)
        for k in range(1, 6):
            power = {}
            for d, mult in shape.items():          # a d-cycle to the k splits into gcd cycles
                g = sp.gcd(d, k)
                power[d//g] = power.get(d//g, 0)+mult*g
            assert (twisted_vacuum(power) == -1) == (k in trivial)
