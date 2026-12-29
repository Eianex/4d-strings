# ruff: noqa: E501
"""Checks of dilaton_target.py: python dilaton_target_test.py"""
from math import isclose, pi

import dilaton_target as d
import numpy as np
from hidden_condense_min import Dilaton, race, term

for g1, g2, x in (((3, 1), (5, 1), 8.0), ((4, 1), (5, 1), 10.0), ((5, 1), (7, 1), 12.0)):
    q = d.needed(x, g1, g2)
    assert isclose(race(1.0, q, g1[::-1], g2[::-1]), x, rel_tol=1e-6)                      # older code, same balance
    (a, p), (b, r) = term(1, *g1[::-1]), term(q, *g2[::-1])
    D = Dilaton([(a, p), (-b, r)], x0=x)
    s = complex(x / 4 / pi)
    assert isclose(D.m32(s), d.race(x, g1, g2), rel_tol=1e-6)                  # gravitino mass from W itself
    v = [D.v(complex(s.real * y)) for y in (0.99, 1, 1.01)]
    assert v[1] < 0 and v[1] < v[0] and v[1] < v[2]
    assert isclose(v[1] / (D.m32(s) / 2.435e18) ** 2, -3, rel_tol=1e-6)
    T = d.least_index(x, g1, g2)
    assert isclose(d.light(x, g2, q, T)[0], d.strong(x, g2, q), rel_tol=1e-9)   # at the least index the matter weighs the strong scale
    assert abs(T - 3 * (g2[0] - g1[0])) < 0.1
# two equal exponents: no minimum
D = Dilaton([term(1, 1, 3), term(-0.3, 1, 3)])
v = [D.v(complex(x / 4 / pi)) for x in np.linspace(1, 30, 400)]
assert not any(np.diff(np.sign(np.diff(v))) > 0)
z = d.z4r_levels()
assert z[1][1] == [1] and z[2][1] == [] and z[3][1] == [1]
print("ok")
