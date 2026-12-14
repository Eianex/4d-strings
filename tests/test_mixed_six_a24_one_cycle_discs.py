"""Global fixed-charge and momentum fibers of the A24 three-quantum channel."""
import unittest
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt, lcm

from sympy import ZZ, Integer, Matrix
from sympy import Rational as R
from sympy.matrices.normalforms import smith_normal_decomp

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_one_cycle_gap import data
from test_mixed_six_a24_one_cycle_locus import F, charges, fixed_norm

BUDGET = {2: R(8, 9), 3: R(5, 8)}
FREE_COORDS = {2: (0, 28, 31), 3: (0, 1, 25, 26)}


def ch(p):
    return 60 * Matrix([sum(p[:6]), *p[6:19],
                        *(p[i] - p[i+1] for i in (19, 21, 23))])


def chargevec(q):
    mean = -sum(q[:14]) / 6
    return Matrix([q[0]/6]*6 + list(q[1:14]) +
                  [x for t in q[14:] for x in (mean + t/2, mean - t/2)] + [0]*7) / 60


def chmat(lattice):
    return Matrix.hstack(*(ch(lattice[:, i]) for i in range(lattice.cols)))


@cache
def sector(k):
    _, basis, _, _, blocks = data()
    i = 1 if k == 2 else 2
    lattice = ibasis(basis * (blocks[0] + blocks[i]))
    m = chmat(lattice)
    d, s, t = smith_normal_decomp(m, domain=ZZ)
    assert s*m*t == d
    assert all(d[i, i] for i in range(17))
    assert not any(d[:, 17:])
    anchor = chargevec(Matrix(next(iter(charges(k, F(0), True)))))
    pure = basis*blocks[i]*(basis.T*basis).inv()*basis.T
    return anchor, lattice, d, s, t, pure


def enumerate_ellipsoid(gram, translate, budget, shell=False):
    """Integer x with (x+translate)^t gram (x+translate) <= budget."""
    left, diag = gram.LDLdecomposition()
    n = gram.rows
    x = [0]*n

    def visit(i, remaining):
        if i < 0:
            if not shell or remaining == 0:
                yield Matrix(x)
            return
        shift = translate[i] + sum(left[j, i]*(x[j]+translate[j]) for j in range(i+1, n))
        d = shift.q
        a = int(shift*d)
        w = isqrt(int((remaining/diag[i, i]*d*d).floor()))
        for xi in range((-w-a+d-1)//d, (w-a)//d + 1):
            x[i] = xi
            yield from visit(i-1, remaining-diag[i, i]*(xi+shift)**2)

    yield from visit(n-1, R(budget))


@cache
def candidates(k):
    anchor, lattice, *_ = sector(k)
    left = ibasis(Matrix.hstack(*(chargevec(ch(lattice[:, i]))
                                  for i in range(lattice.cols))))
    d = lcm(*(x.q for x in left))
    left = (left*d).applyfunc(Integer).T.lll().T / d
    gram = left.T*left
    z = gram.inv()*left.T*anchor
    assert left*z == anchor
    return frozenset(tuple(ch(anchor+left*x))
                     for x in enumerate_ellipsoid(gram, z, BUDGET[k]))


@cache
def triples():
    p = charges(1, F(1, 6))
    return sorted((u, v, w) for u, v in product(p, candidates(2))
                  if (w := tuple(-a-b for a, b in zip(u, v, strict=False))) in candidates(3))


def fiber(k, q):
    anchor, lattice, d, s, t, pure = sector(k)
    y = s*(Matrix(q)-ch(anchor))
    z = Matrix([y[i]/d[i, i] for i in range(17)])
    assert all(x.q == 1 for x in z)
    offset = pure*lattice*t[:, :17]*z
    span = lattice*t[:, 17:]
    assert ch(anchor+lattice*t[:, :17]*z) == Matrix(q)
    assert not any(chmat(span))
    coordinates = list(FREE_COORDS[k])
    basis = ibasis(span[coordinates, :])
    r = basis.inv()*offset[coordinates, :]
    return tuple(basis*Matrix([x % 1 for x in r])), basis


def signvec(q):
    x, u, v = q
    return Matrix([(-1)**i*x for i in range(6)] + [0]*22 + [u, -u, u, v])


def right_roots(w):
    _, basis, _, _, _ = data()
    alt = signvec((1, 0, 0))
    left_rows = basis[:25, :] - alt[:25, :]*(alt.T*basis)/6
    n = basis*kernel(left_rows.col_join(w.T*G*basis))
    gram = -n.T*G*n
    roots = [n*x for x in enumerate_ellipsoid(gram, Matrix([R(0)]*6), 2, shell=True)]
    components = []
    while roots:
        component = [roots.pop()]
        for t in component:
            for j in range(len(roots)-1, -1, -1):
                if (t.T*G*roots[j])[0]:
                    component.append(roots.pop(j))
        components.append((len(component), Matrix.hstack(*component).rank()))
    return gram.det(), sorted(components)


class TestOneCycleDiscs(unittest.TestCase):
    def test_exact_finite_charge_enumeration(self):
        for k, count in ((2, 8), (3, 2)):
            possible = candidates(k)
            self.assertEqual(len(possible), count)
            for q in possible:
                v = chargevec(Matrix(q))
                self.assertEqual((v.T*v)[0], fixed_norm(q))
            self.assertLessEqual(set(charges(k, F(1, 5-k))), possible)
        self.assertEqual(Counter((BUDGET[2]-fixed_norm(q), BUDGET[3]-fixed_norm(a))
                                 for _, q, a in triples()), {(R(1, 6), R(1, 3)): 1,
                                                            (R(1, 3), R(1, 3)): 3})
        self.assertEqual(len({a for _, _, a in triples()}), 1)

    def test_indefinite_fibers_and_nearest_off_axis_examples(self):
        expected2 = {
            (-20, 20, 20, 20, -20): ((R(1, 6), 0, 0), (R(1, 6), 0, 0)),
            (-20, 20, -40, 20, -20): ((0, R(1, 6), R(1, 2)), (R(1, 3), R(1, 6), R(1, 2))),
            (-20, 20, 20, -40, -20): ((0, R(1, 2), R(1, 2)), (R(1, 3), -R(1, 6), R(1, 2))),
            (-20, 20, 20, 20, 40): ((0, R(1, 3), 0), (R(1, 3), R(1, 3), 0)),
        }
        for _, q, a in triples():
            v, b = fiber(2, q)
            self.assertEqual(b, Matrix([[R(1, 3), 0, 0], [0, R(2, 3), R(1, 3)], [0, 0, 1]]))
            v_expected, witness = expected2[q[12:]]
            self.assertEqual(v, v_expected)
            self.assertTrue(all(x.q == 1 for x in b.inv()*(Matrix(witness)-Matrix(v))))
            w = signvec(witness)
            n = BUDGET[2]-fixed_norm(q)
            self.assertEqual((w.T*G*w)[0], n)
            self.assertEqual(6*witness[0]**2/n, 1 if n == R(1, 6) else 2)
            v, b = fiber(3, a)
            self.assertEqual(v, (R(1, 6), R(1, 6), 0, 0))
            self.assertEqual(b, Matrix.diag(R(1, 2), R(1, 2), 1, 1))
            for w, expected_rapidity in (((R(1, 6), R(1, 6), 0, 0), 1),
                                         ((-R(5, 6), R(1, 6), -1, 0), 7)):
                self.assertTrue(all(x.q == 1 for x in b.inv()*(Matrix(w)-Matrix(v))))
                x, y, u, v2 = w
                pl = 4*(x*x + x*y + y*y)
                pr = 2*(u*u + u*v2 + v2*v2)
                self.assertEqual(pl-pr, BUDGET[3]-fixed_norm(a))
                self.assertEqual(pl/(pl-pr), expected_rapidity)

    def test_nearest_new_right_root_system_is_not_the_original(self):
        self.assertEqual(right_roots(signvec((1, 0, 0))), (12, [(6, 2), (24, 4)]))
        for w in ((R(1, 3), R(1, 3), 0), (R(1, 3), R(1, 6), R(1, 2)),
                  (R(1, 3), -R(1, 6), R(1, 2))):
            self.assertEqual(right_roots(signvec(w)), (216, [(6, 2), (6, 2)]))


if __name__ == "__main__":
    unittest.main()
