"""Projected spectrum and exact six-field FI support at the alternate Yukawa."""
import unittest
from collections import Counter
from functools import cache
from itertools import product
from math import lcm

from sympy import Integer, Matrix, zeros
from sympy import Rational as R

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_one_cycle_alt_yukawa import RIGHT, A, P, opposing
from test_mixed_six_a24_one_cycle_discs import ch as narain_charge
from test_mixed_six_a24_one_cycle_discs import (
    chargevec,
    enumerate_ellipsoid,
    fiber,
    sector,
    signvec,
)
from test_mixed_six_a24_one_cycle_fi import TR, ch, func, neg, raw, vsum
from test_mixed_six_a24_one_cycle_gap import data
from test_mixed_six_a24_one_cycle_locus import F, fixed_norm, label, orbit
from test_mixed_six_a24_one_cycle_yukawa import SHIFT
from test_mixed_six_a24_projected_index import V_R, dot
from test_mixed_six_a24_spectator_shift import projected

SUP6 = (
    (-30,) + (0,)*11 + (-10, 40, 40, 40, -40, 30, -50),
    (30,) + (0,)*11 + (-10, 40, -20, 40, -40, -30, 10),
    (30,) + (0,)*11 + (-10, 40, -20, -20, 20, 30, -50),
    (90,) + (0,)*11 + (-10, -20, -20, 40, -40, 30, 70),
    (18,) + (-12,)*11 + (-22, 28, -20, -20, 20, 6, -14),
    (18,) + (-12,)*11 + (38, 28, 40, -20, 20, 6, -14),
)
D6 = tuple(F(x, 12) for x in (4, 6, 1, 7, 5, 13))
SPINS = tuple(s for s in product((F(-1, 2), F(1, 2)), repeat=4) if sum(s) % 2 == 0)


def chx(p):
    return (*ch(p), p[0]+p[3], p[1]+p[4])


def ell(q):
    return func(q[:17])


@cache
def new_sign_fibers():
    anchor, lattice, *_ = sector(2)
    left = ibasis(Matrix.hstack(*(chargevec(narain_charge(lattice[:, i]))
                                  for i in range(lattice.cols))))
    d = lcm(*(x.q for x in left))
    left = (left*d).applyfunc(Integer).T.lll().T / d
    gram = left.T*left
    z = gram.inv()*left.T*anchor
    assert left*z == anchor
    # The first coordinate of P2 p, rather than total p[0], gives t=3x.
    _, base, _, _, ps = data()
    left_inverse = (base.T*base).inv()*base.T
    primary = base*ps[1]*left_inverse*lattice
    assert all(6*x % 1 == 0 for x in primary[0, :])
    out = {}
    for u in enumerate_ellipsoid(gram, z, R(14, 9)):
        q = tuple(narain_charge(anchor+left*u))
        v, lb = fiber(2, q)
        # From x in (1/6)Z and t^2/3 <= 14/9: 0<t<=2.
        for t in (R(1, 2), R(1), R(3, 2), R(2)):
            w = Matrix((t/3, t/3, 0))
            if not all(a.q == 1 for a in lb.inv()*(w-Matrix(v))):
                continue
            grade = R(7, 9)-(fixed_norm(q)+t*t/3)/2
            if grade >= 0 and (3*grade).q == 1:
                assert q not in out
                out[q] = (t, grade)
    return out


@cache
def k2_projection():
    out = (Counter(), Counter())
    added = (Counter(), Counter())
    fibers = new_sign_fibers()
    for norm, excess in ((7200, F(0)), (8400, F(1, 6))):
        for p, states in projected(SHIFT, -2, norm, excess).items():
            if not states or (excess and ch(p) not in fibers):
                continue
            rot = tuple(orbit(p, 2))
            if excess:
                _, degree = fibers[ch(p)]
                s = F(sum(label(x, 2) == (degree, F(2, 3)) for x in rot), len(rot))
                # Both sign orientations are in the sum; the left cube is an
                # isomorphism preserving the three sums of opposite pairs.
                s /= 2
            else:
                s = F(sum(label(x, 2)[1] == 0 for x in rot), len(rot))
            if s:
                for _, r in states:
                    out[r[0] > 0][chx(p)] += s
                    if excess:
                        added[r[0] > 0][chx(p)] += s
    return out, added


@cache
def alt_untwisted():
    g, L, _, _, _ = data()
    e = signvec((1, 0, 0))
    w = signvec((R(1, 3), R(1, 3), 0))
    C = L*kernel(L[25:, :]-w[25:, :]*(e.T*L)/2)
    left = (C[:25, :]-e[:25, :]*(e.T*C)/6).col_join(Matrix.vstack(*[(e.T*C)/6]*3))
    assert left.T*left == C.T*G*C
    d = lcm(*(x.q for x in left))
    _, t = (left*d).applyfunc(Integer).T.lll_transform()
    C = C*t.T
    roots = {tuple(C*x) for x in enumerate_ellipsoid(C.T*G*C, zeros(22, 1), 2, shell=True)}
    fixed = {p for p in roots if tuple(g*Matrix(p)) == p}
    parity = set()
    for a, b in product(range(6), repeat=2):
        if a != b and a % 2 == b % 2:
            parity.add(tuple(int(i == a)-int(i == b) for i in range(32)))
    assert roots-fixed == parity and len(fixed) == 162
    out = (Counter(), Counter())
    gauge = set()

    def count(p, phase):
        charge = chx(tuple(60*x for x in p[:25]))
        if phase % 1 == 0:
            gauge.add(charge)
        for r in SPINS:
            if (phase-dot(r, V_R)) % 1 == 0:
                out[r[0] > 0][charge] += 1

    for p in fixed:
        assert not any(p[25:])
        count(p, sum(a*b for a, b in zip(p[:25], SHIFT, strict=False))/6)
    # In the original toral basis the parity algebra commutes with the
    # opposite-pair shift. For i,j mod 3 the two root eigen-combinations
    # represent E_ij+E_(i+3)(j+3) and E_i(j+3)+E_(i+3)j.
    for i, j in product(range(3), repeat=2):
        if i != j:
            for k in (j, j+3):
                p = tuple(int(a == i)-int(a == k) for a in range(25))
                count(p, F(SHIFT[i]-SHIFT[k], 6))
    return out, gauge


@cache
def alt_spectrum():
    ds = {k: Counter() for k in range(6)}
    ds[0] = alt_untwisted()[0][0]
    for k in (1, 3):
        for p, states in projected(SHIFT, -k).items():
            for _, r in states:
                if r[0] < 0:
                    ds[k][chx(p)] += 1
                elif k == 1:
                    ds[5][neg(chx(p))] += 1
    (n, s), _ = k2_projection()
    ds[2] = n
    ds[4] = Counter({neg(q): m for q, m in s.items()})
    return ds


def marked_charges():
    ds = alt_spectrum()
    ar = tuple(F(x, 6) for x in RIGHT[2])
    return ((1, chx(P)), *((2, q) for q in ds[2] if q[:17] == ch(opposing(P, A))),
            *((3, chx(p)) for p in orbit(A, 3)
              if any(r == ar and s[0] < 0 for r, s in projected(SHIFT, -3)[p])))


def selection(support, legs):
    ds = {k: z.copy() for k, z in alt_spectrum().items()}
    # Include any neutral fields even if they were not counted as roots.
    for z in ds.values():
        z[(0,)*19] += 1
    weights = tuple(-ell(q) for q in support)
    assert min(weights) > 0
    m = max(ell(q) for z in ds.values() for q in z)
    bound = max(m, *(m+ell(q) for _, q in legs))

    def powers(c, i=0):
        if i == len(support):
            yield ()
        else:
            for j in range(c//weights[i]+1):
                for rest in powers(c-j*weights[i], i+1):
                    yield (j, *rest)

    f, masses = [], []
    n = 0
    for d in powers(bound):
        n += 1
        k = sum(d)
        if not k:
            continue
        v = vsum(d, support)
        if neg(v) in ds[-k % 6]:
            f.append(d)
        for a, q in legs:
            other = tuple(-x-y for x, y in zip(q, v, strict=False))
            if other in ds[-(k+a) % 6]:
                masses.append((d, a, other))
    return f, masses, n


class TestAlternateFI(unittest.TestCase):
    def test_exact_new_vectorlike_layer_in_g_minus_two(self):
        fibers = new_sign_fibers()
        self.assertEqual(Counter(fibers.values()), {(1, 0): 6, (1, R(1, 3)): 1})
        self.assertTrue(all(fixed_norm(q) >= F(5, 9) for q in fibers))
        (n, s), (an, ap) = k2_projection()
        self.assertEqual(tuple(sum(z.values()) for z in (n, s, an, ap)), (27, 49, 8, 8))
        # Vectorlike in the old Cartan, not a priori in the larger one.
        self.assertEqual(Counter({q: sum(x for t, x in an.items() if t[:17] == q)
                                  for q in fibers}),
                         Counter({q: sum(x for t, x in ap.items() if t[:17] == q)
                                  for q in fibers}))
        self.assertTrue(all(x.denominator == 1 for z in (n, s) for x in z.values()))

    def test_enhanced_gauge_trace_and_six_positive_vevs(self):
        (u, v), gauge = alt_untwisted()
        self.assertEqual((sum(u.values()), sum(v.values()), len(gauge)), (142, 142, 110))
        ds = alt_spectrum()
        trace = tuple(sum(n*q[i] for s in ds.values() for q, n in s.items()) for i in range(19))
        self.assertEqual(trace, chx(TR))
        original, alternative = Counter(), Counter()
        for z in raw().values():
            for p, (n, _) in z.items():
                if n:
                    original[chx(p)] += n
        for z in ds.values():
            alternative.update(z)
        self.assertTrue(all(original[q]-original[neg(q)] == alternative[q]-alternative[neg(q)]
                            for q in set(original) | set(alternative)))
        d = tuple(-F(x, 48) for x in trace)
        self.assertEqual(vsum(D6, SUP6), d)
        self.assertTrue(all(x > 0 for x in D6))
        self.assertEqual(Matrix(SUP6).rank(), 6)
        self.assertTrue(all(ds[1][q] == 1 for q in SUP6))
        self.assertTrue(all(tuple(a+b for a, b in zip(q, r, strict=False)) not in ds[1]
                            for q, r in product(SUP6, gauge)))

    def test_all_order_f_sources_and_marked_masses_are_forbidden(self):
        legs = set(marked_charges())
        self.assertEqual(Counter(k for k, _ in legs), {1: 1, 2: 2, 3: 2})
        self.assertTrue(all(alt_spectrum()[k][q] for k, q in legs))
        self.assertEqual(selection(SUP6, legs), ([], [], 80))
        m = Matrix(SUP6)
        self.assertTrue(all(m.col_join(Matrix([q])).rank() == 7 for _, q in legs))

    def test_primitive_conservative_chirality(self):
        ds = alt_spectrum()
        basis = Matrix.hstack(*Matrix(SUP6).nullspace())
        n, s = Counter(), Counter()
        for k, z in ds.items():
            for raw, m in z.items():  # noqa: F402
                q = tuple(Matrix([raw])*basis)
                if k == 1:
                    n[q] += m
                s[neg(q)] += m
        self.assertEqual(sum(n.values()), 185)
        self.assertEqual(len(n), 137)
        self.assertEqual(sum(max(0, a-s[q]) for q, a in n.items() if any(q)), 59)


if __name__ == "__main__":
    unittest.main()
