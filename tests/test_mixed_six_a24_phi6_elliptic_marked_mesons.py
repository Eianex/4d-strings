"""Exact charge and right H selection for the marked elliptic cubic after colour dynamics."""

import unittest
from collections import Counter
from itertools import product
from math import lcm

from sympy import ZZ, Matrix, eye, simplify, symbols, zeros
from sympy import Rational as R
from sympy.matrices.normalforms import smith_normal_decomp

from test_mixed_six_a24_phi6_chiral_graph import average
from test_mixed_six_a24_phi6_complement import atlas, coordinates, gram
from test_mixed_six_a24_phi6_elliptic_discrete_fi import pure
from test_mixed_six_a24_phi6_elliptic_fi import (
    SHIFT,
    SUPPORT,
    V_R,
    B,
    F,
    G,
    census,
    charge,
    chiral,
    dot,
    fermions,
    marked_fibers,
    marked_legs,
    untwisted,
)
from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows, residual


def add(*rows):
    return sum(k for k, _ in rows), tuple(map(sum, zip(*(q for _, q in rows), strict=True)))


def diagonal_charges(row):
    k, q = row
    return (*residual(q), pure(k, q))


def support_solver():
    support = Matrix(SUPPORT).T
    _, pivot = support.T.rref()
    assert len(pivot) == 6
    inverse = support[list(pivot), :].inv()

    def powers(*rows):
        k, q = add(*rows)
        q = Matrix(q)
        d = -inverse * q[list(pivot), :]
        if support * d + q != zeros(len(q), 1):
            return None
        if any(t < 0 or t.q != 1 for t in d) or (k + sum(d)) % 6:
            return None
        return tuple(map(int, d))

    return powers


def right_h_weights():
    def scalar(r):
        return tuple(F(1, 2) - x for x in r[1:])

    spins = {R(dot(r, V_R) % 1): scalar(r)
             for r in product((F(-1, 2), F(1, 2)), repeat=4)
             if r[0] < 0 and sum(r) % 2 == 0 and dot(r, V_R) % 1}
    g, *_ = chiral()
    roots = {}
    for t in untwisted():
        p = Matrix(t)
        if g * p == p and (B.T * G * p)[0] == 0:
            pm = (sum(p[i] * SHIFT[i] for i in range(25)) / 6) % 1
            if pm in spins:
                roots[charge(p)] = spins[pm]
    twisted = {}
    for k in range(1, 5):
        h, = [scalar(r) for r in fermions(-k) if r[0] < 0]
        twisted[k] = h

    def required(*rows, d):
        """One unit of right H per plane before scalar minus-one pictures are raised."""
        weights = [twisted[k] if k else roots[q] for k, q in rows]
        return tuple(sum(h[i] for h in weights) + sum(d) * twisted[1][i] - 1
                     for i in range(3))

    return required


def relative_bosonic_labels():
    """Right zero-mode characters relative to the marked k=1 vacuum."""
    g, lattice, _, _, _, (sign, three, _) = chiral()
    b = atlas(sign, lattice) * Matrix([[1, 0], [261, 1]])
    basis = Matrix.hstack(b, atlas(three, lattice))
    minus = eye(g.rows) - g**5
    dm, sm, tm = smith_normal_decomp(coordinates(lattice, minus * lattice), domain=ZZ)
    r = dm.rank()
    rhs = sm * coordinates(lattice, basis)
    cs = Matrix(r, basis.cols, lambda i, j: rhs[i, j] / dm[i, i])
    assert not any(rhs[r:, :]) and all(x.q == 1 for x in cs)
    ell = lattice * tm[:, :r] * cs
    assert minus * ell == basis
    fixed = average(g, 1) * ell
    p0, _, _ = marked_fibers()
    momenta = {q: Matrix(p) for p, (q, orb, _, n) in census(1).items()
               if orb == n == 1}

    def label(q):
        return tuple(v % 1 for v in -fixed.T * G * (momenta[q] - p0))

    return b, label


class TestA24EllipticMarkedMesons(unittest.TestCase):
    def test_exact_support_and_right_h_selection(self):
        _, left, right, _ = colored_mass_rows()
        powers = support_solver()
        picture = right_h_weights()
        marked = marked_legs()
        p, q, a = (marked[i] for i in (0, 3, 2))
        self.assertEqual(tuple(map(diagonal_charges, (p, q, a))),
                         ((-1, 0, 1), (1, -11, 5), (0, 11, 0)))

        neutral_x = Counter()
        forced = {}
        partners = {}
        for ell, m in left.items():
            for rr, n in right.items():
                x, u, z = diagonal_charges(add(ell, rr))
                if x or z:
                    continue
                neutral_x[u] += m * n
                x_left = residual(ell[1])[0]
                if x_left:
                    self.assertNotIn(x_left, forced)
                    self.assertEqual((m, n, u, ell[0], rr[0]), (1, 1, -11, 1, 1))
                    forced[x_left] = (ell, rr)
                if u != 11:
                    continue
                d = powers(p, q, ell, rr)
                if d is not None:
                    self.assertEqual(m * n, 1)
                    shifts = picture(p, q, ell, rr, d=d)
                    self.assertEqual(sum(map(abs, shifts)), 1 + sum(d))
                    if not any(d):
                        self.assertEqual(shifts, (1, 0, 0))
                    partners[(ell, rr)] = (d, shifts)

        self.assertEqual(neutral_x, {-22: 2, -11: 13, 0: 24, 11: 23, 22: 4})
        self.assertEqual(set(forced), {-1, 1})
        self.assertCountEqual([row[0] for row in partners.values()], [
            (0, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0),
            (0, 1, 0, 0, 1, 0), (0, 0, 0, 1, 0, 1), (0, 0, 0, 1, 0, 1),
        ])
        d6 = (0, 0, 0, 0, 0, 1)
        for ell, rr in forced.values():
            self.assertEqual(add(ell, rr, (1, SUPPORT[-1])), add(p, q))
            self.assertEqual(powers(a, ell, rr), d6)
            self.assertEqual(picture(a, ell, rr, d=d6), (0, 0, 1))
            for (flavor, dual), (d, shifts) in partners.items():
                d_more = tuple(x + y for x, y in zip(d, d6, strict=True))
                self.assertEqual(powers(ell, rr, flavor, dual), d_more)
                self.assertEqual(picture(ell, rr, flavor, dual, d=d_more),
                                 (shifts[0], shifts[1], shifts[2] + 1))

    def test_right_sign_plane_has_no_pure_lattice_roots_or_independent_parity(self):
        g, lattice, _, _, _, (sign, _, n) = chiral()
        b = atlas(sign, lattice) * Matrix([[1, 0], [261, 1]])
        self.assertEqual(g * b, -b)
        self.assertEqual(gram(b), Matrix.diag(-4, -6))
        for reflection in (sign, sign + n):
            t = coordinates(lattice, (eye(g.rows) - 2 * reflection) * lattice)
            self.assertEqual(t * t, eye(lattice.cols))
            self.assertEqual(lcm(*(x.q for x in t)), 6)

    def test_two_quartics_have_nonzero_momentum_channels_in_the_right_sign_plane(self):
        _, left, right, _ = colored_mass_rows()
        b, label = relative_bosonic_labels()
        ds = R(1, 2)
        # Relative character of A, dual to the reference P in this pure sign plane:
        # primary e^b has conformal weight -gram(b)/2 and contragredient sign (-1)^h.
        dual = tuple((-gram(b)[i, i] / 4) % 1 for i in range(2))
        self.assertEqual(dual, (0, ds))
        self.assertEqual(label(SUPPORT[-1]), (ds, ds, 0, R(1, 3)))
        candidates = {}
        for ell, rr in product(left, right):
            x = residual(ell[1])[0]
            if x and diagonal_charges(add(ell, rr)) == (0, -11, 0):
                candidates[x] = (label(ell[1]), label(rr[1]))
        self.assertEqual(candidates, {
            -1: ((0, 0, 0, 0), (ds, 0, 0, R(2, 3))),
            1: ((ds, ds, 0, 0), (0, ds, 0, R(2, 3))),
        })
        for ll, rr in candidates.values():
            # Character shift to pair the twisted modules via an untwisted exponential.
            required = tuple((ll[i] + rr[i] + dual[i]) % 1 for i in range(2))
            other = tuple((label(SUPPORT[-1])[i] + 2 * dual[i]) % 1 for i in range(2))
            self.assertEqual(required, other)
            self.assertEqual(other, (ds, ds))
            n = b * Matrix([R(1, 4), R(1, 6)])
            self.assertEqual(tuple((v / 2) % 1 for v in b.T * G * n), other)
            self.assertEqual(tuple((ll[i] + rr[i] + label(SUPPORT[-1])[i]) % 1
                                   for i in range(2, 4)), (0, 0))

    def test_single_ads_forces_perturbative_dependence_on_each_row(self):
        p, a, kappa = symbols("p alpha kappa", positive=True)
        c = symbols("c", nonnegative=True)
        m1, m2, delta = symbols("m_plus m_minus delta", positive=True)
        w_ads = (m1 * m2 * delta) ** (-1 / p)
        for mi in (m1, m2):
            row_ads = simplify(mi * w_ads.diff(mi) / w_ads)
            self.assertEqual(row_ads, -1 / p)
            w_total_ratio = -a / kappa
            self.assertTrue((-row_ads - c * w_total_ratio).is_positive)
