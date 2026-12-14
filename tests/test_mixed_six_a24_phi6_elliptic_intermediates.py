"""Level matching and exact Narain gluing in the marked-meson quartics."""

import unittest
from collections import Counter
from itertools import product

from sympy import ZZ, Matrix, cosh, diag, eye, simplify, sinh, sqrt, symbols
from sympy import Rational as R
from sympy.matrices.normalforms import smith_normal_decomp

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_phi6_chiral_graph import average
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, projector
from test_mixed_six_a24_phi6_elliptic_fi import SUPPORT, census, chiral, fermions, marked_fibers
from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows, residual
from test_mixed_six_a24_phi6_elliptic_marked_mesons import add, diagonal_charges


def integral_lifts(lattice, image, target):
    """Produce full lattice vectors whose image under a projector/difference is target."""
    basis = ibasis(image * lattice)
    m = coordinates(basis, image * lattice)
    rhs = coordinates(basis, target)
    d, s, t = smith_normal_decomp(m, domain=ZZ)
    rhs = s * rhs
    r = d.rank()
    c = Matrix(r, rhs.cols, lambda i, j: rhs[i, j] / d[i, i])
    assert not any(rhs[r:, :]) and all(x.q == 1 for x in c)
    ell = lattice * t[:, :r] * c
    assert image * ell == target
    return ell


def character_pairing(g, lattice, k, b):
    ell = integral_lifts(lattice, eye(g.rows) - g**(6-k), b)
    return -(average(g, k) * ell).T * G


def coset_group(columns):
    states = {(0,) * columns.rows}
    for v in (columns[:, j] for j in range(columns.cols)):
        subgroup = {(0,) * columns.rows}
        x = tuple(t % 1 for t in v)
        while x not in subgroup:
            subgroup.add(x)
            x = tuple((a + b) % 1 for a, b in zip(x, v, strict=True))
        states = {tuple((a + b) % 1 for a, b in zip(x, y, strict=True))
                  for x, y in product(states, subgroup)}
    return states


def shell_weights(t):
    return sum(R(a, 2) * b * b for a, b in zip((6, 12, 4, 6), t, strict=True))


def window(v):
    return tuple((x + R(1, 2)) % 1 - R(1, 2) for x in v)


class TestA24EllipticIntermediates(unittest.TestCase):
    def test_exact_glued_shells_and_relative_characters(self):
        g, lattice, fixed, _, _, (r2, r3, n) = chiral()
        _, _, _, _, p2, p3, _ = cartan(1)
        a = atlas(p2-r2, lattice) * Matrix([[1, 2], [-513, -1025]])
        b = atlas(r2, lattice) * Matrix([[1, 0], [261, 1]])
        c = a.row_join(b)
        metric = (6, 12, 4, 6)
        self.assertEqual(gram(c), diag(6, 12, -4, -6))
        self.assertEqual(g*c, -c)

        _, left, right, _ = colored_mass_rows()
        all_k1 = {q: Matrix(p) for p, (q, orb, degree, count) in census(1).items()
                  if orb == count == 1 and degree == 0}
        p0, q0, aa = marked_fibers()
        s6 = all_k1[SUPPORT[-1]]
        charges = character_pairing(g, lattice, 1, c)
        s6_bits = tuple(2*(v % 1) for v in charges*(s6-p0))
        self.assertEqual(s6_bits, (1, 1, 1, 1))
        dual_bits = tuple((-gram(c)[i, i]/2) % 2 for i in range(4))
        self.assertEqual(dual_bits, (1, 0, 0, 1))
        self.assertEqual(tuple(x % 2 for x in c.T*G*q0), (0, 0, 0, 0))

        targets = {}
        for ell, rr in product(left, right):
            x = residual(ell[1])[0]
            if x and diagonal_charges(add(ell, rr)) == (0, -11, 0):
                momenta = all_k1[ell[1]], all_k1[rr[1]]
                total = sum(momenta, Matrix.zeros(32, 1))
                bits = tuple((2*y+z) % 2 for y, z in
                             zip(charges*(total-2*p0), dual_bits, strict=True))
                self.assertEqual(bits, s6_bits)
                targets[x] = fixed*total
        self.assertEqual(set(targets), {-1, 1})
        self.assertEqual(targets[-1], targets[1])
        self.assertEqual(targets[1] + fixed*(s6+aa), Matrix.zeros(32, 1))
        target = targets[1]

        k2 = average(g, 2)
        seed = k2*(q0+integral_lifts(lattice, fixed, target-fixed*q0))
        moves = ibasis(p2*lattice*kernel(fixed*lattice))
        off = coordinates(c, p2*seed)
        finite = coset_group(coordinates(c, moves))
        cosets = {window(tuple((u+v) % 1 for u, v in zip(off, y, strict=True))) for y in finite}
        admitted = {v for v in cosets if all((t*d) % 2 == 1
                    for t, d in zip(v[2:], metric[2:], strict=True))}
        self.assertEqual(len(admitted), 18)
        self.assertTrue(all((t*d) % 2 == 1 for v in admitted for t, d in
                            zip(v[:2], metric[:2], strict=True)))
        min_right = min(shell_weights((0, 0, *v[2:])) for v in admitted)
        self.assertEqual(min_right, R(5, 24))
        self.assertEqual(Counter(shell_weights((*v[:2], 0, 0)) for v in admitted
                                 if shell_weights((0, 0, *v[2:])) == min_right),
                         {R(1, 8): 4, R(11, 24): 4, R(9, 8): 4})

        # Shortest representatives with the displayed weights are unique in
        # the relevant cosets. Explicitly exclude integer shifts of either left
        # component that would remain below the same left upper bound.
        for v in admitted:
            if shell_weights((0, 0, *v[2:])) != min_right:
                continue
            for i, j in product((-1, 0, 1), repeat=2):
                if (i, j) != (0, 0):
                    self.assertGreater(shell_weights((v[0]+i, v[1]+j, 0, 0)), R(11, 24))
        w_fixed = R(23, 36)
        self.assertEqual((target.T*G*target)[0]/2, w_fixed)
        h_left_twist = R(1, 9)
        h_right_twist = R(2, 9)
        spin, = [r for r in fermions(-2) if r[0] < 0]
        self.assertEqual(tuple(spin), (-R(1, 2), R(1, 6), -R(1, 6), R(1, 2)))
        # The covariant spin field has one additional spacetime spin entry +/-1/2.
        h_spin = (sum(t*t for t in spin)+R(1, 4))/2
        h_R = min_right+h_right_twist+h_spin+R(3, 8)
        self.assertEqual(h_R, R(29, 24))

        right_n = atlas(n, lattice)
        left_3 = atlas(p3-r3, lattice)
        basis = right_n.row_join(atlas(r3, lattice)).row_join(left_3)
        labels = character_pairing(g, lattice, 2, basis)
        lightweight = set()
        ground = set()
        for i, j in product((-1, 1), repeat=2):
            for coeff, ex, subset, n_label in (
                ((R(i, 6), R(j, 12), R(-j, 4), R(-i, 6)), R(1, 3), lightweight,
                 (0, 0 if j < 0 else R(2, 3))),
                ((R(i, 6), R(j, 4), R(j, 4), R(-i, 6)), 0, ground, (0, R(1, 3))),
            ):
                p = target+c*Matrix(coeff)
                self.assertTrue(all(z.q == 1 for z in coordinates(moves, p-seed)))
                self.assertEqual(g**2*p, p)
                self.assertNotEqual(g*p, p)
                self.assertEqual(g*p, target-c*Matrix(coeff))
                self.assertEqual(tuple(z % 1 for z in labels*(p-q0)),
                                 (*n_label, 0, R(1, 3), R(1, 3), R(2, 3)))
                self.assertEqual(w_fixed+h_left_twist+shell_weights((*coeff[:2], 0, 0))+ex,
                                 h_R)
                subset.add(coeff)
        self.assertEqual(lightweight | ground, {
            v for v in admitted if shell_weights((0, 0, *v[2:])) == min_right and
            shell_weights((*v[:2], 0, 0)) <= R(11, 24)
        })

        j0 = eye(g.rows)-2*projector(c[:, [0, 3]])
        t0 = coordinates(lattice, j0*lattice)
        self.assertTrue(all(z.q == 1 for z in t0))
        self.assertEqual(t0*t0, eye(lattice.cols))
        self.assertEqual(j0*g*lattice, g*j0*lattice)
        self.assertEqual(j0*basis, basis)

    def test_boost_separates_the_two_candidate_exchanges(self):
        # Orthonormal plane coordinates are sqrt(12)*u and 2*v.
        # A boost preserves p_L^2-p_R^2 and shifts h_R by p_L*p_R at zero rapidity.
        s = symbols("s", real=True)
        for u, v, derivative in ((R(1, 12), -R(1, 4), -R(1, 12)*R(3)**R(1, 2)),
                                  (R(1, 4), R(1, 4), R(1, 4)*R(3)**R(1, 2))):
            ll, rr = sqrt(12)*u, 2*v
            lp = ll*cosh(s)+rr*sinh(s)
            rp = rr*cosh(s)+ll*sinh(s)
            self.assertEqual(simplify(lp**2-rp**2), simplify(ll**2-rr**2))
            self.assertEqual(simplify((rp**2/2).diff(s).subs(s, 0)), derivative)
