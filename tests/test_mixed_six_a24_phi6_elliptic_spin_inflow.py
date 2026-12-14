"""Perturbative electric lattice and spin-index parity of the elliptic interval."""
import unittest
from collections import Counter

from sympy import Rational as R

from test_mixed_six_a24_phi6_elliptic_bulk5 import rep, states
from test_mixed_six_a24_phi6_elliptic_fi import (
    SHIFT,
    average,
    charge,
    chiral,
    marked_fibers,
)
from test_mixed_six_a24_phi6_elliptic_light import representations, residual, spectrum
from test_mixed_six_a24_phi6_elliptic_odd_fi import light_odd_bulk, localized

CENTER = {"F": 1, "A": -1, "S": 0}
NEUTRAL = ("S", (0, 0))


def reps(rows):
    out = Counter()
    for q, m in rows:
        kind = rep(q)
        if kind == "adjweight":
            continue
        out[kind, residual(q)] += R(m, 1 if kind == "S" else 11)
    assert all(n.q == 1 for n in out.values())
    return out


def periodic():
    rows = []
    for p, (q, m) in states(0, 0).items():
        phase = (
            (sum(p[i] * SHIFT[i] for i in range(25)) / 3) % 1
            if not q[-1]
            else {12: R(1, 3), -12: R(2, 3)}[q[-1]]
        )
        if phase == R(1, 3):
            rows.append((q, m))
    return reps(rows + list(states(2, 0).values()))


def bulk4():
    ds = spectrum()
    # The extra pair at the elliptic point has opposite residual charges,
    # hence cancelling index and even multiplicity in its conjugate class.
    return reps((q, m) for k in (0, 2, 4) for q, m in ds[k].items())


def dual(t):
    kind, (x, u) = t
    return {"F": "A", "A": "F", "S": "S"}[kind], (-x, -u)


def u11_weights(t, roots, xflux):
    kind, (x, u) = t
    f = CENTER[kind]
    j = R(u + f, 11)
    assert j.q == 1
    s = x * xflux - j * sum(roots)
    return [s] if not f else [s + f * r for r in roots]


class TestA24EllipticSpinInflow(unittest.TestCase):
    def test_exact_electric_lattice_on_all_affine_sectors(self):
        g, lattice, *_ = chiral()
        gens = [lattice[:, i] for i in range(lattice.cols)]
        for k in (1, 2, 3):
            fixed = average(g, k)
            self.assertTrue(all(charge(fixed * p) == charge(p) for p in gens))
        for p in gens + list(marked_fibers()):
            q = charge(p)
            weight = tuple(R(y - q[11], 60) for y in q[1:12])
            x, u = residual(q)
            self.assertTrue(all(z.q == 1 for z in (*weight, x, u)))
            self.assertEqual((u + sum(weight)) % 11, 0)
        # Singlet steps and one fundamental class, plus the surviving root lattice,
        # generate the whole electric lattice respecting the congruence.
        matter, _ = representations()
        for t in ((-1, 0), (0, 11)):
            self.assertGreater(matter["singlet"][t], matter["singlet"][tuple(-i for i in t)])
        self.assertGreater(matter["fund"][(-1, -1)], matter["anti"][(1, 1)])

    def test_periodic_parity_classes_and_semiperiodic_exchange_pairs(self):
        bulk, projected = periodic(), bulk4()
        for t in (bulk.keys() | projected.keys()) - {NEUTRAL}:
            self.assertEqual((bulk[t] + bulk[dual(t)] - projected[t] - projected[dual(t)]) % 2, 0)
        anti = reps(states(2, 1).values())
        odd = reps(light_odd_bulk(2).items())
        self.assertEqual(
            anti - odd,
            {("S", (0, -11)): 8, NEUTRAL: 6, ("S", (0, -22)): 4, ("S", (0, 11)): 2},
        )

    def test_centre_constraint_and_nonlifting_spin_index(self):
        bulk = periodic() + reps(states(2, 1).values())
        boundary = reps(
            (q, m) for k in (1, 3) for row in localized(k).values() for q, m in row.items()
        )
        for kind, (x, u) in bulk.keys() | boundary.keys() | bulk4().keys():
            self.assertEqual((u + CENTER[kind]) % 11, 0)
            self.assertEqual(x.q, 1)

        # CP3 is spin and p1=4 H^2. The line index is (d^3-d)/6.
        def cp3(roots):
            return sum(
                n * sum((j**3 - j) / 6 for j in u11_weights(t, roots, 0))
                for t, n in bulk.items()
            )

        self.assertEqual(cp3((1,) + (0,) * 10), 1)
        self.assertEqual(cp3((1,) * 11), 3806)

    def test_abelian_spin_integrality_on_product_cover(self):
        bulk = periodic() + reps(states(2, 1).values())
        coeff = [0] * 7
        for (kind, (x, u)), n in bulk.items():
            terms = (
                x, u, (x**3 - x) / 6, (u**3 - u) / 6, x*u, x*(x - 1)*u / 2, x*u*(u - 1) / 2
            )
            for i, t in enumerate(terms):
                coeff[i] += n * (1 if kind == "S" else 11) * t
        self.assertEqual(coeff, [44, -154, 0, -3806, -308, 176, 176])
        self.assertTrue(all(c % 2 == 0 for c in coeff))
