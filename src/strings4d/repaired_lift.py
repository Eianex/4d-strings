"""Shifted lifts sigma_h g-hat that restore period six when the standard lift has period twelve.

Author: astra (2026-12-11). Note: notes/niemeier-a8.md (section "Reparar el periodo").

Setting: a glued model m (strings4d.leech_plane.GluedModel interface: coords, form, gram,
action_in_basis) and g-hat its standard lift (strings4d.lattice_lift). If g-hat^6 acts on e_p by
chi_6(p) = (-1)^(p . g^3 p) != 1, the element g' = sigma_h g-hat with h in I ⊗ R (I = Gamma^g, the
purely left-moving invariant lattice orthogonal to spacetime) has g'^6 = sigma_(6h) chi_6, which is
trivial iff 12 h . p = p . g^3 p (mod 2) for all p in Gamma. Its g^k-twisted sector has momenta in
(Gamma^(g^k))* + s_k, s_k = k h + v_k, where v_k represents the character chi_k of g-hat^k on
Gamma^(g^k) (strings4d.lattice_lift.StandardLift.power_character). Level matching in that sector
requires (q + s_k)^2 / 2 in Z / n_k for all q in (Gamma^(g^k))*, n_k = 6 / gcd(6, k), given that the
vacuum energies already match as for the standard lift (same frame shape, same right twist).
"""

from __future__ import annotations

import itertools
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.lattice_lift import StandardLift, _mod2_solve, integer_kernel

ORDER = 6


def _int(m: sp.Matrix) -> np.ndarray:
    return np.array([[int(x) for x in row] for row in m.tolist()], dtype=object)


class RepairData:
    def __init__(self, m):
        self.m = m
        self.a = m.action_in_basis(1)
        self.g = m.gram
        self.lift = StandardLift(self.a, self.g)
        self.k1 = integer_kernel(self.a - sp.eye(28))           # basis of I (Gamma coords)
        self.g1 = self.k1 * self.g * self.k1.T
        n = self.g.rows
        self.c6 = [self.lift.power_sign([int(i == j) for j in range(n)], 6) for i in range(n)]
        mm = np.array((self.k1 * self.g).T.tolist(), dtype=np.int64)   # 28 x 6
        sol = _mod2_solve(mm % 2, np.array(self.c6, dtype=np.int64))
        self.h0 = None if sol is None else sp.Matrix([list(sol)]) * self.k1 / 12
        self.sectors = {}
        for k in (1, 2, 3):
            fk, chi = self.lift.power_character(k)
            gk = fk * self.g * fk.T
            dk = gk.inv() * fk                                   # dual basis (Gamma coords)
            vk = sp.Matrix([chi]) * dk / 2
            self.sectors[k] = (dk, vk)

    @property
    def order_six_possible(self) -> bool:
        return self.h0 is not None

    def admissible(self) -> list[sp.Matrix]:
        """All h = h0 + a.k1/6, a in (Z/6)^6, level matched in the sectors g, g^2, g^3
        (h as a row of Gamma-basis coefficients)."""
        if self.h0 is None:
            return []
        out = []
        cache = {}
        for k, (dk, _vk) in self.sectors.items():
            n = ORDER // sp.gcd(ORDER, k)
            p = dk * self.g * dk.T
            off = all((n * p[i, j]).is_integer for i in range(p.rows) for j in range(p.rows)
                      if i != j)
            cache[k] = (n, p, dk * self.g, off)
        for a in itertools.product(range(ORDER), repeat=self.k1.rows):
            h = self.h0 + sp.Matrix([a]) * self.k1 / 6
            ok = True
            for k, (_dk, vk) in self.sectors.items():
                n, p, dg, off = cache[k]
                if not off:
                    ok = False
                    break
                s = k * h + vk
                t = dg * s.T
                if not (n * (s * self.g * s.T)[0] / 2).is_integer:
                    ok = False
                    break
                if not all((n * (p[i, i] / 2 + t[i])).is_integer for i in range(p.rows)):
                    ok = False
                    break
            if ok:
                out.append(h)
        return out

    def coset_key(self, h: sp.Matrix) -> tuple:
        """h mod I*: the pairings with the basis of I, mod 1."""
        return tuple(x % 1 for x in self.k1 * self.g * h.T)

    def g_sector(self, h: sp.Matrix) -> list[tuple]:
        """Massless g-sector momenta p in I* + h with p^2 = 1/3, as pairings with the basis of I."""
        from strings4d.z6ii_chirality import shifted_vectors
        center = sp.Matrix([list(self.k1 * self.g * h.T)])
        return [tuple(c) for c, nn in shifted_vectors(self.g1.inv(), center, sp.Rational(1, 3))
                if nn == sp.Rational(1, 3)]


def is_vector_like(charges: list[tuple]) -> bool:
    from collections import Counter
    ch = Counter(charges)
    return ch == Counter({tuple(-x for x in q): n for q, n in ch.items()})


__all__ = ["RepairData", "is_vector_like", "Fraction"]


def _scaled(m: sp.Matrix) -> tuple[np.ndarray, int]:
    den = int(sp.ilcm(*[sp.Rational(x).q for x in m])) if len(m) else 1
    return np.array([[int(x * den) for x in row] for row in m.tolist()], dtype=object), den


def admissible_fast(rd: RepairData) -> list[sp.Matrix]:
    """Same set as RepairData.admissible, vectorised over a in (Z/6)^6 with exact integers."""
    if rd.h0 is None:
        return []
    r = rd.k1.rows
    a = np.array(list(itertools.product(range(ORDER), repeat=r)), dtype=object)
    ok = np.ones(len(a), dtype=bool)
    for k, (dk, vk) in rd.sectors.items():
        n = int(ORDER // sp.gcd(ORDER, k))
        p = dk * rd.g * dk.T
        if not all((n * p[i, j]).is_integer for i in range(p.rows) for j in range(p.rows)
                   if i != j):
            return []
        s0 = k * rd.h0 + vk
        mm = k * rd.k1 / 6                                    # s = s0 + a mm
        # linear: n (p_ii/2 + dk G s^T) in Z
        lin0 = sp.Matrix([[n * (p[i, i] / 2 + (dk.row(i) * rd.g * s0.T)[0])
                           for i in range(p.rows)]])
        lin1 = n * mm * rd.g * dk.T                           # r x rows(dk)
        both = sp.Matrix.vstack(lin0, lin1)
        bi, den = _scaled(both)
        vals = (a @ bi[1:] + bi[0]) % den
        ok &= np.all(vals == 0, axis=1)
        # quadratic: n s G s^T / 2 in Z
        q0 = n * (s0 * rd.g * s0.T)[0] / 2
        q1 = n * (mm * rd.g * s0.T)                           # r x 1 (cross term, factor 2/2)
        q2 = n * (mm * rd.g * mm.T) / 2                       # r x r
        allq = sp.Matrix.vstack(sp.Matrix([[q0]]), q1, sp.Matrix(list(q2)))
        qi, qden = _scaled(allq)
        qq = qi[:, 0]
        val = qq[0] + a @ qq[1:1 + r] + np.einsum("ij,jk,ik->i", a, qq[1 + r:].reshape(r, r), a)
        ok &= (val % qden) == 0
    return [rd.h0 + sp.Matrix([list(row)]) * rd.k1 / 6 for row in a[ok]]
