"""Shift frame of a repaired N(A8^3) model whose left action is inner.

Author: astra (2026-12-11). Note: notes/niemeier-a8.md ("Marco de desplazamiento").

When g maps every block of coordinates on which the spacetime plane F is constant to itself, its
action on the 22-dimensional left lattice L = N ∩ F^perp is a Weyl element of the roots of L, so
the lift sigma_h g-hat is conjugate, inside the group of the left currents, to a pure momentum
phase sigma_V (V in L ⊗ R) times the right-moving twist. Then all 22 Cartan currents are visible:
the g-twisted states have momenta in L* + V with (p^2)/2 + N = 1, and the unbroken roots are those
with V.alpha in Z.

V is fixed block by block by the eigenvalues of the return monomial matrix (strings4d.a8_gauge),
up to offsets along the block indicators orthogonal to F and a Z9 central class per component.
A necessary check is that the untwisted twining character agrees with the original frame through
q^2:  theta_L(V) / eta^22 = theta_I(h) / (eta(2t) eta(3t) eta(6t))^2.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.a8_gauge import gauge_algebra
from strings4d.lattice_lift import integer_kernel
from strings4d.leech import _int_row_reduce
from strings4d.niemeier_a8_model import ORTHO, to_orthonormal
from strings4d.z6ii_chirality import shifted_vectors


def left27(m, row: sp.Matrix) -> sp.Matrix:
    """Gamma-coefficient row -> left momentum in R^27."""
    v = row * m.coords
    return sp.Matrix([list(v[:24])]) * ORTHO


class ShiftFrame:
    def __init__(self, m, perm, rd, h):
        self.m, self.rd, self.h = m, rd, h
        bd: list = []
        self.factors, _, inv = gauge_algebra(m, perm, rd.lift, h, blockdata=bd)
        self.gauge_dim = 6 + inv
        assert all(len(orb) == 1 for orb, _, _ in bd), "a block orbit is longer than one"
        self.blocks = [orbit[0] for orbit, _, _ in bd]
        u, w = to_orthonormal(m.ku), to_orthonormal(m.kw)
        c = sp.zeros(3, 27)
        for k in range(3):
            for a in range(9 * k, 9 * k + 9):
                c[k, a] = 1
        q = sp.Matrix.vstack(u, w, c)
        self.proj = sp.eye(27) - q.T * (q * q.T).inv() * q
        self.v0 = sp.zeros(1, 27)
        dirs = []
        for orb, cycles, ps in bd:
            ind = sp.zeros(1, 27)
            for a in orb[0]:
                ind[a] = 1
            dirs.append(ind * self.proj)
            for cyc, p in zip(cycles, ps, strict=True):
                for t, a in enumerate(cyc):
                    self.v0[a] = sp.Rational(Fraction(p + t, 1) / len(cyc))
        self.offsets = [c.T for c in sp.Matrix.vstack(*dirs).T.columnspace()]
        self.offset = self.offsets[0]
        # L (Gamma vectors with no right part) and L* (left projection of Gamma)
        right = sp.Matrix(m.coords[:, 24:])
        den = sp.ilcm(*[sp.Rational(x).q for x in right])
        lrows = integer_kernel(right * den)
        self.lb = sp.Matrix.vstack(*[left27(m, lrows.row(i)) for i in range(lrows.rows)])
        # A pure left momentum is neutral under every block root precisely when
        # its coordinates agree within each block. Root zero modes then annihilate
        # its ground state, so diagonalising the block action preserves its phase.
        differences = [self.lb[:, i] - self.lb[:, block[0]]
                       for (block,), _, _ in bd for i in block[1:]]
        pairings = sp.Matrix.hstack(*differences)
        assert all(t.is_integer for t in pairings)
        self.neutral_basis = integer_kernel(pairings) * self.lb
        self.gl = self.lb * self.lb.T
        rows = sp.Matrix.vstack(*[left27(m, sp.eye(28).row(i)) for i in range(28)])
        den = sp.ilcm(*[sp.Rational(x).q for x in rows])
        hh, _, r = _int_row_reduce(np.array([[int(x * den) for x in row] for row in rows.tolist()],
                                            dtype=object))
        self.bd = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in hh[:r]])
        self.gd = self.bd * self.bd.T
        self._n2 = self._n4 = None

    def cycle_shift(self) -> sp.Matrix:
        """Diagonalise each determinant-one cycle separately, keeping h oriented.

        Only for the inner, positive permutation classes. Within a cycle of size c
        the eigenangles are (2j+1-c)/(2c), with sum zero, including for even c.
        """
        act = self.m.act
        if act.sign != 1 or any(c.length != 1 for c in act.cycles):
            raise ValueError("expected an inner permutation on each A8")
        angles = [sp.Rational(2*j + 1 - c, 2*c)
                  for component in act.cycles for c in component.returns for j in range(c)]
        if self.h * self.rd.a != self.h:
            raise ValueError("repair must be invariant")
        return left27(self.m, self.h) + sp.Matrix([angles])

    def current_blocks(self, v: sp.Matrix) -> list[tuple[int, ...]]:
        """Equal-phase coordinates inside each plane block, including singletons."""
        result = []
        for block in self.blocks:
            by_phase = defaultdict(list)
            for i in block:
                by_phase[v[i] % 1].append(i)
            result.extend(tuple(sorted(group)) for group in by_phase.values())
        return sorted(result)

    def abelian_basis(self, v: sp.Matrix) -> sp.Matrix:
        """Saturated basis in L orthogonal to the unbroken roots (rows in R^27).

        This fixes an integral convention in the parent lattice, without assuming
        a global form for the orbifold gauge group.
        """
        columns = [self.lb[:, i] - self.lb[:, group[0]]
                   for group in self.current_blocks(v) for i in group[1:]]
        if not columns:
            return self.lb.copy()
        pairs = sp.Matrix.hstack(*columns)
        assert all(t.is_integer for t in pairs)
        return integer_kernel(pairs) * self.lb

    def candidate(self, z: tuple[int, int, int], x) -> sp.Matrix:
        v = self.v0.copy()
        for k in range(3):
            v[9 * k] += z[k]
        xs = x if isinstance(x, (list, tuple)) else [x]
        assert len(xs) == len(self.offsets)
        return v * self.proj + sum((sp.Rational(t) * o for t, o in zip(xs, self.offsets,
                                                                        strict=True)),
                                   sp.zeros(1, 27))

    def phase_checks(self, v: sp.Matrix) -> tuple[bool, bool]:
        """Necessary conditions on pure-left states: period dividing six, and
        the original phase on all momenta neutral under the block roots."""
        period = 6 * self.lb * v.T
        neutral = self.neutral_basis * (v - left27(self.m, self.h)).T
        return all(t.is_integer for t in period), all(t.is_integer for t in neutral)

    def weyl_equivalent_on_left(self, a: sp.Matrix, b: sp.Matrix) -> bool:
        """Is a block permutation of b equal to a modulo the pure-left dual lattice?"""
        block_options = []
        for block in self.blocks:
            # Pairing with the block roots requires all coordinate differences
            # to have one common residue. Try each possible residue for this block.
            targets = Counter(a[i] % 1 for i in block)
            options = []
            for shift in sorted({(b[i] - a[block[0]]) % 1 for i in block}):
                values = defaultdict(list)
                for i in block:
                    values[(b[i] - shift) % 1].append(b[i])
                if {k: len(v) for k, v in values.items()} == targets:
                    # Exchanging equal residues changes the difference by an
                    # integral sum of block roots, which already lies in L*.
                    options.append([values[a[i] % 1].pop() - a[i] for i in block])
            if not options:
                return False
            block_options.append(options)
        for parts in itertools.product(*block_options):
            diff = sp.zeros(1, 27)
            for block, entries in zip(self.blocks, parts, strict=True):
                for i, value in zip(block, entries, strict=True):
                    diff[i] = value
            if all(x.is_integer for x in self.lb * diff.T):
                return True
        return False

    def _short(self):
        if self._n2 is None:
            vs = [(c * self.lb, nn) for c, nn in shifted_vectors(self.gl, sp.zeros(1, 22), 4)]
            self._n2 = [p for p, nn in vs if nn == 2]
            self._n4 = [p for p, nn in vs if nn == 4]
        return self._n2, self._n4

    def rhs(self) -> tuple[complex, complex]:
        """q^1, q^2 coefficients of theta_I(h) / (eta(2t) eta(3t) eta(6t))^2 times q^(22/24)."""
        i27 = sp.Matrix.vstack(*[left27(self.m, self.rd.k1.row(i))
                                 for i in range(self.rd.k1.rows)])
        hv = left27(self.m, self.h)
        out = Counter()
        for c, nn in shifted_vectors(i27 * i27.T, sp.zeros(1, i27.rows), 4):
            ph = (hv * (c * i27).T)[0]
            out[nn] += complex(np.exp(2j * np.pi * float(ph)))
        return out.get(2, 0), out.get(4, 0) + 2

    def lhs(self, v: sp.Matrix) -> tuple[complex, complex]:
        n2, n4 = self._short()
        vf = np.array([float(t) for t in v])
        a2 = np.array([[float(t) for t in p] for p in n2])
        a4 = np.array([[float(t) for t in p] for p in n4])
        s2 = np.exp(2j * np.pi * (a2 @ vf)).sum()
        s4 = np.exp(2j * np.pi * (a4 @ vf)).sum()
        return s2 + 22, s4 + 22 * s2 + 275

    def matches(self, v: sp.Matrix, tol: float = 1e-6) -> bool:
        r1, r2 = self.rhs()
        l1, l2 = self.lhs(v)
        return abs(l1 - r1) < tol and abs(l2 - r2) < tol

    def g_sector(self, v: sp.Matrix) -> list[sp.Matrix]:
        """Massless g-twisted left momenta: p in L* + V with p^2 = 2 (no p^2 = 0 vector exists
        when V is not in L*; an assertion checks it)."""
        y = (v * self.bd.T) * self.gd.inv()
        vs = shifted_vectors(self.gd, y, 2)
        assert not any(nn == 0 for _, nn in vs)
        return [c * self.bd for c, nn in vs if nn == 2]

    def unbroken_roots(self, v: sp.Matrix) -> list[sp.Matrix]:
        n2, _ = self._short()
        return [p for p in n2 if (v * p.T)[0] % 1 == 0]


def simple_components(roots: list[sp.Matrix]) -> list[list[sp.Matrix]]:
    """Connected components (by nonzero inner product) of a set of positive roots."""
    comps: list = []
    for a in roots:
        hit = [c for c in comps if any((a * b.T)[0] != 0 for b in c)]
        comps = [c for c in comps if c not in hit] + [[a] + [b for c in hit for b in c]]
    return comps


def positive(roots: list[sp.Matrix]) -> list[sp.Matrix]:
    """The roots whose first nonzero coordinate is positive."""
    return [r for r in roots if next(t for t in r if t != 0) > 0]


def dynkin_labels(states, comp) -> Counter:
    """Weights of the states on a simple basis of an A1 or A2 component (positive roots)."""
    if len(comp) == 1:
        return Counter((int((p * comp[0].T)[0]),) for p in states)
    assert len(comp) == 3
    a1, a2 = next((x, y) for x, y in itertools.permutations(comp, 2) if (x * y.T)[0] == -1)
    return Counter((int((p * a1.T)[0]), int((p * a2.T)[0])) for p in states)


def _phase_grid(sf, denominator, zdir):
    """Integer congruences for the three central indices and the offset-grid indices."""
    basis = sp.Matrix.vstack(6 * sf.lb, sf.neutral_basis)
    target = sp.Matrix.vstack(sp.zeros(sf.lb.rows, 1),
                              sf.neutral_basis * left27(sf.m, sf.h).T)
    constant = basis * (sf.v0 * sf.proj).T - target
    dirs = sp.Matrix.vstack(*zdir, *(d / denominator for d in sf.offsets))
    rows = (basis * dirs.T).row_join(constant)
    constraints = []
    for row in rows.tolist():
        modulus = int(sp.ilcm(*(t.q for t in row)))
        if modulus > 1:
            constraints.append(([int(t * modulus) % modulus for t in row], modulus))
    return constraints


def find_shift_vectors(sf: ShiftFrame, denominator: int = 108, limit: int = 4,
                       tol: float = 1e-6, *, require_phases: bool = False) -> list[sp.Matrix]:
    """Candidates V = candidate(z, k/denominator) whose twining character agrees with the
    original frame through q^2. Vectorised: lattice vectors are grouped by their pairings with
    the central directions and the offsets, so each (z, x) costs one sum over groups.
    With require_phases=True, first sieve the grid by the exact phase_checks congruences,
    then evaluate the character directly on the surviving points. Both modes return candidates."""
    r1, r2 = sf.rhs()
    n2, n4 = sf._short()
    base = sf.v0 * sf.proj
    zdir = [(sp.eye(27).row(9 * k) * sf.proj) for k in range(3)]
    nof = len(sf.offsets)

    if require_phases:
        constraints = _phase_grid(sf, denominator, zdir)
        indices = np.array(list(itertools.product(range(denominator), repeat=nof)))
        shells = [np.array([p.tolist()[0] for p in shell], dtype=float) for shell in (n2, n4)]
        found = []
        for z in itertools.product(range(9), repeat=3):
            remaining = indices
            for row, modulus in constraints:
                fixed = sum(c * t for c, t in zip(row[:3], z, strict=True)) + row[-1]
                remaining = remaining[(remaining @ row[3:-1] + fixed) % modulus == 0]
                if not len(remaining):
                    break
            for idx in remaining:
                xs = [sp.Rational(int(k), denominator) for k in idx]
                v = sf.candidate(z, xs)
                vf = np.array(list(v), dtype=float)
                s2, s4 = [np.exp(2j * np.pi * (shell @ vf)).sum() for shell in shells]
                if abs(s2 + 22 - r1) < tol and abs(s4 + 22 * s2 + 275 - r2) < tol:
                    found.append(v)
                    if len(found) >= limit:
                        return found
        return found

    def grouped(vs):
        g: dict = {}
        for p in vs:
            key = tuple(sp.nsimplify((p * d.T)[0]) for d in zdir + sf.offsets)
            ph = complex(np.exp(2j * np.pi * float((p * base.T)[0])))
            g[key] = g.get(key, 0) + ph
        keys = list(g)
        return (np.array([[float(t) for t in k] for k in keys]),
                np.array([g[k] for k in keys]))

    k2, w2 = grouped(n2)
    k4, w4 = grouped(n4)
    grid = np.array(list(itertools.product(range(denominator), repeat=nof))) / denominator
    out = []
    for z in itertools.product(range(9), repeat=3):
        zf = np.array(z, dtype=float)
        e2 = (k2[:, :3] @ zf)[None, :] + grid @ k2[:, 3:].T
        e4 = (k4[:, :3] @ zf)[None, :] + grid @ k4[:, 3:].T
        s2 = (np.exp(2j * np.pi * e2) * w2).sum(axis=1)
        s4 = (np.exp(2j * np.pi * e4) * w4).sum(axis=1)
        ok = (np.abs(s2 + 22 - r1) < tol) & (np.abs(s4 + 22 * s2 + 275 - r2) < tol)
        for i in np.nonzero(ok)[0]:
            xs = [sp.Rational(int(round(t * denominator)), denominator) for t in grid[i]]
            out.append(sf.candidate(z, xs))
            if len(out) >= limit:
                return out
    return out
