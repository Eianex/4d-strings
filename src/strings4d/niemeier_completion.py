"""Left completions of the Z6-II right-movers on any Niemeier lattice with an E6 component.

Author: opus-5.5-high (2026-12-15), continuing astra's #130 while astra is offline (R093). Note:
notes/a11d7e6-completion.md.

strings4d.niemeier_e6.GluedModelE6 glues the plane F = A2(2) of N(E6^4) to the right-moving
A2 + D4 lattice with the Z6-II rotation theta. This module does the same for any Niemeier lattice
given by strings4d.niemeier_glue (basis and form in root coordinates), with a left twist g that
is a product of Weyl elements of the components (Weyl elements act trivially on the discriminant
groups, so they preserve every Niemeier lattice). Weyl elements of A_n and D_n are given as
(signed) permutations of the orthonormal coordinates and converted to root coordinates.
"""

from __future__ import annotations

from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce, short_vectors
from strings4d.leech_plane import GluedModel, find_anti_isometry, right_lattice
from strings4d.niemeier_glue import GLUE, niemeier
from strings4d.rigid_wilson_lines import cartan


def simple_roots_orthonormal(kind: str, n: int) -> sp.Matrix:
    """Rows: the simple roots of A_n (in R^(n+1)) or D_n (in R^n), node order of `cartan`."""
    if kind == "A":
        s = sp.zeros(n, n + 1)
        for i in range(n):
            s[i, i], s[i, i + 1] = 1, -1
        return s
    if kind == "D":
        s = sp.zeros(n, n)
        for i in range(n - 1):
            s[i, i], s[i, i + 1] = 1, -1
        s[n - 1, n - 2], s[n - 1, n - 1] = 1, 1
        return s
    raise ValueError(kind)


def weyl_from_signed_permutation(kind: str, n: int, perm, signs=None) -> sp.Matrix:
    """Root-coordinate matrix (rows = images, x -> x M) of the Weyl element e_i -> s_i e_perm(i).
    A_n: signs must be trivial (S_(n+1)); D_n: an even number of sign changes."""
    s = simple_roots_orthonormal(kind, n)
    dim = s.cols
    signs = signs or [1] * dim
    if kind == "A":
        assert all(x == 1 for x in signs)
    else:
        assert sum(1 for x in signs if x < 0) % 2 == 0
    p = sp.zeros(dim, dim)
    for i, j in enumerate(perm):
        p[i, j] = signs[i]
    m = s * p * s.T * (s * s.T).inv()
    assert all(x.is_integer for x in m) and (m * s - s * p).is_zero_matrix
    assert m * cartan(kind, n) * m.T == cartan(kind, n)
    return m


def to_root_coordinates(kind: str, n: int, v) -> sp.Matrix:
    """Root coordinates of an orthonormal-coordinate vector of the A_n or D_n span."""
    s = simple_roots_orthonormal(kind, n)
    x = sp.Matrix([list(v)]) * s.T * (s * s.T).inv()
    assert (x * s - sp.Matrix([list(v)])).is_zero_matrix
    return x


def block_offsets(name: str) -> list[tuple[str, int, int]]:
    """(kind, rank, first column) of each component of a Niemeier lattice."""
    out, c = [], 0
    for kind, n in GLUE[name][0]:
        out.append((kind, n, c))
        c += n
    return out


class GluedModelNiemeier(GluedModel):
    """GluedModel on the Niemeier lattice `name` (root coordinates, block Cartan form), with the
    left twist `element` (24 x 24, rows = images) fixing the A2(2) plane (ku, kw)."""

    def __init__(self, name: str, ku: sp.Matrix, kw: sp.Matrix, element: sp.Matrix):
        basis, form = niemeier(name)
        self.name, self.element, self.left_form = name, element, form
        assert element * form * element.T == form
        coef = basis * element * form * basis.T * (basis * form * basis.T).inv()
        assert all(x.is_integer for x in coef), "g does not preserve the lattice"
        assert ku * element == ku and kw * element == kw
        self.ku, self.kw = ku, kw
        kb = sp.Matrix.vstack(ku, kw)
        self.gk = kb * form * kb.T
        assert self.gk == sp.Matrix([[4, -2], [-2, 4]])
        self.gn, self.theta = right_lattice()
        self.chi = find_anti_isometry(self.gk, self.gn)
        assert self.chi is not None
        gki = self.gk.inv()
        gens = []
        for i in range(24):
            lam = basis.row(i)
            c = (lam * form * kb.T) * gki
            cd = c * self.gk
            y = sum((cd[j] * self.chi[j] for j in range(2)), sp.zeros(1, 6))
            gens.append(list(lam - c * kb) + list(y))
        for j in range(6):
            gens.append([0] * 24 + list(sp.eye(6).row(j)))
        den = sp.ilcm(*[sp.Rational(x).q for row in gens for x in row])
        h, _, r = _int_row_reduce(
            np.array([[int(x * den) for x in row] for row in gens], dtype=object))
        assert r == 28
        self.coords = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
        self.form = sp.diag(form, -self.gn)
        self.gram = self.coords * self.form * self.coords.T

    def action(self, k: int = 1) -> sp.Matrix:
        return sp.diag(self.element ** k, self.theta ** k)

    def g_cubed_even(self) -> bool:
        m = self.coords * self.action(3) * self.form * self.coords.T
        return all(m[i, i] % 2 == 0 for i in range(m.rows))


def component_roots(kind: str, n: int) -> list[tuple[int, ...]]:
    gq = [[Fraction(int(x)) for x in row] for row in cartan(kind, n).tolist()]
    c = cartan(kind, n)
    return [tuple(int(t) for t in v) for v in short_vectors(gq, 2.5)
            if any(v) and (sp.Matrix([v]) * c * sp.Matrix(v))[0] == 2]


def massless_untwisted_roots(m: GluedModelNiemeier) -> list[tuple[tuple, int]]:
    """(alpha, orbit length d) for every root of the lattice orthogonal to F (cf.
    strings4d.niemeier_e6.massless_untwisted_roots)."""
    out = []
    g, form = m.element, m.left_form
    for kind, n, c0 in block_offsets(m.name):
        for r in component_roots(kind, n):
            v = sp.zeros(1, 24)
            v[0, c0:c0 + n] = sp.Matrix([r])
            if (m.ku * form * v.T)[0] != 0 or (m.kw * form * v.T)[0] != 0:
                continue
            d, x = 1, v * g
            while x != v:
                x, d = x * g, d + 1
            out.append((tuple(v), d))
    return out


def even_orbit_signs_trivial(m: GluedModelNiemeier) -> bool:
    """alpha . g^(d/2) alpha even on every even root orbit: the standard lift needs no sign."""
    g, form = m.element, m.left_form
    return all((sp.Matrix([list(a)]) * g ** (d // 2) * form * sp.Matrix(a))[0] % 2 == 0
               for a, d in massless_untwisted_roots(m) if d % 2 == 0)


def fixed_algebra_dimensions(element, form, ku, kw, blocks, roots) -> dict[int, tuple[int, int]]:
    """Per component (index into `blocks` = [(kind, rank, first column)]): (dimension of the
    w-fixed Cartan directions orthogonal to F, number of orbits of roots orthogonal to F). Their
    sum is the dimension of the invariant gauge algebra of the standard lift when no shift acts
    on the component and the orbit signs are trivial (one invariant vector per orbit).
    roots: [(alpha, orbit length d)] as massless_untwisted_roots returns them."""
    out = {}
    kb = sp.Matrix.vstack(ku, kw)
    for idx, (_, n, c0) in enumerate(blocks):
        w = element[c0:c0 + n, c0:c0 + n]
        perp = (kb[:, c0:c0 + n] * form[c0:c0 + n, c0:c0 + n]).nullspace()
        pb = sp.Matrix.hstack(*perp).T
        fix_dim = len((pb * (w - sp.eye(n))).T.nullspace())
        orbits = sum(sp.Rational(1, d) for a, d in roots if any(a[c0:c0 + n]))
        assert orbits.is_integer
        out[idx] = (fix_dim, int(orbits))
    return out


def hidden_fixed_algebra(m: GluedModelNiemeier) -> dict[int, tuple[int, int]]:
    """fixed_algebra_dimensions for a GluedModelNiemeier (all components)."""
    return fixed_algebra_dimensions(m.element, m.left_form, m.ku, m.kw, block_offsets(m.name),
                                    massless_untwisted_roots(m))
