"""Frozen radii in Z6-II heterotic orbifolds (D = 4 rigidity): opus-5.5-high, 2026-12-14.

An orbifold by g = (g_L, g_R) of a Narain lattice keeps the untwisted moduli d X_L^a dbar X_R^i
that are g-invariant: in a frame where g_L acts on a g-stable Cartan, their real number is the sum
over eigenvalues lambda of m_L(lambda) m_R(conj lambda) (Narain, Sarmadi and Vafa 1987). The count
depends on the frame: an inner rotation is conjugate to a shift, and then the same moduli appear as
commuting combinations of charged currents J^alpha dbar X^i (Astra's A8^3: shift frame for the
spectrum, 20 moduli in the rotating frame). For N = 1 Z6-II the right twist has eigenvalues exp(2
pi i v), v = (1/6, 1/3, -1/2): every nontrivial sixth root of unity. So the untwisted sector has no
candidate modulus J dbar X at all iff g_L acts trivially on the whole left current algebra (no
rotation and a central or zero shift). That is the sufficient condition for frozen radii checked
here.

`e6_rigid_lattice` realises g_R as the Weyl element of class A5 x A1 of E6 on the right part of
Gamma_{6,6}(E6) = (E6 + E6(-1)) glued along the diagonal of Z3. See notes/d4-rigidity.md.
"""

from __future__ import annotations

from collections import Counter
from itertools import product

import sympy as sp

from strings4d.niemeier_e6 import E6_CARTAN, OMEGA1, weyl_class

Z6II_RIGHT = (sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(-1, 2))


def eigen_orders(v) -> Counter:
    """Real multiplicities of the eigenvalues exp(+-2 pi i v_j) of a twist, keyed by the
    eigenvalue as a reduced fraction of a turn in [0, 1)."""
    out: Counter = Counter()
    for x in v:
        out[x % 1] += 1
        out[(-x) % 1] += 1
    return out


def untwisted_moduli(left: Counter, right: Counter) -> int:
    """Real number of g-invariant left x right moduli: sum m_L(lambda) m_R(conj lambda), where the
    complex multiplicities are the real ones of `eigen_orders`."""
    return sum(n * right.get((-k) % 1, 0) for k, n in left.items())


def charpoly_orders(m: sp.Matrix) -> Counter:
    """Eigenvalue multiplicities of an integral matrix of finite order, as fractions of a turn."""
    x = sp.symbols("x")
    out: Counter = Counter()
    for r, n in sp.roots(sp.Poly((x * sp.eye(m.rows) - m.T).det(), x)).items():
        out[sp.nsimplify(sp.arg(r) / (2 * sp.pi)) % 1] += n
    return out


def e6_rigid_lattice() -> dict:
    """Checks for g = (1 on E6 + E8 + E8, w_{A5xA1} on E6(-1)) on Gamma_{6,6}(E6) + E8 + E8."""
    w = weyl_class("A5xA1")
    c = E6_CARTAN
    om = OMEGA1
    order = next(k for k in range(1, 13) if w**k == sp.eye(6))
    trivial_on_glue = all(x.is_integer for x in om * w - om)
    # level matching (Vafa): N p^2/2 in Z on I* = E6*, and p.g^{N/2} p in Z on Gamma for N even
    lm1 = (order * (om * c * om.T)[0] / 2) % 1 == 0
    w3 = w ** (order // 2)
    lm2 = True
    for k in range(3):
        for b in product(range(-1, 2), repeat=6):
            pr = sp.Matrix([b]) + k * om
            pl = k * om
            lm2 &= ((pl * c * pl.T)[0] - (pr * w3 * c * pr.T)[0]) % 1 == 0
    det = (sp.eye(6) - w).det()
    return {
        "order": order,
        "fixed": len((w - sp.eye(6)).T.nullspace()),
        "eigen": charpoly_orders(w),
        "trivial_on_glue": trivial_on_glue,
        "level_matching": lm1 and lm2,
        "fixed_point_degeneracy": sp.sqrt(det / 3),
    }
