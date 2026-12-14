"""N(E6^4) elements that swap two E6 copies (non-Weyl automorphisms): level-2 visible groups.

Author: opus-5.5-high (2026-12-10). Note: notes/niemeier-e6-z6ii.md §3i.

The tetracode {(a, b, a+b, a+2b)} over F3 has monomial automorphisms that fix copy 0, swap
copies 2 and 3 and act by the sign -1 on copy 1 (e.g. permutation (0,1,3,2), signs
(1,2,1,1)). On N(E6^4) the sign is the diagram automorphism D of E6 (27 <-> 27bar), so

    g = ( w0 | D w1 | x2 -> slot 3 by P, x3 -> slot 2 by 1 ),      w0, w1, P in W(E6),

is an automorphism of N(E6^4) (checked: it maps the Niemeier basis into the lattice). The swapped
pair has characteristic polynomial charpoly_P(x^2); with P in the class Phi1^2 Phi3^2 it gives
Phi1^2 Phi2^2 Phi3^2 Phi6^2, and the frame shape 1^2 2^2 3^2 6^2 of 6A needs
profile(w0) + profile(D w1) = Phi1^6 Phi2^2 Phi3^2. Exactly two choices exist (no outer element
has profile Phi2^2 Phi3^2, so no copy stays untouched):

    S1: w0 in Phi1^4 Phi3 (A2 class), D w1 in Phi1^2 Phi2^2 Phi3,
    S2: w0 in Phi1^2 Phi3^2,           D w1 in Phi1^4 Phi2^2 (D itself is in this class).

The A2(2) plane is the diagonal of the P-fixed A2 in copies 2 + 3. The invariant lattice I has
rank 6 and lies in copies 0 + 1, so the twisted-picture charges see the whole visible Cartan.
Massless untwisted vectors come from root orbits of length d with d (alpha . h) integer; in copy
1 the D-orbits of length 2 give the short roots of F4 (norm 1 in I), so subgroups of F4 built
from short roots have level 2.

Chirality conventions (fixed by anomaly cancellation, see `virtual_character`): the virtual
character chi_L - chi_Lbar on I-charges is 2 un(q) + sum_{k=1,2} (tw_k(q) - tw_k(-q)) + 2 tw_3(q)
with un, tw_k from strings4d.z6ii_anomaly.
"""

from __future__ import annotations

from collections import Counter
from functools import cache

import numpy as np
import sympy as sp

from strings4d.leech_plane import nsv_degeneracy
from strings4d.lie_weights import _kind, weights_cartan
from strings4d.niemeier_e6 import (
    E6_CARTAN,
    GluedModelE6,
    cyclotomic_profile,
    even_orbit_signs_trivial,
    massless_untwisted_roots,
    niemeier_e6_basis,
    roots_e6,
)
from strings4d.niemeier_e6_orbits import _profile, weyl_group_e6
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_chirality import invariant_basis

PROFILE_6A = {1: 8, 2: 4, 3: 4, 6: 2}


def diagram_automorphism() -> np.ndarray:
    """D on root coordinates (Bourbaki 1<->6, 3<->5; 2, 4 fixed), row convention."""
    d = np.zeros((6, 6), dtype=int)
    for i, j in enumerate((5, 1, 4, 3, 2, 0)):
        d[i, j] = 1
    return d


@cache
def _reps():
    inner: dict = {}
    outer: dict = {}
    dm = diagram_automorphism()
    for w in weyl_group_e6():
        inner.setdefault(_profile(w), w)
        outer.setdefault(_profile(dm @ w), dm @ w)
    return inner, outer


def outer_profiles() -> list[dict]:
    return [dict(p) for p in _reps()[1]]


@cache
def swap_element(name: str = "S2"):
    """(g, ku, kw) for S1 or S2 (module docstring)."""
    inner, outer = _reps()
    p0, p1 = {"S1": (((1, 4), (3, 1)), ((1, 2), (2, 2), (3, 1))),
              "S2": (((1, 2), (3, 2)), ((1, 4), (2, 2)))}[name]
    w0, w1, p = inner[p0], outer[p1], inner[((1, 2), (3, 2))]
    g = np.zeros((24, 24), dtype=int)
    g[0:6, 0:6] = w0
    g[6:12, 6:12] = w1
    g[12:18, 18:24] = p
    g[18:24, 12:18] = np.eye(6, dtype=int)
    cart = np.array(E6_CARTAN.tolist(), dtype=int)
    fixed = [np.array(r) for r in roots_e6() if (np.array(r) @ p == np.array(r)).all()]
    r1 = fixed[0]
    r2 = next(r for r in fixed if int(r @ cart @ r1) == -1)
    ku = sp.Matrix([[0] * 12 + list(r1) + list(r1)])
    kw = sp.Matrix([[0] * 12 + list(r2) + list(r2)])
    return sp.Matrix(g.tolist()), ku, kw


def swap_model(name: str = "S2") -> GluedModelE6:
    g, ku, kw = swap_element(name)
    return GluedModelE6(ku, kw, g)


def is_lattice_automorphism(g: sp.Matrix) -> bool:
    b = niemeier_e6_basis()
    return all(x.is_integer for x in b * g * b.inv())


def consistency(m) -> tuple:
    return (cyclotomic_profile(m.element), m.g_cubed_even(),
            [m.spin_quantised(k) for k in (1, 2, 3)], [nsv_degeneracy(m, k) for k in (1, 2, 3)],
            even_orbit_signs_trivial(m))


def visible_roots(m, a) -> list[tuple]:
    """I-charges (dual coordinates) of the charged massless untwisted vectors for shift coset a."""
    b1, _ = invariant_basis(m, 1)
    h = sp.Matrix([a]) * b1 / 6
    out = set()
    for r, d in massless_untwisted_roots(m):
        al = sp.Matrix([list(r) + [0] * 6])
        if (d * (h * m.form * al.T)[0]).is_integer:
            q = tuple(b1 * m.form * al.T)
            if any(q):
                out.add(q)
    return sorted(out)


def simple_system(m, roots: list[tuple]) -> tuple[list[tuple], list[list]]:
    """(simple roots, Cartan matrix) of a root system given by I-charges."""
    _, g1 = invariant_basis(m, 1)
    gi = g1.inv()

    def ip(x, y):
        return (sp.Matrix([x]) * gi * sp.Matrix([y]).T)[0]

    f = sp.Matrix([[sp.Rational(1, 7 ** k + 3) for k in range(len(roots[0]))]])
    pos = [r for r in roots if (sp.Matrix([r]) * f.T)[0] > 0]
    ps = set(pos)
    simple = [r for r in pos
              if not any(tuple(x - y for x, y in zip(r, s, strict=True)) in ps
                         for s in pos if s != r)]
    cart = [[2 * ip(x, y) / ip(y, y) for y in simple] for x in simple]
    return simple, cart


def virtual_character(m, a) -> Counter:
    """{I-charge q: chi_L(q) - chi_Lbar(q)} of the massless chiral spectrum (all sectors)."""
    roots = massless_untwisted_roots(m)
    tw = twisted_net(m, a)
    un = untwisted_net(m, a, roots)
    virt: Counter = Counter()

    def neg(q):
        return tuple(-x for x in q)

    for q, n in un.items():
        virt[q] += 2 * n
    for k in (1, 2):
        for q, n in tw[k].items():
            virt[q] += n
            virt[neg(q)] -= n
    for q, n in tw[3].items():
        virt[q] += 2 * n
    return Counter({q: round(v) for q, v in virt.items() if abs(v) > 1e-6})


def su3_pairs(cart) -> list[tuple[int, int]]:
    """Index pairs of the A2 components of a Cartan matrix (G2 components skipped)."""
    n = len(cart)
    g2 = {i for i in range(n) for j in range(n) if cart[i][j] == -3 or cart[j][i] == -3}
    pairs, used = [], set()
    for i in range(n):
        if i in g2 or i in used:
            continue
        nb = [j for j in range(n) if cart[i][j] == -1]
        if len(nb) == 1 and [k for k in range(n) if cart[nb[0]][k] == -1] == [i]:
            pairs.append((i, nb[0]))
            used |= {i, nb[0]}
    return pairs


def su3_decomposition(m, virt: Counter, simple, pairs) -> Counter:
    """Virtual character restricted to the SU(3) factors `pairs`, decomposed into irreps
    {(labels per factor): net number of left-handed multiplets} (other factors as flavour)."""
    _, g1 = invariant_basis(m, 1)
    gi = g1.inv()

    def label(q, s):
        x = 2 * (sp.Matrix([q]) * gi * sp.Matrix([s]).T)[0] / (
            sp.Matrix([s]) * gi * sp.Matrix([s]).T)[0]
        assert x.is_integer
        return int(x)

    v: Counter = Counter()
    for q, n in virt.items():
        v[tuple(tuple(label(q, simple[i]) for i in pr) for pr in pairs)] += n
    v = Counter({k: x for k, x in v.items() if x})
    out: Counter = Counter()

    def height(lab):
        return sum(3 * f[0] + 3 * f[1] for f in lab)

    while v:
        k = max(v, key=lambda kk: (height(kk), str(kk)))
        assert all(x >= 0 for f in k for x in f), k
        n0 = v[k]
        out[k] += n0
        prod = [((), 1)]
        for f in range(len(pairs)):
            prod = [(w + (wf,), c * cf) for w, c in prod
                    for wf, cf in weights_cartan(_kind(2), k[f])]
        for w, c in prod:
            v[w] -= n0 * c
            if v[w] == 0:
                del v[w]
    return out


def anomalous_direction(m, a) -> sp.Matrix:
    """x_A on the visible Cartan (row, 24 left coordinates): Tr over the chiral spectrum of the
    I-charges, mapped back to E6^4 coordinates."""
    b1, g1 = invariant_basis(m, 1)
    tot = sp.zeros(1, g1.rows)
    for q, n in virtual_character(m, a).items():
        tot += n * sp.Matrix([q])
    return (g1.inv() * tot.T).T * b1[:, :24]


@cache
def cycle_element():
    """(g, ku, kw) of the 3-cycle element C3: tetracode automorphism with permutation
    (0, 2, 3, 1) and signs (2, 2, 1, 1): copy 0 by D (F4, A2(2) plane = (a1 + a6, a3 + a5)),
    copy 1 -> slot 2 by D, copy 2 -> slot 3 and copy 3 -> slot 1 by the identity. The cycle
    product is D, so the cycle block has charpoly (x^3 - 1)^4 (x^3 + 1)^2 and the diagonal of the
    three copies carries F4 at level 3. Inner-class choices for copy 0 (2A1) fail g^3 even:
    x . s_b s_c x = x^2 - (x.b)^2 - (x.c)^2 is odd for some x in E6."""
    dm = diagram_automorphism()
    g = np.zeros((24, 24), dtype=int)
    g[0:6, 0:6] = dm
    g[6:12, 12:18] = dm
    g[12:18, 18:24] = np.eye(6, dtype=int)
    g[18:24, 6:12] = np.eye(6, dtype=int)
    ku = sp.Matrix([[1, 0, 0, 0, 0, 1] + [0] * 18])
    kw = sp.Matrix([[0, 0, 1, 0, 1, 0] + [0] * 18])
    return sp.Matrix(g.tolist()), ku, kw
