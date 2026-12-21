"""Front B-38: the Z6 x Z2 model G = <theta> x <theta^3_L> of front-b-34 at the enhanced points
V_W and P* of the Wilson-line ball B^4, read with "families = the 3 fixed points"
(notes/front-b-38.md, R1940-R1959).

Author: opus-5.5-high (2026-12-18). Issue #606.

Only the Narain point changes: front_b31.grams_at(v) moves the right 1/3-plane to span(v, theta v)
(v in B^4). k = theta^3_L fixes v and theta v (checked: `k_fixes_point`), so G acts at the point;
the Bakalov-Kac phase data of front_b34 (the refinements EPS1, EPS3 and the constants of the two
torsions) depend only on the lattice and on the twist, not on the moduli, and are re-validated at
each point by the orbit support test and by integrality of all twelve sectors.

Implementation: `at_point(v)` swaps front_b33.base for the exact engine at v (front_b31.orbifold_at)
and clears the caches of front_b33 / front_b34, so every function of front_b34 (seeds, orbits,
cyclic engines <theta k>, <theta^2 k>, sector projections) runs at v unchanged.
"""

from __future__ import annotations

import contextlib
import functools
from collections import Counter
from fractions import Fraction as Fr
from functools import cache

import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b28 as b28
from strings4d import front_b30 as b30
from strings4d import front_b31 as b31
from strings4d import front_b33 as b33
from strings4d import front_b34 as b34

HALF = Fr(1, 2)
POINTS = {"W_R": None, "V_W": b30.V_W, "P*": b28.V_PSTAR}
_ORIG_BASE = b33.base


def _clear_caches() -> None:
    for mod in (b33, b34):
        for obj in vars(mod).values():
            if isinstance(obj, functools._lru_cache_wrapper):
                obj.cache_clear()


@contextlib.contextmanager
def at_point(v):
    """Run front_b33 / front_b34 at the point v of B^4 (None = the base point W_R)."""
    o = b31.orbifold_at(v) if v is not None else _ORIG_BASE()
    _clear_caches()
    b33.base = cache(lambda: o)
    try:
        yield o
    finally:
        b33.base = _ORIG_BASE
        _clear_caches()


def k_fixes_point(v) -> bool:
    """k = theta^3_L fixes v and theta v, hence the right 1/3-plane R = span(v, theta v); it is
    left-only, so it also fixes W_R: G acts on the Narain point."""
    b = b31._base()
    co = b["m"].coords
    k = b33.kmat()
    pinv = co.T * (co * co.T).inv()
    x = sp.Matrix([list(v)]) * b["MR"]
    ok = True
    for y in (x, x * b["theta"]):
        c = y * pinv
        assert c * co == y
        ok &= (c * k - c).is_zero_matrix
    return bool(ok)


@cache
def point_data(name: str, torsion: str = "+") -> dict:
    """Everything at one point for one torsion: the support/closure checks of the two orbits, the
    twelve-sector spectrum (raises if a multiplicity is not a non-negative integer) and the
    vectors of every sector."""
    v = POINTS[name]
    j1, j3 = b34.TORSIONS[torsion]
    with at_point(v):
        sup1 = b34.orbit_support(1, b34.EPS1)
        sup3 = b34.orbit_support(3, b34.EPS3)
        spec = b34.spectrum(b34.EPS1, b34.ROOTS[j1], b34.EPS3, b34.ROOTS[j3])
    return {"support1": sup1, "support3": sup3, "spec": spec}


def vectors(spec: dict) -> dict:
    """{sector name: Counter(charge -> number of massless vectors)} (right state r = (1, 0, 0,
    0))."""
    out = {}
    for g, st in spec.items():
        c = Counter()
        for (ch, r, _), n in st.items():
            if r[0] == 1 and not any(r[1:]):
                c[ch] += n
        if c:
            out[b34.element_name(g)] = c
    return out


def gauge_roots(spec: dict) -> list:
    """Charged gauge bosons (non-zero U(1)^6 charge) of all sectors, with multiplicity."""
    out = []
    for c in vectors(spec).values():
        for ch, n in c.items():
            if any(ch):
                out += [ch] * n
    return out


def census(spec: dict) -> dict:
    return {b34.element_name(g): v for g, v in b34.chirality_table(spec).items()}


def u1_anomaly(name: str, torsion: str = "+") -> dict:
    """U(1)^6 anomalies (front_b34.u1_anomaly; the form gram_l - gram_r is moduli-independent)."""
    return b34.u1_anomaly(point_data(name, torsion)["spec"])


# ================================================================ multiplets at the points


def charged_weights(spec: dict) -> frozenset:
    """I-weights of all charged massless vectors of G (untwisted and k-twisted)."""
    return frozenset(gauge_roots(spec))


def fermion_charges(spec: dict, g, hel: Fr) -> Counter:
    out = Counter()
    for (ch, r, _), n in spec[g].items():
        if r[0] == hel:
            out[ch] += n
    return out


def _add(*vs):
    return tuple(sum(x) for x in zip(*vs, strict=True))


def patterns(charges, weights) -> dict:
    """Necessary weight patterns in a set of I-charges for root I-weights `weights`: su(2) pairs
    (q, q + r), unit triangles (q, q + a, q + a + b with a, b, a + b roots) and (3,2) patterns (a
    unit triangle all of whose points are shifted into the set by a root r that is not an edge),
    as in front_b28.quark_doublet_patterns (R1473/R1481). Absence excludes the representation."""
    st = set(charges)
    w = set(weights) - {(0,) * 6}
    pairs = {frozenset((q, _add(q, r))) for q in st for r in w if _add(q, r) in st}
    tris = {frozenset((q, _add(q, a), _add(q, a, b))) for q in st for a in w
            if _add(q, a) in st for b in w if _add(a, b) in w and _add(q, a, b) in st}
    n32 = 0
    for t in tris:
        tl = list(t)
        edges = {tuple(x - y for x, y in zip(p, q, strict=True)) for p in tl for q in tl}
        n32 += sum(1 for r in w if r not in edges and all(_add(p, r) in st for p in tl))
    return {"pairs": len(pairs), "triangles": len(tris), "quark_doublets": n32}


def sixth_and_third(spec: dict) -> dict:
    """The 1/6 (theta, theta k) and 1/3 (theta^2, theta^2 k) charges, left-handed = helicity -1/2
    (a helicity +1/2 state of a 1/3 sector is listed as itself; its CPT conjugate, of charge -q,
    is a left-handed state of the conjugate sector)."""
    lh, rh = -HALF, HALF
    th, thk = fermion_charges(spec, (1, 0), lh), fermion_charges(spec, (1, 1), lh)
    out = {"theta": th, "theta k": thk, "sixth": th + thk}
    for g, nm in (((2, 0), "theta2"), ((2, 1), "theta2 k")):
        out[nm + " L"] = fermion_charges(spec, g, lh)
        out[nm + " R"] = fermion_charges(spec, g, rh)
    return out


def multiplet_report(name: str, torsion: str = "+") -> dict:
    """Pattern tests of every 1/6 and 1/3 charge set with all charged vectors of the point."""
    spec = point_data(name, torsion)["spec"]
    w = charged_weights(spec)
    return {k: {"charges": len(v), "mult": sorted(set(v.values())), **patterns(v, w)}
            for k, v in sixth_and_third(spec).items()}


def yukawa(name: str, torsion: str = "+") -> dict:
    """R1746's Q u^c H channels (front_b34.yukawa_channels) at the point."""
    return b34.yukawa_channels(point_data(name, torsion)["spec"])


def third_left(spec: dict) -> Counter:
    """All left-handed (helicity -1/2) states of the four 1/3 sectors theta^2, theta^4, theta^2 k,
    theta^4 k: every Weyl fermion of the 1/3 sector pair once, as a left-handed field."""
    out = Counter()
    for g in ((2, 0), (4, 0), (2, 1), (4, 1)):
        out += fermion_charges(spec, g, -HALF)
    return out


def untwisted_root_phases(spec: dict) -> dict:
    """Helicity -1/2 untwisted fermions of zero I-charge with pL^2/2 = 1, by the phase r.v of the
    right-moving label (as front_b31.untwisted_zero_charge_fermions)."""
    out = Counter()
    for (ch, r, pl2), n in spec[(0, 0)].items():
        if r[0] == -HALF and not any(ch) and pl2 == 1:
            out[sum(x * y for x, y in zip(r, fa.Z6II_V, strict=True)) % 1] += n
    return dict(out)


def w_invariant_yukawa(spec: dict) -> dict:
    """At V_W: the su(3)_W triangles of the 1/6 sectors and, for each Yukawa triple of R1746
    (front_b33.right_twist_triples), the number of (triangle T, u^c) such that the whole triangle
    couples (every q in T has a scalar H of charge -(q + u^c)): a necessary condition for an
    su(3)_W-invariant Q u^c H with Q in a triplet."""
    w = charged_weights(spec)
    by_left = {(j, (j + 3 * kk) % 6): (j, kk) for j, kk in b33.ELEMENTS}
    out = {}
    for a1, a2, a3 in b33.right_twist_triples():
        g1, g2, g3 = by_left[(1, a1)], by_left[(2, a2)], by_left[(3, a3)]
        q1 = set(fermion_charges(spec, g1, -HALF))
        q2 = set(fermion_charges(spec, g2, -HALF))
        h = {ch for (ch, r, _), _n in spec[g3].items() if r[0] == 0}
        tris = {frozenset((q, _add(q, a), _add(q, a, b))) for q in q1 for a in w
                if _add(q, a) in q1 for b in w if _add(a, b) in w and _add(q, a, b) in q1}
        full = sum(1 for t in tris for u in q2
                   if all(tuple(-x - y for x, y in zip(q, u, strict=True)) in h for q in t))
        out[tuple(b34.element_name(g) for g in (g1, g2, g3))] = {"triangles": len(tris),
                                                                "full_couplings": full}
    return out
