"""Which N(E6^4) frame-shape elements and shift cosets are really different models.

Author: opus-5.5-high (2026-12-10). Note: notes/niemeier-e6-z6ii.md §3g.

Two results, both exact:

1. *Frame-shape combinations.* The characteristic polynomials of W(E6) that contain only the
   cyclotomic factors Phi_1, Phi_2, Phi_3, Phi_6 combine in exactly 27 multisets of four into the
   6A profile Phi_1^8 Phi_2^4 Phi_3^4 Phi_6^2 (frame shape 1^2 2^2 3^2 6^2). Only two of them leave
   one E6 copy untouched (the identity class, a "visible" E6 with rank-6 gauge group) and have a
   copy whose fixed lattice is the rank-2 A2(2) plane needed by the Z6-II construction: the
   elements IV = (D4, 1, A5xA1, 3A2) and V = (4A1, 1, Phi_3 Phi_6^2, 3A2) of
   strings4d.niemeier_e6.

2. *Shift cosets up to symmetry.* Any w in W(E6)^4 commuting with g (and, on copy 0, fixing the
   A2(2) plane) is an automorphism of the model (Weyl groups act trivially on the glue), so shift
   cosets in one orbit of the centraliser give the same model. For IV and V the 2 + 27 + 80 + 2160
   admissible cosets fall into exactly four orbits, one per order 1, 2, 3, 6. The invariant
   lattice is the visible E6 itself, so the four orbits are the four admissible inner
   automorphisms of the visible E6: E6, SO(10) x U(1), SU(3)^3, SU(3) x SU(2)^2 x U(1)^2.
   Hence every order-6 model of IV is the left-right model of notes §3d (one SM family, FI
   obstruction), and the random-coset robustness checks of §3f are explained.
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache

import numpy as np
import sympy as sp

from strings4d.niemeier_e6 import GluedModelE6, a2_2_plane_in_component, element, simple_reflection
from strings4d.z6ii_chirality import invariant_basis, shift_cosets

PROFILE_6A = Counter({1: 8, 2: 4, 3: 4, 6: 2})


@cache
def weyl_group_e6() -> tuple[np.ndarray, ...]:
    """All 51840 elements of W(E6) as integer matrices (root coordinates, row convention)."""
    gens = [np.array(simple_reflection(i).tolist(), dtype=int) for i in range(6)]
    seen = {np.eye(6, dtype=int).tobytes(): np.eye(6, dtype=int)}
    front = [np.eye(6, dtype=int)]
    while front:
        new = []
        for m in front:
            for s in gens:
                p = m @ s
                k = p.tobytes()
                if k not in seen:
                    seen[k] = p
                    new.append(p)
        front = new
    return tuple(seen.values())


def _profile(w: np.ndarray) -> tuple:
    """Cyclotomic profile {d: multiplicity of Phi_d} from the eigenvalues (orders divide 12)."""
    ev = np.linalg.eigvals(w.astype(float))
    orders = Counter()
    for lam in ev:
        t = (np.angle(lam) / (2 * np.pi)) % 1
        q = sp.Rational(round(t * 360), 360)
        orders[int(q.q)] += 1
    phi = {d: orders[d] // int(sp.totient(d)) for d in orders}
    return tuple(sorted(phi.items()))


@cache
def weyl_profiles() -> dict[tuple, np.ndarray]:
    """{cyclotomic profile: a representative} over W(E6)."""
    out: dict = {}
    for w in weyl_group_e6():
        out.setdefault(_profile(w), w)
    return out


def _fixed_rank_two_has_a2_2(w: np.ndarray) -> bool:
    try:
        a2_2_plane_in_component(sp.diag(sp.Matrix(w.tolist()), sp.eye(18)), 0)
        return True
    except ValueError:
        return False


def frame_shape_combinations() -> list[tuple[tuple, ...]]:
    """Multisets of four W(E6) profiles (only Phi_1,2,3,6) whose product is the 6A profile."""
    names = sorted((p for p in weyl_profiles() if {d for d, _ in p} <= {1, 2, 3, 6}), key=str)
    out = []
    for c in itertools.combinations_with_replacement(names, 4):
        tot: Counter = Counter()
        for p in c:
            tot.update(dict(p))
        if tot == PROFILE_6A:
            out.append(c)
    return out


def visible_candidates() -> list[tuple[tuple, ...]]:
    """Combinations with an identity copy and a copy whose fixed lattice is an A2(2) plane."""
    reps = weyl_profiles()
    ident = ((1, 6),)
    out = []
    for c in frame_shape_combinations():
        if ident not in c:
            continue
        if any(dict(p).get(1, 0) == 2 and _fixed_rank_two_has_a2_2(reps[p]) for p in c):
            out.append(c)
    return out


def centraliser_orbits(name="IV") -> list[tuple[int, int, tuple]]:
    """[(order, orbit size, representative)] of the admissible shift cosets of element `name`
    (or a 24x24 block matrix g, A2(2) plane in copy 0) under the copywise centraliser of g in
    W(E6)^4 (copy 0: also fixing the A2(2) plane)."""
    g = element(name) if isinstance(name, str) else name
    ku, kw = a2_2_plane_in_component(g, 0)
    m = GluedModelE6(ku, kw, g)
    b1, g1 = invariant_basis(m, 1)
    gmat = np.array(g.tolist(), dtype=int)
    k_u = np.array(ku.tolist(), dtype=int)[0, :6]
    k_w = np.array(kw.tolist(), dtype=int)[0, :6]
    weyl = weyl_group_e6()
    gens6 = [np.array(simple_reflection(i).tolist(), dtype=int) for i in range(6)]
    b1n = np.array(b1.tolist(), dtype=object)
    pinv = b1.T * (b1 * b1.T).inv()
    ts: dict = {}
    for c in range(4):
        blk = gmat[6 * c:6 * c + 6, 6 * c:6 * c + 6]
        cen = [w for w in weyl if (w @ blk == blk @ w).all()]
        if c == 0:
            cen = [w for w in cen if (k_u @ w == k_u).all() and (k_w @ w == k_w).all()]
        if len(cen) == len(weyl):
            cen = gens6
        for w in cen:
            cm = np.eye(30, dtype=int).astype(object)
            cm[6 * c:6 * c + 6, 6 * c:6 * c + 6] = w
            if (b1n @ cm == b1n).all():
                continue
            t = b1 * sp.Matrix(cm.tolist()) * pinv
            assert all(x.is_integer for x in t)
            tn = np.array(t.tolist(), dtype=object)
            ts[tn.tobytes()] = tn
    g1n = np.array(g1.tolist(), dtype=object)

    def key(a):
        return tuple(sp.Rational(int(x), 6) % 1 for x in np.array(a, dtype=object) @ g1n)

    cos = shift_cosets(m)
    orbits, done = [], set()
    for k0, a0 in cos.items():
        if k0 in done:
            continue
        orb, front = {k0}, [a0]
        while front:
            new = []
            for a in front:
                for t in ts.values():
                    k2 = key(tuple(np.array(a, dtype=object) @ t))
                    if k2 not in orb:
                        orb.add(k2)
                        new.append(cos[k2])
            front = new
        done |= orb
        o = min(n for n in (1, 2, 3, 6) if all((n * v).is_integer for v in k0))
        orbits.append((o, len(orb), a0))
    return sorted(orbits)
