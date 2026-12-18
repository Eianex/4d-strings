"""Front B-45: the full symmetry of the four planes inside Co_0, through the complex Leech lattice.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-45.md (R2200-R2207). Issue #606.
Continues front-b-43 (R2080-R2087), where only K <-> L2 had been found inside Co_0 (monomial
subgroup) for the Leech model.

1. The centraliser (R2200, R2201). C = C_{Co_0}(w) of the 6A element w (cycle shape 1^2 2^2 3^2 6^2)
   has order 41472 = 2^9 3^4 (PARI qfauto with the extra form x . w y; the three generators are
   stored in front_b45_leech.json and the closure is recomputed here). Only <w> acts trivially on
   S = Lambda^w, and C induces all of S_4 on the four planes {K, L1, L2, L3}: the stabiliser of the
   frame has 13824 elements (576 per permutation).
2. The complex Leech lattice (R2202). C contains exactly four fixed-point-free elements of order 3
   (trace -12) fixing every plane; for such an omega, C cap C(omega) has order 20736 and still gives
   all of S_4. So w lies in C_{Co_0}(omega) = 6.Suz, the automorphism group of the complex Leech
   lattice (Lambda as a Z[omega]-lattice of rank 12): the four planes are four Z[omega]-lines and
   the S_4 is Z[omega]-linear. Explicit generators t (an involution, K <-> L1), f (order 4,
   K -> L1 -> L2 -> L3 -> K) and s (order 3, L1 -> L2 -> L3), all commuting with w and omega.
3. The full string (R2203, R2204). Every element of C sending K to a plane P extends, with a
   rotation rho of the right lattice commuting with the Z6-II twist (18 of the 216 such rho), to an
   isomorphism of the whole even unimodular lattice Gamma_K -> Gamma_P commuting with g = (w,
   Z6-II). The stabiliser of K permutes the 8 chiral shift cosets as the 48 symmetries of a cube
   (S_3 on the three lines, independent sign flips), transitively.
"""

from __future__ import annotations

import json
from functools import cache
from pathlib import Path

import numpy as np
import sympy as sp

DATA_FILE = Path(__file__).with_name("front_b45_leech.json")
EIGHT = 8          # Leech matrices are stored as 8 sigma in the scaled coordinates (form I/8)


# ================================================================ data and basic checks


@cache
def data() -> dict:
    raw = json.loads(DATA_FILE.read_text())
    out = {}
    for k, v in raw.items():
        if k == "right_centraliser_generators":
            out[k] = [np.array(m, dtype=np.int64) for m in v]
        elif k == "rho":
            out[k] = {n: np.array(m, dtype=np.int64) for n, m in v.items()}
        elif k == "centraliser_generators":
            out[k] = [np.array(m, dtype=np.int64) for m in v]
        else:
            out[k] = np.array(v, dtype=np.int64)
    return out


@cache
def leech_frame():
    """(basis B, w as 8 x permutation matrix, four plane bases 2 x 24) of the Leech model."""
    from strings4d import front_b12 as f12
    from strings4d import front_b43 as fb
    from strings4d.leech import ELEMENT_6A, _perm_matrix, leech_basis
    b = np.array(leech_basis().tolist(), dtype=np.int64)
    w = EIGHT * np.array(_perm_matrix(ELEMENT_6A).tolist(), dtype=np.int64)
    pl = [np.array(p.tolist(), dtype=object) for p in fb.planes(f12.leech_model(f12.CHIRAL))]
    return b, w, pl


def mul(a, b):
    """Product of two 8-scaled matrices."""
    return (a @ b) // EIGHT


def order(g) -> int:
    one = EIGHT * np.eye(len(g), dtype=np.int64)
    x, k = g, 1
    while not (x == one).all():
        x, k = mul(x, g), k + 1
    return k


def in_co0(g) -> bool:
    """g / 8 is orthogonal and maps the Leech lattice to itself (B g B^-1 integral)."""
    b, _, _ = leech_frame()
    if not (g @ g.T == EIGHT * EIGHT * np.eye(24, dtype=np.int64)).all():
        return False
    m = sp.Matrix(b.tolist()) * sp.Matrix(g.tolist()) / EIGHT * sp.Matrix(b.tolist()).inv()
    return all(x.is_integer for x in m)


def commutes(a, b) -> bool:
    return (a @ b == b @ a).all()


def is_fixed_point_free_order_3(g) -> bool:
    """g^3 = 1 and trace -12: the eigenvalue 1 has multiplicity a, omega and omega-bar b each, with
    a + 2b = 24 and a - b = -12, so a = 0 (the 3A class whose centraliser is 6.Suz)."""
    return order(g) == 3 and int(np.trace(g)) == -12 * EIGHT


def plane_perm(g, planes=None) -> tuple:
    """Image index of each plane (None if the image is not one of the four planes)."""
    pl = leech_frame()[2] if planes is None else planes
    out = []
    for p in pl:
        q = (p @ g) / EIGHT
        out.append(next((j for j, r in enumerate(pl)
                         if sp.Matrix(np.vstack([q, r]).tolist()).rank() == 2), None))
    return tuple(out)


def plane_perm_float(g, planes) -> tuple:
    pf = [np.array(p, dtype=float) for p in planes]
    out = []
    for p in pf:
        q = p @ g / EIGHT
        out.append(next((j for j, r in enumerate(pf)
                         if np.linalg.matrix_rank(np.vstack([q, r]), tol=1e-6) == 2), None))
    return tuple(out)


def perm_closure(perms: list[tuple]) -> set[tuple]:
    """The permutation group generated by `perms` (images p[i] of i)."""
    one = tuple(range(len(perms[0])))
    grp, frontier = {one}, [one]
    while frontier:
        new = []
        for a in frontier:
            for p in perms:
                c = tuple(p[a[i]] for i in range(len(a)))
                if c not in grp:
                    grp.add(c)
                    new.append(c)
        frontier = new
    return grp


# ================================================================ 1-2. the centraliser in Co_0


def centraliser_elements() -> list:
    """Closure of the three stored generators of C_{Co_0}(w) (8-scaled, ambient coordinates)."""
    gens = data()["centraliser_generators"]
    one = EIGHT * np.eye(24, dtype=np.int64)
    grp = {one.tobytes(): one}
    frontier = [one]
    while frontier:
        new = []
        for g in frontier:
            for x in gens:
                y = mul(g, x)
                k = y.tobytes()
                if k not in grp:
                    grp[k] = y
                    new.append(y)
        frontier = new
    return list(grp.values())


def centraliser_summary() -> dict:
    """Order of C, the kernel on S, the plane permutations, the fixed-point-free omegas and the
    permutations realised inside C(omega)."""
    from collections import Counter
    _, w, pl = leech_frame()
    els = centraliser_elements()
    perms = [plane_perm_float(g, pl) for g in els]
    frame = Counter(p for p in perms if None not in p)
    one = EIGHT * np.eye(24, dtype=np.int64)
    omegas = [g for g, p in zip(els, perms, strict=True)
              if p == (0, 1, 2, 3) and int(np.trace(g)) == -12 * EIGHT
              and (mul(mul(g, g), g) == one).all()]
    om = data()["omega"]
    c_om = [p for g, p in zip(els, perms, strict=True) if commutes(g, om)]
    return {"order": len(els), "all_commute_with_w": all(commutes(g, w) for g in els),
            "w_in_C": any((g == w).all() for g in els),
            "frame_stabiliser": sum(frame.values()), "permutations": len(frame),
            "per_permutation": set(frame.values()), "omegas": len(omegas),
            "omega_stored_is_one": any((g == om).all() for g in omegas),
            "C_omega_order": len(c_om),
            "C_omega_permutations": len({p for p in c_om if None not in p})}


def fixed_kernel_order() -> int:
    """Number of elements of C acting trivially on S (= on the four planes pointwise)."""
    _, _, pl = leech_frame()
    pf = [np.array(p, dtype=np.int64) for p in pl]
    return sum(all(((p @ g) == EIGHT * p).all() for p in pf) for g in centraliser_elements())


def generator_report() -> dict:
    """For the stored omega, t, f, s, u, e: in Co_0, commute with w and omega, order, plane
    permutation; and the group generated by the plane permutations of t, f, s."""
    d = data()
    _, w, _ = leech_frame()
    om = d["omega"]
    out = {"omega": (in_co0(om), commutes(om, w), is_fixed_point_free_order_3(om),
                     plane_perm(om))}
    for n in ("t", "f", "s", "u", "e"):
        g = d[n]
        out[n] = (in_co0(g), commutes(g, w), commutes(g, om), order(g), plane_perm(g))
    out["S4"] = len(perm_closure([out[n][4] for n in ("t", "f", "s")]))
    return out


# ================================================================ 3. the full string


@cache
def leech_plane_models() -> dict:
    """The Leech model rebuilt with K (0) and L1 (1) as spacetime plane (front_b43.plane_model)."""
    from strings4d import front_b12 as f12
    from strings4d import front_b43 as fb
    m = f12.leech_model(f12.CHIRAL)
    return {j: fb.plane_model(m, j) for j in (0, 1)}


def right_centraliser() -> list[sp.Matrix]:
    """The 216 isometries of the right lattice A2 + D4 commuting with the Z6-II twist theta
    (closure of the stored PARI qfauto generators for the forms G and G theta^T; rows = images)."""
    from strings4d.leech_plane import right_lattice
    gn, th = right_lattice()
    gens = [sp.Matrix(r.tolist()) for r in data()["right_centraliser_generators"]]
    grp = {tuple(sp.eye(6)): sp.eye(6)}
    frontier = [sp.eye(6)]
    while frontier:
        new = []
        for g in frontier:
            for x in gens:
                y = g * x
                if tuple(y) not in grp:
                    grp[tuple(y)] = y
                    new.append(y)
        frontier = new
    assert all(r * gn * r.T == gn and r * th == th * r for r in grp.values())
    return list(grp.values())


def string_map(sigma, rho) -> sp.Matrix:
    return sp.diag(sp.Matrix(sigma.tolist()) / EIGHT, sp.Matrix(rho.tolist()))


def lifts(sigma, rho, src, dst) -> bool:
    """sigma + rho maps Gamma_src into Gamma_dst (hence onto: both are unimodular) and commutes
    with g = (w, theta)."""
    mm = string_map(sigma, rho)
    x = src.coords * mm * dst.form * dst.coords.T
    return (all(v.is_integer for v in x)
            and src.action(1) * mm == mm * dst.action(1))


@cache
def chiral_cosets(j: int) -> tuple:
    """(keys, shift vectors h in ambient coordinates, basis of I) of the 8 chiral cosets of plane
    model j."""
    from strings4d import front_b25 as f25
    from strings4d import z6ii_chirality as zc
    pm = leech_plane_models()[j]
    b1, _ = zc.invariant_basis(pm, 1)
    cs = f25.chiral_shifts(pm)
    keys = tuple(sorted(cs))
    return keys, tuple(sp.Matrix([cs[k]]) * b1 / 6 for k in keys), b1


def coset_image(sigma, rho, src: int, dst: int) -> tuple:
    """Index (in chiral_cosets(dst)) of the image of each chiral coset of src under sigma + rho;
    None if the image is not a chiral coset."""
    pm = leech_plane_models()[dst]
    mm = string_map(sigma, rho)
    _, hs_src, _ = chiral_cosets(src)
    _, hs_dst, b1 = chiral_cosets(dst)
    out = []
    for h in hs_src:
        hp = h * mm
        out.append(next((i for i, hd in enumerate(hs_dst)
                         if all(v.is_integer for v in (hp - hd) * pm.form * b1.T)), None))
    return tuple(out)


def coset_signs() -> list[tuple]:
    """For each chiral coset of the K model: its class on each family line, read from h . u for
    the two basis vectors u of the line (mod 1). Two cosets are cube-adjacent iff they differ on
    exactly one line."""
    _, _, pl = leech_frame()
    pm = leech_plane_models()[0]
    _, hs, _ = chiral_cosets(0)
    f = pm.form[:24, :24]
    out = []
    for h in hs:
        left = h[:, :24]
        out.append(tuple(tuple(v % 1 for v in left * f * sp.Matrix(pl[i].tolist()).T)
                         for i in (1, 2, 3)))
    return out


def k_stabiliser_on_cosets() -> dict:
    """The stored K-fixing generators s, u, e (with their right rotations) as permutations of the
    8 chiral cosets of the K model: group order, transitivity, and whether it preserves the cube
    (Hamming adjacency of the line classes)."""
    d = data()
    src = leech_plane_models()[0]
    perms, ok = [], True
    for n in ("s", "u", "e"):
        ok &= lifts(d[n], d["rho"][n], src, src)
        perms.append(coset_image(d[n], d["rho"][n], 0, 0))
    grp = perm_closure(perms)
    signs = coset_signs()

    def dist(a, b):
        return sum(x != y for x, y in zip(signs[a], signs[b], strict=True))

    cube = all(dist(p[a], p[b]) == dist(a, b) for p in grp for a in range(8) for b in range(8))
    nonzero = all(all(any(v) for v in s) for s in signs)
    orbit = {p[0] for p in grp}
    return {"lift": ok, "order": len(grp), "transitive": len(orbit) == 8, "cube": cube,
            "all_lines_nonzero": nonzero, "distinct_signs": len(set(signs))}


def vacuum_line_symmetry() -> dict:
    """Pairs (plane permutation, coset permutation) generated by s, u, e; for every chiral coset,
    the line permutations of the elements that fix it (exact symmetries of that vacuum)."""
    d = data()
    gens = [(plane_perm(d[n]), coset_image(d[n], d["rho"][n], 0, 0)) for n in ("s", "u", "e")]
    one = (tuple(range(4)), tuple(range(8)))
    grp, frontier = {one}, [one]
    while frontier:
        new = []
        for a in frontier:
            for g in gens:
                c = (tuple(g[0][a[0][i]] for i in range(4)), tuple(g[1][a[1][i]] for i in range(8)))
                if c not in grp:
                    grp.add(c)
                    new.append(c)
        frontier = new
    return {"pairs": len(grp),
            "fixing": [len({p for p, c in grp if c[k] == k}) for k in range(8)]}


def spacetime_swap_report() -> dict:
    """t (K <-> L1) and f (K -> L1) with their rho: isomorphisms Gamma_K -> Gamma_L1 commuting
    with g, and bijections of the 8 chiral cosets."""
    d = data()
    pms = leech_plane_models()
    out = {}
    for n in ("t", "f"):
        ok = lifts(d[n], d["rho"][n], pms[0], pms[1])
        img = coset_image(d[n], d["rho"][n], 0, 1)
        out[n] = (ok, sorted(img) == list(range(8)))
    return out


# ================================================================ 4. the observation, refuted


def charged_vector_bosons_by_line(m) -> dict:
    """Massless untwisted vector bosons (helicity 1) of the first chiral coset of a model, as
    {line index (by the 2 x 2 blocks of the gauge lattice): number of charged ones}, with
    'neutral' the number of uncharged ones."""
    from collections import Counter

    from strings4d import front_a3 as fa
    from strings4d import front_b25 as f25
    cs = f25.chiral_shifts(m)
    orb = f25.orbifold(m, cs[sorted(cs)[0]], "Z6-II")
    spec = fa.spectrum(orb)
    g = sp.Matrix(orb.I.G.tolist())
    blocks: list[set] = []
    for i in range(g.rows):
        for blk in blocks:
            if any(g[i, j] != 0 for j in blk):
                blk.add(i)
                break
        else:
            blocks.append({i})
    out: Counter = Counter()
    for (ch, r, _), n in spec[0].items():
        if r[0] != 1:
            continue
        supp = {i for i, x in enumerate(ch) if x != 0}
        if not supp:
            out["neutral"] += n
            continue
        hit = [b for b, blk in enumerate(blocks) if supp & blk]
        out[hit[0] if len(hit) == 1 else "mixed"] += n
    return dict(out)


def root_plane_profile(m) -> list[tuple]:
    """For each plane (K, L1, L2, L3): the multiset of squared projections of the roots of N."""
    from collections import Counter

    from strings4d import front_b43 as fb
    b, f, _ = fb.ambient(m)
    roots = [sp.Matrix([v]) * b for v in fb._vecs_of_norm(b * f * b.T, 2)]
    out = []
    for p in fb.planes(m):
        gp = p * f * p.T
        gpi = gp.inv()
        c: Counter = Counter()
        for a in roots:
            x = a * f * p.T * gpi
            c[(x * gp * x.T)[0]] += 1
        out.append(tuple(sorted(c.items())))
    return out


__all__ = ["DATA_FILE", "centraliser_elements", "centraliser_summary",
           "charged_vector_bosons_by_line", "chiral_cosets", "commutes", "coset_image",
           "coset_signs", "data", "fixed_kernel_order",
           "generator_report", "in_co0", "is_fixed_point_free_order_3", "k_stabiliser_on_cosets",
           "leech_frame", "leech_plane_models", "lifts", "mul", "order", "perm_closure",
           "plane_perm", "plane_perm_float", "right_centraliser", "root_plane_profile",
           "spacetime_swap_report", "string_map", "vacuum_line_symmetry"]
