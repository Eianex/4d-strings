"""Front A-22: families in a large factor *and* a visible-charged 1/3 sector; the W-term rule.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-22.md (R1960-...). Issue #605.

Setting as in front_a15 / front_a20: N a Niemeier lattice with E blocks, w a 6A-shaped Weyl
element, F an A2(2) plane (Z6-II on the right) with 3 | D_1 and H1, shift frame V = V_K + mu.

Pieces:

* ``gross_states`` / ``third_sector_rows`` (R1960): the census of front_a15.z6ii_gut_rows with,
  for every GUT-type factor (A_n n >= 4, D_n n >= 5, E6) of one lift per gauge group, its net
  family number and the number of 1/3-sector (theta^2, theta^4) states charged under it,
  counted without cancellation (vector-like pairs count: they are what the D-cone needs).
* ``three_questions`` (R1961): the three cheap questions of front-a-20 (leak, orientations,
  closing invariant outside W) on one GUT reading of an exact model (front_a20.Model).
* ``untwisted_plane_triples`` / ``twisted_h_sums`` / ``all_cubic_invariants`` /
  ``w_rule_holds`` (R1963, the proof of R1908 for untwisted fields and its check for all
  sectors): an untwisted chiral superfield of plane i has x.V = -v_i mod 1, so a gauge-invariant
  untwisted cubic needs v_i + v_j + v_l in Z, which leaves only one field per plane
  (1/6 + 1/3 + 1/2 = 1: the H-momentum rule) or three of the 1/3 plane (3 x 1/3 = 1, not a
  W-term). Over the full spectra of six models every gauge-invariant cubic monomial is a W-term
  except the "three thirds": (0, 0, 0) in the 1/3 plane and (theta^4)^3. ``phase_residue`` /
  ``residue_table`` / ``w_rule_table``: the residue x.V - q.v is a function of the plane for
  untwisted fields; for twisted ones it takes several values (fixed-point data), which is why
  the twisted half is a check and not a proof.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as Fr

import numpy as np

from strings4d import front_a9 as a9
from strings4d import front_a15 as a15
from strings4d import front_b11 as b11
from strings4d.front_a3 import _short_shifted

SCALE = a9.SCALE
TWIST = (Fr(1, 6), Fr(1, 3), Fr(-1, 2))           # Z6-II twist vector v (front_a3.Z6II_V)


# ================================================================ R1960: the census


def gross_states(e: a9.ShiftEngine, a, k: int, mult: int) -> list[np.ndarray]:
    """Every massless state (non-zero sector sign, x and -x both kept when present) of the
    shift-frame sector (k, mult) of front_a9.SECTORS, as left weights (ortho coordinates):
    the net index without the cancellation of vector-like pairs."""
    vr = e.v_root(tuple(int(t) for t in a))
    h = a9._f(vr)[0] @ e.h_map
    q, g, gi, qgl = e.pre[k]
    y = mult * (h @ qgl.T) @ gi
    out = []
    for c in _short_shifted(g, y, 2.0 + 1e-6):
        z = np.array(c, dtype=float) + y
        if abs(z @ g @ z - 2) > 1e-7:
            continue
        xg = z @ q
        xv = round(float(xg @ e.gl @ h) * SCALE)
        if b11.sector_sign(k, Fr(xv % SCALE, SCALE)) == 0:
            continue
        out.append(xg @ e.amb)
    return out


GUT_PREFIX = ("A", "D", "E6")


def _is_large(typ: str) -> bool:
    n = int(typ[1:])
    return (typ[0] == "A" and n >= 4) or (typ[0] == "D" and n >= 5) or typ == "E6"


def factor_rows(e: a9.ShiftEngine, a) -> list[dict]:
    """For one lift: every large factor (SU(n >= 5), SO(2n >= 10), E6) with its net family
    number (front_a15.family_totals) and the 1/3-sector states charged under it (gross)."""
    s = e.spectrum(tuple(int(t) for t in a))
    third = gross_states(e, a, 2, 2)
    group = tuple(sorted(a9.gauge_group(s.roots).items()))
    out = []
    for c in a9.components(s.roots):
        typ = a9.component_type(c)
        if not _is_large(typ):
            continue
        per = {k: a15.irrep_counts(s.net[k], c)[1] for k in s.net}
        if typ[0] == "A":
            fam = tuple(int(sum(a15.su5_families(typ, cnt)[j] for cnt in per.values()))
                        for j in (0, 1))
        elif typ[0] == "D":
            fam = int(sum(cnt.get("s", 0) - cnt.get("c", 0) for cnt in per.values()))
        else:
            fam = int(sum(cnt.get("27", 0) - cnt.get("27b", 0) for cnt in per.values()))
        pr = np.linalg.pinv(c) @ c
        n3 = sum(1 for x in third if np.linalg.norm(pr @ x) > 1e-9)
        out.append({"type": typ, "families": fam, "third_charged": n3,
                    "third_net": {str(n): m for n, m in per.get(2, Counter()).items()},
                    "group": group})
    return out


def three_families(row: dict) -> bool:
    f = row["families"]
    if isinstance(f, tuple):
        return tuple(abs(t) for t in f) == (3, 3)
    return abs(f) == 3


def third_sector_rows(names=a15.CENSUS_LATTICES, reps=None, progress=None):
    """R1960. The front_a15.z6ii_gut_rows census (A2(2) planes, 3 | D_1, H1, one lift per gauge
    group with a GUT factor) with factor_rows for every large factor. Yields one dict per
    (element, plane type, gauge group)."""
    import sympy as sp

    from strings4d import front_a12 as a12
    reps = reps or a12.e_reps_default()
    for name in names:
        combos = a12.six_a_combinations(name, reps)
        for i, combo in enumerate(combos):
            labels = [[str(t) for t in x[0] if not str(t).startswith("#")] for x in combo]
            vk = a12.combo_kostant(combo)
            if progress:
                progress(name, i, len(combos), labels, vk is not None)
            if vk is None:
                continue
            w = sp.diag(*[x[1] for x in combo])
            for det, planes in sorted(a12.plane_classes_fast(name, w).items()):
                r = (15552 / det) ** 0.5
                if abs(r - round(r)) > 1e-9 or round(r) % 3:
                    continue
                types: dict = {}
                for u, v in planes:
                    types.setdefault(a12._plane_type(name, u, v), (u, v))
                for (u, v) in types.values():
                    if not a12._h1(name, u, v, w):
                        continue
                    ge = a15.GaugeEngine(name, w, u, v, vk)
                    prof = a15.gauge_profile(ge)
                    gut = {gr: (n, a) for gr, (n, a) in prof.items()
                           if any(_is_large(t) for t, _m in gr)}
                    if not gut:
                        continue
                    e = a12.GenericEngine(name, w, u, v, vk)
                    for gr, (n, a) in gut.items():
                        yield {"lattice": name, "labels": labels, "det": det, "d1": round(r),
                               "group": [list(t) for t in gr], "lifts": n,
                               "lift": [int(t) for t in a], "factors": factor_rows(e, a)}


# ================================================================ R1963: the W-term rule


def phase_residue(md, i: int) -> Fr:
    """rho = x.V - q.v mod 1 of the chiral superfield i of a front_a20.Model (V the shift of the
    lift, v the Z6-II twist, q its bosonic H-momentum), as an exact fraction of 1/(6 SCALE)."""
    k, q, x = md.fields[i]
    xv = Fr(round(float(x @ md.s.v) * 6 * SCALE), 6 * SCALE)
    qv = sum((Fr(t) * w for t, w in zip(q, TWIST, strict=True)), Fr(0))
    return (xv - qv) % 1


def residue_table(md) -> dict:
    """{(k, q): set of residues rho} over every chiral superfield of the model."""
    out: dict = {}
    for i, (k, q, _x) in enumerate(md.fields):
        out.setdefault((k, tuple(q)), set()).add(phase_residue(md, i))
    return out


def w_rule_table(table: dict) -> list[tuple]:
    """For every unordered triple of (k, q) classes of the table with sectors adding to 0 mod 6
    and residues adding to 0 mod 1 (the condition that gauge invariance forces, given that rho
    depends on (k, q) only): (classes, H-rule satisfied, all three q equal). R1963 is the
    statement that the H-rule holds exactly when the three q are not all equal."""
    keys = sorted(table, key=str)
    out = []
    for a, ka in enumerate(keys):
        for b in range(a, len(keys)):
            for c in range(b, len(keys)):
                kb, kc = keys[b], keys[c]
                if (ka[0] + kb[0] + kc[0]) % 6:
                    continue
                ra, rb, rc = (next(iter(table[t])) for t in (ka, kb, kc))
                if (ra + rb + rc) % 1:
                    continue
                h = all(ka[1][j] + kb[1][j] + kc[1][j] == 1 for j in range(3))
                out.append(((ka, kb, kc), h, ka[1] == kb[1] == kc[1]))
    return out


# ================================================================ R1961: census hits as models


def census_engine(row: dict):
    """(GenericEngine, lift) of a census row: the element with the row's labels, the first plane
    type of its det K' class with H1 whose lift `row['lift']` has the row's gauge group."""
    import sympy as sp

    from strings4d import front_a12 as a12
    name = row["lattice"]
    want = tuple(sorted((t, m) for t, m in row["group"]))
    for combo in a12.six_a_combinations(name, a12.e_reps_default()):
        labels = [[str(t) for t in x[0] if not str(t).startswith("#")] for x in combo]
        if labels != row["labels"]:
            continue
        vk = a12.combo_kostant(combo)
        if vk is None:
            continue
        w = sp.diag(*[x[1] for x in combo])
        planes = a12.plane_classes_fast(name, w).get(row["det"], [])
        types: dict = {}
        for u, v in planes:
            types.setdefault(a12._plane_type(name, u, v), (u, v))
        for (u, v) in types.values():
            ge = a15.GaugeEngine(name, w, u, v, vk)
            got = a15.gauge_profile(ge, np.array([row["lift"]]))
            if want in got and a12._h1(name, u, v, w):
                return a12.GenericEngine(name, w, u, v, vk), tuple(row["lift"])
    raise ValueError("census row not found")


def census_model(row: dict, key: str = "census"):
    """front_a20.Model of a census row (exact engine: every chiral superfield)."""
    from strings4d import front_a20 as H
    e, a = census_engine(row)
    return H.build(key, e, a)


def three_questions(md, rd) -> dict:
    """The three questions of front-a-20 (R1909) on one reading, plus the minimal k_Y:
    q1: three-family hypercharges as (k_Y, leak, stuck roots, fractional colourless states);
    q2: does 0 lie in the cone of the commutant charges of the SU(3) x SU(2) singlets (D-flat
    breaking without hypercharge, stage A); and the same without the 1/3 sector;
    q3: stage A with cubic F-flatness; third: chiral superfields of theta^2, theta^4 charged
    under the visible factors."""
    from strings4d import front_a20 as H
    ys = [h for h in H.hypercharges(md, rd) if h["families"]]
    q1 = sorted((round(h["kY"] * 6) / 6, round(H.leak(md, rd, h["y0"]) * 6) / 6,
                 H.stuck_roots(md, rd, h["y0"]), H.colourless_fractional(md, rd, h["y0"]))
                for h in ys)
    a_d = H.breaking_filter(md, rd, f_flat=False)
    a_d3 = H.breaking_filter(md, rd, f_flat=False, exclude_sectors=(2, 4))
    a_df = H.breaking_filter(md, rd, f_flat=True)
    prs = [md.grp.factors[i][2] for i in rd.visible]
    third = sum(1 for k, _q, x in md.fields
                if k in (2, 4) and any(np.linalg.norm(p @ x) > 1e-9 for p in prs))
    return {"q1": q1, "q2": a_d.feasible, "q2_without_third": a_d3.feasible,
            "q3": a_df.feasible, "ys": ys, "third": third}


# ================================================================ R1963: every invariant


def all_cubic_invariants(md) -> Counter:
    """{(sorted sectors, allowed in W, all three q equal): number} over every gauge-invariant
    cubic monomial (left weights adding to 0) of the full chiral spectrum (distinct (sector, q,
    x) counted once). R1963: the second entry is False exactly when the third is True, and the
    equal-q monomials are "three thirds": three untwisted fields of the 1/3 plane (sectors
    (0, 0, 0), q = (0, 1, 0)) or three fields of one 1/3 sector ((2, 2, 2) or (4, 4, 4))."""
    from strings4d import front_a18 as G
    uniq: dict = {}
    for i, (k, q, x) in enumerate(md.fields):
        uniq.setdefault((k, tuple(q), G._key(x)), i)
    ids = list(uniq.values())
    by: dict = {}
    for i in ids:
        by.setdefault(G._key(md.fields[i][2]), []).append(i)
    out: Counter = Counter()
    for a, i in enumerate(ids):
        for j in ids[a:]:
            for m in by.get(G._key(-md.fields[i][2] - md.fields[j][2]), []):
                if m < j:
                    continue
                f = (md.fields[i], md.fields[j], md.fields[m])
                same = tuple(f[0][1]) == tuple(f[1][1]) == tuple(f[2][1])
                out[(tuple(sorted(t[0] for t in f)), G.cubic_allowed(*f), same)] += 1
    return out


def w_rule_holds(inv: Counter) -> bool:
    """R1963 on the output of all_cubic_invariants: in W <=> not all three q equal, and the
    equal-q monomials are three thirds (untwisted (0, 0, 0) or one 1/3 sector)."""
    return all(allowed != same and (not same or secs in ((0, 0, 0), (2, 2, 2), (4, 4, 4)))
               for (secs, allowed, same) in inv)


def untwisted_plane_triples() -> dict:
    """{sorted plane triple: sum of the twist fractions v_i mod 1 is 0}: the paper half of R1963.
    An untwisted chiral superfield of plane i has x.V = -v_i mod 1 (orbifold projection), so a
    gauge-invariant monomial (sum x = 0) needs v_i + v_j + v_l in Z: only {1, 2, 3}
    (1/6 + 1/3 + 1/2 = 1, the H-momentum rule) and {2, 2, 2} (3 x 1/3 = 1, not a W-term)."""
    import itertools
    v = (Fr(1, 6), Fr(1, 3), Fr(1, 2))
    return {t: sum(v[i - 1] for i in t) % 1 == 0
            for t in itertools.combinations_with_replacement((1, 2, 3), 3)}


def twisted_h_sums() -> dict:
    """{sorted sector triple adding to 0 mod 6: sum of the twisted-plane H-momenta} for the
    chiral superfields' q of each twisted sector (theta^2 (2/3, 1/3, 0), theta^3 (1/2, 0, 1/2),
    theta^4 (1/3, 2/3, 0), theta^5 (1/6, 1/3, 1/2)); the 1/6 + 1/3 + 1/2 triple (3, 4, 5) gives
    (1, 1, 1) with no freedom left."""
    import itertools
    q = {2: (Fr(2, 3), Fr(1, 3), Fr(0)), 3: (Fr(1, 2), Fr(0), Fr(1, 2)),
         4: (Fr(1, 3), Fr(2, 3), Fr(0)), 5: (Fr(1, 6), Fr(1, 3), Fr(1, 2))}
    out = {}
    for t in itertools.combinations_with_replacement((2, 3, 4, 5), 3):
        if sum(t) % 6 == 0:
            out[t] = tuple(sum(q[k][j] for k in t) for j in range(3))
    return out


# ================================================================ R1964: thirds are F-flat


Q_TABLE = {0: [(Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(1))],
           2: [(Fr(2, 3), Fr(1, 3), Fr(0))], 3: [(Fr(1, 2), Fr(0), Fr(1, 2))],
           4: [(Fr(1, 3), Fr(2, 3), Fr(0))], 5: [(Fr(1, 6), Fr(1, 3), Fr(1, 2))]}
THIRD_PLANE = (0, (Fr(0), Fr(1), Fr(0)))


def cubic_partner_exists(f1: tuple, f2: tuple) -> bool:
    """Is there a (sector, q) of a chiral superfield (Q_TABLE: the bosonic H-momenta of the
    chiral superfields of every sector, as in all the models) completing (k1, q1), (k2, q2) to
    sectors adding to 0 mod 6 and q adding to (1, 1, 1)?"""
    k3 = (-f1[0] - f2[0]) % 6
    need = tuple(Fr(1) - f1[1][j] - f2[1][j] for j in range(3))
    return need in Q_TABLE.get(k3, [])


def thirds_classes(sector: int) -> list[tuple]:
    """The classes of R1964: untwisted fields of the 1/3 plane and the fields of one 1/3 sector
    (sector = 2 or 4)."""
    return [THIRD_PLANE, (sector, Q_TABLE[sector][0])]


def thirds_are_f_flat() -> dict:
    """R1964 (paper proof by enumeration of the H-momentum arithmetic): for sector = 2 and 4, no
    two fields of thirds_classes(sector) (equal or different) have a cubic W partner. Returns
    {sector: True if no pair has a partner}; also {(2, 4): ...} for the mixed set, which fails
    (theta^2 theta^4 times a plane-3 untwisted field is a W-term)."""
    out = {}
    for name, cls in ((2, thirds_classes(2)), (4, thirds_classes(4)),
                      ((2, 4), [THIRD_PLANE, (2, Q_TABLE[2][0]), (4, Q_TABLE[4][0])])):
        out[name] = not any(cubic_partner_exists(a, b) for a in cls for b in cls)
    return out


def is_third(sector: int):
    """Predicate for front_a20.breaking_filter(keep=...): the field is in thirds_classes."""
    def keep(f) -> bool:
        k, q, _x = f
        return (k, tuple(Fr(t) for t in q)) in thirds_classes(sector)
    return keep
