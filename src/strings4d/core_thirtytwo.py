"""R620-: sweep of the level-1-colour points with the three-u^c filter (core-32).

Author: opus-5.5-high (2026-12-16). Note: notes/core-32.md. Only the primes 2 and 3.

Builds on core_thirty (R600-R605: exact k_Y floors with true signed indices by branch and bound
over closed equality flats) and on the R541 census of 6A x Z6-II (core_twentyseven /
core_twentynine: 110 root-system classes of rational right planes).

Pipeline.
  1. census: the 110 classes, g0 with levels for one representative plane each (g0_fast);
  2. selection: classes with a level-1 simple factor of rank >= 2 (a root A2 of such a factor
     is a level-1 colour su(3); all root A2 of a simply-laced simple factor are Weyl-conjugate,
     and the chiral weight multiset is W(g0)-invariant, so one A2 per factor suffices);
  3. frozen spectrum: the first core-17 frame (diagram choice, shift solution) that is
     level-matched AND consistent: integer state counts in every twisted sector, t_A central
     (Green-Schwarz) and no cubic anomaly of any non-abelian factor (core-29 needed frame (0, 6)
     at c49 because the first frames fail these);
  4. embeddings: colour = one A2 per level-1 factor of rank >= 2; su(2)_L = a root A1 commuting
     with it, of level 1 (a level-1 su(2) factor, or a root of another level-1 factor, or of the
     colour factor itself: the SU(5)-like case), one per factor (Weyl-conjugate within the
     centraliser up to the finite list we try: we take every candidate root of every factor
     and deduplicate by the reduced problem);
  5. the u^c filter: core_thirty.floor with need=("u",) (price of three u^c alone; R601 showed it
     already exceeds the budget 1.7 at the E7 point), both readings (direct and CP-conjugate);
  6. for survivors (u^c price <= 1.7): full floors with 1, 2, 3 families and with integer
     charges on free singlets (core_thirty.quant_floor).

Structure of the obstruction (R624). A u^c is a (3bar, 1) multiplet with charge -2/3. With rows
r_1..r_m of (3bar, 1) multiplets, three u^c at -2/3 cost at least the min-norm point of three
affine equations; `uc_structure` reports the sectors, the Gram matrix of the cheapest triple and
the single-state prices 2 (2/3)^2 / |r|^2 (the R581 one-state floor).
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d import core_thirty as c30

F = Fraction
BUDGET = F(17, 10)


# ----------------------------------------------------------------------- census and building


def rep_of(row: dict) -> tuple:
    """Representative plane (B6, B3, B2 rows) of a census row as nested tuples."""
    return tuple(tuple(tuple(int(x) for x in r) for r in blk) for blk in row["rep"])


def class_g0(label: str, rep: tuple) -> dict:
    """g0 with levels at the class representative (core_twentyseven.g0_fast), JSON-ready."""
    from strings4d import core_twentyseven as c27

    name = c27.register(f"II-{label}", *rep)
    g = c27.g0_fast(name)
    return {"factors": [[t, round(float(lv), 3)] for t, lv in g["factors"]], "u1": g["u1"]}


def colour_factors(g0: dict) -> list:
    """Level-1 simple factors containing a level-1 root su(3): an A2 of long roots, i.e. su(n >= 3),
    so(n >= 7) and e6, e7, e8 (sp(2n) and so(5) = sp(4) have no two adjacent long simple roots;
    their short-root su(3) has level 2)."""
    return [(t, lv) for t, lv in g0["factors"] if abs(lv - 1) < 1e-6
            and t != "su(2)" and not t.startswith("sp(") and t not in ("so(5)", "g2", "f4")]


def has_level1_colour(g0: dict) -> bool:
    return bool(colour_factors(g0))


def _cubic_anomalies(pb: dict, ct) -> list:
    """Tr h^3 over the chiral states for two generic Cartan elements h of every non-abelian
    factor of rank >= 2 (zero for a consistent spectrum)."""
    out = []
    ws = [s[0] for s in pb["states"]]
    for f in pb["factors"]:
        if len(f["simple"]) < 2:
            continue
        for coeffs in ((1, 2, 3, 5, 7, 11, 13, 17), (3, -1, 4, -1, 5, -9, 2, 6)):
            h = tuple(sum((c * a[i] for c, a in zip(coeffs, f["simple"], strict=False)), F(0))
                      for i in range(len(f["simple"][0])))
            out.append(sum((ct.ip(w, h) ** 3 for w in ws), F(0)))
    return out


def frame_checks(point: str, which: tuple) -> dict:
    """Integer state counts, t_A central and cubic anomalies of a frame candidate."""
    from strings4d import core_seventeen as c17

    integer = True
    for k in range(1, 6):
        for (_, r), n in c17.invariant_new(point, k, which=which).items():
            if r[0].denominator == 2 and r[0] < 0 and F(n).denominator != 1:
                integer = False
    return {"integer": integer}


def build_class_point(label: str, rep: tuple, max_frames: int = 40) -> dict:
    """Frozen spectrum (core_twentyseven.build_point format) at the first consistent frame."""
    import json
    import tempfile

    from strings4d import core_seventeen as c17
    from strings4d import core_twenty as ct
    from strings4d import core_twentyseven as c27

    name = c27.register(f"II-{label}", *rep)
    sf = c17.shift_frame(name, c27.KEY)
    tried = []
    for fl in range(len(sf["choices"])):
        for so in range(len(c17.shift_vector(name, c27.KEY, fl)["solutions"])):
            if len(tried) >= max_frames:
                return {"error": "no consistent frame", "tried": tried}
            which = (fl, so)
            if not all(c17.n0_new(name, k, c27.KEY, which) for k in (1, 2)):
                continue
            try:   # core-39: a non-integral projection phase in this frame is a bad frame
                chk = frame_checks(name, which)
            except AssertionError:
                chk = {"integer": False}
            if not chk["integer"]:
                tried.append([fl, so, "non-integer"])
                continue
            try:
                d = c27.build_point(name, which)
            except AssertionError as e:
                tried.append([fl, so, "build-assert", repr(e)[:80]])
                continue
            with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
                json.dump(d, fh)
            ct.use_data(fh.name)
            pb = ct.point_b()
            an = ct.anomalous()
            cub = _cubic_anomalies(pb, ct)
            chk.update(central=bool(an["central"]), norm=str(an["norm"]),
                       cubic_zero=all(x == 0 for x in cub),
                       sectors=dict(Counter(str(t) for _, t, _ in pb["states"])))
            if not (chk["central"] and chk["cubic_zero"]):
                tried.append([fl, so, "inconsistent", chk])
                continue
            d["checks"], d["tried"], d["rep"] = chk, tried, [list(map(list, b)) for b in rep]
            return d
    return {"error": "no consistent frame", "tried": tried}


# ----------------------------------------------------------------- embeddings at a frozen point


def load(path) -> None:
    """Point core_twenty / core_twentytwo at a frozen spectrum (clears their caches)."""
    from strings4d import core_twentytwo as c22

    c22.use_point(path)
    if hasattr(c22.su3_embeddings, "cache_clear"):
        c22.su3_embeddings.cache_clear()


def _factor_levels(path) -> list:
    """Levels of the factors of a frozen point: 2 / |long root|^2 in the lattice metric (roots
    of a level-k factor have length^2 2/k)."""
    from strings4d import core_twenty as ct

    out = []
    for f in ct.point_b()["factors"]:
        n2 = max(ct.ip(a, a) for a in f["simple"])
        out.append(F(2) / n2)
    return out


def embeddings(path) -> list:
    """(colour A2 (a, b), colour factor, su(2)_L root, its factor) for every level-1 factor of
    rank >= 2 (one A2) and every commuting level-1 root A1 (one per factor and per orbit class
    of the reduced problem is left to the caller)."""
    from strings4d import core_twenty as ct

    load(path)
    pb = ct.point_b()
    fr = ct.factor_roots()
    lev = _factor_levels(path)
    out = []
    for i3, f in enumerate(pb["factors"]):
        if len(f["simple"]) < 2 or lev[i3] != 1:
            continue
        # a root A2 inside factor i3: two simple roots joined in the Dynkin diagram
        a = b = None
        for x, y in itertools.combinations(f["simple"], 2):
            if ct.ip(x, x) == ct.ip(y, y) == 2 and 2 * ct.ip(x, y) == -ct.ip(x, x):
                a, b = x, y
                break
        if a is None:
            continue
        ab = tuple(x + y for x, y in zip(a, b, strict=True))
        col = {a, b, ab, ct._neg(a), ct._neg(b), ct._neg(ab)}
        allroots = set(pb["roots"])
        for il, rs in enumerate(fr):
            if lev[il] != 1:
                continue
            seen = []
            for r in rs:
                if ct.ip(r, r) != 2 or any(ct.ip(r, s) for s in (a, b)):
                    continue
                if any(tuple(x + y for x, y in zip(r, s, strict=True)) in allroots for s in col):
                    continue
                if ct._neg(r) in seen or r in seen:
                    continue
                seen.append(r)
            # another factor: its Weyl group (a symmetry of the spectrum commuting with the
            # colour) makes all its roots equivalent; inside the colour factor keep them all
            for r in (seen if il == i3 else seen[:1]):
                out.append(((a, b), i3, r, il))
    return out


def _attach_sectors(pt: c30.Point, ws: list, roots: list, n: int) -> c30.Point:
    """pt.info['sectors'][i] = Counter of twisted sectors of the states of multiplet i (states
    matched by reduced row and colour x su(2)_L weight class; highest weights only)."""
    basis = c30.nullspace(roots, n)
    bysec: dict = defaultdict(Counter)
    hw: dict = {}
    for w, pq, nl, key in ws:
        r = tuple(c30._dot(w, b) for b in basis)
        sec = key[0] if isinstance(key, tuple) else key
        bysec[r][str(sec)] += 1
        hw.setdefault((r, pq, nl), w)
    pt.info["sectors"] = [dict(bysec.get(r, {})) for _, _, r, _ in pt.mults]
    pt.info["hw_weight"] = [hw.get((r, h, nl)) for h, nl, r, _ in pt.mults]
    return pt


def full_metric_inv(metric_full: list) -> sp.Matrix:
    return sp.Matrix([[sp.Rational(str(x)) for x in r] for r in metric_full]).inv()


def gen_point(path, a, b, al, i3: int, il: int, tr_zero: bool = True,
              tag: str = "") -> c30.Point:
    """core_thirty.Point for colour A2 (a, b) and su(2)_L root al at a frozen point (as
    core_thirty.ct_point, with a free choice of roots). Hidden singlets: orthogonal to every
    root of g0 outside colour and su(2)_L, with no neighbour at w +- alpha."""
    from strings4d import core_twenty as ct

    load(path)
    pb = ct.point_b()
    fr = ct.factor_roots()
    g = [[F(str(x)) for x in row] for row in pb["fgram"].tolist()]
    metric = [[2 * x for x in row] for row in g]
    ab = tuple(x + y for x, y in zip(a, b, strict=True))
    special = {a, b, ab, ct._neg(a), ct._neg(b), ct._neg(ab), al, ct._neg(al)}
    hidden_roots = [r for rs in fr for r in rs if r not in special
                    and ct.ip(r, a) == 0 and ct.ip(r, b) == 0 and ct.ip(r, al) == 0]
    # roots not orthogonal to colour/su(2)_L but outside them break the factor anyway; a state
    # is a hidden singlet only if orthogonal to all hidden roots and with no neighbour
    present = {(s[0], s[1], s[2]) for s in pb["states"]}
    ws, ok = [], []
    for w, t, rb in pb["states"]:
        p = int(2 * ct.ip(w, a) / ct.ip(a, a))
        q = int(2 * ct.ip(w, b) / ct.ip(b, b))
        nl = int(2 * ct.ip(w, al) / ct.ip(al, al))
        ws.append((w, (p, q), nl, (t, rb)))
        sing = all(ct.ip(w, r) == 0 for r in hidden_roots) and not any(
            (tuple(x + y for x, y in zip(w, r, strict=True)), t, rb) in present
            for r in hidden_roots)
        ok.append(sing)
    roots = [list(a), list(b), list(al)]
    ta = tuple(sum((s[0][j] for s in pb["states"]), F(0)) for j in range(len(g)))
    pt = c30._reduce(tag or f"{path}[{i3},{il}]", ws, metric, roots, ta, ok, tr_zero,
                     {"source": str(path), "states": len(ws), "colour": i3, "su2L": il})
    pt.info["full_metric"], pt.info["t_A"] = metric, ta
    return _attach_sectors(pt, ws, roots, len(metric))


def problem_key(pt: c30.Point) -> tuple:
    """A cheap fingerprint of the reduced problem (to skip duplicate embeddings): sorted
    (kind, multiplicity, |row|^2) of the candidate multiplets."""
    mi = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in pt.metric]).inv()
    out = []
    for hw, nl, r, m in pt.mults:
        if (hw, nl) not in (((1, 0), 1), ((0, 1), 1), ((0, 1), 0), ((1, 0), 0), ((0, 0), 1),
                            ((0, 0), 0)):
            continue
        v = sp.Matrix([sp.Rational(str(x)) for x in r])
        out.append((hw, nl, m, str((v.T * mi * v)[0, 0])))
    return tuple(sorted(out))


# ------------------------------------------------------------------------- the u^c filter


def uc_price(pt: c30.Point, families: int = 3) -> dict:
    """Exact floor of k_Y with only n_u >= families (the R601 filter), plus its flat."""
    r = c30.floor(pt, families, need=("u",))
    return {"price": r.get("exact"), "S": r["S"], "nodes": r["nodes"]}


def sweep_point(pt: c30.Point, budget: F = BUDGET, full: bool = True,
                quant_cap: float = 0) -> dict:
    """u^c filter on pt and its CP conjugate; the full floors (1, 2, 3 families) on readings whose
    three-u^c price is <= budget (or all readings if full == 'all')."""
    out = {}
    for p in (pt, c30.conjugate(pt)):
        rec: dict = {}
        u = uc_price(p)
        rec["uc"] = None if u["price"] is None else str(u["price"])
        rec["uc_nodes"] = u["nodes"]
        if u["S"] is not None:
            an = uc_anatomy(p, u["S"])
            rec["anatomy"] = {k: v for k, v in an.items() if k not in ("gram",)}
        surv = u["price"] is not None and u["price"] <= budget
        if full == "all" or (full and surv):
            for f in (1, 2, 3):
                r = c30.floor(p, f)
                rec[f"floor{f}"] = None if r.get("exact") is None else str(r["exact"])
                rec[f"index{f}"] = r.get("index")
        if quant_cap and surv:
            for f in (1, 3):
                r = c30.quant_floor(p, f, "leptons", cap=quant_cap)
                rec[f"quant{f}"] = None if r.get("exact") is None else str(r["exact"])
        out["conj" if p is not pt else "direct"] = rec
    return out


# -------------------------------------------------------------------- the structure (R624)


def uc_candidates(pt: c30.Point) -> list:
    """(3bar, 1) multiplets of pt: (index, multiplicity, sector-free row, |row|^2_dual,
    one-state price 2 (2/3)^2 / |r|^2... in the metric: (2/3)^2 / (r M^-1 r))."""
    mi = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in pt.metric]).inv()
    fixed = [sp.Matrix([sp.Rational(str(x)) for x in r]) for r in pt.fixed]
    out = []
    for i, (hw, nl, r, m) in enumerate(pt.mults):
        if hw != (0, 1) or nl != 0:
            continue
        v = sp.Matrix([sp.Rational(str(x)) for x in r])
        # project out the fixed rows (Tr Y = 0) in the dual metric
        for f in fixed:
            ff = (f.T * mi * f)[0, 0]
            if ff:
                v = v - ((f.T * mi * v)[0, 0] / ff) * f
        n2 = (v.T * mi * v)[0, 0]
        price = F(4, 9) / F(str(n2)) if n2 else None
        out.append({"i": i, "mult": m, "norm2": F(str(n2)), "one_state": price})
    return out


UC_Y = F(-2, 3)


def triple_price(pt: c30.Point, idx: tuple, y: F = UC_Y) -> F | None:
    """Exact min k_Y with the multiplets idx all at charge y (and the fixed rows at 0)."""
    rows = [list(r) for r in pt.fixed] + [list(pt.mults[i][2]) for i in idx]
    vals = [F(0)] * len(pt.fixed) + [y] * len(idx)
    return c30.exact_price(rows, vals, pt.metric)[0]


def uc_structure(pt: c30.Point) -> dict:
    """Anatomy of the three-u^c price: number of (3bar, 1) and (3, 1) multiplets, the best
    one-state price, the Gram matrix (dual metric, Tr Y projected) of the cheapest triple, the
    'orthogonal' bound sum 4/9 / |r_i|^2 and the bound through the Gram inverse."""
    cands = uc_candidates(pt)
    trip = c30.floor(pt, 3, need=("u",))
    out = {"n_3bar1": sum(c["mult"] for c in cands), "n_3bar1_classes": len(cands),
           "n_31": sum(m for hw, nl, _, m in pt.mults if hw == (1, 0) and nl == 0),
           "best_one_state": min((c["one_state"] for c in cands if c["one_state"]),
                                 default=None),
           "uc3": trip.get("exact"), "S": trip["S"]}
    return out


def gram_dual(pt: c30.Point, idx: list) -> sp.Matrix:
    """Gram matrix h(r_i, r_j) = r_i M^-1 r_j of multiplet rows, Tr Y projected out."""
    mi = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in pt.metric]).inv()
    fixed = [sp.Matrix([sp.Rational(str(x)) for x in r]) for r in pt.fixed]
    vs = []
    for i in idx:
        v = sp.Matrix([sp.Rational(str(x)) for x in pt.mults[i][2]])
        for f in fixed:
            ff = (f.T * mi * f)[0, 0]
            if ff:
                v = v - ((f.T * mi * v)[0, 0] / ff) * f
        vs.append(v)
    return sp.Matrix([[(u.T * mi * v)[0, 0] for v in vs] for u in vs])


def charge_lattice_bound(pt: c30.Point) -> dict:
    """Largest dual norm |r|^2 among (3bar, 1) rows (bounds the one-state price below) and the
    number of rows reaching it."""
    cands = uc_candidates(pt)
    if not cands:
        return {"max_norm2": None, "count": 0}
    mx = max(c["norm2"] for c in cands)
    return {"max_norm2": mx, "count": sum(c["mult"] for c in cands if c["norm2"] == mx)}


def summarise(rows: list) -> Counter:
    """Count readings by outcome: 'no u^c triple', 'above budget', 'survivor'."""
    out = Counter()
    for r in rows:
        u = r.get("uc")
        if u is None:
            out["none"] += 1
        elif F(u) > BUDGET:
            out["above"] += 1
        else:
            out["survivor"] += 1
    return out


def uc_anatomy(pt: c30.Point, S: tuple | None = None) -> dict:
    """Anatomy of the cheapest three-u^c flat S (computed if not given): for its u^c rows r_i
    (Tr Y projected out, dual metric h = M^-1), the Gram matrix H, the one-state prices
    (4/9) / H_ii, the exact price (4/9) 1^T H^-1 1 (when the rows are independent) and the
    Cauchy-Schwarz bound 4 / sum(H) (Y . (r_1 + r_2 + r_3) = -2 forces k_Y >= 4 / |r_1 + r_2 +
    r_3|^2), the multiplicities and the sectors of each multiplet. With k distinct rows (a row of
    multiplicity m counts m times in n_u, so k can be 1 or 2): k_Y >= (8 k^2 / 9) / |P|^2,
    |P|^2 = k sum |p_i|^2 - sum_{i<j} |p_i - p_j|^2 - (2/3) k^2 - A^2."""
    if S is None:
        S = c30.floor(pt, 3, need=("u",))["S"]
    if S is None:
        return {"S": None}
    idx = [i for i, y in S if pt.mults[i][0] == (0, 1) and pt.mults[i][1] == 0
           and y == F(-2, 3)]
    h = gram_dual(pt, idx)
    hs = [[F(str(h[i, j])) for j in range(h.cols)] for i in range(h.rows)]
    tot = sum((x for row in hs for x in row), F(0))
    one = [F(4, 9) / hs[i][i] for i in range(len(idx))]
    price = triple_price(pt, tuple(idx))
    secs = pt.info.get("sectors")
    lat, anat = None, {}
    if pt.info.get("hw_weight") and pt.info.get("full_metric"):
        mi = full_metric_inv(pt.info["full_metric"])
        ws = [sp.Matrix([sp.Rational(str(x)) for x in pt.info["hw_weight"][i]]) for i in idx]
        lg = [[2 * (u.T * mi * v)[0, 0] for v in ws] for u in ws]
        lat = [[str(x) for x in row] for row in lg]
        ta = sp.Matrix([sp.Rational(str(x)) for x in pt.info["t_A"]])
        sgn = -1 if pt.info.get("conjugated") else 1
        nt = 2 * (ta.T * mi * ta)[0, 0]
        a = sum(sgn * 2 * (w.T * mi * ta)[0, 0] for w in ws)
        norms = sum(lg[i][i] for i in range(len(ws)))
        spread = sum(lg[i][i] + lg[j][j] - 2 * lg[i][j]
                     for i, j in itertools.combinations(range(len(ws)), 2))
        k = len(ws)
        sump = k * norms - spread
        a2 = a ** 2 / nt if nt else 0
        col = F(2, 3) * k * k
        num = F(8, 9) * k * k
        anat = {"sum_norm2": str(norms), "spread": str(spread), "sum_p2": str(sump),
                "A2": str(a2), "k": k,
                "bound": str(num / (sump - col - a2)) if sump - col - a2 > 0 else None,
                "bound_no_tr": str(num / (sump - col)) if sump > col else None}
    return {"S": [(i, str(y)) for i, y in S], "rows": idx,
            "mult": [pt.mults[i][3] for i in idx],
            "gram": [[str(x) for x in row] for row in hs],
            "one_state": [str(x) for x in one], "sum_one_state": str(sum(one, F(0))),
            "cs_bound": str(F(4, 9) * len(idx) ** 2 / tot) if tot else None,
            "price": str(price),
            "sectors": [secs[i] for i in idx] if secs else None, "lattice_gram": lat, **anat}


# --------------------------------------- R520 points of the balanced form 1^7 2^-5 3^-5 6^7


E8_B2 = {  # B2 planes (block coordinates) with B3 = the A2(-2) atom (core_trinification.E8_B3)
    "A2^2+D4+E6+E8": ((-2, -3, -3, -5), (-2, -2, -3, -3)),
    "D4+E7+E8": ((-2, -3, -4, -5), (-2, -3, -3, -5)),
    "A2+D4+E6+E8": ((-2, -3, -4, -5), (-1, -3, -2, -5)),
    "D4+E8^2": ((-2, -3, -4, -5), (-1, -2, -2, -4)),
    "A1+D4+E6+E8": ((-2, -3, -4, -5), (0, -1, 0, -2)),
}


def build_balanced_point(name: str) -> dict:
    """chi-free chiral spectrum (core-21 method, Gepner helicity classes) at an R520 point of the
    balanced form with B3 = A2(-2) and B2 = E8_B2[name], with the invariant form and the simple
    roots of g0 in the rational weight basis: the format of core_thirty.TRI_DATA. Also the
    cubic anomaly of every factor of rank >= 2 (R555: at D4 + E7 + E8 the su(6) is anomalous,
    so these chi-free spectra carry that caveat)."""
    from functools import cache

    from strings4d import core_trinification as tri
    from strings4d import core_twentysix as c26

    k = c26.BALANCED
    pname = "R520-" + name
    c26.POINTS[pname] = {**c26.gepner_block_planes(k), "B3": tri.E8_B3, "B2": E8_B2[name]}
    m = c26.point_c21(pname, k)
    if not hasattr(m.ct.fixed_subalgebra, "cache_info"):
        m.ct.ad_matrices = cache(m.ct.ad_matrices)
        m.ct.fixed_subalgebra = cache(m.ct.fixed_subalgebra)
    cw = c26.chiral_weights(pname, k)
    labs = {s: [m.labels(mu, k) for mu in ws] for s, ws in cw.items()}
    gf = m.g0_factors(k)["factors"]
    sp_ = {"cw": cw, "labs": labs, "factors": [(f["type"], f["rank"]) for f in gf], "m": m}
    w = np.array([mu for s in cw for mu in cw[s]], dtype=complex)
    rows: list[int] = []
    for i in range(len(w)):
        if np.linalg.matrix_rank(w[rows + [i]], tol=1e-6) > len(rows):
            rows.append(i)
    binv = np.linalg.inv(w[rows])
    cart = m.ct.gauge_algebra(k)["cartan"]
    bf = c26.invariant_form(m, k)
    g = np.array([[bf(cart[:, i], cart[:, j]) for j in range(cart.shape[1])]
                  for i in range(cart.shape[1])])
    kf = 2 * binv.T @ g @ binv

    def fr(x, d=100000):
        f = F(float(np.real(x))).limit_denominator(d)
        assert abs(float(f) - np.real(x)) < 1e-8 and abs(np.imag(x)) < 1e-8
        return str(f)

    labs_all = [lb for s in labs for lb in labs[s]]
    q = tri.real_weights(cw)
    out = {"name": name, "factors": [list(f) for f in sp_["factors"]],
           "labels": [[list(x) for x in lb] for lb in labs_all],
           "sectors": [s for s in cw for _ in cw[s]],
           "q": [[fr(v, 1000) for v in row] for row in q],
           "kform": [[fr(x) for x in row] for row in kf],
           "roots": [[[fr(x) for x in (np.array(a) @ binv)] for a in f["simple"]]
                     for f in gf]}
    out["anomaly"] = balanced_anomalies(out)
    return out


def balanced_anomalies(raw: dict) -> list:
    """Tr h^3 over the chiral states for a generic Cartan element h of every factor of rank >= 2,
    with h a combination of its simple roots (charges q . K . root)."""
    kq = np.linalg.inv(np.array([[float(F(x)) for x in r] for r in raw["kform"]]))
    q = (np.array([[float(F(x)) for x in r] for r in raw["q"]]) if "q" in raw
         else np.array(raw["q12"], dtype=float) / 12)
    out = []
    for rs in raw["roots"]:
        if len(rs) < 2:
            out.append(None)
            continue
        cf = np.array([1, 2, 3, 5, 7, 11, 13, 17][:len(rs)], dtype=float)
        h = cf @ np.array([[float(F(x)) for x in a] for a in rs])
        ch = q @ kq @ h
        out.append(round(float(np.sum(ch ** 3)), 6))
    return out


def bal_point(raw: dict, colour: tuple, weak: tuple, tr_zero: bool = True) -> c30.Point:
    """core_thirty.Point at a balanced-form point (raw = build_balanced_point output): colour =
    simple roots (i, i + 1) of factor colour[0] (colour = (f, i)); su(2)_L = simple root weak[1]
    of factor weak[0] (commuting with the colour roots). Hidden singlets: label 0 in every
    factor other than the colour and weak factors."""
    kq = [[F(x) for x in r] for r in raw["kform"]]
    labs = [tuple(tuple(x) for x in lb) for lb in raw["labels"]]
    qs = ([tuple(F(x) for x in r) for r in raw["q"]] if "q" in raw
          else [tuple(F(x, 12) for x in r) for r in raw["q12"]])
    fc, ic = colour
    fw, iw = weak
    roots = [[F(x) for x in raw["roots"][fc][ic]], [F(x) for x in raw["roots"][fc][ic + 1]],
             [F(x) for x in raw["roots"][fw][iw]]]
    hidden = [f for f in range(len(raw["factors"])) if f not in (fc, fw)]
    sect = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}
    ws, ok = [], []
    for lb, qq, s in zip(labs, qs, raw["sectors"], strict=True):
        ws.append((qq, (lb[fc][ic], lb[fc][ic + 1]), lb[fw][iw], sect.get(s, s)))
        ok.append(all(not any(lb[f]) for f in hidden))
    ta = tuple(sum((r[j] for r in qs), F(0)) for j in range(len(qs[0])))
    pt = c30._reduce(f"{raw['name']}[{colour},{weak}]", ws, kq, roots, ta, ok, tr_zero,
                     {"states": len(ws), "colour": colour, "weak": weak})
    pt.info["full_metric"], pt.info["t_A"] = kq, ta
    return _attach_sectors(pt, ws, roots, len(kq))


def e7_raw() -> dict:
    """The E7 point of core-28 (core_twentyeight_e7.json) in the format of bal_point."""
    import json

    from strings4d import core_twentyeight as c28

    raw = json.loads(c28.DATA.read_text())
    return {"name": "E6^2+E7", "factors": [[t, len(cm)] for t, cm in raw["factors"]],
            "labels": [s[2] for s in raw["states"]], "sectors": [s[0] for s in raw["states"]],
            "q": [s[3] for s in raw["states"]], "kform": raw["kform"], "roots": raw["roots"]}


def bal_embeddings(raw: dict) -> list:
    """(colour, weak) choices at a balanced point: colour = two adjacent long simple roots
    (i, i + 1 in the stored numbering) of a level-1 factor; weak = a long simple root orthogonal
    to both. For another factor one root suffices (its Weyl group relates them). Inside the colour
    factor (su(n): the commutant of the colour A2 contains an su(n - 3) whose roots are all
    Weyl-conjugate) we take the orthogonal simple root nearest to the colour pair in the Dynkin
    diagram, so that colour + weak + the path between them is an su(5) (the SU(5) embedding)."""
    kq = np.linalg.inv(np.array([[float(F(x)) for x in r] for r in raw["kform"]]))
    rts = [[np.array([float(F(x)) for x in a]) for a in rs] for rs in raw["roots"]]

    def ip(x, y):
        return 2 * float(x @ kq @ y)

    out = []
    for fc, rs in enumerate(rts):
        if len(rs) < 2 or abs(ip(rs[0], rs[0]) - 2) > 1e-6:
            continue
        pair = next(((i, i + 1) for i in range(len(rs) - 1)
                     if abs(ip(rs[i], rs[i + 1]) + 1) < 1e-6
                     and abs(ip(rs[i], rs[i]) - 2) < 1e-6
                     and abs(ip(rs[i + 1], rs[i + 1]) - 2) < 1e-6), None)
        if pair is None:
            continue
        n = len(rs)
        adj = {i: [j for j in range(n) if j != i and abs(ip(rs[i], rs[j])) > 1e-6]
               for i in range(n)}
        dist = {pair[0]: 0, pair[1]: 0}
        frontier = list(pair)
        while frontier:
            nxt = []
            for i in frontier:
                for j in adj[i]:
                    if j not in dist:
                        dist[j] = dist[i] + 1
                        nxt.append(j)
            frontier = nxt
        for fw, ws in enumerate(rts):
            cands = [iw for iw, r in enumerate(ws) if abs(ip(r, r) - 2) < 1e-6
                     and not (fw == fc and iw in pair)
                     and (fw != fc or all(abs(ip(r, rs[x])) < 1e-6 for x in pair))]
            if not cands:
                continue
            iw = min(cands, key=lambda c: dist.get(c, 99)) if fw == fc else cands[0]
            out.append(((fc, pair[0]), (fw, iw)))
    return out


# ------------------------------- R621-R622: three families at D4 + E7 + E8 inside su(6)_1


SU6_COLOUR, SU6_WEAK = (0, 0), (0, 3)   # simple roots 0, 1 (colour) and 3 (su(2)_L) of su(6)
# stored su(6) simple roots are not in chain order: the chain is 3 - 2 - 0 - 1 - 4, so colour
# {0, 1} and su(2)_L {3} sit inside the su(5) of roots {3, 2, 0, 1} (the SU(5) embedding)
SU6_FLAT = ((275, F(1, 6)), (272, F(1, 6)), (273, F(1, 6)), (287, F(-2, 3)), (274, F(1, 6)),
            (276, F(1, 3)))   # optimal 3-family flat (CP-conjugate reading)
SU5_BREAKERS = (74, 76, 78, 79, 101)   # SM-singlet multiplets charged under su(5) / SM


def tri_raw() -> dict:
    import json

    raw = json.loads(c30.TRI_DATA.read_text())
    raw["name"] = "D4+E7+E8"
    return raw


def su6_point(conj: bool = True) -> c30.Point:
    """D4 + E7 + E8 with colour and su(2)_L inside su(6)_1 (SU(5)-like), CP-conjugate reading."""
    pt = bal_point(tri_raw(), SU6_COLOUR, SU6_WEAK)
    return c30.conjugate(pt) if conj else pt


def full_y(raw: dict, colour: tuple, weak: tuple, x: list) -> list:
    """Full-space hypercharge vector c = sum_j x_j b_j (b_j: basis of the reduced x-space)."""
    fc, ic = colour
    fw, iw = weak
    roots = [[F(v) for v in raw["roots"][fc][ic]], [F(v) for v in raw["roots"][fc][ic + 1]],
             [F(v) for v in raw["roots"][fw][iw]]]
    basis = c30.nullspace(roots, len(raw["kform"]))
    return [sum((x[j] * basis[j][k] for j in range(len(x))), F(0))
            for k in range(len(raw["kform"]))]


def net_sm(pt: c30.Point, x: list) -> dict:
    """Net SM content N(R) - N(Rbar) > 0 at hypercharge x: {(colour hw, 2 T, Y): count}."""
    net = Counter()
    for hw, nl, r, mult in pt.mults:
        y = c30._dot(r, x)
        net[(hw, nl, y)] += mult
        net[((hw[1], hw[0]), nl, -y)] -= mult
    return {k: v for k, v in net.items() if v > 0}


def cubic_u1_traces(raw: dict, trials: int = 4, seed: int = 1) -> list:
    """Tr (q.x)(q.z)(q.u) over the chiral states for random integer Cartan directions with
    Tr q = 0 (orthogonal to t_A in the pairing): zero for an anomaly-free spectrum (every
    non-anomalous U(1), including the Cartans of the non-abelian factors). Exact rationals."""
    qs = ([[F(v) for v in r] for r in raw["q"]] if "q" in raw
          else [[F(v, 12) for v in r] for r in raw["q12"]])
    n = len(qs[0])
    ta = [sum((r[j] for r in qs), F(0)) for j in range(n)]
    tt = c30._dot(ta, ta)
    rng = np.random.default_rng(seed)

    def rnd():
        v = [F(int(a)) for a in rng.integers(-5, 6, n)]
        c = c30._dot(v, ta) / tt
        return [a - c * b for a, b in zip(v, ta, strict=True)]

    out = []
    for _ in range(trials):
        x, z, u = rnd(), rnd(), rnd()
        out.append(sum((c30._dot(r, x) * c30._dot(r, z) * c30._dot(r, u) for r in qs), F(0)))
    return out


def su6_roots(raw: dict, f: int = 0) -> list:
    """Positive roots of the su(6) factor f (rational, q-coordinates), by closure."""
    kinv = sp.Matrix([[sp.Rational(str(v)) for v in r] for r in raw["kform"]]).inv()
    simple = [sp.Matrix([sp.Rational(str(v)) for v in a]) for a in raw["roots"][f]]

    def n2(v):
        return 2 * (v.T * kinv * v)[0, 0]

    pos = list(simple)
    grown = True
    while grown:
        grown = False
        for a in list(pos):
            for b in simple:
                c = a + b
                if n2(c) == 2 and c not in pos:
                    pos.append(c)
                    grown = True
    return pos


def su5_unbroken_roots(raw: dict, y: list) -> dict:
    """Positive su(6) roots orthogonal (pairing 2 w K^-1 r) to every SM-singlet weight state with
    Y = 0 (colour labels 0, su(2)_L label 0): roots that no SM- and Y-preserving vev can break
    (level-1 su(6) matter is minuscule, so a zero pairing means a singlet of that su(2))."""
    kinv = sp.Matrix([[sp.Rational(str(v)) for v in r] for r in raw["kform"]]).inv()
    pos = su6_roots(raw)
    fc, ic = SU6_COLOUR
    fw, iw = SU6_WEAK
    qs = [sp.Matrix([sp.Rational(v, 12) for v in r]) for r in raw["q12"]]
    yv = sp.Matrix([sp.Rational(str(v)) for v in y])
    allowed = [q for q, lb in zip(qs, raw["labels"], strict=True)
               if lb[fc][ic] == 0 and lb[fc][ic + 1] == 0 and lb[fw][iw] == 0
               and (q.T * yv)[0, 0] == 0]
    unb = [r for r in pos if all((q.T * kinv * r)[0, 0] == 0 for q in allowed)]
    return {"positive_roots": len(pos), "allowed_states": len(allowed), "unbroken": len(unb)}



def gut_obstruction(raw: dict, colour: tuple, weak: tuple, conj: bool, S: tuple,
                    families: int = 3, run_floors: bool = True) -> dict:
    """For colour and su(2)_L inside one level-1 factor (su(n >= 5)): the su(5) of simple roots on
    the Dynkin path joining them, its 6 leptoquark roots, the SM-singlet Y = 0 weights at the
    optimal flat S (pairing with leptoquark roots: if none, no SM-preserving vacuum breaks
    SU(5)), and the k_Y floor with each leptoquark-charged SM-singlet multiplet forced to Y = 0
    (a necessary step to break SU(5) with that Y)."""
    fc, ic = colour
    fw, iw = weak
    assert fc == fw
    kinv = sp.Matrix([[sp.Rational(str(v)) for v in r] for r in raw["kform"]]).inv()
    simple = [sp.Matrix([sp.Rational(str(v)) for v in a]) for a in raw["roots"][fc]]
    n = len(simple)
    adj = {i: [j for j in range(n) if j != i and (simple[i].T * kinv * simple[j])[0, 0] != 0]
           for i in range(n)}
    # shortest path from the colour pair to the weak root in the Dynkin diagram
    start = {ic, ic + 1}
    prev, frontier, seen = {}, list(start), set(start)
    while iw not in seen:
        nxt = []
        for i in frontier:
            for j in adj[i]:
                if j not in seen:
                    seen.add(j)
                    prev[j] = i
                    nxt.append(j)
        frontier = nxt
    path, j = {iw}, iw
    while j not in start:
        j = prev[j]
        path.add(j)
    sub = sorted(start | path)
    pos = su6_roots(raw, fc)

    def in_span(r, idx):
        a = sp.Matrix.hstack(*[simple[i] for i in idx])
        try:
            a.gauss_jordan_solve(r)
            return True
        except ValueError:
            return False

    sm = [r for r in pos if in_span(r, [ic, ic + 1]) or in_span(r, [iw])]
    lq = [r for r in pos if in_span(r, sub) and r not in sm]
    pt = bal_point(raw, colour, weak)
    p = c30.conjugate(pt) if conj else pt
    v = c30.verify(p, S, None, families)
    x = v["x"]
    y = full_y(raw, colour, weak, [-a for a in x] if conj else x)
    qs = ([[F(a) for a in r] for r in raw["q"]] if "q" in raw
          else [[F(a, 12) for a in r] for r in raw["q12"]])
    qm = [sp.Matrix([sp.Rational(str(a)) for a in r]) for r in qs]
    yv = sp.Matrix([sp.Rational(str(a)) for a in y])
    labs = raw["labels"]

    def smsing(lb):
        return lb[fc][ic] == 0 and lb[fc][ic + 1] == 0 and lb[fw][iw] == 0

    zero = [q for q, lb in zip(qm, labs, strict=True) if smsing(lb) and (q.T * yv)[0, 0] == 0]
    unbroken_lq = [r for r in lq if all((q.T * kinv * r)[0, 0] == 0 for q in zero)]
    basis = c30.nullspace([[F(a) for a in raw["roots"][fc][ic]],
                           [F(a) for a in raw["roots"][fc][ic + 1]],
                           [F(a) for a in raw["roots"][fw][iw]]], len(raw["kform"]))
    rowidx = {r: i for i, (hw, nl, r, _) in enumerate(pt.mults) if hw == (0, 0) and nl == 0}
    breakers = set()
    for q, qq, lb in zip(qm, qs, labs, strict=True):
        if not smsing(lb):
            continue
        r = tuple(c30._dot(qq, b) for b in basis)
        if r in rowidx and any((q.T * kinv * b)[0, 0] != 0 for b in lq):
            breakers.add(rowidx[r])
    out = {"price": str(v["exact"]), "attained": v["attained"], "su5_simple": sub,
           "leptoquark_roots": len(lq), "unbroken_leptoquark": len(unbroken_lq),
           "net": {str(k): c for k, c in net_sm(p, x).items()},
           "free_charges": {str(k): c for k, c in c30.light_charges(p, x).items()},
           "breakers": sorted(breakers)}
    if run_floors:
        fl = {}
        for i in sorted(breakers):
            r = c30.floor(p, families, extra=((i, F(0)),))
            fl[i] = None if r.get("exact") is None else str(r["exact"])
        out["breaker_floors"] = fl
        vals = [F(a) for a in fl.values() if a is not None]
        out["min_breaking_floor"] = str(min(vals)) if vals else None
    return out


def factor_net(raw: dict, f: int = 0) -> dict:
    """Net irreps N(R) - N(Rbar) > 0 of factor f (an A_n) from the weight labels, with the
    conjugation read off the Dynkin diagram of the stored simple roots (which need not be in
    chain order). Returns {'net': {labels: n}, 'naive': the same with reversed labels (the
    convention of scripts/core28_d4e7e8.py, right only in chain order)}."""
    from strings4d import core_twentyone as c21

    kinv = np.linalg.inv(np.array([[float(F(v)) for v in r] for r in raw["kform"]]))
    rts = [np.array([float(F(v)) for v in a]) for a in raw["roots"][f]]
    n = len(rts)
    cm = np.array([[int(round(2 * (a @ kinv @ b) / (b @ kinv @ b))) for b in rts] for a in rts])
    # chain order: start from an end node (one neighbour) and walk
    nb = {i: [j for j in range(n) if j != i and cm[i, j]] for i in range(n)}
    chain = [next(i for i in range(n) if len(nb[i]) <= 1)]
    while len(chain) < n:
        chain.append(next(j for j in nb[chain[-1]] if j not in chain))
    perm = {chain[k]: chain[n - 1 - k] for k in range(n)}
    inv = np.linalg.inv(cm)
    wts = Counter(tuple(lb[f]) for lb in raw["labels"])
    dec, fw = Counter(), {}
    while wts:
        top = max(wts, key=lambda t: (float(np.sum(inv @ np.array(t))), t))
        mlt = wts[top]
        dec[top] += mlt
        if top not in fw:
            fw[top] = c21._freudenthal(cm, top)
        for w, mm in fw[top].items():
            wts[tuple(w)] -= mlt * mm
        wts = Counter({k: v for k, v in wts.items() if v})
    out = {}
    for name, cj in (("net", lambda t: tuple(t[perm[i]] for i in range(n))),
                     ("naive", lambda t: tuple(reversed(t)))):
        net = Counter()
        for hw, mlt in dec.items():
            net[hw] += mlt
            net[cj(hw)] -= mlt
        out[name] = {k: v for k, v in net.items() if v > 0}
    out["chain"] = chain
    return out
