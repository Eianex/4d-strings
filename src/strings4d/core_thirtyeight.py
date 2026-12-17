"""R730-R736: the hypercharge ladder when fractional charges are confined by a hidden group
(core-38). Generalises R720 (core_thirtyseven) from "no fractional charge" to "every fractional
charge is carried by the centre of a confining hidden group".

Author: opus-5.5-high (2026-12-17). Note: notes/core-38.md. Lean (arithmetic):
lean/FourDStrings/HyperchargeGlueHidden.lean.

Conventions (as core_thirtyseven): roots have length^2 2, a state of weight p has hypercharge
p . Y, k_Y = 2 |Y|^2 (SU(5): 5/3).

R730 (theorem). Gamma even self-dual (Euclidean or Lorentzian), S = A2 + A1 (colour, su(2)_L)
and H (hidden, simply laced, level 1) root sublattices, S + H primitive, Y left-moving and
orthogonal to S + H. Suppose there is a class c of H*/H (a centre element of the hidden group)
such that every x in Gamma obeys Y . x + t(x)/3 + d(x)/2 + <c, x> in Z (fractional charges are
exactly compensated by the hidden centre: confinement with no free fractional charge). Then
    h_J = 1/3 + 1/4 + h_c + k_Y/4  is an integer,
where h_c = mu(c)/2 is the conformal weight of the hidden simple current of class c (mu(c) the
shortest norm of the class). So k_Y = k_min(h_c) + 4 m, m >= 0, with
    k_min(h) = the smallest positive number congruent to -7/3 - 4 h modulo 4.
c = 0 gives R720 (5/3 + 4 m). The minimum is attained only by a lattice vector v of norm
mu_w + |Y|^2, mu_w = 7/6 + mu(c): a root (a gauge boson joining colour, su(2)_L and H: a
GUT-like enhancement that must be broken) iff mu(c) < 5/6, i.e. only for c = 0 (SU(5)) among
the window classes. Higher levels / non-simply-laced factors: the same with the simple-current
weight h_c (CFT version, physical argument).

R731 (window). With hidden centres from the primes 2 and 3 (su(2), su(3), su(4), su(6),
so(2n), E6, E7 and products), 4 h_c is in Z/6, so k_Y is in Z/6, and
    1.26 <= k_Y <= 1.7  iff  k_Y in {4/3, 3/2, 5/3}  iff  h_c = 1/12, 1/24, 0 (mod 1),
with no root (no GUT gauge boson) in the first two cases and for c != 0 in the third.
"""

from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

F = Fraction
DATA = Path(__file__).resolve().parents[2] / "tests" / "data"
SM_WEIGHT = F(1, 3) + F(1, 4)        # colour 3bar current (1/3) + su(2)_L doublet current (1/4)
WINDOW = (F(126, 100), F(17, 10))


def _frac(x: F) -> F:
    return x - math.floor(x)


# ------------------------------------------------------------- R730: simple-current weights


def classes(group: str, level: int = 1) -> list:
    """Centre classes of a hidden factor and the conformal weights h of their simple currents
    (Schellekens-Yankielowicz; Di Francesco et al. ch. 17): su(n)_k: k a (n-a) / (2n);
    so(2n)_k: vector k/2, spinors k n/8; so(2n+1)_k: k/2; sp(2n)_k: k n/4; E6_k: 2k/3 (two);
    E7_k: 3k/4; E8: none. At level 1 (simply laced) h = (shortest norm of the class)/2.
    group: 'su(n)', 'so(m)', 'sp(m)', 'E6', 'E7', 'E8'. Returns [(label, h)]."""
    k = F(level)
    if group.startswith("su("):
        n = int(group[3:-1])
        return [(a, k * a * (n - a) / (2 * n)) for a in range(n)]
    if group.startswith("so("):
        m = int(group[3:-1])
        if m % 2:
            return [(0, F(0)), ("v", k / 2)]
        n = m // 2
        return [(0, F(0)), ("v", k / 2), ("s", k * n / 8), ("c", k * n / 8)]
    if group.startswith("sp("):
        n = int(group[3:-1]) // 2
        return [(0, F(0)), (1, k * n / 4)]
    return {"E6": [(0, F(0)), (1, 2 * k / 3), (2, 2 * k / 3)],
            "E7": [(0, F(0)), (1, 3 * k / 4)], "E8": [(0, F(0))]}[group]


def kmin(h: F) -> F:
    """Smallest positive k_Y with h_J = 7/12 + h + k_Y/4 integer (-7/3 - 4h mod 4, in (0, 4])."""
    r = (-F(7, 3) - 4 * F(h)) % 4
    return r if r else F(4)


def on_ladder(k: F, h: F) -> bool:
    """k_Y allowed by the glue of hidden weight h (R730): k = kmin(h) + 4 m, m >= 0."""
    m = (F(k) - kmin(h)) / 4
    return m >= 0 and m.denominator == 1


def required_h(k: F) -> F:
    """The hidden weight (mod 1) a value k_Y needs: h = -(7/3 + k)/4 mod 1."""
    return _frac(-(F(7, 3) + F(k)) / 4)


def is_root(h: F) -> bool:
    """Level 1: the minimum is reached by a root (GUT-like gauge boson) iff mu_w = 7/6 + 2h < 2."""
    return F(7, 6) + 2 * F(h) < 2


GROUPS_23 = ("su(2)", "su(3)", "su(4)", "su(6)", "so(8)", "so(10)", "so(12)", "so(14)",
             "so(16)", "E6", "E7")


def ladder_table(groups: tuple = GROUPS_23) -> list:
    """R730 per single hidden factor (level 1): every centre class, its h, k_min, whether k_min
    is in the window 1.26-1.7 and whether it needs a root (GUT-like gauge boson)."""
    out = [{"group": "-", "class": 0, "h": F(0), "kmin": kmin(F(0)), "root": True,
            "window": _in_window(kmin(F(0)))}]
    for g in groups:
        for lab, h in classes(g):
            if lab == 0:
                continue
            km = kmin(h)
            out.append({"group": g, "class": lab, "h": h, "kmin": km, "root": is_root(h),
                        "window": _in_window(km)})
    return out


def _in_window(k: F) -> bool:
    return WINDOW[0] <= k <= WINDOW[1]


def combos(factors: list) -> list:
    """All centre elements of a product of hidden factors [(group, level)]: [(labels, h)]."""
    lists = [classes(g, lv) for g, lv in factors]
    return [(tuple(lab for lab, _ in c), sum((h for _, h in c), F(0)))
            for c in itertools.product(*lists)]


def window_glue(factors: list) -> dict:
    """R731 at a given hidden content: the k_Y values of the window allowed by some glue class,
    with an example class and whether it is root-free (no GUT boson)."""
    out: dict = {}
    for labs, h in combos(factors):
        km = kmin(h)
        if _in_window(km):
            nontriv = any(lab != 0 for lab in labs)
            prev = out.get(str(km))
            entry = {"k": km, "h": h, "class": labs, "root_free": nontriv and not is_root(h)}
            if prev is None or (entry["root_free"] and not prev["root_free"]):
                out[str(km)] = entry
    return out


def window_theorem() -> dict:
    """R731 checked on the grid: for 24 h in Z (primes 2 and 3 at level 1), the window values
    and the h (mod 1) that give them."""
    hits = {}
    for n in range(24):
        h = F(n, 24)
        if _in_window(kmin(h)):
            hits[str(h)] = kmin(h)
    grid = {_frac(h) for g in GROUPS_23 for _, h in classes(g)}
    return {"window": hits, "grid_ok": all((24 * h).denominator == 1 for h in grid)}


# ------------------------------------------------------------------- R732: data on the ladder


def _parse_factor(f) -> tuple:
    name, lv = f
    return name, int(round(lv))


def sweep_ladder() -> list:
    """core32_sweep.json: every finished 3-family floor, the hidden weight it needs, and whether
    the point's g0 (all factors, a superset of the hidden group) has such a glue class."""
    d = json.loads((DATA / "core32_sweep.json").read_text())
    bal = {"D4+E7+E8": D4E7E8_HIDDEN}
    out = []
    for r in d["rows"]:
        if r.get("floor3") in (None, "cap"):
            continue
        k = F(r["floor3"])
        facs = ([_parse_factor(f) for f in d["classes"][r["point"]]["g0"]["factors"]]
                if r["point"] in d["classes"] else bal.get(r["point"]))
        need = required_h(k)
        ok = None if facs is None else any(_frac(h) == need for _, h in combos(facs))
        out.append({"point": r["point"], "emb": r["emb"], "k": k, "need_h": need,
                    "glue_available": ok, "trivial_glue": need == 0})
    return out


ASTRA_POINTS = {
    # Astra's line (E6^4 points), unbroken hidden groups from the centre audit (FastQuant):
    # R534 / R644 37/15: hidden su(3) x su(5) x su(5); R474 (k = 2): two su(2), su(3)',
    # su(3) x su(2) (centralizer in su(6)), E6. Matching centre elements found by
    # scratch run of astra_line21.FastQuant (see note): 37/15 -> colour 3bar, su(3) trivial,
    # su(5) class +-1 twice (h = 0 + 2/5 + 2/5); R474 -> none.
    "37/15": {"k": F(37, 15), "hidden": [("su(3)", 1), ("su(5)", 1), ("su(5)", 1)],
              "audit_match_h": F(4, 5), "audit_pass": True},
    "2 (R474)": {"k": F(2), "hidden": [("su(2)", 1), ("su(2)", 1), ("su(3)", 1), ("su(3)", 1),
                                       ("su(2)", 1), ("E6", 1)],
                 "audit_match_h": None, "audit_pass": False},
}


def astra_check() -> dict:
    """R733: the astra-line values against the ladder: 37/15 needs h = 4/5 (Z5: su(5) glue,
    outside the primes 2 and 3) and the audit's matching element has exactly that weight;
    19/9 needs h = 8/9 (no factor of the E6^4 points has a Z9 current: must leave free charges,
    as R534 found); k = 2 needs h = 11/12 (available: the ladder allows it, the audit still fails:
    necessary, not sufficient)."""
    out = {}
    for name, p in ASTRA_POINTS.items():
        need = required_h(p["k"])
        avail = sorted({str(_frac(h)) for _, h in combos(p["hidden"])})
        out[name] = {"need_h": need, "available": str(need) in avail,
                     "audit_h_ok": (p["audit_match_h"] is None
                                    or _frac(p["audit_match_h"]) == need),
                     "h_J": (SM_WEIGHT + p["audit_match_h"] + p["k"] / 4
                             if p["audit_match_h"] is not None else None),
                     "audit_pass": p["audit_pass"]}
    out["19/9"] = {"need_h": required_h(F(19, 9)),
                   "needs_Z9": (9 * required_h(F(19, 9))).denominator == 1
                   and (3 * required_h(F(19, 9))).denominator != 1}
    return out


def z3_check() -> dict:
    """R721's 7/6 at the Z3 orbifold needs h = 1/8 (mod 1); the hidden groups commuting with SM
    there (su(3) family, the su(3) of E6 commuting with colour x su(2)_L, E8) give only
    h in {0, 1/3, 2/3}: so 7/6 must leave free fractional charges (seen: 68 weights, singlets
    with Y = 3/4). Window there: only 5/3 with c = 0 (SU(5))."""
    hid = [("su(3)", 1), ("su(3)", 1), ("E8", 1)]
    need = required_h(F(7, 6))
    return {"need_h": need,
            "available": any(_frac(h) == need for _, h in combos(hid)),
            "window": {k: (v["class"], v["root_free"]) for k, v in window_glue(hid).items()}}


def z6i_check() -> dict:
    """core35_z6i.json quantised floors (integer charge on free singlets) against R720/R730:
    values needing trivial glue are on the c = 0 ladder."""
    d = json.loads((DATA / "core35_z6i.json").read_text())
    vals = sorted({F(r["Qu_quant"]) for r in d["quant"] if r.get("Qu_quant")})
    return {str(v): {"need_h": required_h(v), "c0_ladder": on_ladder(v, F(0))} for v in vals}


# ------------------------------------------------------ R734: confined floor at D4 + E7 + E8


def factor_data(raw: dict) -> list:
    """Per g0 factor of a balanced-form raw point: level (2 / |alpha|^2 in the invariant form),
    inverse Cartan matrix, and its centre classes {row of A^-1 mod 1: (node, h)} with the
    lightest representative node; h = level * (A^-1)_jj / 2 (simply laced)."""
    import sympy as sp

    ki = sp.Matrix([[sp.Rational(str(v)) for v in r] for r in raw["kform"]]).inv()
    out = []
    for rs in raw["roots"]:
        vs = [sp.Matrix([sp.Rational(str(x)) for x in a]) for a in rs]
        g = [[2 * (u.T * ki * w)[0, 0] for w in vs] for u in vs]
        lv = 2 / max(g[i][i] for i in range(len(vs)))
        cm = sp.Matrix([[2 * g[i][j] / g[j][j] for j in range(len(vs))]
                        for i in range(len(vs))])
        ai = cm.inv()
        rows = [[F(str(ai[j, i])) for i in range(len(vs))] for j in range(len(vs))]
        cls: dict = {}
        for j, row in enumerate(rows):
            key = tuple(_frac(x) for x in row)
            if not any(key):
                continue
            h = F(str(lv)) * rows[j][j] / 2
            if key not in cls or h < cls[key][1]:
                cls[key] = (j, h)
        out.append({"level": F(str(lv)), "ainv": rows, "classes": cls})
    return out


def confined_point(raw: dict, colour: tuple, weak: tuple, glue: dict, conj: bool = True):
    """core_thirty.Point with every state listed for quantisation modulo the hidden centre:
    allowed Y = SM offset + chi (mod 1), chi(state) = sum over glued factors f of the centre
    phase of its Dynkin labels a under the coweight of node glue[f]: sum_i a_i (A_f^-1)_{j i}.
    Glued factors must stay unbroken: their simple roots are fixed rows (Y orthogonal).
    Returns (pt, chi)."""
    from strings4d import core_thirty as c30

    kq = [[F(x) for x in r] for r in raw["kform"]]
    labs = [tuple(tuple(x) for x in lb) for lb in raw["labels"]]
    qs = ([tuple(F(x) for x in r) for r in raw["q"]] if "q" in raw
          else [tuple(F(x, 12) for x in r) for r in raw["q12"]])
    fc, ic = colour
    fw, iw = weak
    roots = [[F(x) for x in raw["roots"][fc][ic]], [F(x) for x in raw["roots"][fc][ic + 1]],
             [F(x) for x in raw["roots"][fw][iw]]]
    fd = factor_data(raw)
    sect = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}
    ws, chis = [], []
    for lb, qq, s in zip(labs, qs, raw["sectors"], strict=True):
        ws.append((qq, (lb[fc][ic], lb[fc][ic + 1]), lb[fw][iw], sect.get(s, s)))
        chis.append(_frac(sum((sum((F(a) * x for a, x in zip(lb[f], fd[f]["ainv"][j],
                                                                 strict=True)), F(0))
                               for f, j in glue.items() if j is not None), F(0))))
    ta = tuple(sum((r[j] for r in qs), F(0)) for j in range(len(qs[0])))
    pt = c30._reduce(f"{raw['name']}[glue {glue}]", ws, kq, roots, ta, [True] * len(ws), True,
                     {"states": len(ws)})
    basis = c30.nullspace(roots, len(kq))

    def red(w):
        return tuple(c30._dot(w, b) for b in basis)

    for f, j in glue.items():
        if j is not None:
            for a in raw["roots"][f]:
                pt.fixed.append(red([F(x) for x in a]))
    bychi: dict = {}
    for (w, _, _, _), ch in zip(ws, chis, strict=True):
        if bychi.setdefault(red(w), ch) != ch:
            raise AssertionError("hidden class not constant on a reduced row")
    chi = [bychi[r] for _, _, r, _ in pt.mults]
    if conj:
        pt = c30.conjugate(pt)
        chi = [_frac(-c) for c in chi]
    return pt, chi


def glue_classes(raw: dict, hidden: list) -> list:
    """All glue choices on the hidden factors: [({factor: node or None}, h)], one per +- pair
    (the conjugate class gives the same floor with the conjugate reading)."""
    fd = factor_data(raw)
    opts = [[(None, F(0))] + sorted(fd[f]["classes"].values()) for f in hidden]
    seen, out = set(), []
    for c in itertools.product(*opts):
        g = {f: j for f, (j, _) in zip(hidden, c, strict=True)}
        key = tuple(tuple(fd[f]["classes"] and _row_key(fd[f], j)) for f, j in g.items())
        neg = tuple(tuple(_frac(-x) for x in k) if k else k for k in key)
        if neg in seen:
            continue
        seen.add(key)
        out.append((g, sum((h for _, h in c), F(0))))
    return out


def _row_key(fd: dict, j):
    return () if j is None else tuple(_frac(x) for x in fd["ainv"][j])


def confined_floor(pt, chi: list, families: int = 3, cap: float = 4.0) -> dict:
    """core_thirty.quant_floor with the allowed charges shifted by the hidden-centre character
    chi (one value mod 1 per multiplet): Y in SM offset + chi + Z on every listed state."""
    import numpy as np
    import sympy as sp

    from strings4d import core_thirty as c30

    ql = list(pt.quant)
    rows = [list(pt.mults[i][2]) for i in ql]
    basis: list = []
    for k in range(len(rows)):
        if sp.Matrix([rows[j] for j in basis + [k]]).rank() > len(basis):
            basis.append(k)
    bm = sp.Matrix([[sp.Rational(str(x)) for x in rows[k]] for k in basis])
    allrows = rows + [list(r) for r in pt.fixed]
    coef = []
    for r in allrows:
        try:
            sol = bm.T.gauss_jordan_solve(sp.Matrix([sp.Rational(str(x)) for x in r]))[0]
        except ValueError:
            coef.append(None)
            continue
        coef.append([F(str(v)) for v in sol])
    n = len(basis)

    def off(i):
        return _frac(c30.allowed_charge(*pt.mults[i][:2])[0] + chi[i])

    offs = [off(ql[k]) for k in basis]
    roffs = [off(i) for i in ql]
    mi = np.linalg.inv(np.array([[float(x) for x in r] for r in pt.metric]))
    bf = np.array([[float(x) for x in rows[k]] for k in basis])
    rt = np.linalg.cholesky(np.linalg.inv(bf @ mi @ bf.T)).T
    best = {"price": cap, "S": None, "lattice": 0, "admissible": 0}

    def admissible(q):
        for k, cf in enumerate(coef):
            if cf is None:
                continue
            v = sum((a * b for a, b in zip(cf, q, strict=True)), F(0))
            if k < len(rows):
                if (v - roffs[k]).denominator != 1:
                    return False
            elif v != 0:
                return False
        return True

    def leaf(q):
        best["lattice"] += 1
        if not admissible(q):
            return
        best["admissible"] += 1
        ex = tuple((ql[basis[j]], q[j]) for j in range(n))
        r = c30.floor(pt, families, None, ub=best["price"], extra=ex)
        if r["S"] is not None and r["exact"] < best["price"]:
            best["price"], best["S"] = r["exact"], r["S"]

    def enum(j, q, partial):
        if j < 0:
            leaf(list(q))
            return
        s = sum(rt[j, k] * float(q[k]) for k in range(j + 1, n))
        rem = float(best["price"]) + 1e-9 - partial
        if rem < 0:
            return
        rad = math.sqrt(rem) / abs(rt[j, j])
        c0 = -s / rt[j, j]
        lo = math.ceil(c0 - rad - float(offs[j]))
        hi = math.floor(c0 + rad - float(offs[j]))
        for z in sorted(range(lo, hi + 1), key=lambda z: abs(float(offs[j]) + z - c0)):
            q[j] = offs[j] + z
            t = rt[j, j] * float(q[j]) + s
            enum(j - 1, q, partial + t * t)
        q[j] = F(0)

    enum(n - 1, [F(0)] * n, 0.0)
    out = {"cap": cap, "rank": n, "lattice_points": best["lattice"],
           "admissible": best["admissible"], "S": best["S"], "exact": None}
    if best["S"] is not None:
        v = c30.verify(pt, best["S"], None, families)
        out.update(exact=v["exact"], attained=v["attained"], index=v["index_at_minimiser"],
                   x=v["x"])
    return out


D4E7E8_HIDDEN = [("su(3)", 1), ("su(3)", 1), ("su(3)", 1), ("su(2)", 1), ("su(2)", 3)]
# factor 5 of tri_raw is an A1 whose root has norm 2/3 in the invariant form: su(2) at level 3
# (labels up to 3), simple current h = 3/4. Factors 1-3 (A2) and 4 (A1) have roots of norm 2.


def confined_scan(raw: dict, colour: tuple, weak: tuple, hidden: list, conj: bool,
                  cap: float = 1.7, window_only: bool = False) -> list:
    """R734/R735: exact 3-family floor with charges quantised modulo each hidden glue class (on
    every massless state), below `cap`. Rows: glue, h, k_min, floor (None: nothing below cap),
    whether the floor is on the R730 ladder of its glue."""
    out = []
    for g, h in glue_classes(raw, hidden):
        if window_only and not _in_window(kmin(h)):
            continue
        pt, chi = confined_point(raw, colour, weak, g, conj)
        r = confined_floor(pt, chi, 3, cap)
        out.append({"glue": g, "h": h, "kmin": kmin(h), "exact": r["exact"],
                    "index": r.get("index"), "x": r.get("x"),
                    "on_ladder": None if r["exact"] is None else on_ladder(r["exact"], h)})
    return out


def d4e7e8_confined(glue: dict, conj: bool = True, cap: float = 4.0) -> dict:
    """R734: exact 3-family floor at D4 + E7 + E8 (colour, su(2)_L in su(6)_1) with charges
    quantised modulo the hidden centre class `glue` ({factor: node or None}) on every massless
    state."""
    from strings4d import core_thirtytwo as m

    raw = m.tri_raw()
    pt, chi = confined_point(raw, m.SU6_COLOUR, m.SU6_WEAK, glue, conj)
    r = confined_floor(pt, chi, 3, cap)
    fd = factor_data(raw)
    h = sum((fd[f]["ainv"][j][j] * fd[f]["level"] / 2 for f, j in glue.items()
             if j is not None), F(0))
    r.update(glue=glue, conj=conj, h=h, kmin=kmin(h),
             on_ladder=None if r["exact"] is None else on_ladder(r["exact"], h))
    return r
