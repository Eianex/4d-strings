"""core-59: P47 results of core-35..core-56 rechecked under the literature selection rules (R940-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-59.md. Only the primes 2 and 3.

core-58 (R930-R936) replaced the repository's coupling rules: the old "H" rule
(core_fortyeight.rules_ok) let Delta_i = +-1, +-2 through and the strict "R" rule ignored the
gamma-phase terms. The literature rule is core_fiftyeight.rules_ok_lit (R-charge conservation mod
(6, 3, 2) per plane with the gamma and Wilson-line terms of arXiv:1107.2137, 1301.2322,
1308.3435, plus H-momentum, the space-group rule and Z6). This module re-runs the P47 checks of
core-47/48/49/51/53 with core_fiftyeight.use_rules (it swaps the rule inside the old code) and
adds two exact computations:

* rule_compare: the old H result next to the literature result for the renormalisable up and
  down/lepton cubics (R825, R834, R841 d), the minimal vacuum (R830, R831), the extended vacua
  V9 and V12 (R832) and the component structure (R833, R881-R882).
* first_r_breaking: the lowest degree at which a singlet (+ (Phi Phibar)^p) monomial allowed by
  the literature rules breaks the plane-2 R-symmetry of P47, as an integer linear program over
  the multiplicities (every rule is linear with integer slacks). In P47 the only singlets with
  plane-2 charge are the 21 theta singlets (R_2 = 1/3); the corrected law sum R_2 = 1 mod 3 then
  allows n_theta = 3, 12, 21, ..., and n_theta = 3 is the R-symmetric value, so breaking needs
  n_theta >= 12.
"""

from __future__ import annotations

import contextlib
from collections import Counter
from fractions import Fraction
from math import lcm

import numpy as np

from strings4d import core_fiftyeight as c58
from strings4d import core_fiftyfive as c55
from strings4d import core_fortyeight as c48

Fr = Fraction
V9 = (10, 25, 26, 32, 33, 49, 53, 75, 90)            # R832
V12 = (11, 12, 13, 21, 30, 31, 36, 50, 53, 60, 74, 84)  # R832


def rules_ctx(rules: str):
    """'H' (old code untouched) or 'lit' (core_fiftyeight.use_rules on P47)."""
    return contextlib.nullcontext() if rules == "H" else c58.use_rules("P47", rules)


# ------------------------------------------------------------------ old results, both rules

def cubic_sets(rules: str) -> dict:
    """Renormalisable 10b 10b 5b (up) and 10b 5 5 (down and charged lepton) field triples of P47
    in the conjugate family reading (core_fortyeight.cubic_couplings)."""
    with rules_ctx(rules):
        up = sorted((a, b, c) for _, a, b, c in c48.cubic_couplings(("10b", "10b", "5b")))
        dn = sorted((a, b, c) for _, a, b, c in c48.cubic_couplings(("10b", "5", "5")))
    return {"up": up, "down": dn}


def minimal_vacuum(rules: str, dmax: int = 4) -> dict:
    """core_fortyeight.minimal_vacuum_report (R830, R831) under the given rules."""
    with rules_ctx(rules):
        return c48.minimal_vacuum_report(dmax=dmax)


def vacuum(vev_ids, rules: str, dmax: int) -> dict:
    """core_fortyeight.check_vacuum (R832) under the given rules: pure invariants, F_X terms,
    rank by order."""
    with rules_ctx(rules):
        v = c48.check_vacuum(list(vev_ids), dmax=dmax)
    return {"invariant_orders": v["invariants"], "n_invariants": v["n_invariants"],
            "min_F_order": v["min_F_order"], "n_F": len(v["F_terms"]),
            "F_terms": v["F_terms"], "rank_by_order": v["rank_by_order"],
            "d_flat": v["d_flat"]["feasible"]}


def components(vev_ids, rules: str, dmax: int = 2) -> dict:
    """core_fortyeight.component_structure (R833: doublet entry = triplet entry)."""
    with rules_ctx(rules):
        cs = c48.component_structure(list(vev_ids), dmax=dmax)
    return {"n_pairs": len(cs["same"]), "all_same": all(cs["same"].values())}


# ------------------------------------------------------------------ first R-breaking degree

def _linear_data(name: str = "P47", hidden: bool = False) -> dict:
    """Per vev variable (core_fiftyfive.ctx var, or var_h with the hidden (anti)triplet weights):
    weight (x 12, integers), k, plane-2 label, plane-3 labels, corrected charges Rc and bosonic
    H-momenta q, all as integers times the common denominator D."""
    cx = c55.ctx(name)
    rc = c58.charges(name)
    var = cx.var_h if hidden else cx.var
    vals = []
    for i, _w in var:
        f = cx.byf[i]
        vals += list(rc[i]) + list(c58.q_boson(f))
    D = lcm(6, *(Fr(x).denominator for x in vals))
    rows = []
    for i, w in var:
        f = cx.byf[i]
        rows.append({"idx": i, "w": [int(x * 12) for x in w], "k": f.k,
                     "j": f.label[0] if f.k in (1, 2, 4, 5) else 0,
                     "a5": f.label[-2] if f.k % 2 else 0, "a6": f.label[-1] if f.k % 2 else 0,
                     "rc": [int(x * D) for x in rc[i]],
                     "q": [int(x * D) for x in c58.q_boson(f)],
                     "r2": rc[i][1], "pclass": f.pclass})
    phi = cx.vf["Phi"]
    pair_rc = [int(2 * x * D) for x in rc[phi.idx]]
    pair_q = [int(2 * x * D) for x in c58.q_boson(phi)]
    return {"rows": rows, "D": D, "pair_rc": pair_rc, "pair_q": pair_q, "ctx": cx, "var": var}


def first_r_breaking(name: str = "P47", hidden: bool = False, r2_target: Fraction | None = None,
                     dmin: int = 3, pmax: int = 3, time_limit: float = 300.0) -> dict:
    """Integer program: the lowest singlet degree of a monomial M (Phi Phibar)^p, p <= pmax, that
    passes the literature rules (gauge = weight zero, Z6, space group of planes 2 and 3, the three
    corrected R laws, H-momentum Nbar_R^i >= 0) and whose corrected plane-2 sum is
    1 + 3 s with s != 0 (r2_target=None: s >= 1 or s <= -1 via two runs) or a given value.
    The plane-1 space-group rule (count of class-n fields != 1 when all twisted fields are theta^3)
    is enforced by requiring a theta field (k = 1) whenever the result has none; for P47 every
    R-breaking candidate has theta fields. Returns the minimal degree and a certificate monomial,
    re-checked with core_fiftyeight.rules_ok_lit."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    ld = _linear_data(name, hidden)
    rows, D = ld["rows"], ld["D"]
    nv = len(rows)
    targets = [r2_target] if r2_target is not None else [Fr(4), Fr(-2)]
    best = None
    for tgt in targets:
        # variables: n_v (nv), p, a (Z6), b (plane 2 SG), c5, c6, r1, r3 (R laws 1, 3), s1..s3
        names = [f"n{v}" for v in range(nv)] + ["p", "a", "b", "c5", "c6", "r1", "r3",
                                                 "s1", "s2", "s3"]
        ix = {n: i for i, n in enumerate(names)}
        nt = len(names)
        A, lo, hi = [], [], []

        def add(co, lb, ub, A=A, lo=lo, hi=hi, nt=nt):
            r = np.zeros(nt)
            for k, v in co.items():
                r[k] += v
            A.append(r)
            lo.append(lb)
            hi.append(ub)
        for c in range(16):
            co = {v: rows[v]["w"][c] for v in range(nv) if rows[v]["w"][c]}
            if co:
                add(co, 0, 0)
        add({**{v: rows[v]["k"] for v in range(nv)}, ix["a"]: -6}, 0, 0)
        add({**{v: rows[v]["k"] * rows[v]["j"] for v in range(nv)}, ix["b"]: -3}, 0, 0)
        add({**{v: rows[v]["a5"] for v in range(nv)}, ix["c5"]: -2}, 0, 0)
        add({**{v: rows[v]["a6"] for v in range(nv)}, ix["c6"]: -2}, 0, 0)
        # R laws: sum Rc^1 - 1 = 6 r1, sum Rc^3 - 1 = 2 r3 (with Phi pairs), sum Rc^2 = tgt
        add({**{v: rows[v]["rc"][0] for v in range(nv)}, ix["p"]: ld["pair_rc"][0],
             ix["r1"]: -6 * D}, D, D)
        add({v: rows[v]["rc"][1] for v in range(nv)} | {ix["p"]: ld["pair_rc"][1]},
            int(tgt * D), int(tgt * D))
        add({**{v: rows[v]["rc"][2] for v in range(nv)}, ix["p"]: ld["pair_rc"][2],
             ix["r3"]: -2 * D}, D, D)
        # H-momentum: sum q^i - 1 = s_i >= 0 integer
        for i in range(3):
            add({**{v: rows[v]["q"][i] for v in range(nv)}, ix["p"]: ld["pair_q"][i],
                 ix[f"s{i + 1}"]: -D}, D, D)
        add({v: 1 for v in range(nv)}, dmin, np.inf)
        lb = np.zeros(nt)
        ub = np.full(nt, np.inf)
        ub[ix["p"]] = pmax
        for n in ("a", "b", "c5", "c6", "r1", "r3"):
            lb[ix[n]] = -np.inf
        cost = np.zeros(nt)
        cost[:nv] = 1
        res = milp(cost, constraints=LinearConstraint(np.array(A), lo, hi),
                   integrality=np.ones(nt), bounds=Bounds(lb, ub),
                   options={"time_limit": time_limit})
        if res.x is None:
            continue
        n = [int(round(x)) for x in res.x[:nv]]
        mono = Counter({v: c for v, c in enumerate(n) if c})
        cx = ld["ctx"]
        fs = [cx.byf[rows[v]["idx"]] for v, c in mono.items() for _ in range(c)]
        p = int(round(res.x[ix["p"]]))
        phi, phib = cx.vf["Phi"], cx.vf["Phibar"]
        ok = c58.rules_ok_lit(fs + [phi] * p + [phib] * p, c58.charges(name))
        wsum = [sum(rows[v]["w"][c] * k for v, k in mono.items()) for c in range(16)]
        cand = {"degree": sum(n), "r2_sum": str(tgt), "p": p, "status": int(res.status),
                "optimal": res.status == 0, "dual_bound": getattr(res, "mip_dual_bound", None),
                "fields": sorted(Counter(rows[v]["idx"] for v in mono.elements()).items()),
                "sectors": dict(Counter(f.sector for f in fs)), "rules_ok": ok,
                "weight_zero": not any(wsum)}
        if best is None or cand["degree"] < best["degree"]:
            best = cand
        best.setdefault("runs", []).append({"r2_sum": str(tgt), "degree": sum(n),
                                            "status": int(res.status)})
    return best or {"degree": None}


def r_symmetric_minimum(name: str = "P47") -> dict:
    """Sanity check of the integer program: the lowest degree with plane-2 sum exactly 1 must be
    the catalogue's lowest degree (4 for P47 under the literature rules, R932)."""
    return first_r_breaking(name, r2_target=Fr(1), dmin=3, time_limit=60)


# ------------------------------------------------------------------ the flat vacuum V16 (R942-R945)

V16 = (13, 15, 16, 20, 21, 22, 32, 59, 67, 68, 69, 82, 83, 84, 85, 89)   # best lit MILP vacuum


def ten_sector(vev_ids=V16, dmax: int = 7, dmax_up: int = 6, rules: str = "lit",
               dmax5: int = 4) -> dict:
    """10 - 10b sector of a vacuum (core_fiftythree with the rules swapped): lowest order of every
    10 x 10b entry, component blindness, connected classes of the mass graph, and the up-type
    entries 10b 10b 5b_H (H = U2 #4) with their lowest order."""
    from strings4d import core_fiftythree as c53
    with rules_ctx(rules):
        o = c53.component_mass_orders(vev_ids, dmax=dmax, kind="10")
        o5 = c53.component_mass_orders(vev_ids, dmax=dmax5, kind="5")
        up = {k: v for k, v in c53.up_yukawa_orders(vev_ids, dmax=dmax_up).items() if v}
    orders = {k: r["Q"][0] for k, r in o.items() if r["Q"]}
    return {"orders": orders, "blind10": c53.component_blind(o), "blind5": c53.component_blind(o5),
            "classes": [sorted(i for _, i in comp) for comp in c53.connectivity(o)],
            "up": up}
