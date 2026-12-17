"""Yukawa couplings and vector-like masses at the three-family k_Y = 5/3 point (core-35, R670-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-35.md. Only the primes 2 and 3.

D4 + E7 + E8, colour and su(2)_L inside su(6)_1, CP-conjugate reading, hypercharge at the
minimiser of the exact five-type floor (5/3). Uses tests/data/core35_tri.json
(scripts/core35_tri_planes.py). Writes tests/data/core35_yukawa.json (~15-30 min, nice it):

* where every SM multiplet lives (sector, untwisted plane);
* cubic Yukawas (top Q u^c H_u, down Q d^c H_d, lepton L e^c H_d): Z6 only, Z6 + exact H-momentum,
  untwisted coefficients (frame-independent |y| in units of g), multiplet structure;
* lowest-order masses of the vector-like pairs (Qbar-Q, ubar-u, ebar-e, dbar-d, H_u-L) with up to
  3 SM-singlet Y = 0 insertions (degree <= 5), selection rules only, per multiplet pair;
* higher-order Yukawas (up to 3 insertions, rules H and R) for the plane-2 families and the
  twisted d^c / L;
* the tropical light states: with every singlet vev ~ eps, an entry of degree n is ~ eps^(n-2);
  the minimum-degree perfect matching of the barred multiplets decides which unbarred ones stay
  light (exact for generic coefficients, a heuristic otherwise).
"""
from __future__ import annotations

import json
import pickle
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import core_thirtyfive as m  # noqa: E402

OUT = ROOT / "tests" / "data" / "core35_yukawa.json"
CACHE = Path("/home/ubuntu/work/4d-strings/local/core35/singlets3.pkl")
if not CACHE.parent.exists():
    CACHE = ROOT / "local" / "core35" / "singlets3.pkl"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def key_str(k):
    return f"{k[0]},{k[1]}"


def main():
    t0 = time.time()
    raw = m.load_tri()
    ff = m.five_flat(raw)
    st = m.typed_states(raw, ff["x"])
    out = {"full": str(ff["full"]), "Qu": str(ff["Qu"]),
           "index_at_min": ff["index_at_min"], "free_charges": ff["free"],
           "where": m.sector_table(st)}
    log("flat", out["full"], out["index_at_min"], out["free_charges"])
    yk = {}
    for w in ("top", "down", "lepton"):
        r = m.yukawa_cubics(raw, st, w)
        ym = m.yukawa_matrix(st, r)
        ys = sorted({round(row[4], 6) for row in raw["untwisted_cubics"]
                     if tuple(sorted(row[:3])) in {tuple(sorted(x["idx"])) for x in r["rows"]
                                                   if x["H"]}}) if raw["untwisted_cubics"] and \
            len(raw["untwisted_cubics"][0]) > 4 else []
        yk[w] = {k: v for k, v in r.items() if k not in ("rows", "coefs")}
        yk[w]["y_invariant"] = ys
        yk[w]["structure"] = [{"third": key_str(h), "rows": [key_str(a) for a in v["rows"]],
                               "cols": [key_str(a) for a in v["cols"]], "rank": v["rank"]}
                              for h, v in ym.items()]
        log(w, yk[w])
    out["cubics"] = yk
    if CACHE.exists():
        sing = pickle.loads(CACHE.read_bytes())
    else:
        sing = m.Singlets(st, 3)
        CACHE.write_bytes(pickle.dumps(sing))
    log("singlets", len(sing.idx), round(time.time() - t0))

    def bymult(kind):
        d = defaultdict(list)
        for k, s in enumerate(st):
            if kind in s[1]:
                d[m.multiplet(s)].append(k)
        return d

    masses = {}
    for bar, kind in (("Qb", "Q"), ("ub", "u"), ("eb", "e"), ("db", "d"), ("Hu", "L")):
        bm, km = bymult(bar), bymult(kind)
        bl, kl = sorted(bm), sorted(km)
        deg = np.full((len(bl), len(kl)), 99)
        for i, b in enumerate(bl):
            for j, k in enumerate(kl):
                r = m.lowest(st, [bm[b], km[k]], sing)
                if r["degree"] is not None:
                    deg[i, j] = r["degree"]
        ri, ci = linear_sum_assignment(deg)
        light = [kl[j] for j in range(len(kl)) if j not in set(ci)]
        opt = int(deg[ri, ci].sum())
        can = []     # columns left unmatched by SOME optimal matching (ties)
        for j in range(len(kl)):
            sub = np.delete(deg, j, axis=1)
            a, b = linear_sum_assignment(sub)
            if int(sub[a, b].sum()) == opt:
                can.append(key_str(kl[j]))
        masses[f"{bar}-{kind}"] = {
            "rows": [key_str(b) for b in bl], "cols": [key_str(k) for k in kl],
            "degree": deg.tolist(), "matching_cost": int(deg[ri, ci].sum()),
            "light": [key_str(k) for k in light], "can_be_light": can}
        log(bar, kind, masses[f"{bar}-{kind}"])
    out["masses"] = masses

    def sel(kind, sec=None, pl=None):
        return [k for k, s in enumerate(st) if kind in s[1] and (sec is None or s[2][0] == sec)
                and (pl is None or s[2][1] == pl)]

    cases = {"Q2 u2 Hu": [sel("Q", 0, 2), sel("u", 0, 2), sel("Hu")],
             "Q1 u1 Hu": [sel("Q", 0, 1), sel("u", 0, 1), sel("Hu")],
             "Q2 d(theta) L": [sel("Q", 0, 2), sel("d", 1, 0), sel("L")],
             "Q2 d(theta4) L": [sel("Q", 0, 2), sel("d", 4, 0), sel("L")],
             "L(theta) e2 L": [sel("L", 1, 0), sel("e", 0, 2), sel("L")],
             "L(theta4) e2 L": [sel("L", 4, 0), sel("e", 0, 2), sel("L")]}
    higher = {}
    for rules in ("H", "R"):
        for name, fx in cases.items():
            r = m.lowest(st, fx, sing, rules=rules)
            higher[f"{rules}: {name}"] = {"degree": r["degree"],
                                          "keys": sorted({str(k) for k in r["keys"]})}
            log(rules, name, higher[f"{rules}: {name}"])
    out["higher"] = higher
    out["seconds"] = round(time.time() - t0)
    OUT.write_text(json.dumps(out, indent=0, default=str))
    log("wrote", OUT)


if __name__ == "__main__":
    main()
