# ruff: noqa: E501
"""Ranking of the contents by a possible origin of supersymmetry breaking and of the dilaton mass (task hidden-condense, points 3 and 4).

From the scans of hidden_condense.py: for every H with a proof of D = 0 and all its matter massive up to order 6, P = eps^K with the lowest orders.
 single  largest x at which m_3/2 (minimum with W0, hidden_condense_min.single) is at least 1e3 GeV, for eps = 0.1, 0.2, 0.3; value at x = 12, eps = 0.2; power n of eps that W0 must have.
 pair    different exponents: P_fast / P_slow needed at x against eps^(K_fast - K_slow); slack 100 for coefficients of order one (1/10 to 10 each).
Classes: I race with a minimum in 5.6 <= x <= 14 and 1e3 <= m_3/2 <= 1e12 GeV; II one useful condensate, W0 needed; III a condensate, not useful, or part of its matter light; IV none.
Run: python FILE OUT.json NAME=SCAN.jsonl ...
"""

import json
import sys
from fractions import Fraction as Fr
from math import log

import numpy as np
from hidden_condense_min import ratio, single

CAS = {"A1": 2, "A2": 3, "A3": 4, "C2": 3}
XS, EPS = np.round(np.arange(5.6, 14.01, 0.2), 1), (0.1, 0.2, 0.3)
SLACK = 100


def one(k, c, K):
    r = {"group": f"C {c} level {k}", "K": round(float(K), 2)}
    for e in EPS:
        m = [(x, single(x, k, c)[1] * e**K) for x in XS]
        ok = [x for x, v in m if 1e3 <= v <= 1e12]
        r[f"useful x, eps {e}"] = [float(min(ok)), float(max(ok))] if ok else None
    w, m = single(12, k, c)
    r["m_3/2 at x = 12, eps = 0.2"] = m * 0.2**K
    x = r["useful x, eps 0.3"]
    if x:
        r["power of eps needed for W0 at the largest useful x, eps 0.3"] = K + log(abs(single(x[1], k, c)[0])) / log(0.3)
    r["power of eps needed for W0 at x = 12, eps 0.2"] = K + log(abs(w)) / log(0.2)
    return r


def pair(a, b):
    """a, b = (k, C, K); the faster one first. Best point: smallest miss of the ratio."""
    if Fr(a[0], a[1]) < Fr(b[0], b[1]):
        a, b = b, a
    best = None
    for e in EPS:
        for x in XS:
            need, have = ratio(x, a[:2], b[:2]), e ** (float(a[2]) - float(b[2]))
            m = single(x, *b[:2])[1] * e ** float(b[2])
            m *= 1 - (4 * np.pi * b[0] * x / b[1] + 2) / (4 * np.pi * a[0] * x / a[1] + 2)          # |W| = |W_slow| - |W_fast| at the extremum, over the KKLT value
            off = max(need / have, have / need)
            row = (off, float(x), e, m, need, have)
            if 1e3 <= m <= 1e12 and (best is None or off < best[0]):
                best = row
    z = {"fast": list(map(str, a)), "slow": list(map(str, b)), "gap K_slow - K_fast": float(b[2] - a[2]), "gap needed at x = 10, eps 0.2": log(ratio(10, a[:2], b[:2])) / log(5)}
    if best:
        z |= dict(zip(("miss factor", "x", "eps", "m_3/2", "P ratio needed", "P ratio of the lowest orders"), best, strict=True))
    return z


def content(r):
    out = {"key": r["key"], "symmetry": r["kind"], "hidden": r["hidden"], "characters": r["characters with the light top"], "single": [], "pair": [], "light matter": [], "only Cartan": []}
    for h in r["H"]:
        lv = [(k, n) for k, n, _ in h["H"]]
        for o in h["orders"]:
            if o["state"] != "proof" or not h["regular"] and len(o["without mass up to order 6"]) == 0 and o["state"] != "proof":
                out["only Cartan"].append(h["name"])
                continue
            if o["without mass up to order 6"]:
                out["light matter"].append([h["name"], o["b after the masses"]])
                continue
            K = [Fr(z) for z in o["K"]]
            if len(lv) == 1:
                out["single"].append((h["name"], lv[0][1], CAS[lv[0][0]], K[0]))
            else:
                for i in range(len(lv)):
                    for j in range(i):
                        a, b = ((lv[t][1], CAS[lv[t][0]], K[t]) for t in (i, j))
                        out["pair"].append((h["name"], a, b))
    s = {}
    for n, k, c, K in out["single"]:
        if (n, k, c) not in s or K < s[n, k, c]:
            s[n, k, c] = K
    out["single"] = sorted(({"H": n, **one(k, c, float(K))} for (n, k, c), K in s.items()), key=lambda z: -z["m_3/2 at x = 12, eps = 0.2"])
    race, same = {}, set()
    for n, a, b in out["pair"]:
        if Fr(a[0], a[1]) == Fr(b[0], b[1]):
            same.add(n)
            continue
        z = pair(a, b)
        key = n
        if key not in race or z.get("miss factor", 1e99) < race[key].get("miss factor", 1e99):
            race[key] = z
    out["pair"], out["two with equal exponents"] = [{"H": n, **z} for n, z in sorted(race.items(), key=lambda q: q[1].get("miss factor", 1e99))], sorted(same)
    out["light matter"] = [json.loads(x) for x in sorted({json.dumps(x) for x in out["light matter"]})]
    out["only Cartan"] = sorted(set(out["only Cartan"]))
    useful = any(z["useful x, eps 0.3"] or z["useful x, eps 0.2"] for z in out["single"])
    out["class"] = "I" if any(z.get("miss factor", 1e99) <= SLACK for z in out["pair"]) else "II" if useful else "III" if out["single"] or out["light matter"] or out["only Cartan"] else "IV"
    return out


def main(out, *scans):
    res = {}
    for s in scans:
        n, p = s.split("=")
        rows = [content(json.loads(x)) for x in open(p, encoding="utf8")]
        rows.sort(key=lambda r: (["I", "II", "III", "IV"].index(r["class"]), -(r["single"][0]["m_3/2 at x = 12, eps = 0.2"] if r["single"] else 0)))
        res[n] = rows
        count = {}
        for r in rows:
            count.setdefault((r["symmetry"], r["class"]), []).append(r["key"])
        print("##", n, {f"{a} {b}": len(v) for (a, b), v in sorted(count.items())})
        for r in rows:
            b = r["single"][0] if r["single"] else None
            print(r["class"], r["key"], r["symmetry"], "+".join(r["hidden"]), "|", f"{b['H']} K {b['K']} x<= {(b['useful x, eps 0.2'] or [0, 0])[1]}, {(b['useful x, eps 0.3'] or [0, 0])[1]} m12 {b['m_3/2 at x = 12, eps = 0.2']:.1e} n {b['power of eps needed for W0 at x = 12, eps 0.2']:.0f}" if b else "-",
                  "|", "; ".join(f"{z['H']} gap {z['gap K_slow - K_fast']:.1f}/{z['gap needed at x = 10, eps 0.2']:.1f} miss {z.get('miss factor', float('inf')):.1e} x {z.get('x')} m {z.get('m_3/2', 0):.0e}" for z in r["pair"][:2]), "| equal:", len(r["two with equal exponents"]), "light:", len(r["light matter"]), "Cartan:", len(r["only Cartan"]))
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=0, default=float)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
