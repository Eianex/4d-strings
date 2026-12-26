# ruff: noqa: E501
"""Ranking of the 284 det 192 entries by the exact symmetry that can protect the proton (nothing is discarded).

class 3: order 3 (no baryon-number violation of dimension 4 or 5), D = 0 with every generator leaves only the Standard Model.
class 2: order 3 exists with D = 0 for the Cartan part, but more than the Standard Model is left (or D = 0 fails with the hidden roots).
class 1: matter parity only, D = 0 with every generator leaves only the Standard Model.   class 0: none of these found.
Run: PYTHONPATH=<repo>/src:. python FILE SCAN.jsonl MASSES.jsonl MIRROR.jsonl OUT.json
"""

import json
import sys
from collections import Counter


def solved(c):
    return c["D"][1] < 1e-20 and c["D"][2] == 12 and c["D"][3] > 1e-4


def short(c):
    y = c["yukawa"]
    r = [y[k][-1] if isinstance(y[k], list) else 0 for k in ("up", "down", "lepton")]
    n = [c["proton"][k] for k in ("QQQL", "uude")]
    return {"class": c["class"], "N": c["N"], "cubic top": c["top"], "D": c["D"], "Yukawa ranks allowed, up to 4 vevs (u, d, e)": r,
            "pairs without mass at 6 vevs": {t: v[1][-1] for t, v in c["masses"].items() if v[1][-1]}, "vevs of QQQL, uude": n, "chi": c["chi"], "charges": c["charges"]}


def key(s):
    n = [5 if x == ">4" else 9 if x == "forbidden" else x for x in s["vevs of QQQL, uude"]]
    return -sum(s["Yukawa ranks allowed, up to 4 vevs (u, d, e)"]), sum(s["pairs without mass at 6 vevs"].values()), -min(n), not s["cubic top"]


if __name__ == "__main__":
    scan, masses, mirror = ([json.loads(z) for z in open(p)] for p in sys.argv[1:4])
    ma = {r["entry"]: r for r in masses}
    wm = {r["entry"] for r in mirror if r["g"]}
    out = []
    for r in scan:
        i, best = r["entry"], None
        cs = ma[i]["characters"] if i in ma else []
        three = any(k["D"] for k in r["kept 3"])
        for want, n in (((lambda c: "tri" in c["class"] or "B+L" in c["class"]), 3), ((lambda c: c["class"] == "parity"), 1)):
            z = sorted((short(c) for c in cs if want(c) and solved(c)), key=key)
            if z and best is None:
                best = n, z[0]
        kind = 3 if best and best[0] == 3 else 2 if three else best[0] if best else 0
        out.append({"entry": i, "name": r["name"], "group": r["group"], "class": kind, "best": best and best[1], "W -> -W isometry": i in wm,
                    "parities": r["classes 2"].get("parity", 0), "order 3": {k: v for k, v in r["classes 3"].items() if k != "other"}, "table 3": r["table 3"]})
    out.sort(key=lambda r: (-r["class"], key(r["best"]) if r["best"] else (0, 99, 0, True), r["entry"]))
    json.dump(out, open(sys.argv[4], "w"), indent=0)
    print("classes", Counter(r["class"] for r in out), "with W -> -W", Counter(r["class"] for r in out if r["W -> -W isometry"]))
    full = [r for r in out if r["class"] in (1, 3) and key(r["best"])[:2] == (-9, 0)]
    print("all Yukawa ranks and all pairs allowed:", len(full), Counter((r["class"], r["best"]["cubic top"]) for r in full))
    for r in out[:30]:
        b = r["best"]
        print(r["class"], r["entry"], r["name"], b and (b["class"], b["cubic top"], *list(b.values())[4:7], b["D"][1:]), "W->-W" if r["W -> -W isometry"] else "")
