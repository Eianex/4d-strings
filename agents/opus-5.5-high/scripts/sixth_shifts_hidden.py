# ruff: noqa: E501, E741
r"""Hidden groups of every three-family string of sixth_shifts_scan2.py, and what becomes of the pure E6 of M30 and M31  (task sixth-shifts)

b = sum T(R) - 3 C_2 with all the matter; negative means strong at low energy.  hidden-scale (R10260 on): with the matter of M30 only C_2 <= 5 fits for a group without matter.
`from E6`: simple factors inside the component of the parent's pure E6.
Run: python OUT.json PARENT:SCAN.json ...
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_z3_class import algebra
from sixth_shifts_engine import Shifted
from sixth_shifts_scan import BASE, L, SModel
from sixth_shifts_short import dual_coxeter


def parent_e6(lab):
    d = BASE[lab]
    S = Shifted(L, d["V"])
    P = np.array([x[1] for x in S.chirals()])
    for n, s in algebra(S.gauge()):
        if n == "E6" and np.abs(P @ s.T).max() < 1e-6:
            return s
    raise ValueError("no pure E6")


def main():
    res, tot = [], {}
    for a in sys.argv[2:]:
        lab, path = a.split(":")
        e6 = parent_e6(lab)
        proj = np.linalg.pinv(e6) @ e6
        d = BASE[lab]
        M = SModel(Shifted(L, d["V"]), d["c"], d["w"], d["Y"])
        K = np.vstack([M.c, M.w])
        c = tot.setdefault(a.split("/")[-1], Counter())
        for r in json.load(open(path))["rows"]:
            S = Shifted(L, BASE[lab]["V"], np.array(r["l"]) / r["n"], r["n"], r["k"])
            P = np.array([x[1] for x in S.chirals()])
            al = [(n, s) for n, s in algebra(S.gauge()) if np.abs(s @ np.linalg.pinv(K) @ K - s).max() > 1e-6]
            f = [(n, int((np.abs(P @ s.T).max(1) > 1e-6).sum()), round(float(((P @ s[0])**2).sum() / 4) - 3 * dual_coxeter(n), 3), bool(np.abs(s @ proj - s).max() < 1e-6)) for n, s in al]
            inside = "+".join(sorted(n for n, _, _, i in f if i)) or "none"
            pure = "+".join(sorted(n for n, m, _, _ in f if not m)) or "none"
            strong = "+".join(sorted(n for n, m, b, _ in f if b < 0)) or "none"
            c["three families"] += 1
            c["E6 -> " + inside] += 1
            c["pure: " + pure] += 1
            c["strong: " + strong] += 1
            res.append({"parent": lab, "l": r["l"], "n": r["n"], "k": r["k"], "hidden": f, "from E6": inside, "pure": pure, "strong": strong, "up": max([y["ranks"]["up"][0] for y in r["Y"] if not y["free"]] or [-1])})
        for q in ("E6 ->", "pure:", "strong:"):
            print(a, {k: v for k, v in c.most_common() if k.startswith(q)}, flush=True)
        json.dump({"count": {k: dict(v) for k, v in tot.items()}, "rows": res}, open(sys.argv[1], "w"))


if __name__ == "__main__":
    main()
