# ruff: noqa: E501, E741
r"""Forces against proton: the generous window when the extra even d pairs weigh as much as their terms allow instead of being free  (task guarded-build, step 3)

A light even d pair makes Q Q Q L and u u d e as 1 / M_d.  Same window as guarded_build_window.py (masses up to 3 x 1e17 x 0.56^n GeV); kinds in HEAVY have their largest mass, the others are free below it.
Only the EVEN d pairs are asked to be heavy (odd ones cannot carry the exchange).
Run: python FILE OUT.json WINDOW.json,DENSE.json ...
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_forces import shifts
from b_plus_l_search import load
from guarded_build_window import MS, SIZE, SLACK, UNIT, order_list
from m32_forces import bare, top
from scipy.optimize import linprog
from sixth_susy_parity import parities


def window(N, kY, ms, heavy=(), factor=1.):
    c = Counter((k, n) for k, l in N.items() for n in l)
    G = np.array([np.array(shifts(k)) * 2 * c[k, n] for k, n in c])
    m = np.array([UNIT * SIZE**n * SLACK for _, n in c])
    H = np.array([k in heavy for k, _ in c])
    best = (9e9, 0)
    for x in np.arange(1, 40, 1.):
        M = top(x)
        lo = np.maximum(np.log(M / np.minimum(m, M)) / 2 / np.pi, 0)
        full = np.log(M / ms) / 2 / np.pi
        lo = np.minimum(lo, full)
        hi = np.where(H, np.minimum(lo + np.log(factor) / 2 / np.pi, full), full)
        r = bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([G.T, -G.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)])
        best = min(best, (round(float(z.fun), 2), float(x)))
    return best


if __name__ == "__main__":
    out = []
    for f in sys.argv[2:]:
        W, D = (json.load(open(x)) for x in f.split(","))
        r, best = W[0], {}
        M = load(r)
        F = parities(M)[1]
        for o in D:
            p = r["passes"][o["pass"]]
            N = order_list(M, (F @ np.array(p["z"]) % 2).astype(bool), o["on"], light=p["light H_u"], top_=6, split=True)
            e = N.pop("even d")
            N = {f"{a} {b:g}": v for (a, b), v in N.items()}
            for n in e:
                N["(3,1) -2"].remove(n)
            N["(3,1) -2.0"] = e
            for nm, h, k in (("free", (), 1.), ("even d at the largest mass", ("(3,1) -2.0",), 1.), ("even d within 30 of it", ("(3,1) -2.0",), 30.)):
                e = [window({a: v for a, v in N.items() if v}, r["kY"], m, h, k)[0] for m in MS]
                if nm not in best or e[0] < best[nm][0]:
                    best[nm] = e
        out.append({"V": D[0]["V"], "sets": len(D), "m_S": MS, "least errors": best})
        print(D[0]["V"], len(D), best, flush=True)
    json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"))
