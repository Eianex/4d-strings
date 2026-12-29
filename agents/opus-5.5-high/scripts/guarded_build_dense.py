# ruff: noqa: E501, E741
r"""The window of guarded_build_window.py on sets of values that also pass the cubic F terms  (task guarded-build, step 3)

For every parity kept there: sets with as many values on as possible (D = 0, no cubic F term alone, top kept, no U(1) left; SEEDS different costs), true least orders of all masses up to six values, and again the generous window (each pair at most 3 x 1e17 x 0.56^n GeV).
Run: python FILE OUT.json WINDOW.json ROWS [seeds]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from b_plus_l_search import load
from guarded_build_window import MS, Case, largest, order_list, window
from sixth_susy_engine import cubics
from sixth_susy_parity import Even, parities

if __name__ == "__main__":
    D, t0, res = {o["row"]: o for o in json.load(open(sys.argv[2]))}, time.time(), []
    for i in map(int, sys.argv[3].split(",")):
        r = D[i]
        M = load(r)
        F = parities(M)[1]
        T = {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)}
        for j, p in enumerate(r["passes"]):
            odd = (F @ np.array(p["z"]) % 2).astype(bool)
            v = Even(M, odd, []).prepare()
            s = Case(r, M, odd, v, T)
            rk = lambda on: int(np.linalg.matrix_rank(np.vstack([M.P[on], M.c, M.w, M.Y[None]]), tol=1e-6))   # noqa: E731, B023
            seen = set()
            for seed in range(int(sys.argv[4]) if len(sys.argv) > 4 else 3):
                c = -np.ones(len(s.on)) if not seed else -np.random.default_rng(seed).uniform(0, 1, len(s.on))
                on, why = s.solve(off=p["off for the top"], limit=20, cost=c)
                if on is None or tuple(on) in seen:
                    continue
                seen.add(tuple(on))
                u = rk(s.on) - rk(on)
                N = order_list(M, odd, on, light=p["light H_u"], top_=6)
                o = {"row": i, "V": r["V"], "pass": j, "seed": seed, "on": on, "of": len(s.on), "U(1) left": u, "largest log10 m_S": largest(N, r["kY"]), "errors": [window(N, r["kY"], m)[0] for m in MS], "orders": {f"{a} {b:g}": c for (a, b), c in N.items()}}
                res.append(o)
                print(i, j, seed, len(on), "of", len(s.on), "U(1)", u, o["largest log10 m_S"], o["errors"], {k: dict(sorted(Counter(c).items())) for k, c in o["orders"].items()}, round(time.time() - t0), flush=True)
                json.dump(res, open(sys.argv[1], "w"), separators=(",", ":"))
