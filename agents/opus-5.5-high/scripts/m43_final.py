# ruff: noqa: E501, E741
r"""One set of m43_hop.py read again without moving it: other gaugino and higgsino masses, other m_S, and the mu its charges allow  (task m43-proton, steps 1 and 2)

Run: python FILE OUT.json WINDOW.json SETS.json INDEX SET
"""
import json
import sys

import m43_proton as Q
import numpy as np
from guarded_build_sizes import C0, LO, error
from scipy.optimize import linprog

if __name__ == "__main__":
    a = sys.argv
    S, o = Q.String(a[2]), json.load(open(a[3]))[int(a[4])]
    seed = int(a[5].replace("dense", "0"))
    on, _ = S.s.solve(off=S.kill, limit=30, cost=-np.ones(len(S.s.on)) if not seed else -np.random.default_rng(seed).uniform(0, 1, len(S.s.on)))
    X = np.clip([o["X"][str(i)] for i in on], LO, 6)
    K, C = Q.Bound(S, on, 5), Q.Couplings(S, on, 5)
    sp, c, main = K.at(X), C.at(X), [f for f, x in zip(on, X, strict=True) if x > 1e-6]
    out = {"set": o, "lone cubic F terms": len(S.lone(on)), "the same with only the values above 1e-6": {int(k): v for k, v in S.lone(main).items()}, "rank of the charges, all allowed fields and these": [S.full, S.rank(main)], "scan": [], "couplings, no mixing angles": {k: float(f"{np.exp(v):.2g}") for k, v in c.items()}}
    for ms in (1e10, 3e10, 1e11):
        for g, h in ((1e3, 1e3), (3e3, 1e3), (3e3, 3e3), (3e3, ms), (6e3, 3e3), (3e4, 3e4), (1e6, 1e6), (ms, ms)):
            Q.GAUGINO, Q.HIGGSINO = g, h
            v = [float(f"{np.exp(t):.3g}") for t in Q.proton(c, sp, ms)[:4]]
            out["scan"].append({"m_S": ms, "gaugino": g, "higgsino": h, "error (free 1, 3, 10)": [round(error(sp, S.kY, ms, f, 5)[0], 2) for f in (1., 3., 10.)], "proton violations": v})
            print(out["scan"][-1], flush=True)
    l = C0 + .5 * np.log(X)                                    # largest mass that the charges allow for the light pair H_u 170 x H_d- 48
    P = S.M.P
    z = linprog(-l, A_eq=K.A, b_eq=-K.B @ (P[170] + P[48]), bounds=(0, None))
    out["mu allowed by the charges, GeV (real exponents)"] = float(f"{np.exp(-z.fun - C0) * 1.94e17 * Q.G0**2:.1e}") if z.status == 0 else None
    out["number of values in it"] = float(z.x.sum()) if z.status == 0 else None
    print({k: v for k, v in out.items() if k not in ("set", "scan")})
    json.dump(out, open(a[1], "w"), separators=(",", ":"))
