# ruff: noqa: E501, E741
r"""For the best matter parity of every string of sixth_shifts_parity.py: exchange of an even d pair (Q Q D, u e D with Q L D~, u d D~), mu, neutrinos, orders  (task sixth-shifts, step 3)

Orders = least number of even neutral values with the fine rule (coefficients not computed); "none" up to 14.
exchange: u e D times u d D~ gives uude, Q Q D times Q L D~ gives QQQL; divided by the mass of the pair.
Run: python FILE OUT.json PARITY.json
"""
import json
import sys
import time

import numpy as np
from sixth_shifts_orders import C3, Q3, least
from sixth_shifts_tests import model
from sixth_susy_parity import parities
from sixth_susy_yukawa import pick


def study(M, z):
    _, X, _ = parities(M)
    odd = (X @ np.array(z) % 2).astype(bool)
    p = lambda c, w, y, q: (lambda i: i[odd[i] == q])(pick(M.P, M.c, M.w, M.Y, (c, w, y)))      # noqa: E731
    QQ = (((1, 0), 1), ((-1, 1), -1))                                    # with D of weight (0, -1)
    neg = lambda c: (-c[0], -c[1])                                        # noqa: E731
    a = M.at
    on = a["N"][~odd[a["N"]]]
    N = a["N"][odd[a["N"]]]
    u, d = [p(c, 0, -4, True) for c in C3], [p(c, 0, 2, True) for c in C3]
    Q = [p(c, w, 1, True) for c, w in Q3]
    e, L = a["e"][odd[a["e"]]], a["L-"][odd[a["L-"]]]
    Lp = a["L+"][odd[a["L+"]]]
    D, Db = [p(neg(c), 0, -2, False) for c in C3], [p(c, 0, 2, False) for c in C3]
    Hu, Hd = a["Hu-"][~odd[a["Hu-"]]], a["L+"][~odd[a["L+"]]]
    f = lambda *g: least(M, g, on, 14)[0] if all(len(x) for x in g) else None    # noqa: E731
    o = {"uude": f(u[0], u[1], d[2], e), "QQQL": f(*Q, L)}
    o["u e D"] = f(u[0], e, D[0])
    o["u d D~"] = f(u[0], d[1], Db[2])
    o["Q Q D"] = f(*(p(c, w, 1, True) for c, w in QQ), D[2])
    o["Q L D~"] = f(Q[0], L, Db[0])
    o["mass D D~"] = f(D[0], Db[0])
    o["mu"] = f(Hu, Hd)
    o["L H_u N"] = f(Lp, Hu, N)
    o["N N"] = f(N, N)
    return o | {"odd N": len(N), "even N": len(on)}


if __name__ == "__main__":
    out, t0 = [], time.time()
    for r in json.load(open(sys.argv[2])):
        if not r["parities"]:
            continue
        M = model(r["parent"], r, r)
        seen = set()
        for a in r["parities"]:
            k = json.dumps([a["ranks"], a["uude"], a["QQQL"], a["even doublets"], a["odd neutral"]])
            if k in seen or len(seen) > 2:
                continue
            seen.add(k)
            o = study(M, a["z"])
            print(r["parent"], r["n"], r["kY"], r["algebra"], [r[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], a["ranks"], "forces", bool(a["forces"]["range"]), o, round(time.time() - t0), flush=True)
            out.append({x: r[x] for x in ("parent", "l", "n", "k", "kY", "algebra")} | {"z": a["z"], "ranks": a["ranks"], "forces": bool(a["forces"]["range"]), "orders": o})
        json.dump(out, open(sys.argv[1], "w"))
