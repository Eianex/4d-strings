# ruff: noqa: E501, E741
r"""Exact matter parity (order 2, inside the gauge group) without the symmetry t: D = 0 with even fields, all extra pairs with an allowed mass, one heavy family, forces with free pair masses, orders of uude and QQQL between odd fields, and neutrinos  (task sixth-shifts, step 3)

Same conditions as sixth_susy_parity.py.   seesaw: L H_u N and N N allowed with even neutral values (cone rule).
Run: python FILE OUT.json TESTS.json ... [MOST: parities tried for each string, 400]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from sixth_shifts_orders import least, lists
from sixth_shifts_tests import model
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, higgs, pairs, parities
from sixth_susy_vacuum import forces


def study(M, conf, most=400):
    E, X, Z = parities(M)
    N, seen, res = M.at["N"], set(), []
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        key = (tuple(odd[N].tolist()), tuple(odd[np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])].tolist()))
        if key not in seen:
            seen.add(key)
            res.append((int((~odd[N]).sum()), odd, z))
    res.sort(key=lambda t: -t[0])
    c, out = Counter({"parities": len(Z), "different": len(res)}), []
    for n, odd, z in res[:most]:
        c["tried"] += 1
        v = Even(M, odd, conf)
        if not len(v.p) or not v.solvable():
            continue
        c["D = 0"] += 1
        v.prepare()
        p = pairs(v, odd)
        lost = sum(x[3] for x in p)
        if lost:
            continue
        c["all pairs may weigh"] += 1
        r = cubic_ranks(M, odd)
        rk = [r[x][0] for x in ("up", "down", "lepton")]
        if not rk[0]:
            continue
        c["some up at first order"] += 1
        c["exactly one up"] += rk[0] == 1
        g = [f[odd[f]] for f in lists(M)["uude"]], [f[odd[f]] for f in lists(M)["QQQL"]]
        on = N[~odd[N]]
        o = {"z": z.tolist(), "even neutral": n, "ranks": rk, "one component": [r[x][1] for x in ("up", "down", "lepton")], "pairs": p, "even doublets": higgs(v, odd), "forces": forces(float(2 * M.Y @ M.Y), p, grid=np.arange(1, 30, 1.)),
             "uude": least(M, g[0], on), "QQQL": least(M, g[1], on), "odd neutral": int(odd[N].sum())}
        out.append(o)
        c["forces with free masses"] += bool(o["forces"]["range"])
    return c, out


if __name__ == "__main__":
    out, t0 = [], time.time()
    most = int(sys.argv.pop()) if sys.argv[-1].isdigit() else 400
    for path in sys.argv[2:]:
        for o in json.load(open(path))["rows"]:
            M = model(o["parent"], o, o)
            c, r = study(M, o["confining"], most)
            r.sort(key=lambda a: (a["ranks"][0] != 1, not a["forces"]["range"], -(a["uude"][0] if a["uude"][0] is not None else 99) - (a["QQQL"][0] if a["QQQL"][0] is not None else 99)))
            print(o["parent"], o["n"], o["k"], o["kY"], o["algebra"], [o[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], "conf", o["confining"], dict(c), round(time.time() - t0), flush=True)
            for a in r[:3]:
                print("    ranks", a["ranks"], "forces", a["forces"]["range"], a["forces"]["d pair at most"], "uude", a["uude"], "QQQL", a["QQQL"], "even doublets", a["even doublets"], flush=True)
            out.append({x: o[x] for x in ("parent", "l", "n", "k", "kY", "Y", "algebra", "chirals", "numbers", "ranks", "confining", "mirror Q", "extra u", "extra d", "extra e", "Higgs", "sign")} | {"count": dict(c), "parities": r[:20]})
            json.dump(out, open(sys.argv[1], "w"), default=int)
