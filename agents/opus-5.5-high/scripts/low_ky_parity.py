# ruff: noqa: E501, E741, B023, UP031
r"""Matter parities of the strings with k_Y < 5/3 that pass low_ky_pass.py  (task low-ky, step 4)

For every different parity (up to MOST, those with more even neutral fields first): D = 0, U(1)s left besides Y, pairs without a mass, neutrinos with a Majorana mass allowed, cubic ranks inside the parity.  No hidden group is asked to stay whole.
Run: python low_ky_parity.py TAG PASS.json OUT.json [MOST]
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from low_ky_pass import left
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import model
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, higgs, pairs, parities
from sixth_susy_signs import Cocycle

if __name__ == "__main__":
    out, most = [], int(sys.argv[4]) if len(sys.argv) > 4 else 300
    for o in json.load(open(sys.argv[2])):
        if not o["D = 0"] or o["never massive"] > 3 or not o["quarks massive"][0] :
            continue
        t0 = time.time()
        M = model(sys.argv[1], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
        try:
            _, X, Z = parities(M)
        except MemoryError:
            print("memory", o["V"])
            continue
        N, seen, todo = M.at["N"], set(), []
        for z in Z:
            odd = (X @ z % 2).astype(bool)
            k = (tuple(odd[N].tolist()), tuple(odd[np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])].tolist()))
            if k not in seen:
                seen.add(k)
                todo.append((int((~odd[N]).sum()), odd, z))
        todo.sort(key=lambda t: -t[0])
        C, res = Cocycle(M), []
        for n, odd, z in todo[:most]:
            v = Even(M, odd, [])
            if not len(v.p) or not v.solvable():
                res.append({"D = 0": False})
                continue
            v.prepare()
            p = pairs(v, odd) + neutral_doublets(v, odd)
            c = cubic_ranks(M, odd, C)
            res.append({"D = 0": True, "z": z.tolist(), "even neutral": n, "on": len(v.i), "without mass": float(sum(x[3] for x in p)), "U(1) left": left(v)[0], "on known matter": left(v)[1], "Majorana": neutrinos(v, odd), "even doublets": higgs(v, odd), "cubic": {a: [int(i) for i in y] for a, y in c.items()}, "pairs": p})
        out.append({k: o[k] for k in ("V", "c", "w", "kY", "y", "free", "hidden")} | {"parities": len(Z), "different": len(todo), "tried": len(res), "models": res})
        json.dump(out, open(sys.argv[3], "w"), separators=(",", ":"))
        print(round(o["kY"], 4), o["V"], o["w"], o["hidden"], "parities", len(Z), "different", len(todo), "tried", len(res), round(time.time() - t0), "s")
        for k, n in Counter((r["D = 0"], r.get("without mass"), r.get("U(1) left"), r.get("on known matter"), r.get("Majorana"), str(r.get("even doublets")), str([x[:2] for x in r.get("cubic", {}).values()])) for r in res).most_common(8):
            print("     ", n, "D=0 %s, without mass %s, U(1) left %s (on known matter %s), Majorana %s, even doublets %s, ranks %s" % k, flush=True)
