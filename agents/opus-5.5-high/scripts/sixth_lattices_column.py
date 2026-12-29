# ruff: noqa: E501, E741
r"""Column of dilaton-target for the survivors: two unbroken hidden groups with Coxeter numbers C1 < C2, C1 from 3 to 5, matter index T2 >= 3 (C2 - C1) on the larger one, all of it able to become massive  (task sixth-lattices, step 3)

Two answers for each string: 'content' (index of the massless matter, before choosing what is on) and 'vacuum' (factors that no field that is on breaks, in the parity stored in the data file).
Run: python FILE data/sixth_lattices.json      (adds the key 'two hidden groups' to every survivor)
"""
import json
import sys

import numpy as np
from sixth_lattices_final import confining
from sixth_lattices_tests import model
from sixth_susy_parity import Even, parities

if __name__ == "__main__":
    D = json.load(open(sys.argv[1]))
    for o in D["survivors"]:
        M = model(o["tag"], {"V": tuple(o["V"]), "c": o["colour"], "w": o["weak"], "kY": o["k_Y"], "y": np.array(o["y"])})
        names = [f"{n}:{i}" for i, (n, _) in enumerate(M.al) if i not in (M.ic, M.iw)]
        z = next((b["z"] for b in o["by rank at three fields"] if "z" in b), None)
        _, X, _ = parities(M) if z else (0, 0, 0)
        odd = (X @ np.array(z) % 2).astype(bool) if z else np.zeros(len(M.P), bool)
        v = Even(M, odd, o["confining"]).prepare()
        g = confining(v, names)
        whole = [n for n in names if np.abs(v.p[v.i] @ M.al[int(n.split(":")[1])][1].T).max() < 1e-6]

        def ask(use, light, g=g):
            out = []
            for a in use:
                for b in use:
                    c1, c2 = g[a]["3C"] // 3, g[b]["3C"] // 3
                    if 3 <= c1 <= 5 and c1 < c2 and g[b]["T"] >= 3 * (c2 - c1) and not (light and (g[a]["T never massive"] or g[b]["T never massive"])):
                        out.append([a, b, g[b]["T"]])
            return out
        o["two hidden groups"] = {"groups": {n: [g[n]["3C"] // 3, g[n]["T"], g[n]["T never massive"]] for n in names if g[n]["3C"] > 6}, "unbroken": whole, "content": ask(names, False), "vacuum": ask(whole, True)}
        x = o["two hidden groups"]
        print(o["tag"], o["V"], o["test 1"], o["test 2"], x["groups"], "unbroken", whole, "content", x["content"], "vacuum", x["vacuum"], flush=True)
        json.dump(D, open(sys.argv[1], "w"), separators=(",", ":"))
