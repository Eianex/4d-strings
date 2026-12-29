# ruff: noqa: E501, E741
r"""Can two hidden groups stay whole, with D = 0, the matter parity and every extra pair with an allowed mass?  (task sixth-shifts, filter of dilaton-target)

Keeps the confining groups and every further set of up to two hidden factors SU(3) to SU(6).  Also counts the neutral matter charged under the kept groups that never gets a mass.
Run: python FILE OUT.json PARITY.json ...
"""
import itertools
import json
import sys

import numpy as np
from sixth_shifts_tests import model
from sixth_susy_parity import Even, pairs, parities

BIG = {"A2", "A3", "D3", "A4", "A5"}


def neutral(v, M, odd, conf):
    """(neutral fields charged under a kept group, never massive)."""
    s = np.vstack([M.al[int(c.split(":")[1])][1] for c in conf]) if conf else np.zeros((0, M.P.shape[1]))
    I = M.at["N"][np.abs(M.P[M.at["N"]] @ s.T).max(1, initial=0) > 1e-6]
    lost = 0
    for q in (True, False):
        J = I[odd[I] == q]
        lost += len(J) - v.match(v.table(J, J)) if len(J) else 0
    return len(I), lost


if __name__ == "__main__":
    out = []
    for path in sys.argv[2:]:
        for r in json.load(open(path)):
            M = model(r["parent"], r, r)
            K = np.vstack([M.c, M.w])
            big = [f"{n}:{i}" for i, (n, s) in enumerate(M.al) if n in BIG and np.abs(s @ K.T).max() < 1e-6]
            base = r["confining"]
            if len([b for b in {*big, *base} if b.split(":")[0] in BIG]) < 2:
                continue
            _, X, _ = parities(M)
            seen = set()
            for a in r["parities"]:
                if a["ranks"][0] != 1:
                    continue
                odd = (X @ np.array(a["z"]) % 2).astype(bool)
                for m in range(3):
                    for e in itertools.combinations([b for b in big if b not in base], m):
                        c = base + list(e)
                        if len([b for b in c if b.split(":")[0] in BIG]) < 2 or (tuple(c), a["odd neutral"]) in seen:
                            continue
                        seen.add((tuple(c), a["odd neutral"]))
                        v = Even(M, odd, c)
                        o = {"D = 0": bool(len(v.p) and v.solvable())}
                        if o["D = 0"]:
                            v.prepare()
                            o |= {"never massive": sum(x[3] for x in pairs(v, odd)), "neutral charged matter, never massive": neutral(v, M, odd, c)}
                        out.append({x: r[x] for x in ("parent", "l", "n", "k", "kY", "algebra")} | {"kept": c, "z": a["z"], "ranks": a["ranks"], "uude": a["uude"][0], "QQQL": a["QQQL"][0]} | o)
                        if o["D = 0"]:
                            print(r["parent"], r["n"], r["kY"], r["algebra"], c, a["ranks"], a["uude"][0], a["QQQL"][0], o, flush=True)
    print(len(out), "cases", sum(o["D = 0"] for o in out), "with D = 0", sum(o.get("never massive") == 0 for o in out), "with every pair")
    json.dump(out, open(sys.argv[1], "w"), default=int)
