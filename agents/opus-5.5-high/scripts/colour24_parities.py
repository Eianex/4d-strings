# ruff: noqa: E501, E741
r"""Every different matter parity of one string, not only the stored one: does D = 0 with the cubic F terms and a light top doublet have a solution, and do the forces meet with the forced masses?  (task colour-24, step 1)

Order for a parity: cubic top, D = 0, no extra U(1), two Majorana neutrinos, every extra pair massive by charges (as in forces_filter_parity.py), then colour24_test.py.
LOOSE: the groups that confine the charges +-1/2 may break (as in the 88 parities of M33): then particles of charge 1/2 stay loose, one obstacle more.
Run: python FILE OUT.json ROWS(comma) [largest number of parities = 400] [seconds for one programme] [LOOSE]
"""
import json
import sys
import time
from collections import Counter

import colour24_test as ct
import numpy as np
from forces_filter_parity import left, load, neutrinos, zero_doublets
from sixth_susy_look import cubic_ranks
from sixth_susy_parity import Even, pairs, parities


def every(r, most=400):
    M = load(r)
    _, X, Z = parities(M)
    a, seen, c, n = M.at, set(), Counter(), 0
    fam = np.concatenate([a[k] for k in ("N", "Q+", "u", "d", "L+", "e", "Hu-")])
    Z = [Z[i] for i in np.random.default_rng(0).permutation(len(Z))]
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = odd[fam].tobytes()
        if k in seen:
            continue
        seen.add(k)
        q = {x: [int(i) for i in y[:2]] for x, y in cubic_ranks(M, odd).items()}
        if not q["up"][0]:
            continue
        n += 1
        if n > most:
            c["cut"] = 1
            break
        c["cubic top"] += 1
        v = Even(M, odd, r["confining"])
        if not len(v.p) or not v.solvable():
            continue
        c["D = 0"] += 1
        v.prepare()
        if left(v):
            continue
        c["no U(1)"] += 1
        N = neutrinos(v, odd)
        if N < 2 or sum(x[3] for x in pairs(v, odd) + zero_doublets(v, odd)):
            continue
        c["Majorana, pairs massive"] += 1
        yield {"z": z.tolist(), "ranks": q, "neutrinos": N}, c


if __name__ == "__main__":
    R, t0, res = ct.rows(), time.time(), []
    limit = float(sys.argv[4]) if len(sys.argv) > 4 else 20
    ct.load = lambda r, memo={}: memo.setdefault(json.dumps(r["V"] if "V" in r else r["l"]) + str(r["kY"]), load(r))   # noqa: B006
    for k in (int(x) for x in sys.argv[2].split(",")):
        if "LOOSE" in sys.argv:
            R[k] = (R[k][0] | {"confining": []}, R[k][1])
        r, st, best, c, why = R[k][0], Counter(), [], {}, Counter()
        for m, c in every(r, int(sys.argv[3]) if len(sys.argv) > 3 else 400):   # noqa: B007
            C = ct.Case(r, m)
            I = np.eye(len(C.v.i))
            on = {C.v.kinds[q][0] for n, q in enumerate(C.v.i) if len(C.v.kinds[q]) == 1 and C.v.T.least(I[n], C.v.b) > 1e-6}
            alone = [(j, t) for j, F in C.dW.items() if len(F) == 1 for t in F if set(t) <= on and not C.more[j]]
            s, a = ct.solved(ct.Programme(C, 1e9, ct.WINDOWS[0], False, forces=False), limit)
            st["weak " + a] += 1
            why["one F term with both values forced, nothing up to five fields to cancel it"] += bool(alone)
            if s and sum(len(x["m"]["z"]) > 0 for x in best) < 6:          # forces for six parities at most
                f, b = ct.largest(C, False, limit)
                g, h = ct.largest(C, True, limit) if b else ({}, None)
                best.append({"m": m, "weak": f, "strict": g, "weak best": b, "strict best": h})
                st[f"forces weak {max((float(x) for x in f if f[x] == 'ok'), default=0):.0e}"] += 1
                st[f"forces strict {max((float(x) for x in g if g[x] == 'ok'), default=0):.0e}"] += 1
        res.append({"row": k, "V": r.get("V", r.get("l")), "counts": dict(c), "status": dict(st), "why": dict(why), "best": best})
        print(k, r.get("V", ""), dict(c), dict(st), dict(why), round(time.time() - t0), flush=True)
        json.dump(res, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
