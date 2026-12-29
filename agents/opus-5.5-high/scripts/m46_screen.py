# ruff: noqa: E501, E741
r"""Children of M46 and M47 with one added order-3 shift: filters in the order B - L broken, one heavy up quark, D = 0, pairs, charges  (task m46-children, step 2)

1. B - L: for every matter parity, all even neutral fields on (D = 0 not asked): does a U(1) stay on the odd known matter?  Best possible case, by charges, exact.
2. One heavy up quark: rule of one_heavy_screen.families, with the same fields on.
2 and 3 as run: D = 0, U(1)s, pairs and Majorana first (fast), then the family rule on the parities that pass; first with the hidden factors that confine all fractional charges kept whole, then without that condition.
At most PER rows of every signature (k_Y, free directions, chirals, gauge bosons, class sums) are built; equal contents (numbers and hidden algebra) are studied once for every signature row.
Run: python m46_screen.py PARENTS.json INDEX OUT.json META.json PER CHILD.out [CHILD.out ...]
"""
import json
import os
import sys
import time
from collections import Counter

import numpy as np
from low_ky2_best import anomaly
from low_ky_pass import fractional, left
from one_heavy_children import read
from one_heavy_children_screen import build
from one_heavy_screen import families, good
from sixth_lattices_parity import neutral_doublets, neutrinos
from sixth_lattices_tests import hidden, model
from sixth_susy_parity import Even, pairs, parities
from sixth_susy_scan import numbers
from sixth_susy_vacuum import centre

KNOWN = ("Q+", "u", "d", "e", "L-")


def stays(M, odd, on):
    """Number of U(1)s on the odd known matter (Y apart) that no field of `on` breaks."""
    s = np.linalg.svd(np.vstack([M.c, M.w, M.Y[None], M.P[on]]))
    K = s[2][int((s[1] > 1e-6).sum()):]
    I = np.concatenate([M.at[k][odd[M.at[k]]] for k in KNOWN])
    return int(np.linalg.matrix_rank(M.P[I] @ K.T, tol=1e-6)) if len(K) else 0


def study(M, most=16, deep=5):
    """Counts and models: D = 0 for at most `most` parities that break B - L, families for at most `deep` different ones with no U(1) on the known matter, all pairs massive and two Majorana masses."""
    _, X, Z = parities(M)
    N, seen, out, todo = M.at["N"], set(), [], []
    known = np.concatenate([M.at[k] for k in (*KNOWN, "Hu-", "L+")])
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = (tuple(odd[N].tolist()), tuple(odd[known].tolist()))
        if k not in seen:
            seen.add(k)
            todo.append((int((~odd[N]).sum()), odd, z))
    todo.sort(key=lambda t: -t[0])
    r = {"parities": len(todo), "B - L broken": 0, "D = 0": 0, "no U(1), D = 0": 0, "pairs": 0, "one up": 0, "models": out}
    C = [n for n, _ in centre(M)[:6]]                                   # hidden factors that must stay whole so that no charge is loose
    r["charges"] = "loose" if not C else "whole" if not C[0] else "confinable"
    kinds_, tried = set(), 0
    for _, odd, z in todo:
        ev = N[~odd[N]]
        if not len(ev) or stays(M, odd, ev):
            continue
        r["B - L broken"] += 1
        if tried >= most:
            continue
        tried += 1
        done = False
        for names in [*C, None]:                                       # None: nothing asked of the hidden groups
            if names is None and done:
                break
            v = Even(M, odd, names or [])
            if not len(v.p) or not v.solvable():
                continue
            r["D = 0"] += 1
            v.prepare()
            u = left(v)
            if u[1]:
                continue
            r["no U(1), D = 0"] += 1
            lost, nu = float(sum(x[3] for x in pairs(v, odd) + neutral_doublets(v, odd))), neutrinos(v, odd)
            if lost or nu < 2:
                continue
            r["pairs"] += 1
            done = True
            on = [int(i) for q in v.i for i in v.kinds[q]]
            k = (names is None, len(on), nu, u, tuple(int(odd[M.at[q]].sum()) for q in KNOWN), len(kinds_) if len(kinds_) < 2 else 0)
            if k in kinds_ or len(kinds_) >= deep:
                continue
            kinds_.add(k)
            f = families(M, odd, on)
            g = good(f)
            r["one up"] += g["up"]
            out.append({"z": z.tolist(), "confining": names, "on": len(on), "Majorana": nu, "U(1) left": u[0], "one heavy": g, "families": f})
    return r


if __name__ == "__main__":
    o, per, t0 = json.load(open(sys.argv[1]))[int(sys.argv[2])], int(sys.argv[5]), time.time()
    P = model(o["tag"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    meta, res, sig, seen, cnt, clock = json.load(open(sys.argv[4])), [], Counter(), set(), Counter(), Counter()
    for path in sys.argv[6:]:
        rows = list(read(path, meta))
        f = [x.split("|") for x in open(path)]
        for r, x in zip(rows, f, strict=False):
            cnt["rows"] += 1
            s = (round(r["kY"], 4), r["free"], r["chirals"], int(x[3].split()[1]))
            if sig[s] >= per:
                continue
            sig[s] += 1
            t1 = time.time()
            M = build(P.L, tuple(o["V"]), r["l"], r["k"], P.c, P.w, r["Y"])
            n = numbers(M.P, M.c, M.w, M.Y)
            clock["build"] += time.time() - t1
            k = json.dumps([*s, hidden(M), sorted((str(a), b) for a, b in n.items())])
            if k in seen:
                continue
            seen.add(k)
            cnt["contents"] += 1
            t1 = time.time()
            e = {"l": np.round(r["l"], 6).tolist(), "k": r["k"], "kY": r["kY"], "free": r["free"], "hidden": hidden(M), "Y": M.Y.tolist(), "chirals": len(M.ch), "gauge": len(M.g), "fractional": int(fractional(M).sum()),
                 "extra Q u d e, Hu": [int(n[x]) for x in (("~Q", -1.), ("3", 4.), ("3", -2.), ("1", -6.), ("2", 3.))]}
            try:
                e |= study(M)
            except (MemoryError, AssertionError) as q:
                cnt["failed"] += 1
                print("failed", repr(q)[:80], flush=True)
                continue
            clock["study"] += time.time() - t1
            for q in ("parities", "B - L broken", "D = 0", "no U(1), D = 0", "pairs", "one up"):
                cnt[q] += e[q] > 0
            if e["B - L broken"]:
                cnt["broken, confinable"] += e["charges"] != "loose"
                cnt["one up, confining kept"] += any(m["one heavy"]["up"] and m["confining"] is not None for m in e["models"])
                e["anomaly"] = anomaly(M)
                res.append(e)
            if e["B - L broken"] and e["pairs"]:
                print(round(e["kY"], 4), e["charges"], e["hidden"], e["extra Q u d e, Hu"], "frac", e["fractional"], "k", e["k"], {q: e[q] for q in ("parities", "B - L broken", "D = 0", "no U(1), D = 0", "pairs", "one up")}, flush=True)
                for m in e["models"][:4]:
                    print("     Majorana", m["Majorana"], "on", m["on"], "confining", m["confining"], "U(1)", m["U(1) left"], {q: [y[:2] for y in w.values()] for q, w in m["families"].items()}, m["one heavy"], flush=True)
                json.dump(res, open(sys.argv[3] + ".tmp", "w"), separators=(",", ":"))
                os.replace(sys.argv[3] + ".tmp", sys.argv[3])
            if cnt["contents"] % 100 == 0:
                print("   ", dict(cnt), len(sig), {a: round(b) for a, b in clock.items()}, round(time.time() - t0), "s", flush=True)
    json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
    print("END", dict(cnt), "signatures", len(sig), {a: round(b) for a, b in clock.items()}, round(time.time() - t0), "s")
