# ruff: noqa: E501, E741
r"""Clean vacuum of a string with a matter parity: masses order by order, light Higgs and first-order masses inside the parity  (task sixth-susy, step 3)

Run: python FILE E8_OR_E6 PARITY.json OUT.json [TOP]
"""
import json
import sys
import time

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from sixth_susy_flat import mirrors, problem
from sixth_susy_orders import Orders
from sixth_susy_parity import parities
from sixth_susy_yukawa import Model, ranks


def matched(T, m):
    A = (T >= 0) & (T <= m)
    return int((maximum_bipartite_matching(csr_matrix(A)) >= 0).sum()) if A.size else 0


def cubic_ranks(M, odd, signs=None):
    """Rank of the first-order matrices between odd matter and an even Higgs: (generic, one component)."""
    a, out = M.at, {}
    for n, (A, B, H) in {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+"), "lepton": ("e", "L-", "L+")}.items():
        A, B, H = a[A][odd[a[A]]], a[B][odd[a[B]]], a[H][~odd[a[H]]]
        T = M.cubic(A, B, H)
        s = signs.cubic(A[[t[0] for t in T]], B[[t[1] for t in T]], H[[t[2] for t in T]]) if signs and T else None
        out[n] = ranks(T, len(A), len(B), len(H), s)
    return out


def vacuum(M, odd, conf, top=4, time_=30., **k):
    N, cuts = M.at["N"], []
    N = N[~odd[N]]
    for step in range(60):                                              # until no F term with up to `top` + 1 fields is left
        r = problem(M, odd, conf, time=time_, cuts=cuts, **k)
        if r is None:
            return None
        O = Orders(M, r["on"], top)
        bad = O.violations(N)
        if not bad:
            break
        cuts += list(bad)
    r["rounds"], r["cuts"] = step + 1, len(cuts)
    r["pairs by order"] = {}
    for nm, y, I, J in mirrors(M):
        T = {q: O.table(I[odd[I] == q], J[odd[J] == q]) for q in (True, False)}
        n = sum(min(t.shape) for t in T.values())
        r["pairs by order"][f"{nm} {y:g}"] = [n, [sum(matched(t, m) for t in T.values()) for m in range(top + 1)]]
    r["F terms"] = len(bad)
    return r


if __name__ == "__main__":
    t0, out, top = time.time(), [], int(sys.argv[4]) if len(sys.argv) > 4 else 4
    for d in json.load(open(sys.argv[2])):
        M = Model(sys.argv[1], d["V"], d["c"], d["w"], d["Y"])
        E, X, Z = parities(M)
        for m in d["models"]:
            if m["never massive"]:
                continue
            odd = (X @ np.array(m["z"]) % 2).astype(bool)
            c = cubic_ranks(M, odd)
            if not c["up"][0]:
                continue
            r = vacuum(M, odd, d["confining"], top)
            if r is None:
                continue
            out.append({k: d[k] for k in ("V", "c", "w", "kY", "Y", "algebra", "confining")} | {"z": m["z"], "even doublets": m["even doublets"], "cubic": c} | r)
            left = {k: v[0] - v[1][-1] for k, v in r["pairs by order"].items()}
            print(d["V"], d["kY"], {k: v[:2] for k, v in c.items()}, "even H", m["even doublets"], "on", len(r["on"]), "left", left, "F", r["F terms"], "rounds", r["rounds"], round(time.time() - t0), flush=True)
            json.dump(out, open(sys.argv[3], "w"))
