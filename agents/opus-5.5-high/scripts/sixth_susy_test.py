# ruff: noqa: E501, E741
r"""Directed checks of the task sixth-susy, about two minutes, and the small data file.   Run: python FILE [OUT.json]"""
import json
import sys

import numpy as np
from sixth_susy_look import cubic_ranks, parities
from sixth_susy_orders import Orders, exact
from sixth_susy_signs import Cocycle, invariance
from sixth_susy_yukawa import Model

# label, V, k_Y, wanted first-order ranks (up, down, lepton), gauge rank-independent of the Higgs direction
MODELS = [("S1", [0, 23, 37, 3, 15], 3., (1, 1, 1)), ("S2", [3, 10, 23, 8, 23], 11 / 3, (1, 0, 1)), ("S3", [0, 18, 23, 8, 15], 3., (1, 0, 1)), ("S4", [3, 10, 105, 8, 8], 11 / 3, (1, 0, 0))]


def anomalies(M):
    """Largest cubic and mixed anomaly of hypercharge, and its trace."""
    y = M.P @ M.Y
    a = [abs((y**3).sum()), abs(y.sum())]
    for _, s in M.al:
        a.append(abs((y * ((M.P @ s.T)**2).sum(1)).sum()))
    return float(max(a))


if __name__ == "__main__":
    D = {(tuple(d["V"]), round(d["kY"], 3)): d for d in json.load(open(sys.argv[2]))} if len(sys.argv) > 2 else {(tuple(d["V"]), round(d["kY"], 3)): d for d in json.load(open("../data/sixth_susy.json"))["strings"]}
    out = []
    for lab, V, k, want in MODELS:
        d = D[tuple(V), round(k, 3)]
        M = Model("e6", d["V"], d["c"], d["w"], d["Y"])
        C = Cocycle(M)
        _, X, Z = parities(M)
        inv, n = invariance(M, C, 6)[:2]
        best = None
        zs = [np.array(d["z"])] if "z" in d else [np.array(m["z"]) for m in d["models"] if not m["never massive"]]
        for z in zs:
            odd = (X @ z % 2).astype(bool)
            r = cubic_ranks(M, odd, C)
            if tuple(r[x][0] for x in ("up", "down", "lepton")) == want:
                best = z, odd, r
                break
        assert best, lab
        z, odd, r = best
        one = {x: v[:2] for x, v in r.items()}
        assert all(v[0] == v[1] for v in one.values()), "the rank must not depend on the Higgs direction"
        where = {}
        for x, (A, B, H) in {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+"), "lepton": ("e", "L-", "L+")}.items():
            a = M.at
            A, B, H = a[A][odd[a[A]]], a[B][odd[a[B]]], a[H][~odd[a[H]]]
            where[x] = sorted({f"{M.K[A[i]]}{M.K[B[j]]}{M.K[H[l]]}" for i, j, l in M.cubic(A, B, H)})
        # integer programme against direct enumeration
        N = M.at["N"][~odd[M.at["N"]]][:12]
        O = Orders(M, N, 4)
        bad = tot = 0
        for i in M.at["d"][:6]:
            for j in M.at["~d"][:6]:
                t, e = O.least((i, j)), exact(O, (i, j), 4)
                tot += 1
                bad += (t[0] if t else None) != e
        assert not bad and inv < 1e-9 and anomalies(M) < 1e-8, (bad, inv, anomalies(M))
        print(lab, V, round(k, 3), d["algebra"], len(M.P), "chirals; gauge identities", n, "violation", inv, "; anomalies", f"{anomalies(M):.0e}", "; ranks", one, where, "; orders", tot, "equal", flush=True)
        out.append({"label": lab, **{x: d[x] for x in ("V", "c", "w", "kY", "Y", "algebra", "confining")}, "z": z.tolist(), "ranks": [r[x][0] for x in ("up", "down", "lepton")], "sectors (Q, u, H), (Q, d, H), (e, L, H)": where,
                    "even pairs": {x: int((~odd[M.at[x]]).sum()) for x in ("~Q-", "~d", "~u", "~e", "Hu-")}, "pairs beyond the families": {x: len(M.at[x]) for x in ("~Q-", "~d", "~u", "~e")}, "H_u": len(M.at["Hu-"])})
    if len(sys.argv) > 2:
        json.dump({"task": "sixth-susy", "strings": out}, open(sys.argv[1], "w"))
