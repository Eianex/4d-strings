# ruff: noqa: E501, E741
"""Small data of task order6: counts, the model that passes the class test, the models with exact families (from the working files in /tmp/order6)."""

import json
import pickle
from collections import Counter
from pathlib import Path

import numpy as np
import order6_z3z3 as z

D = Path("/tmp/order6")
OUT = Path(__file__).resolve().parents[1] / "data" / "order6.json"
FUN = [[0, 0, 0, 2, 0, 0, 6, 0, 2, 0, 1, 1, 0, 0, 0, 0], [0, 0, 0, 2, 0, 0, 6, 0, 2, 0, 1, 0, 1, 0, 0, 0], [0, 0, 0, 2, 0, 0, 2, 4, 2, 0, 1, 1, 0, 0, 0, 0], [0, 0, 0, 2, 0, 0, 2, 4, 2, 0, 1, 0, 1, 0, 0, 0]]


def ints(x):
    y = np.rint(2 * np.array(x)).astype(int)
    assert np.abs(2 * np.array(x) - y).max() < 1e-9
    return y.tolist()


def load(n):
    with open(D / n, "rb") as f:
        return pickle.load(f)


if __name__ == "__main__":
    vis, tr, _ = load("z3z3.pkl")
    P = z.model(vis[565], tr[9866])
    out = {"units": "shift vectors are given times 2; z33: P1 = 3 V1, P2 = 3 V2, A = 3 W; z36: P = 6 V2, A = 3 V1"}
    out["z33_passing"] = {"P1,P2,A x2": [ints(p) for p in P], "torsion": [1, 0], "Y index": 3, "functionals": FUN}
    _, vecs, hid, ok, net = load("z36net.pkl")
    out["z36_net_Q"] = {str(t): {str(k): v for k, v in sorted(Counter(np.abs(net[t][ok]).tolist()).items())} for t in range(3)}
    rows = []
    for i, x, t, Y, ky, free, fi, ex, _, r, g in load("z36hycls.pkl"):
        rows.append({"P x2": ints(np.r_[vecs[i][0], hid[x][0]]), "A x2": ints(np.r_[vecs[i][1], hid[x][1]]), "torsion": t, "Y": Y, "k_Y": ky, "free": free, "D0": bool(fi), "extra": ex, "stops": r[0][1] if r[0][0] == 0 else "d or L (e last)", "group": g})
    out["z36_exact_general_Y"] = rows
    n, C, res = load("z33run.pkl")
    out["z33_general_counts"] = {str(k): v for k, v in sorted(C.items(), key=str)}
    tab = Counter((r[7], "D0" if r[9] and not r[10] else "no D0", "pass" if r[12][0] not in (0, "cap") else "stopped" if r[12][0] == "cap" else "fails at " + r[12][1]) for r in res)
    out["z33_general_table"] = [[*k, v] for k, v in sorted(tab.items(), key=str)]
    OUT.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    print(OUT, OUT.stat().st_size, len(rows), len(res), n)
