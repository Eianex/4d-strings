# ruff: noqa: E501, E731, E741
r"""Numbers of the split models (colour and weak in different E8) that pass the judge: extra pairs and forces (task order6-hyper, point 3).
Run: python FILE JUDGED.pkl OUT.json
"""

import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import order6_class as cl
import order6_full as f
import order6_z3z3 as z
import order6hyper_forces as Fo
from order6hyper_split_top import T, model


def pairs(P, a, b, Y, S):
    """Extra pairs, those swallowed by heavy gauge bosons and the light Higgs pair taken away."""
    w, I = z.chiral(*P, a, b)
    key = lambda x: (*np.rint(T @ x).astype(int).tolist(), round(6 * float(x @ Y)))
    C, E = Counter(), Counter()
    for x, m in zip(w / 6, (I[:, 2] * I[:, 6]).tolist(), strict=True):
        C[key(x)] += m
    for x in f.gauge_roots(S):
        E[key(x)] += 1
    out = {}
    for (p, q, r, y), n in cl.KIND.items():
        out[n] = int(min(C[p, q, r, y], C[q, p, r, -y]) - E[p, q, r, y]) - (n == "L")
    return out


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as fh:
        L = [r for r in pickle.load(fh) if r[5][0] == "LIVE"]
    out = []
    for n, (t, u, c, r, a, b), _, ky, Y, det in L:
        P = model(t, u, c, r)
        S = [2 * p for p in P]
        e = {"number": n, "group": f.group(S), "k_Y": str(ky), "P1, P2, A x2": [np.rint(2 * p).astype(int).tolist() for p in P], "torsion": [int(a), int(b)], "colour and weak roots": T.astype(int).tolist(), "Y": [str(Fr(float(q)).limit_denominator(1000)) for q in Y], "pairs": pairs(P, a, b, Y, S), "operators allowed": det[1]["ops"]}
        for ms in (1e3, 3e3, 1e5):
            e[f"miss {ms:g} GeV"] = round(Fo.miss(ky, e["pairs"], ms)[0], 3)
        out.append(e)
        print(n, e["group"], "k", e["k_Y"], e["pairs"], "miss", e["miss 3000 GeV"], flush=True)
    with open(sys.argv[2], "w") as fh:
        fh.write(json.dumps(out, separators=(",", ":")) + "\n")
