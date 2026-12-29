# ruff: noqa: E501, E741
r"""Hidden groups of M30, M31 and string 56 that can survive the neutral values, and how much of their matter those values can make heavy  (task hidden-scale, step 1)

M30, M31: exact spectrum of sixth_susy_yukawa.Model, matter parity of data/sixth_susy.json.  For every set H of hidden simple factors kept whole: only even neutral singlets of H can be on; is D = 0 solvable;
which charged fields can pair to all orders (minus the total charge in the cone of the fields that are on; H-momentum rules not applied, so "heavy" is the most favourable case).
C_eff = C - (pairs without mass from W) x (2 T of one component).  String 56: spectrum of su5su2_string.
Run: python FILE OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import networkx as nx
import numpy as np
from sixth_susy_look import parities
from sixth_susy_parity import Even, pairs
from sixth_susy_yukawa import Model

COX = {"A1": 2, "A2": 3, "D3": 4, "E6": 12}


def index2(M, i, F):
    """Sum of 2 T over the fields F (all components listed) for the factor i, level one."""
    s = M.al[i][1]
    return float(((M.P[F] @ np.linalg.pinv(s) @ s) ** 2).sum() / len(s)) if len(F) else 0.0


def unpaired(v, M, i, odd):
    """2 T left without mass by the best pairing of the fields charged under the factor i."""
    s = M.al[i][1]
    F = np.flatnonzero(np.abs(M.P @ s.T).max(1) > .5)
    W = np.round(M.P[F] @ s.T).astype(int)
    G = nx.Graph()
    G.add_nodes_from(range(len(F)))
    for a, b in itertools.combinations(range(len(F)), 2):
        if (W[a] == -W[b]).all() and odd[F[a]] == odd[F[b]] and np.abs((M.P[F[a]] + M.P[F[b]]) @ np.vstack([M.c, M.w, M.Y[None]]).T).max() < 1e-4 and v.ok(M.P[F[a]] + M.P[F[b]]):
            G.add_edge(a, b)
    m = nx.max_weight_matching(G, maxcardinality=True)
    left = [F[a] for a in set(range(len(F))) - {x for e in m for x in e}]
    return index2(M, i, F), index2(M, i, np.array(left, int))


def string(d):
    M = Model("e6", d["V"], d["c"], d["w"], d["Y"])
    _, X, _ = parities(M)
    odd = (X @ np.array(d["z"]) % 2).astype(bool)
    vis = [i for i, (_, s) in enumerate(M.al) if np.abs(s @ np.vstack([M.c, M.w]).T).max() > 1e-6]
    hid = [i for i in range(len(M.al)) if i not in vis]
    out = {"factors": [], "kept": []}
    for i in hid:
        n, s = M.al[i]
        q = np.round(M.P @ s.T).astype(int)
        dom = Counter(str(tuple(map(int, x))) for x in q[(q >= 0).all(1) & (q != 0).any(1)])
        F = np.flatnonzero((q != 0).any(1))
        t2 = index2(M, i, F)
        out["factors"].append({"factor": f"{n}:{i}", "level": round(2 / float(s[0] @ s[0]), 3), "C": COX[n], "highest weights": dom, "2T": round(t2, 3), "b = 3C - T, all matter": 3 * COX[n] - t2 / 2, "carries hypercharge": bool(np.abs(s @ M.Y).max() > 1e-6)})
    small = [i for i in hid if out["factors"][hid.index(i)]["2T"] > 0]
    for r in range(len(small) + 1):
        for H in itertools.combinations(small, r):
            v = Even(M, odd, [f"{M.al[i][0]}:{i}" for i in H])
            row = {"kept besides E6": [f"{M.al[i][0]}:{i}" for i in H], "even singlets": len(v.kinds), "D = 0": bool(len(v.p) and v.solvable())}
            if row["D = 0"]:
                v.prepare()
                row["on"] = len(v.i)
                row["2T of H, 2T without mass"] = [[round(z, 3) for z in unpaired(v, M, i, odd)] for i in H]
                p = pairs(v, odd)
                row["Standard Model pairs: name, 6Y, number, never massive"] = [[a, b, float(c), float(e)] for a, b, c, e in p]
                row["never massive"] = float(sum(x[3] for x in p))
            out["kept"].append(row)
            print(d["label"], {k: z for k, z in row.items() if not k.startswith("Stand")}, flush=True)
    return out


def s56():
    import su5su2_string as s
    alg, f, _, _ = s.string(56, (48, 60))
    i = alg.names.index("SU(3)_1")
    Z = [x for x in f if x.dims[i] != 1]
    N = [x for x in f if x.dims == (1, 1, 1)]
    return {"algebra": alg.names, "hidden fields": [{"name": x.name, "labels": str(x.labels[i]), "charges": x.free, "classes g, h": str((x.g, x.h))} for x in Z], "neutral singlets": len(N), "b = 9 - T, all matter": 9 - len(Z) / 2}


if __name__ == "__main__":
    res = {"note": __doc__, "56": s56()}
    print(res["56"])
    for d in json.load(open("../data/sixth_susy.json"))["strings"]:
        if d["label"] in ("S1", "S3"):
            res[{"S1": "M30", "S3": "M31"}[d["label"]]] = o = string(d)
            print(o["factors"])
    json.dump(res, open(sys.argv[1], "w"), indent=0)
