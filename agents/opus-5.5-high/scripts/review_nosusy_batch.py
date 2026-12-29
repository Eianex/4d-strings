# ruff: noqa: E501
"""One-loop masses of every massless scalar of the 193 strings called stable, by the second code, with the least slope along D = 0 (linear programme).

Run: python FILE INPUT.pkl OUT.pkl [V ...]
"""
import pickle
import sys

import numpy as np
from review_nosusy_linear import String, masses
from scipy.optimize import linprog


def worst(W, m):
    """Least sum m_i t_i with sum t_i w_i = 0, sum t = 1, t >= 0 (None without a flat direction)."""
    r = linprog(m, A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(W.shape[1]), 1], bounds=(0, None), method="highs")
    return r.fun if r.status == 0 else None


if __name__ == "__main__":
    inp = pickle.load(open(sys.argv[1], "rb"))
    out = sys.argv[2]
    try:
        res = pickle.load(open(out, "rb"))
    except FileNotFoundError:
        res = {}
    vs = [tuple(map(int, x.split(","))) for x in sys.argv[3:]] or sorted(inp["lattices"]["E6E6E6A2A2"][2])
    for V in vs:
        if V not in res:
            S = String(inp, "E6E6E6A2A2", V)
            r = masses(S)
            W = np.vstack([x[0] for x in r])
            res[V] = {"class": np.concatenate([np.full(len(x[0]), c) for c, x in enumerate(r)]), "w": W, "m2": np.concatenate([x[1] + x[2] for x in r]),
                      "smooth": np.concatenate([x[1] for x in r]), "T": [x[3] for x in r]}
            pickle.dump(res, open(out, "wb"))
        r = res[V]
        each = [worst(r["w"][r["class"] == c], r["m2"][r["class"] == c]) if (r["class"] == c).any() else None for c in range(4)]
        print(V, "weights", len(r["w"]), "negative", int((r["m2"] < 0).sum()), "one class", [None if x is None else round(float(x), 4) for x in each], "all four", worst(r["w"], r["m2"]), flush=True)
