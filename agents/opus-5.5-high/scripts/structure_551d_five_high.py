# ruff: noqa: E501
"""Run: python FILE FIELDS.pkl LIST.json OUT.json. More samples for the degree-5 coefficient that came out compatible with zero, in every convergent assignment, and its partner as a control."""
import json
import sys

import b565_descent_zeros as bz
import higher_couplings_mc as mc
import numpy as np

amp, at, osc = bz.amplitude(sys.argv[1])
rows = json.load(open(sys.argv[2]))["monomials"]
out = {}
for k in (0, 1):
    q = tuple(rows[k]["ids"])
    acc, tw = mc.pieces(amp, q)
    acc = {a: w for a, w in acc.items() if abs(w) > 1e-12}
    res = []
    for seed in (0, 1, 2, 3):
        o, mg = mc.best(amp, q, seed=seed)
        if mg is None or mg < 0.05:
            continue
        x, e, n, low = mc.amplitude(amp, o, 20000000, seed=seed + 11)
        res.append([list(map(int, o)), float(np.real(x)), float(np.imag(x)), float(e), float(mg), int(n)])
        print(rows[k]["fields"], res[-1], flush=True)
    v = np.array([r[1] for r in res])
    e = np.array([r[3] for r in res])
    out[str(rows[k]["fields"])] = {"pieces with different exponents (first ordering)": len(acc), "sum of their weights": [float(np.real(sum(acc.values()))), float(np.imag(sum(acc.values())))], "sum of |weights|": float(sum(abs(w) for w in acc.values())),
                                   "runs [ordering, mu, imaginary, error, margin, pieces]": res, "mean": float(v.mean()), "error of the mean": float(np.sqrt((e**2).sum()) / len(e)), "spread": float(v.std())}
    print(out[str(rows[k]["fields"])]["mean"], out[str(rows[k]["fields"])]["error of the mean"], flush=True)
json.dump(out, open(sys.argv[3], "w"), indent=1)
