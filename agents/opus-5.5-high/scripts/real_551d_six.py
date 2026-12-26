# ruff: noqa: E501
"""551D40AD725A character 39: the degree-6 coefficients of the mass terms of the octet and of W3 (question R7775 of task 551d-unify: are they equal?).

Rows of the tensors MW3 and Moctet of total degree 6 (two legs and four vevs) of the table, with the Monte Carlo of exact_higher_b565.py `six` (higher_couplings_mc):
zero or two twist fields only. mu = d^6 W / (g_st^4 alpha'^(3/2)); the coefficient of the table is 1.12^3 mu / (factorials of repeated fields).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE X.pkl FIELDS.pkl OUT.json [SAMPLES] [SEEDS]
"""
import json
import pickle
import sys
import time
from collections import Counter
from math import factorial

import b565_descent_zeros as bz
import higher_couplings_mc as mc
import numpy as np

d = pickle.load(open(sys.argv[1], "rb"))
amp, at, osc = bz.amplitude(sys.argv[2])
samples, seeds = int(sys.argv[4]) if len(sys.argv) > 4 else 1000000, int(sys.argv[5]) if len(sys.argv) > 5 else 2
keys = {int(i): str(k) for i, k in zip(d["ids"], d["keys"], strict=True)}
out, t0 = [], time.time()
for _, name, deg, q in bz.rows(d):
    if name not in ("MW3", "Moctet") or deg not in (4, 6):
        continue
    row = {"tensor": name, "degree": deg, "fields": list(q), "vevs": [keys[i] for i in q if i in keys], "legs": [i for i in q if i not in keys], "oscillator state": bool(osc & set(q))}
    if not row["oscillator state"]:
        ids = tuple(at[i] for i in q)
        row["twist fields"] = int(sum(amp.al.tw[i] for i in ids))
        row["factorials of repeated fields"] = int(np.prod([factorial(c) for c in Counter(q).values()]))
        if deg == 6 and row["twist fields"] in (0, 2):
            runs = []
            for seed in range(seeds):
                o, mg = mc.best(amp, ids, seed=seed)
                if mg is None:
                    runs.append([None, 0.0, 0.0, 0.0, None])
                    break
                if mg >= 0.05:
                    x, e, _, _ = mc.amplitude(amp, o, samples, seed=seed + 1)
                    runs.append([list(map(int, o)), float(np.real(x)), float(np.imag(x)), float(e), float(mg)])
                print("  ", name, row["vevs"], runs[-1] if runs else "no convergent assignment", f"{time.time() - t0:.0f} s", flush=True)
            if runs:
                v, e = np.array([r[1] for r in runs]), np.array([r[3] for r in runs])
                row |= {"runs [ordering, mu, imaginary, error, margin]": runs, "mu": float(v.mean()), "error": float(max(np.sqrt((e**2).sum()) / len(e), v.std() / max(1, np.sqrt(len(v) - 1)) if len(v) > 1 else 0)),
                        "table coefficient": float(1.12**3 * v.mean() / row["factorials of repeated fields"])}
    out.append(row)
    print(json.dumps({a: b for a, b in row.items() if not a.startswith("runs")}), flush=True)
    json.dump({"note": "degree-4 and degree-6 rows of the octet and W3 mass tensors of 551D40AD725A character 39; mu = d^6 W / (g_st^4 alpha'^(3/2)), Monte Carlo of higher_couplings_mc", "samples": samples, "rows": out}, open(sys.argv[3], "w"), indent=1)
