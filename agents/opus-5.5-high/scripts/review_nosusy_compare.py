# ruff: noqa: E501, UP031
"""Masses of every scalar weight: second code against the counting formula under test (nosusy_htypes_vacuum.vacuum with higgs_zero_counting.json).

Run: python FILE MASSES.pkl
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from nosusy_e6_engine import Left
from nosusy_htypes_flat import Mass
from nosusy_htypes_vacuum import vacuum
from review_nosusy_batch import worst

L, mass = Left("E6E6E6A2A2"), Mass(Path(__file__).parents[1] / "data" / "higgs_zero_counting.json")
res, big, n, sign, neg = pickle.load(open(sys.argv[1], "rb")), [], 0, 0, []
for V, r in sorted(res.items()):
    W, m, *_ = vacuum(L, V, mass)
    d = np.abs(r["w"][:, None] - W[None]).max(-1)
    j = d.argmin(1)
    assert len(W) == len(r["w"]) and d.min(1).max() < 1e-4 and len(set(j.tolist())) == len(j), V
    e = np.abs(m[j] - r["m2"])
    big.append((e.max(), V))
    n += len(e)
    sign += int(((m[j] < 0) != (r["m2"] < 0)).sum())
    s = worst(r["w"], r["m2"])
    if V != (0, 17, 47, 9, 20) and s is not None and s < 0:
        neg.append((V, round(s, 4)))
print(len(res), "strings,", n, "weights; largest difference", max(big), "signs that differ", sign, "| strings with a negative slope by the second code", neg)
if len(sys.argv) > 2:                                                # table for data/review_nosusy_slopes.json
    import json
    out = []
    for V, r in sorted(res.items()):
        c = r["class"]
        s = [worst(r["w"][c == k], r["m2"][c == k]) if (c == k).any() else None for k in range(4)] + [worst(r["w"], r["m2"])]
        s = [None if x is None else round(float(x), 4) for x in s]
        out.append({"V": V, "weights": len(c), "negative": int((r["m2"] < 0).sum()), "least slope, one class": s[:4], "least slope, all classes": s[4]})
    with open(sys.argv[2], "w") as f:
        f.write("[\n" + ",\n".join(json.dumps(x) for x in out) + "\n]\n")
