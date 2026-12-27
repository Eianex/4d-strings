# ruff: noqa: E501
"""LIST.json for exact_higher_b565.py five: the W monomials of degree 5 of 551D40AD725A character 39 (and the cubic ones, for the relation of the competing equations)."""
import json
import pickle
import sys

import b565_descent_zeros as bz

d = pickle.load(open(sys.argv[1], "rb"))
amp, at, osc = bz.amplitude(sys.argv[2])
out = []
for _, name, deg, q in bz.rows(d):
    if name == "W" and deg == 5:
        out.append({"fields": list(q), "ids": [at[i] for i in q], "twist": int(sum(amp.al.tw[at[i]] for i in q)), "in": ["W"]})
json.dump({"monomials": out}, open(sys.argv[3], "w"))
print(len(out), [m["twist"] for m in out])
