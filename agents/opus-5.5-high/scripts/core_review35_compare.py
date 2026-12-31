# ruff: noqa: E501
"""core-review35: the five strings of core_real8.py against the torus of core_review35.py, and state lists compared.

Run: python core_review35_compare.py PATH_TO_core_real8.py  (that file lives in opus-5.5-high/core-real8 @ e6a79600).
For each string: (a) q^0 term of the whole torus, from its shift and turn only, against the sum over its net states;
(b) for B and D, invariants sum n(p) n(p') (p.p')^m of its list and of ours: equal if the lists differ by a rotation.
"""
import importlib.util
import json
import sys

import core_review35 as me
import numpy as np

spec = importlib.util.spec_from_file_location("real8", sys.argv[1])
their = importlib.util.module_from_spec(spec)
spec.loader.exec_module(their)
U = their.U
g = np.random.default_rng(2)


def w(i, n):
    return np.array(their.weight(i, n)) / U


def flip(x):
    """Their E6 has the first three entries equal, ours the last three."""
    return np.asarray(x)[..., ::-1]


third = np.array([1, -1, 0]) / 3
torus = {"A": (me.shifted(w(2, 3), w(2, 3), third, 2 / 3, "A2"), 3), "B": (me.shifted(w(3, 4), w(8, 4), np.zeros(4), 1 / 2, "A1"), 4),
         "C": (me.shifted(w(4, 6), w(4, 6), np.zeros(3), 1 / 3, "A2"), 6), "E": (me.shifted(w(4, 6), w(7, 6), np.zeros(3), 1 / 3, "A2"), 6),
         "D": (me.exchanged(flip(their.X8) / 8, flip(their.X2) / 4), 4)}


def invariants(p, c, split):
    """Exact: p integer (scaled), metric by blocks given as (columns, weight)."""
    q = sum(k * (p[:, a:b].astype(object) @ p[:, a:b].T.astype(object)) for a, b, k in split)
    return [int((np.outer(c, c).astype(object) * q ** m).sum()) for m in (1, 3, 5, 7, 9)]


def test(key, r):
    """Their net states against the torus."""
    p, c = np.array(list(r["net"])), np.array(list(r["net"].values()))
    (f, sq), n = torus[key]
    tor, sta = [], []
    for _ in range(3):
        if key == "D":
            z = [g.normal(size=8) * .1 for _ in range(2)]
            for x in z:
                x[5:] = x[5:].mean()
            y = np.concatenate([flip(z[1]), flip(z[0])])  # their order: common pair first
        else:
            z = [g.normal(size=8) * .1, g.normal(size=8) * .1, g.normal(size=p.shape[1] - 16) * .1]
            z[2] -= z[2].mean() if key != "B" else np.repeat([z[2][:2].mean(), z[2][2:].mean()], 2)
            y = np.concatenate(z)
        tor.append(me.torus(f, sq, n, z))
        sta.append((c * np.exp(2j * np.pi * (p @ y) / U)).sum())
    return me.against(tor, sta)


out = {}
for key, make in their.strings():
    if key not in torus:
        continue
    r = make()
    p, c = np.array(list(r["net"])), np.array(list(r["net"].values()))
    out[key] = {"each hand": r["charged fermions of hand +/-"][0], "whole torus against their states, relative": test(key, r)}
    if key in "BD":
        st = me.string_b() if key == "B" else me.string_d()
        mine = {}
        for h in st["hand"].values():
            for (q, e), v in h.items():
                mine[st["flat"](q)] = mine.get(st["flat"](q), 0) + e * v
        mine = {q: v for q, v in mine.items() if v}
        a = np.array([[int(x * U) for x in q] for q in mine])
        d = np.array(list(mine.values()))
        # twice the metric, to stay in integers: level 2 charges weigh 1/2
        i1 = invariants(p, c, [(0, 8, 1), (8, 16, 2)] if key == "D" else [(0, 20, 2)])
        i2 = invariants(a, d, [(0, 8, 2), (8, 16, 1)] if key == "D" else [(0, 16, 2), (16, 18, 1)])
        out[key]["same list up to a rotation (five exact invariants)"] = i1 == i2
        out[key]["different net charges, theirs and ours"] = [len(p), len(a)]
    print(key, out[key], flush=True)
# does the test see the three repairs? take them out one at a time
source = open(sys.argv[1]).read()
for what, old, new, keys in (("Gauss sign", "(H if kind == \"A2\" and k == 2 else 0)", "0", "CE"),
                             ("class shift", "if kind == \"A1\" and k == 2 else 0", "if False else 0", "B"),
                             ("two copies", "copies = 2 ", "copies = 1 ", "D"), ("quarter phase", "+ F(1, 4) - (r * v", "- (r * v", "D"),
                             ("sign of the quarter phase", "+ F(1, 4) - (r * v", "- F(1, 4) - (r * v", "D")):
    assert source.count(old) == 1
    name = {}
    exec(compile(source.replace(old, new), "mutant", "exec"), name)
    for key, make in name["strings"]():
        if key in keys:
            try:
                r = make()
            except AssertionError as err:
                out[f"{key} without the {what}"] = f"their own check stops: {err}"
                print(key, "without", what, "stops:", err, flush=True)
                continue
            out[f"{key} without the {what}"] = {"each hand": list(r["charged fermions of hand +/-"]), "whole torus, relative": test(key, r)}
            print(key, "without", what, out[f"{key} without the {what}"], flush=True)
with open("agents/opus-5.5-high/data/core_review35_compare.json", "w") as fh:
    json.dump(out, fh, indent=1)
