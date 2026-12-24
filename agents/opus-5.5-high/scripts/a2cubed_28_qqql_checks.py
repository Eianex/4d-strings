# ruff: noqa: E501
"""Checks of a2cubed_28_qqql.py and the fast score for a vacuum search.

score(d)    for a file of a2cubed_28_qqql_terms.py: log10 of the least m_S from dimension 5 (C ~ 1 / m_S), and log10 of the
            factor by which every triplet mass must grow for scalar exchange at m_S = 1e10 GeV (C ~ 1 / M^2). Want <= 10 and <= 0.
`remove`    the same without the lightest one, two, three triplets (couplings of the others unchanged);
`relabel`   best case over which light state is called first, second, third family (top kept);
`channels`  which exchange dominates: A Ap (QQ - ue) or B Bp (QL - ud).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE A.pkl [...]
"""

import json
import pickle
import sys
import time
from dataclasses import replace
from itertools import permutations, product
from pathlib import Path

import a2cubed_28_qqql as q
import numpy as np

FIVE, SIX = q.Setup("seen", parts=("wino", "higgsino")), q.Setup("seen", parts=("six",))


def ratio(z, m, s):
    return max(w / q.width(q.LIMIT[k][0]) for k, w in q.rates(z, m, s).items())


def numbers(z, m=1e10):
    return np.log10(m) + np.log10(ratio(z, m, FIVE)) / 2, np.log10(max(ratio(z, m, SIX), 1e-99)) / 4


def score(d, draws=20, seed=1):
    rng = np.random.default_rng(seed)
    return np.median([numbers(q.light(q.draw(rng, d["tensors"], v))) for v in d["vevs"][:draws]], 0)


def cut(z, n):
    s = z["S"].copy()
    s[len(s) - n:] = 1e9
    return z | {"S": s}


def relabel(z, m=1e10, five=4e10):
    """(least log10 mass factor over the names of the light families, does one name pass both: factor <= 1 and dimension 5
    at m_S <= `five`); the top's Q and u stay third."""
    best, both = 99, False
    for a, b, c, e in product(([0, 1, 2], [1, 0, 2]), ([0, 1, 2], [1, 0, 2]), permutations(range(3)), permutations(range(3))):
        r = z["rot"]
        y = z | {"rot": {"u": (r["u"][0][:, a], r["u"][1][:, b]), "d": (r["d"][0], r["d"][1][:, list(c)]), "e": (r["e"][0][:, list(e)], r["e"][1][:, list(e)])}}
        x = np.log10(max(ratio(y, m, SIX), 1e-99)) / 4
        best, both = min(best, x), both or (x <= 0 and ratio(y, five, FIVE) <= 1)
    return best, both


def main(*paths):
    p = Path(__file__).resolve().parents[1] / "data" / "a2cubed_28_qqql_checks.json"
    out = {}
    for path in paths:
        with open(path, "rb") as fh:
            d = pickle.load(fh)
        t = time.time()
        r = out[d["name"]] = {"score, 20 draws": score(d).round(2).tolist()}
        r["seconds"] = round(time.time() - t, 2)
        rng = np.random.default_rng(7031)
        zs = [q.light(q.draw(rng, d["tensors"], v)) for v in d["vevs"]]

        def quant(x):
            return np.quantile(np.array(x), [.1, .5, .9], axis=0).round(2).tolist()

        r["(log10 m_S from dimension 5, log10 mass factor from dimension 6): 10, 50, 90 %"] = quant([numbers(z) for z in zs])
        for m in (1e8, 4e10, 2e11):
            r[f"mass factor at m_S = {m:.0e}"] = quant([np.log10(max(ratio(z, m, SIX), 1e-99)) / 4 for z in zs])
        for n in (1, 2, 3, 4):
            r[f"without the {n} lightest"] = quant([numbers(cut(z, n)) for z in zs])
        for k, off in (("A Ap only", "B"), ("B Bp only", "A")):
            r["mass factor, " + k] = quant([numbers(z | {off: 0 * z[off]})[1] for z in zs])
        r["lightest triplet, GeV, log10"] = quant([np.log10(z["S"][-1] * SIX.m_unit * q.field("dd", 1e12, SIX)) for z in zs])
        x = [relabel(z) for z in zs[:100]]
        r["mass factor, best names of the families"] = quant([y[0] for y in x])
        r["best names: share that passes dimension 6 at m_S = 1e10; and also dimension 5 at 4e10"] = [float(np.mean([y[0] <= 0 for y in x])), float(np.mean([y[1] for y in x]))]
        r["share that passes dimension 6 at m_S = 1e10, 2e11"] = [float(np.mean([ratio(z, m, SIX) <= 1 for z in zs])) for m in (1e10, 2e11)]
        r["largest uude and QQQL coefficient of one light-family entry, units 1/M"] = quant([[
            abs(np.einsum("ias,jbs,s->iajb", z["Ap"], z["Bp"], 1 / z["S"])).max(), abs(np.einsum("ijs,kls,s->ijkl", z["A"], z["B"], 1 / z["S"])).max()] for z in zs])
        for k, x in (("wino, QQQL", ("wino",)), ("higgsino, QQQL and uude", ("higgsino",))):
            r["log10 m_S from dimension 5, " + k] = quant([10 + np.log10(max(ratio(z, 1e10, replace(FIVE, parts=x)), 1e-99)) / 2 for z in zs])
        for k, x in (("QQQL", ("A", "F")), ("uude", ("Ap", "R"))):
            r["log10 m_S from dimension 5 without " + k] = quant([10 + np.log10(max(ratio(z | {a: 0 * z[a] for a in x}, 1e10, FIVE), 1e-99)) / 2 for z in zs])
        for k, f in (("no direct terms", replace(FIVE, direct=False)), ("direct terms alone", None)):
            r["log10 m_S from dimension 5, " + k] = quant([10 + np.log10(ratio(z if f else cut(z, 7), 1e10, f or FIVE)) / 2 for z in zs])
        print(d["name"])
        for k, x in r.items():
            print("  ", k, x, flush=True)
    out = (json.loads(p.read_text()) if p.exists() else {}) | out
    p.write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
