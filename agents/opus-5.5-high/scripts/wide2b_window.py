# ruff: noqa: E501
"""Forces at one loop when every extra pair weighs between LOW and 1 in units of the string scale (tasks wide2b and wide-20).

1/alpha_i(M_s) = k_i x with k = (2, 2, 10/3), M_s = 5.27e17 GeV sqrt(4 pi/x), Standard Model up to m_S, superpartners and the second doublet at m_S, no string thresholds.
Each copy has its own mass in the window, so the miss is a linear programme on a grid of x: it is a LOWER bound for any vacuum whose extra pairs all lie in the window.
A content is a dict {(l1, l2, 2T, 6Y): number of pairs}, pairs eaten by broken vectors already taken off.
Run: python FILE table LIST.json [OUT.json]      lists wide2.json, wide2_b.json, wide2_c.json
     python FILE known A2CUBED_FILTERS_ALL.json  the 169 entries, by their own names
"""

import json
import sys
from collections import Counter
from math import log, pi, sqrt
from pathlib import Path

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

GRID = np.arange(4, 26.1, 0.5)


def miss(pairs, low=0.01, ms=(1e3, 1e4)):
    """(least miss in 1/alpha, x, m_S, {type: mean log10(M_s/m)})."""
    best = (99.0,)
    ts = [t for t, n in pairs.items() if n > 0]
    n = len(ts)
    b = np.array([rt.db(t) / 2 / pi for t in ts]).reshape(n, 3).T
    for x0 in GRID:
        big = 5.27e17 * sqrt(4 * pi / x0)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi
        g = np.c_[b, rt.SUSY / 2 / pi, rt.K, np.zeros(3)]  # pairs, superpartners, x, miss
        m = np.c_[np.zeros((3, n + 2)), np.ones(3)]
        s = linprog(np.r_[np.zeros(n + 2), 1], A_ub=np.r_[g - m, -g - m], b_ub=np.r_[r, -r], method="highs",
                    bounds=[(0, pairs[t] * log(1 / low)) for t in ts] + [(log(big / ms[1]), log(big / ms[0])), (x0 - 0.25, x0 + 0.25), (0, None)])
        if s.status == 0 and s.x[-1] < best[0] - 1e-9:
            best = (float(s.x[-1]), round(float(s.x[n + 1]), 2), float(f"{big * np.exp(-s.x[n]):.1e}"), {rt.name(t): round(float(s.x[i]) / pairs[t] / log(10), 2) for i, t in enumerate(ts)})
    return best


def content(text):
    return {tuple(int(v) for v in k.split(",")): int(n) for k, n in (z.split(":") for z in text.split())}


def row(pairs):
    a, b = miss(pairs), miss(pairs, ms=(1e3, 1e12))
    return {"miss, m_S 1 to 10 TeV": round(a[0], 3), "miss, m_S 1 TeV to 1e12 GeV": round(b[0], 3), "x": b[1], "m_S": b[2], "log10(M_s/m), mean by type": b[3]}


def table(path, out=None):
    res = {m["key"]: {"P": m["P"], "kind": m["kind"], "m": m["m"], "pairs": m["pairs left"], **row(content(m["pairs left"]))} for m in json.loads(Path(path).read_text(encoding="utf8"))["models"]}
    show(res)
    if out:
        Path(out).write_text("{" + ",\n".join(json.dumps(k) + ": " + json.dumps(v) for k, v in res.items()) + "}\n", encoding="utf8")


def known(path):
    name = {v: k for k, v in rt.NAME.items()}
    d = json.loads(Path(path).read_text(encoding="utf8"))
    res = {}
    for k, r in d.items():
        p = {name.get(t) or tuple(int(v) for v in t.strip("()").split(",")): n for t, n in r["forces"]["pairs"].items()}
        res[k] = {"P": r["forces"]["P"], **row(p)}
    show(res)


def show(res):
    a, b = "miss, m_S 1 to 10 TeV", "miss, m_S 1 TeV to 1e12 GeV"
    print("entries", len(res), "| miss <= 0.5 with m_S to 10 TeV:", sum(r[a] <= 0.5 for r in res.values()), "| to 1e12 GeV:", sum(r[b] <= 0.5 for r in res.values()), "| m_S scale of those:", sorted(Counter(round(log(r["m_S"], 10)) for r in res.values() if r[b] <= 0.5).items()))
    for k, r in sorted(res.items(), key=lambda z: (z[1][a], z[1][b])):
        if r[b] <= 0.5:
            print("  ", k, "P", r["P"], r.get("kind", ""), r[a], r[b], r["x"], r["m_S"], r["log10(M_s/m), mean by type"])


if __name__ == "__main__":
    {"table": table, "known": known}[sys.argv[1]](*sys.argv[2:])
