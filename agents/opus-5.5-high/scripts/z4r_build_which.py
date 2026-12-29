# ruff: noqa: E501, E741
r"""Which net classes (0, 1/4, 1/2, 3/4) the d quarks and the doublets take when Q, u and e of the three families are alike, over all order 4 elements  (task z4r-build)

Run: python FILE INDEX.json EXE ROW ...     (rows of z4r_build_index.py; first colour, weak factor and Y of the row)
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
import target_symmetry_flip as ts
import z4r_build_phases as zp
from z4r_build_classes import Rows

D, L = ("3b", 2.), ("2", 3.)
FAM = [k for k in ts.TARGET if k not in (D, L)]


def which(fl, act, exe, top=6):
    """{'d': {(n0, n1, n2, n3): elements}, 'doublets': ..., 'both': ...} with Q, u, e in class 1/4."""
    h = Rows(fl, act)
    if h.note:
        return h.note
    S, out = h.S, {"d": Counter(), "doublets": Counter(), "both": Counter()}
    grid = [(a, b, c, 3 - a - b - c) for a, b, c in itertools.product(range(-top, top + 1), repeat=3) if abs(3 - a - b - c) <= top]
    for n, k in (("d", D), ("doublets", L)):
        h.S = {x: S[x] for x in (*FAM, k)}
        for g in grid:
            m = ts.count(h, exe, ts.TARGET | {k: g})[1]
            if m:
                out[n][g] = m
    h.S = {x: S[x] for x in ts.TARGET}
    for a, b in itertools.product(out["d"], out["doublets"]):
        m = ts.count(h, exe, ts.TARGET | {D: a, L: b})[1]
        if m:
            out["both"][a, b] = m
    return out


def main(src, exe, *rows):
    zp.lats()
    d = json.load(open(src))["rows"]
    for i in map(int, rows):
        r = d[i]
        y = r["sm"][0]
        s = y["sol"][0]
        fl = zp.load(r, y["c"], y["w"], s["Y"])
        acts, _ = zp.actions(fl, r["case"], np.array(r["h"]) / 144, want=("1++-", "1+-+"))
        print(i, r["case"], r["algebra"], "k_Y", s["kY"], flush=True)
        for k in ((0, 1, -1, 1), (0, -1, 0, -4), (0, 0, 0, 6), (0, -1, 0, 2), (0, 1, 0, -2), (0, 0, -1, 3), (0, 0, -1, -3)):
            print("   ", k, "sector, H momentum in sixths:", dict(Counter((f.n[0], tuple(int(t) for t in f.r)) for f in fl.f if f.lab == k)))
        for a in acts[:1]:
            w = which(fl, a, exe)
            if isinstance(w, str):
                print(w)
                continue
            for n, c in w.items():
                print("  ", a["kind"], n, len(c), sorted(c.items(), key=lambda t: sum(map(abs, np.array(t[0]).ravel())))[:14], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
