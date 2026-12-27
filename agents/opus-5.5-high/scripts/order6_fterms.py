# ruff: noqa: E501, E731, E741
"""Counting of F = 0 in the live Z3 x Z3 models (task order6): neutral states of class 0 (they may be switched on; their own F vanishes by class), of class 2 (one equation each), broken gauge generators."""

import json
from collections import Counter
from pathlib import Path

import numpy as np
import order6_class as cl
import order6_full as f
import order6_residual as R
from order6_z36_end import prep

DATA = Path(__file__).resolve().parents[1] / "data" / "order6_live.json"

if __name__ == "__main__":
    L = json.loads(DATA.read_text())
    for e in L:
        P = [np.array(p) / 2 for p in e["P1,P2,A x2"]]
        w, J, c, S, Y, den = R.model(P, *e["torsion"], e["Y"])
        rows, sing, base = prep(w, J, c, S, Y * den, den)
        so, _ = cl.solve(rows, sing, base, cap=3_000_000, e_last=True)
        G, Ks = so["G"], so["Ks"]
        while G.shape[1] < Ks.shape[1]:
            G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
        k = np.array([q[1] for q in sing])
        m = J[[q[2] for q in sing], 6]
        C = (k + G @ Ks.T) % 4
        broken = 16 + len(f.gauge_roots(S)) - 12
        n0, n2 = ((C == 0) * m).sum(1), ((C == 2) * m).sum(1)
        n13 = ((C == 1) * m).sum(1) - ((C == 1) * 0).sum(1), ((C == 3) * m).sum(1)
        ups = Counter(zip(n0.tolist(), n2.tolist(), n13[0].tolist(), n13[1].tolist(), strict=True))
        best = max(ups, key=lambda q: q[0] - q[1])
        e["class 0, 2, 1, 3 neutral states; broken generators"] = [*best, broken]
        print(e["id"], "neutral states", int(m.sum()), "best (class 0, 2, 1, 3)", best, "broken", broken, "left class 0 - broken - class 2 =", best[0] - broken - best[1])
    DATA.write_text(json.dumps(L, separators=(",", ":")) + "\n")
