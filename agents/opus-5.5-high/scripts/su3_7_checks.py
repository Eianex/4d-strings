# ruff: noqa: E501
"""Two small checks of the SU(3)^7 model (task su3-7-breaking).

charges   massless scalars with fractional electric charge once colour is confined, for every embedding
rrule     first allowed order of the best circuits of su3_7_allorders for the three possible R charges of the
          T3 adjoints (dp = -1 is the one derived in the report) and with no R rule at all
Run: python FILE charges|rrule
"""

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import su3_7_allorders as so
import su3_7_embed as se
import su3_7_flat as sf

DATA = Path(__file__).parent.parent / "data"


def charges():
    for emb, ys, _ in sf.solutions():
        _, cont = se.content(emb)
        x = []
        for i, e in enumerate(emb):
            x += {"W": [ys[i][0]], "N": [ys[i][0], ys[i][1]]}.get(e, [])
        worst = []
        for s in (1, -1):
            bad = tot = 0
            for irr in cont.values():
                for (c, d, y), k in irr.items():
                    q = sum(a * b for a, b in zip(y, [*x, Fr(1)], strict=True)) + Fr(d - 1, 2)
                    size = k * d * ((c[0] + 1) * (c[1] + 1) * (c[0] + c[1] + 2) // 2)
                    tot += size
                    if (q - Fr(2 * s * (c[0] - c[1]), 3)).denominator != 1:
                        bad += size
            worst.append(bad)
        print("".join(emb), [str(v) for v in se.levels(emb, ys)], "scalars", tot, "with fractional charge", min(worst))


def rrule():
    d = json.loads((DATA / "su3_7_allorders_2.json").read_text())
    for dp in (-1, 0, 1, None):
        k = dp or 0
        so.R6 = {"A": 0, "B1": 6, "B2": 0, "B3": 0, "C": 3 - 6 * k, "P": 3 + 6 * k, "D": 2, "E": 2, "F": 1 - 6 * k}
        w = so.Weights(2)
        if dp is None:
            w.allowed = lambda n, w=w: not (np.asarray(n) @ w.q).any() and not ((np.asarray(n) @ w.tri) % 3).any() and (np.asarray(n) @ w.grade) % 6 == 0
        for r in d["best"][:4]:
            print("dp", dp, r["support"], r["m0"], "first allowed", min((x[1] for x in w.orders(r["indices"], r["m0"])), default=None), flush=True)


if __name__ == "__main__":
    {"charges": charges, "rrule": rrule}[sys.argv[1]]()
