# ruff: noqa: E501
"""lr-check, point 5: how many invented contents fit the forces as well (one loop, same free quantities: 1/alpha_st, eps, v_R, m_S in 1-10 TeV).

A content keeps the field types of the model and gets 11 to 18 pairs; types uniform among those of the model, orders drawn from the model's own
list. W_R and chi, chi' as in the models. Seed 1. Run: python FILE [NUMBER]"""

import sys
from math import log, pi

import lr_check_forces as fo
import numpy as np

X = np.arange(6, 20.01, 0.25)
LS = np.log(np.geomspace(1e3, 1e4, 8))
VR = np.log(np.geomspace(1e3, 3e17, 120))


def least(pairs, low, eps):
    """Least miss over the grids."""
    top = 99.0
    ms, st = fo.scale(X)
    for e in eps:
        r = fo.INV - np.outer(np.log(ms / fo.MZ), fo.SM) / 2 / pi - np.outer(X, fo.K)
        for t, k in pairs:
            r = r - np.outer(np.log(ms / np.minimum(ms, st * e**k)), fo.B[t]) / 2 / pi
        r = r[:, None, :] - (np.log(ms)[:, None] - LS)[..., None] * (fo.MSSM - fo.SM) / 2 / pi
        lr = np.maximum(np.log(ms)[:, None] - VR, 0)
        s = lr[..., None] * fo.WR / 2 / pi
        for t, k in low:
            s = s + (lr + k * log(1 / e))[..., None] * np.array(fo.B[t]) / 2 / pi
        d = np.abs(r[:, :, None, :] - s[:, None, :, :]).max(-1)
        ok = VR[None, None, :] - (sum(k for _, k in low[:1]) * log(1 / e)) >= LS[None, :, None]
        top = min(top, float(np.where(ok, d, 99).min()))
    return top


def main(n=1000):
    grids = {"eps free in 0.05-0.5": np.geomspace(0.05, 0.5, 9), "eps = 0.1": [0.1], "eps = 0.13": [0.13]}
    for name, m in fo.MODELS.items():
        rng = np.random.default_rng(1)
        pr = [(t, k) for t, k, _ in m["pairs"]]
        types, orders = sorted({t for t, _ in pr}), [k for _, k in pr]
        own = {g: least(pr, m["low"], e) for g, e in grids.items()}
        res = {g: [] for g in grids}
        for _ in range(int(n)):
            p = [(types[rng.integers(len(types))], orders[rng.integers(len(orders))]) for _ in range(rng.integers(11, 19) - len(m["low"]))]
            for g, e in grids.items():
                res[g].append(least(p, m["low"], e))
        for g, r in res.items():
            r = np.array(r)
            print(name, "types", types, "|", g, "| model", round(own[g], 2), "| invented: <= 0.5", round(float((r <= 0.5).mean()), 3), "as good as the model", round(float((r <= own[g] + 1e-9).mean()), 3), "median", round(float(np.median(r)), 2), flush=True)
        none = least([], [], [0.1])
        print("   no extra pair at all, only W_R, chi, chi':", round(none, 2))


if __name__ == "__main__":
    main(*sys.argv[1:])
