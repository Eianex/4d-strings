"""Lowest orders of Yukawas and of proton decay operators, with and without a matter parity
(task z3xz6-yukawas). Order = number of vevs of neutral fields; -1: none up to K.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KEY [K]
"""

import itertools
import json
import sys
import time

import numpy as np
import z3xz6_vacua as vc
import z3xz6_yukawas as yk


def operators(m):
    """{name: lists of copies, one weight for each field, that contain the invariant}."""
    g, i = m.sets(), m.ids
    return {
        "up": (g["Q"], g["u"], g["Hu-"]),
        "down": (g["Q"], g["d"], g["L-"]),
        "lepton": (g["L+"], g["L-"], g["e"]),
        "udd": (g["u1"], g["d2"], g["d"]),
        "QQQL": (g["Q"], i(1, -1, 1, 1), i(-1, 0, -1, 1), g["L-"]),
        "uude": (g["u1"], g["u2"], g["d"], g["e"]),
    }


def orders(mo, lists, kmax):
    a = np.full([len(x) for x in lists], -1)
    for idx in itertools.product(*map(range, a.shape)):
        f = tuple(x[k] for x, k in zip(lists, idx, strict=True))
        for k in range(kmax + 1):
            if any(vc.present(mo, f, r) for r in mo.find(f, k).tolist()):
                a[idx] = k
                break
    return a


def rank(a):
    """Largest matching of the entries of a matrix that are true."""
    from scipy.optimize import linear_sum_assignment

    r, c = linear_sum_assignment(-a.astype(int))
    return int(a[r, c].sum())


def growth(a, kmax):
    return {k: rank((a >= 0) & (a <= k)) for k in range(kmax + 1)}


def summary(m, mo, kmax):
    out = {}
    for n, x in operators(m).items():
        a = orders(mo, x, kmax if n in ("up", "down", "lepton") else min(kmax, 6))
        out[n] = {
            "min": int(a[a >= 0].min()) if (a >= 0).any() else -1,
            "entries by order": {int(k): int((a == k).sum()) for k in np.unique(a)},
        }
        if n == "up":
            out[n]["rank by order, each H_u"] = {
                h: growth(a[:, :, h], kmax) for h in range(a.shape[2]) if (a[:, :, h] >= 0).any()
            }
        if n == "down":
            out[n]["rank by order, each H_d"] = {
                h: growth(a[:, :, h], kmax) for h in range(a.shape[2]) if (a[:, :, h] >= 0).any()
            }
        if n == "lepton":
            out[n]["rank by order, each H_d"] = {
                h: growth(a[:, h], kmax) for h in range(a.shape[1]) if (a[:, h] >= 0).any()
            }
        if n in ("QQQL", "uude"):
            out[n]["min by copy of the last field"] = [
                int(b[b >= 0].min()) if (b >= 0).any() else -1 for b in np.moveaxis(a, 3, 0)
            ]
    return out


def main(key, kmax=5):
    t0, kmax, m, res = time.time(), int(kmax), yk.Model(key), {}
    mo = vc.Monomials(m, (min(kmax, 4) + 1) // 2)
    res["all"] = summary(m, mo, min(kmax, 4))
    print(key, "all", json.dumps(res["all"]), round(time.time() - t0), "s", flush=True)
    c, par = vc.parities(key)
    for w, r in enumerate(par):
        e = vc.Even(c, r, 3, 1)
        mo = vc.Monomials(e.m, (kmax + 1) // 2, e.ids)
        res[w] = {"H_u": e.hu, "H_d": e.hd, "even": len(e.ids)} | summary(e.m, mo, kmax)
        print(key, "parity", w, json.dumps(res[w]), round(time.time() - t0), "s", flush=True)
    return res


if __name__ == "__main__":
    main(*sys.argv[1:])
