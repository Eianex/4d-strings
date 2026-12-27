"""Check of the charge keys of e6_z6i_scan.net_index (task z6i-yukawa-orders).

Until 24 December 2026 net_index rounded orthonormal charges to 1e-6. The points of block 3 carry an
error of up to 5e-8, so one charge could become two and the total of net states could be wrong. Now
the keys are integers. Here both versions run on random models: how often the old one split a
charge, and whether the numbers used by the scans changed (net weights of Q, u, d, L, e per frame,
full readings, Green-Schwarz). The net weights are sums over charges with integer labels, taken with
a tolerance of 1e-3, and a split keeps the sum: they cannot change.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [MODELS PER LATTICE]
"""

import sys
from collections import Counter

import e6_z6i_index as zi
import e6_z6i_nosusy as ns
import e6_z6i_odd as od
import e6_z6i_scan as sc
import numpy as np


def old(m):
    """net_index before the correction."""
    q, n = m.net()
    q = np.round(sc.euclid(q), 6) + 0.
    u, inv = np.unique(np.vstack([q, -q]), axis=0, return_inverse=True)
    w = np.zeros(len(u))
    np.add.at(w, inv.ravel(), np.concatenate([n, -n]))
    keep = w > 1e-6
    return u[keep], w[keep]


def compare(m, fr, stat, basis):
    (q0, n0), (q, n) = old(m), sc.net_index(m)
    stat["models"] += 1
    stat["charge split in two"] += len(q0) != len(q)
    stat["total of net states wrong"] += abs(n0.sum() - n.sum()) > 1e-6
    stat["Green-Schwarz fails"] += sc.gs_defect(q, n, basis) > 1e-6 * max(1, n.sum())
    if fr:
        stat["with a frame"] += 1
        stat["net weights changed"] += (sc.weight_counts(q0, n0, fr) != sc.weight_counts(
            q, n, fr)).any()
        stat["reading changed"] += any(sc.canon(sc.reading(q0, n0, f)) != sc.canon(sc.reading(
            q, n, f)) for f in fr[:3])


def main(per):
    rng = np.random.default_rng(3)
    for t in od.types():
        x = t["case A"] or t["case B"]
        sp = sc.space(x[0])
        lat = sc.Lattice(sp, np.array(x[2]), x[1])
        fv, stat = lat.f_vectors(), Counter()
        h2, g = lat.two_parts(), np.round(lat.g).astype(int)
        while stat["models"] < per:
            c = rng.integers(0, 3, 14)
            if (c @ g @ c) % 3:
                continue
            h = c @ lat.b / 3 + h2[rng.integers(len(h2))]
            m = zi.Model(x[0], h, lat.delta, lat.m)
            u = fv[0] @ sc.G24 @ h
            compare(m, sc.frames(sc.unbroken(lat, h), fv[1][np.abs(u - np.round(u)) < 1e-6]),
                    stat, sp.b)
        print("N = 1, lattice", t["type"], dict(stat), flush=True)
    stat = Counter()
    import json
    for row in json.loads(od.DATA.read_text())["(-1)^F e(p.delta), three families without tachyon"]:
        h, d = (np.array(row[k]) / 216 for k in ("216 h", "216 delta"))
        compare(ns.NoSusy(row["case"], h, d, row["eps"]), ns.frames_of(row["case"], h, d)[1], stat,
                sc.space(row["case"]).b)
    print("the 13 models without supersymmetry", dict(stat))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 20)
