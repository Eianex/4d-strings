# ruff: noqa: E501
"""Mass matrices and top couplings at the stored example point of set 1 or 2 (su3_7_nine_point.py), exact invariants, one example of the unknown coefficients.

Entries that cancel to 1e-12 of their largest term count as zero (coefficients are double precision); the Goldstone directions must be among them (they are: the truncated W is gauge invariant and F = 0 to 1e-60).
Run: python FILE SET      (stores data/su3_7_nine_mass_SET.json)
"""

import json
import sys

import mpmath as mp
import numpy as np
import su3_7_nine as nn
import su3_7_nine_w as nw

mp.mp.dps = 50


def point(n):
    d = json.loads((nn.ss.DATA / f"su3_7_nine_point_{n}.json").read_text())
    return d, {i: mp.mpc(*x) for (i, _), x in zip(d["fields"], d["z"], strict=True)}


def matrix(w, k, z):
    """Mass matrix, and the largest single term of every entry (to tell a zero from a cancellation)."""
    a, b = w["charged"][k]
    m, big = mp.zeros(len(a), len(b)), np.zeros((len(a), len(b)))
    sa, sb = {x: i for i, x in enumerate(a)}, {y: j for j, y in enumerate(b)}
    for mono, v in w["poly"].items():
        c = [x for x in mono if x >= 64]
        if len(c) == 2 and c[0] in sa and c[1] in sb:
            t = mp.mpf(v)
            for x in mono:
                if x < 64:
                    t *= z[x]
            m[sa[c[0]], sb[c[1]]] += t
            big[sa[c[0]], sb[c[1]]] = max(big[sa[c[0]], sb[c[1]]], float(abs(t)))
    for i in range(len(a)):
        for j in range(len(b)):
            if abs(m[i, j]) < 1e-12 * big[i, j]:
                m[i, j] = 0
    return a, b, m, big


def main(n):
    d, z = point(n)
    w = nw.build(n, d["top"], d["seed"])
    out = {"top": d["top"], "seed": d["seed"], "size": d["size"], "sectors": {}}
    vec = {}
    for k in "QudeL8W":
        a, b, m, _ = matrix(w, k, z)
        t = len(a) < len(b)
        u, s, v = mp.svd_c(m.T if t else m)
        s = list(s)
        scale = max([abs(x) for x in m] + [mp.mpf(1)])
        good = [x for x in s if x > 1e-14 * scale]
        out["sectors"][k] = {"copies": [len(a), len(b)], "masses": [mp.nstr(x, 4) for x in good], "zero": len(s) - len(good), "dropped": [mp.nstr(x, 2) for x in s if x not in good and x > 0][:3]}
        print(k, out["sectors"][k], flush=True)
        vec[k] = m
    (nn.ss.DATA / f"su3_7_nine_mass_{n}.json").write_text(json.dumps(out, indent=0))
    return w, z, vec


if __name__ == "__main__":
    main(int(sys.argv[1]))
