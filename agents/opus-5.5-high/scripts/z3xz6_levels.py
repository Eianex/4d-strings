"""Colour x weak of any level in the Z3 x Z6 orbifolds of z3xz6_index.py (task z3xz6): seeded
sample.

No hypercharge is assumed. h, s and the torsion are random (h, s in I/6, I/3, level matched;
`delta`: an extra
order-2 shift). For each simple factor and root length one colour A2 (level 1 or 2), then one weak
root per
simple factor of what is orthogonal to it and root length. A candidate has net 3 (3, 2) + 6 (3bar,
1) and nothing
else coloured. `enlarged`: some root of the group has colour and weak charge at once, so that the
two
sit in a common simple factor; a candidate that is not enlarged cannot be inside SU(5).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE CASE MODELS SEED LOG [delta]
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z3xz6_index as zx

EPS = 1e-5


def pairs(r):
    """[(a, b, w, level of colour, level of weak)]."""
    out = []
    for _, n, _, x in sc.components(r):
        if n < 6:
            continue
        nx = np.einsum("ni,ni->n", x, x)
        for lev in (1, 2):
            y = x[np.abs(nx - 2 / lev) < EPS]
            if not len(y):
                continue
            ip = y @ y.T
            i, j = np.nonzero(np.abs(ip + 1 / lev) < EPS)
            if not len(i):
                continue
            a, b = y[i[0]], y[j[0]]
            rest = r[(np.abs(r @ a) < EPS) & (np.abs(r @ b) < EPS)]
            for _, _, _, z in sc.components(rest) if len(rest) else ():
                nz = np.einsum("ni,ni->n", z, z)
                for lw in (1, 2):
                    t = z[np.abs(nz - 2 / lw) < EPS]
                    if len(t):
                        out.append((a, b, t[0], lev, lw))
    return out


def content(q, n, a, b, w):
    lab = np.stack([2 * q @ x / (x @ x) for x in (a, b, w)], 1)
    z = np.round(lab).astype(int)
    assert np.abs(lab - z).max(initial=0) < 1e-3
    d = Counter()
    for t, k in zip(z.tolist(), n, strict=True):
        d[tuple(t)] += k
        d[tuple(-x for x in t)] -= k
    low = {(2, 0): [(0, 1, 1)], (0, 2): [(1, 0, 1)], (1, 1): [(0, 0, 2)]}
    out = {}
    tops = sorted(
        {t for t in d if t[0] >= 0 and t[1] >= 0 and t[2] >= 0}, key=lambda t: (-t[0] - t[1], -t[2])
    )
    for c in tops:
        k = d[c]
        if abs(k) < 1e-6:
            continue
        out[c] = int(round(k))
        for zz in range(c[2], -1, -2):
            d[c[0], c[1], zz] -= k
            for x, y, m in low.get(c[:2], []):
                d[x, y, zz] -= k * m
    return {c: k for c, k in out.items() if k > 0}


def models(case, rng, delta):
    sp = sc.space(case)
    g0 = np.round(sp.g).astype(int)
    plain = sc.Lattice(sp, np.zeros(14, int), 2)
    while True:
        lat, ld = plain, None
        if delta:
            c = rng.integers(0, 2, 14)
            if (c @ g0 @ c) % 8 or not c.any():
                continue
            lat = sc.Lattice(sp, c, 2)
            ld = lat.delta
        t = lat.two_parts()
        g = np.round(lat.g).astype(int)
        x = rng.integers(0, 3, (400, 14))
        x = x[np.einsum("ni,ij,nj->n", x, g, x) % 3 == 0]
        if not t:
            continue
        h = x[0] @ lat.b / 3 + t[rng.integers(len(t))]
        v = np.round(6 * lat.b @ sc.G24 @ h).astype(int)
        y = x[1:][(x[1:] @ v) % 3 == 0]
        if len(y):
            yield h, y[0] @ lat.b / 3, ld


def main(case, count, seed, log, *more):
    rng, t0, stat = np.random.default_rng(int(seed)), time.time(), Counter()
    hits = Counter()
    for h, s, d in models(case, rng, "delta" in more):
        if stat["models"] >= int(count):
            break
        kappa = int(rng.integers(3))
        m = zx.Model(case, h, s, kappa, d)
        if m.gravitini(m.extra_susy()):
            stat["N > 1"] += 1
            continue
        stat["models"] += 1
        if stat["models"] % 100 == 0:
            zx.free_memory()
        r, neutral = m.vectors()
        q, n = m.net()
        assert zx.gs(case, q, n) < 1e-6
        for a, b, w, lev, lw in pairs(r) if len(r) else ():
            d1 = content(q, n, a, b, w)
            col = {k: v for k, v in d1.items() if k[0] or k[1]}
            big = bool(((np.abs(r @ a) + np.abs(r @ b) > EPS) & (np.abs(r @ w) > EPS)).any())
            stat[f"pairs of levels {lev}, {lw}{', enlarged' if big else ''}"] += 1
            k = [col.pop((0, 1, 1), 0) - 0, col.pop((1, 0, 1), 0)]
            sm = k[0] or k[1]
            anti = col.pop((1, 0, 0), 0) if k[0] else col.pop((0, 1, 0), 0)
            if not col and not (k[0] and k[1]) and anti == 2 * sm and sm:
                hits[lev, lw, big, sm] += 1
                if sm == 3 and not big:
                    with open(log, "a", encoding="utf8") as f:
                        f.write(
                            json.dumps(
                                {
                                    "case": case,
                                    "216 h": np.round(216 * h).astype(int).tolist(),
                                    "216 s": np.round(216 * s).astype(int).tolist(),
                                    "kappa": kappa,
                                    "216 delta": None
                                    if d is None
                                    else np.round(216 * d).astype(int).tolist(),
                                    "levels": [lev, lw],
                                    "neutral vectors": float(neutral),
                                    "group": " x ".join(
                                        f"{sc.label(*t[:2])}_{t[2]}" for t in sc.components(r)
                                    ),
                                    "families": 3,
                                    "content": {str(x): y for x, y in d1.items()},
                                    "a, b, w": [np.round(x, 7).tolist() for x in (a, b, w)],
                                }
                            )
                            + "\n"
                        )
        if stat["models"] % 1000 == 0:
            show(stat, hits, t0)
    show(stat, hits, t0)


def show(stat, hits, t0):
    print(
        dict(stat),
        "| net k (3,2) + 2k (3bar,1), no more colour, {(level 3, level 2, enlarged, k): pairs}:",
        dict(sorted(hits.items())),
        round(time.time() - t0),
        "s",
        flush=True,
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
