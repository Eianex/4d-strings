"""Gauge roots of the Z6-I class, also those that live in the sector of the extra shift delta.

For the 46 lattices, h = 0 and COUNT random h: the roots of e6_z6i_scan.unbroken (built sector by
sector of delta) against all vectors of norm 2 of L' = N' without the plane K, taken from the
lattice at once. E_x goes to e(x.h) E_theta(x): a fixed x survives if x.h is integer, a pair if
2 x.h is.
Prints how many roots exist only in the sectors delta^k, k > 0.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE COUNT [type ...]
"""

import sys

import e6_z6i_levels as lv
import e6_z6i_scan as sc
import index_audit_rank22 as r22
import numpy as np

EPS = 1e-5


def direct(big, h):
    x = np.round(sc.zi.short(big @ r22.G24 @ big.T, np.zeros(22), 2.)) @ big
    x = x[np.abs(np.einsum("ni,ij,nj->n", x, r22.G24, x) - 2) < EPS]
    y = x @ r22.twist()
    fixed = np.abs(x - y).max(1) < EPS
    out = []
    for z in h:
        t = x @ r22.G24 @ z * np.where(fixed, 1, 2)
        q = ((x + y) / 2)[np.abs(t - np.round(t)) < EPS]
        q = sc.euclid(sc.proj(q))
        out.append(np.unique(np.round(q[np.abs(q).max(1) > EPS], 6) + 0., axis=0))
    return out


def main(count, which):
    rng, total = np.random.default_rng(6410), 0
    for t in which:
        _, lat, case = lv.lattice(r22.TYPES[t])
        h2, hs = lat.two_parts(), [np.zeros(24)]
        while len(hs) <= count:
            x = rng.integers(0, 3, 14)
            if round(x @ lat.g @ x) % 3 == 0:
                hs.append(x @ lat.b / 3 + h2[rng.integers(len(h2))])
        a = direct(r22.left_lattice(lat, case), hs)
        bad = extra = 0
        for x, h in zip(a, hs, strict=True):
            y = np.unique(np.round(sc.unbroken(lat, h), 6) + 0., axis=0)
            bad += len(x) != len(y) or np.abs(gap(x, y)) > 1e-4
            ph = sc.phase(lat.qx, h)
            n0 = len(lat.model.sector(0, 0)[0])
            ok = np.abs(ph - np.round(ph)) < EPS
            ok |= ~lat.fixed & (np.abs(2 * ph - np.round(2 * ph)) < EPS)
            ok &= np.abs(lat.x).max(1) > EPS
            first = np.unique(np.round(lat.x[:n0][ok[:n0]], 6) + 0., axis=0)
            extra += len(first) < len(y)
        total += bad
        print(t, "det", lat.det, "order of delta", lat.m, "roots h = 0:", len(a[0]),
              "| models", len(hs), "with roots only in the delta sectors", extra,
              "| mismatches", bad, flush=True)
    print("mismatches in all", total)


def gap(x, y):
    """Largest distance from a row of x to the nearest of y."""
    return max((np.abs(y - z).max(1).min() for z in x), default=0.)


if __name__ == "__main__":
    main(int(sys.argv[1]), [int(z) for z in sys.argv[2:]] or range(46))
