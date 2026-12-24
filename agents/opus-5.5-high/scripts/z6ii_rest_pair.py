"""Is the pair (3, 2, -5/6) forced in the class of z6ii_rest_index.py (task z6ii-rest)?

A frame has F in I with F^2 = 4 and F.h integer. X = F/2 has the charges of (3, 2, -5/6) or its
conjugate and norm 1. If X is a root of the N = 4 quotient by x, its eta phase is X.h + a k/2, that
is 0 or 1/2. Phase 0: X is a massless vector (SU(5)). Phase 1/2: the right plane that turns by a
half gives one chiral multiplet X and one X-bar. So outside SU(5) one pair is always there.
This script tests the hypothesis (F/2 is a root) for every frame of seeded quotients by x, and the
phase for the stored models. Run: python FILE CASE QUOTIENTS SEED MODELS.json [delta]
"""

import json
import sys
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z6ii_rest_index as zr
import z6ii_rest_scan as zs


def is_root(r, f):
    return bool((np.abs(r - f / 2).max(1) < 1e-5).any())


def main(case, count, seed, models, *more):
    sp, rng, stat = sc.space(case), np.random.default_rng(int(seed)), Counter()
    for n, (_, delta, _, d, fv) in enumerate(zs.theories(sp, rng, "delta" in more, stat)):
        if n >= int(count):
            break
        r, tw = zs.twisted_roots(zr.Model(case, d, np.zeros(24), 0, delta))
        fr = zs.frames_of(np.unique(np.round(r, 7) + 0.0, axis=0), *fv, (d,))
        stat["quotients"] += 1
        for f in {tuple(np.round(x[3], 7)) for x in fr}:
            f = np.array(f)
            hit = np.flatnonzero(np.abs(r - f / 2).max(1) < 1e-5)
            stat["F with F/2 a root" if len(hit) else "F with F/2 NOT a root"] += 1
            stat["of them in the sector x"] += bool(len(hit) and tw[hit[0]])
    print(case, "neighbours" if more else "", dict(stat))
    for i, one in enumerate(json.load(open(models, encoding="utf8"))):
        row = one["row"]
        if row["case"] == case and (row.get("216 delta") is not None) == bool(more):
            d, h = (np.array(row[k]) / 216 for k in ("216 d", "216 h"))
            dl = np.array(row["216 delta"]) / 216 if more else None
            m, x = zr.Model(case, d, h, row["k"], dl), np.array(row["frame"][3]) / 2
            for a in (0, 1):
                q, _, ph, w = m.left(a, 0)
                hit = (np.abs(sc.euclid(q) - x).max(1) < 1e-5) & (w > 0)
                if hit.any():
                    print("entry", i, "F/2 in sector x^", a, "eta phase", np.round(ph[hit] % 1, 4))


if __name__ == "__main__":
    main(*sys.argv[1:])
