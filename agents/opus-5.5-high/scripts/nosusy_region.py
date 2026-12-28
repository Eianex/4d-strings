# ruff: noqa: E501
r"""607 inside its tachyon-free region: is any scalar H of h, theta^2 h, theta^4 h still massless?  (task nosusy-cubic)

alpha' m^2 = 2 (p_R^2 - top) for H, and only the part y of p_R in the block theta = -1 moves.  `still`: massless H vectors at the rational point with x = 0 or y = 0
(their mass does not change at first order).  Then the largest margin min(p_R^2 - top) over all vectors reached from a few starts (class table of e6_tree_stability):
a positive value means no tachyon and no massless H with y != 0 in an open set.  Control: the same for 610, whose region is known from the exact engine.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ORB5   (pickle of e6_no_susy_orbits.setup(5))
"""
import pickle
import sys
from pathlib import Path

import e6_tree_stability as ts
import numpy as np

SHIFT = {610: [0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0], 607: [0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 0, 0]}


def still(g, d):
    """[sector, vectors at zero mass, with y = 0, with x = 0 and y != 0] after the theta^2 projection used in e6_tree_stability.local."""
    orb, form, out = g.orb, ts.num(g.F), []
    for a, lat, level, top in ((0, orb.lats[6], 1., 1.), (2, orb.lats[2], 5 / 3, 1 / 3)):
        shift = np.array(d) / 2 @ ts.num(orb.I.basis) + a * ts.num(g.h)[0]
        c = shift @ form @ ts.num(lat.basis).T @ lat.dual_u_inv
        p = ts.enum(lat.dual_maj, c - np.floor(c), level + 2 * top + 1e-6) @ lat.dual_u @ ts.num(lat.Ginv) @ ts.num(lat.basis)
        r = ts.sq(p, ts.num(g.R))
        p = p[(abs(ts.sq(p, ts.num(g.L)) - r - level) < 1e-6) & (abs(r - top) < 1e-6)]
        b = p @ ts.num(g.proj)
        x, y = ts.sq(b, ts.num(g.L)), ts.sq(b, ts.num(g.R))
        if a == 0:
            ph = 2 * p @ form @ ts.num(g.h)[0]
            ok = (top - y > 1e-6) | (abs(ph - np.round(ph)) < 1e-6)
            p, x, y = p[ok], x[ok], y[ok]
        out.append((f"theta^{a} h", len(p), int((y < 1e-6).sum()), int(((x < 1e-6) & (y > 1e-6)).sum())))
    return out


if __name__ == "__main__":
    g = ts.Geo(pickle.loads(Path(sys.argv[1]).read_bytes())["orb"])
    for n, d in SHIFT.items():
        print(n, "sector, massless vectors, y = 0, x = 0:", still(g, d), flush=True)
        reg, rng = ts.Region(g, d), np.random.default_rng(3)
        got = []
        for _ in range(4):
            e = rng.normal(size=16)
            got.append(round(float(reg.run(reg.start @ reg.boost(1.5 * e / np.linalg.norm(e)))[0]), 4))
        print(n, "largest margins from 4 starts", sorted(got), flush=True)
