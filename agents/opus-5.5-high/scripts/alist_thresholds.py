# ruff: noqa: E501
"""One-loop string thresholds of a wide content whose hidden groups may be SU(3) (task alist-hidden): b8_thresholds.py with other directions.

a2cubed_thresholds.directions stops at hidden factors larger than SU(2). Here: colour, weak, Y and one root of each simple factor of the massless group besides
colour and weak (roots with hypercharge included and marked: their factor contains part of Y). No U(1) directions.
Run: python FILE formula|integral DEFS.json 0:ORDER:TORSION:0 OUT.json [CAP]
"""

import sys

import a2cubed_check_models as cm
import a2cubed_thresholds as at
import b8_thresholds as b8
import numpy as np


def directions(sp, fr, sm_only=False):
    names, dirs, lev = SM(sp, fr, True)
    lat, (a, b, w, _) = sp.lat, fr
    r = np.array([q for q in sp.gauge if any(q)], float).reshape(-1, 22) / cm.U
    hid = r[(np.abs(lat.ip(r, a)) + np.abs(lat.ip(r, b)) + np.abs(lat.ip(r, w))) < 1e-6]
    names, out = list(names), list(dirs)
    while len(hid):
        block = np.zeros(len(hid), bool)
        block[0] = True
        while True:  # connected component
            more = (np.abs(lat.ip(hid, hid[block].T.T)) > 1e-6).any(1) if block.any() else block
            if (more == block).all():
                break
            block = more
        z = hid[0]
        y = np.abs(lat.ip(hid[block], dirs[2])).max() > 1e-6
        names.append(f"SU({ {2: 2, 6: 3, 12: 4}[int(block.sum())] }){' containing part of Y' if y else ' hidden'}")
        out.append(z / lat.ip(z, z))
        hid = hid[~block]
    out = np.array(out)
    lev = 2 * np.einsum("ni,ij,nj->n", out, lat.gram, out)
    assert np.allclose(lev[:3], [2, 2, 10 / 3])
    return names, out, lev


SM = at.directions
if __name__ == "__main__":
    at.directions = directions
    b8.main(*sys.argv[1:])
