# ruff: noqa: E501, E731, E741
r"""The string without supersymmetry of origin-9 along its four-letter ray (task origin-11, step 2): weights of its massless scalars.

A sector is given by its charges on the four letters (sqrt3 left | sqrt3 right).  The scalars below have LG weight hbar = 1/3 at the start and 1/6 from the other letters:
total 1/2, massless.  hbar < 1/3 means a tachyon.  At the end of the ray origin11_bulk.py gives hbar = 1/8.
Scale: v = energy of the right R current, whose weights are always (0, 1).
"""
import sys

import numpy as np
from origin11_susy import Susy

SECTORS = ([0.75, -1.25, 0.75, -0.25, 0, 1, 0, -1], [0.45, -0.15, -0.95, 0.65, 0, 0, 1, -1])


def run(cut, gs, sectors=SECTORS):
    """(v, lightest neutral weight, weights of the sectors) for each coupling."""
    vac, cur, sec = Susy("four", cut), Susy("four", cut, 1), [Susy("four", cut, 0, s) for s in sectors]
    v, first, out = [], [], []
    for g in gs:
        a = vac.levels(g, 2)
        v.append(cur.levels(g, 2)[0] - a[0])
        first.append((a[1] - a[0]) / v[-1])
        out.append([(t.levels(g, 2)[0] - a[0]) / v[-1] for t in sec])
    return np.array(v), np.array(first), np.array(out).T


if __name__ == "__main__":
    gs = [0.1, 0.2, 0.3, 0.4, 0.6, 0.8]
    for cut in map(float, sys.argv[1:] or ["1.4", "2"]):
        v, first, out = run(cut, gs)
        print("cut", cut, "g", gs, "v", np.round(v, 4), "lightest neutral", np.round(first, 4), "massless scalars of string b", np.round(out, 4).tolist(), flush=True)
