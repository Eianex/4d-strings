# ruff: noqa: E501, E741
r"""All left shifts s of order 3 that can be added to a one-turn string (lattice, h) of the A2^3 class  (task z4r-shift, step 1)

s in I / 3 with s = nu s, modulo I and modulo the Weyl elements (with translations) that commute with nu and fix h; level matching 3 s^2 / 2 and 6 h.s whole (a2cubed_index.level).
Per orbit of blocks: s = y X / 3 (plane_exchange_test.Block), orbits of y mod Q under the reflections on the walls of h.  The orbits are glued by the code.
Left over, not divided out: translations of h by glue vectors that fix h only after a rotation, and permutations of blocks: they repeat models, they lose none.
shifts(lat, h) -> blocks, [(s of the orbit of blocks, size of the class)]
"""
import itertools

import numpy as np
from plane_exchange_test import Block, U, reduce_mod, whole


def options(lat, b, h):
    """(s of one member, size) of every orbit of y mod Q; h is folded into the alcove first and s carried back by the inverse of the folding."""
    n = len(b.X)
    hh = np.zeros(22, np.int64)
    for i in b.orb:
        a = slice(lat.off[i], lat.off[i + 1])
        hh[a] = whole(U * h[a])
    # fold h and remember the linear part of the folding
    back, x = np.eye(22), hh.copy()
    while True:
        t = x @ b.co.T
        lo, hi = np.flatnonzero(t < 0), np.flatnonzero(t > U)
        if not len(lo) and not len(hi):
            break
        j, k = (lo[0], 0) if len(lo) else (hi[0], U)
        x = x - b.half((t[j] - k) * b.v[j])
        back = back - np.outer(back @ b.co[j], b.v[j]) / 2
    wall = np.flatnonzero((t == 0) | (t == U))
    mats = [whole((b.X - np.outer(b.X @ b.co[j], b.v[j]) / 2) @ b.pin) for j in wall]
    ys = np.array(list(itertools.product(*[range(b.Q[i, i]) for i in range(n)])), np.int64)
    base = np.array([1] + [int(b.Q[i, i]) for i in range(n)][:-1]).cumprod()
    code = lambda z: z @ base                                                 # noqa: E731
    par = np.zeros(int(np.prod(np.diag(b.Q))), np.int64)
    par[code(ys)] = np.arange(len(ys))
    lab = np.arange(len(ys))
    im = [par[code(reduce_mod(ys @ m, b.Q))] for m in mats]
    while True:
        new = lab.copy()
        for i in im:
            new = np.minimum(new, new[i])
            np.minimum.at(new, i, new.copy())
        new = new[new]
        if np.array_equal(new, lab):
            break
        lab = new
    rep = np.flatnonzero(lab == np.arange(len(lab)))
    size = np.bincount(lab, minlength=len(lab))[rep]
    return ys[rep] @ b.X / 9 @ np.linalg.inv(back), size                       # X is stored as 3 X


def shifts(lat, h):
    orbs, _ = lat.fixed_checks()
    bl = [Block(lat, o) for o in orbs]
    opt = []
    for b in bl:
        s, size = options(lat, b, np.array(h, float))
        opt.append((s, size))
    return bl, opt
