# ruff: noqa: E501, E731, E741
r"""Isolation in D = 8 (task origin-7): all sectors of the control of origin-4, SO(10)^3 x U(1)^3 with a frozen plane, as one odd unimodular lattice (18, 3).

Left E6^3 with glue (1, 1, 1), right A2 (turn of order 3 written as the shift rho / 3) and one H-momentum, twist 2/3.  Every sector has index 1 (origin7_growth.index),
so the massless scalars are p^2 = 2, right norm 1, and c = number of commuting currents per right part.  Tree-level tachyons are listed too.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import numpy as np
import origin6_lattice as la
from origin4_frozen8 import INV, choose
from origin4_planes import E6, block
from origin5_grow import flat
from origin6_lattice import integral, pari, to_pari

SG = np.r_[np.ones(18), -np.ones(3)]
CH = np.linalg.cholesky(block(E6, E6, E6).astype(float))
R2 = np.array([[np.sqrt(2), 0], [-np.sqrt(0.5), np.sqrt(1.5)]])  # simple roots of A2


def lattice():
    lams = choose()
    z = np.zeros(6)
    left = lambda x: np.asarray(x) @ CH
    w = np.linalg.inv(R2 @ R2.T) @ R2  # fundamental weights
    gen = [np.r_[left(e), 0, 0, 0] for e in np.eye(18)]
    gen += [np.r_[left(np.r_[INV[0], INV[0], INV[0]]), 0, 0, 0], np.r_[left(np.r_[INV[0], 2 * INV[0], z]), w[0], 0]]
    gen += [np.r_[np.zeros(18), r, 0] for r in R2] + [np.r_[np.zeros(20), 1]]
    gen = np.array(gen)
    frame = np.linalg.inv(np.block([[CH, np.zeros((18, 3))], [np.zeros((2, 18)), R2, np.zeros((2, 1))], [np.zeros((1, 20)), np.ones((1, 1))]]))
    red = lambda g, den: la.reduce_basis(g @ frame, den) @ np.linalg.inv(frame)
    b = red(gen, 3)
    check(b)
    sh = np.r_[left(np.concatenate(lams) / 3), w.sum(0) / 3, 2 / 3]
    pair = integral((b * SG) @ sh * 3)
    k = la.kernel_mod(pair, 3)
    lev = sh @ (SG * sh)
    near = lambda a: abs(a - round(a)) < 1e-6
    tw = next(sh + a @ b for a in la.small(len(b)) if near((a @ b * SG) @ sh + lev / 2) or near(2 * ((a @ b * SG) @ sh) + lev))
    out = red(np.vstack([k @ b, tw]), 9)
    check(out)
    return out


def check(b):
    g = integral((b * SG) @ b.T)
    assert len(b) == 21 and abs(int(pari.matdet(to_pari(g)))) == 1


def study():
    b = lattice()
    den = 36
    n, _, vs = pari.qfminim(to_pari(integral(b @ b.T * den)), 3 * den, None, 0)
    a = la.from_pari(vs).T.astype(int)
    v = np.vstack([a, -a]) @ b
    l, r = (v[:, :18] ** 2).sum(1), (v[:, 18:] ** 2).sum(1)
    is_ = lambda x, y: (np.abs(l - x) < 1e-6) & (np.abs(r - y) < 1e-6)
    roots, f = v[is_(2, 0)][:, :18], v[is_(2, 1)]
    cls = {}
    for x in f:
        cls.setdefault(tuple(np.round(x[18:], 4) + 0.0), []).append(x[:18])
    tach = (np.abs(l - r - 1) < 1e-6) & (r < 1 - 1e-6)
    rows = []
    for k, p in cls.items():
        c, _, _, _ = flat(np.array(p), roots)
        rows.append((k, len(p), c))
    return {"roots": len(roots), "right norm 1 only": int(is_(0, 1).sum()), "classes (right part, fields, c)": sorted(rows), "tachyonic vectors": int(tach.sum())}


if __name__ == "__main__":
    for k, v in study().items():
        print(k, ":", v)
