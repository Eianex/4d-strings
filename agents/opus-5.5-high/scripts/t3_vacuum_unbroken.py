# ruff: noqa: E501, E741, E731, B007
"""What gauge group is left at a point of T3 (task t3-vacuum): dimension, rank, U(1) centre and which matter feels it.

Generators: the 22 charges and every root vector.  The hidden ones (no Standard Model charge) are matrices on all 466 fields; the pure SU(3) factor, felt by
no field, is counted apart.  Roots with hypercharge or colour stay unbroken only if no field of the point carries their charge.
Run: python FILE TABLE POINT.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from t2_vacuum import Model
from t2_vacuum_point import algebra


def load_point(m, path):
    p = {int(k): complex(float(a), float(b)) for k, (a, b) in json.loads(Path(path).read_text()).items()}
    return np.array([p.get(i, 0) for i in range(len(m.v))])


def null(a, tol=1e-8):
    if a.shape[0] > a.shape[1]:
        a = np.linalg.qr(a, mode="r")
    _, s, vt = np.linalg.svd(a)
    return vt[int((s > tol * max(s[0], 1)).sum()) :]


class Group:
    def __init__(self, m):
        self.m = m
        idx = list(range(len(m.v)))
        _, mat, neg = algebra(m, idx)
        car = m.q @ np.linalg.cholesky(m.gi)
        _, s, vv = np.linalg.svd(car, full_matrices=False)
        g = [np.diag(car @ v) for v in vv[: int((s > 1e-8).sum())]]
        self.nc = len(g)
        for i, e in mat.items():
            if e.any():
                g += [(e + e.T) / 2**0.5, (e - e.T) * 1j / 2**0.5]
        self.g = np.array([x.astype(complex) for x in g])
        self.sm = [r for r, l in zip(m.gauge, m.glab, strict=True) if any(l) and (l[3] or (l[0] == l[1] == 0 and l[2] == 0))]
        self.e = np.array([[float(x) for x in l] for l in m.lab])

    def left(self, phi):
        """Report of the unbroken algebra: hidden dimension (Standard Model Cartan part removed), centre, matter that feels it, unbroken roots with hypercharge."""
        a = np.array([x @ phi for x in self.g])
        z = null(np.r_[a.real.T, a.imag.T])  # rows: combinations that kill phi
        gen = np.einsum("ka,aij->kij", z, self.g)
        # remove the four Standard Model charges (diagonal, proportional to the labels)
        lab = np.array([np.diag(self.e[:, k]).ravel() for k in range(4)]).T
        fl = gen.reshape(len(gen), -1)
        ql, _ = np.linalg.qr(lab)
        rest = fl - (fl @ ql) @ ql.T
        u, s, vt = np.linalg.svd(rest, full_matrices=False)
        r = int((s > 1e-7).sum())
        h = vt[:r].reshape(r, *gen.shape[1:])
        # centre: combinations commuting with all
        if r == 0:
            return {"hidden": 0, "centre": 0, "feel": {}, "feel centre": {}, "roots with Y left": self.roots(phi)}
        # only two generic elements are needed to find the centre
        two = [np.einsum("a,aij->ij", f(1.3 * np.arange(r) + 1), h) for f in (np.cos, np.sin)]
        com = np.array([np.concatenate([(x @ y - y @ x).ravel() for y in two]) for x in h])
        c = null(np.r_[com.real.T, com.imag.T], 1e-7)
        ce = np.einsum("ka,aij->kij", c, h)
        kill = np.array([(x @ y - y @ x).ravel() for x in h for y in [np.einsum("a,aij->ij", np.cos(1 + np.arange(r)), h)]])
        rank = r - int(np.linalg.matrix_rank(np.c_[kill.real, kill.imag], tol=1e-7))
        feel, fc = Counter(), Counter()
        for l in sorted(self.m.by):
            if min(l[:3]) >= 0:
                ii = self.m.by[l]
                k = np.concatenate([x[np.ix_(ii, ii)] for x in h])
                feel[" ".join(map(str, l))] = int(np.linalg.matrix_rank(k, tol=1e-7))
                if len(ce):
                    fc[" ".join(map(str, l))] = int(np.linalg.matrix_rank(np.concatenate([x[np.ix_(ii, ii)] for x in ce]), tol=1e-7))
        return {"hidden": r, "rank": rank, "centre": len(ce), "feel": {k: v for k, v in feel.items() if v}, "feel centre": {k: v for k, v in fc.items() if v}, "roots with Y left": self.roots(phi)}

    def roots(self, phi):
        on = [i for i in self.m.ne if abs(phi[i]) > 1e-12]
        gi = self.m.gi
        return sum(all(abs(self.m.q[i] @ gi @ (np.array(r[:22]) / 6)) < 1e-9 for i in on) for r in self.sm)


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    gr = Group(mo)
    for f in sys.argv[2:]:
        print(Path(f).stem, json.dumps(gr.left(load_point(mo, f))), flush=True)
