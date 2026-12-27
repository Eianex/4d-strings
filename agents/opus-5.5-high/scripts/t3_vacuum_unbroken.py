# ruff: noqa: E501, E741, E731, B007
"""What gauge group is left at a point of T3 (task t3-vacuum): dimension, rank, U(1) centre and which matter feels it.

Generators: the 22 charges and every root vector.  The hidden ones (no Standard Model charge) are matrices on all 466 fields; the pure SU(3) factor, felt by
no field, is counted apart.  Roots with hypercharge or colour stay unbroken only if no field of the point carries their charge.
Run: python FILE TABLE POINT.json
"""

import json
import sys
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
        # only two generic elements are needed to find the centre; the four Standard Model charges are part of it
        r = len(gen)
        two = [np.einsum("a,aij->ij", f(1.3 * np.arange(r) + 1), gen) for f in (np.cos, np.sin)]
        com = np.array([np.concatenate([(x @ y - y @ x).ravel() for y in two]) for x in gen])
        c = null(np.r_[com.real.T, com.imag.T], 1e-7)
        ce = np.einsum("ka,aij->kij", c, gen)
        k1 = np.array([(x @ two[0] - two[0] @ x).ravel() for x in gen])
        rk = r - int(np.linalg.matrix_rank(np.c_[k1.real, k1.imag], tol=1e-7))
        # U(1)s: how many combinations, modulo the Standard Model charges, act on each kind (a hidden charge that a kind does not feel can be written so)
        feel = {}
        for l, ii in self.m.by.items():
            if min(l[:3]) < 0:
                continue
            both = np.concatenate([[x[np.ix_(ii, ii)].ravel() for x in ce], [np.diag(self.e[ii, k]).ravel() for k in range(4)]])
            both = np.c_[both.real, both.imag]
            n = int(np.linalg.matrix_rank(both, tol=1e-7)) - int(np.linalg.matrix_rank(self.e[ii], tol=1e-7))
            if n:
                feel[" ".join(map(str, l))] = n
        return {"hidden generators left": r - 4, "hidden rank": rk - 4, "hidden U(1)s": len(c) - 4, "U(1)s felt, by kind": feel, "roots with Y left": self.roots(phi)}

    def roots(self, phi):
        on = [i for i in self.m.ne if abs(phi[i]) > 1e-12]
        gi = self.m.gi
        return sum(all(abs(self.m.q[i] @ gi @ (np.array(r[:22]) / 6)) < 1e-9 for i in on) for r in self.sm)


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    gr = Group(mo)
    for f in sys.argv[2:]:
        print(Path(f).stem, json.dumps(gr.left(load_point(mo, f))), flush=True)
