# ruff: noqa: E501
"""Content 51: exact programme for "the H_u of the cubic top has no mass term at any order and every extra pair has one".

Necessary conditions only. S = set of vevs (binaries), |v|^2 = x >= 0 on S with D = 0; the massless doublet with X = 1 is L_d.
No term H172 L_d at any order means (Farkas) a functional y with y.q >= 0 on S and y(H172 + L_d) = 1. Then every operator that
exists has y(O) <= 0: the masses of a perfect matching of all the other pairs must satisfy it. Infeasible for the five L_d =
impossible. Feasible = the set is then tested with real terms. Optional: bottom (some Q d L_d-mixing entry) is not imposed.
Run: python FILE SECONDS
"""

import sys
import time

import a2cubed_51_neutrinos_search as se
import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

YMAX, XMAX = 40.0, 400.0


def main(seconds=300):
    from a2cubed_51_neutrinos_cone import Cone
    k = Cone()
    t = k.t
    c, g = t.c, t.g
    nv, nq = 14, 50
    fi = (c.q.sum(0).astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))) @ k.u
    q = c.q.astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))
    pq = q @ k.u
    # y must see hypercharge-neutral operators only: the projection is exact there (the 14 directions are orthogonal to the rest)
    for d in t.lx[1]:
        pairs, groups = [], []
        ld = g["H L"][1][d][0]

        def block(rows, cols, need_cols=False):
            """Each row matched to one column, each column at most once."""
            ids = []
            for a, (ka, i) in enumerate(rows):
                for b, (kb, j) in enumerate(cols):
                    if (t.x[ka] + t.x[kb]) % 3 == 0:
                        ids.append((a, b, len(pairs)))
                        pairs.append(pq[i] + pq[j])
            for a in range(len(rows)):
                groups.append(([p for r, _, p in ids if r == a], 1, 1))
            for b in range(len(cols)):
                groups.append(([p for _, s, p in ids if s == b], 1 if need_cols else 0, 1))
        for o in ("db d", "ub u", "eb e"):
            block(g[o][0], g[o][1])
        block([z for i, z in enumerate(g["H L"][0]) if i != k.top], [z for j, z in enumerate(g["H L"][1]) if j != d])
        w = g["W3 W3"][0]
        x3 = [t.x[z[0]] for z in w]
        assert x3 == [0, 0]
        ws = [(pq[g["W3 W3"][0][a][1]] + pq[g["W3 W3"][1][b][1]]) for a, b in ((0, 0), (1, 1), (0, 1))]
        base = len(pairs)
        pairs.extend(ws)                                              # either both diagonal or the mixed one
        groups.append(([base, base + 2], 1, 1))
        groups.append(([base + 1, base + 2], 1, 1))
        n = nv + nq + nq + len(pairs)                                 # y, s, x, p
        rows, lo, hi = [], [], []

        def add(z, a, b, rows=rows, lo=lo, hi=hi, n=n):
            r = np.zeros(n)
            for i, v in z:
                r[i] = v
            rows.append(r)
            lo.append(a)
            hi.append(b)
        vq = k.v
        for i in range(nq):
            m = YMAX * np.abs(vq[i]).sum()
            add([*((j, vq[i, j]) for j in range(nv)), (nv + i, -m)], -m, np.inf)
            add([(nv + nq + i, 1), (nv + i, -XMAX)], -np.inf, 0)
        for j in range(nv):
            add([(nv + nq + i, vq[i, j]) for i in range(nq)], -fi[j], -fi[j])
        for v in t.twin:
            add([(nv + i, 1) for i in v], 0, 1)
        ch = pq[c.comp((se.HU, 0), 0, 0, -1)] + pq[g["H L"][1][d][1]]
        add([(j, ch[j]) for j in range(nv)], 1, 1)
        for a, p in enumerate(pairs):
            m = YMAX * np.abs(p).sum()
            add([*((j, p[j]) for j in range(nv)), (nv + 2 * nq + a, m)], -np.inf, m)
        for ids, a, b in groups:
            add([(nv + 2 * nq + i, 1) for i in ids], a, b)
        t0 = time.time()
        integ = np.r_[np.zeros(nv), np.ones(nq), np.zeros(nq), np.ones(len(pairs))]
        r = milp(np.r_[np.zeros(nv), -np.ones(nq), np.zeros(nq + len(pairs))], integrality=integ,
                 bounds=Bounds(np.r_[np.full(nv, -YMAX), np.zeros(n - nv)], np.r_[np.full(nv, YMAX), np.ones(nq), np.full(nq, XMAX), np.ones(len(pairs))]),
                 constraints=LinearConstraint(sparse.csr_matrix(np.array(rows)), lo, hi), options={"time_limit": float(seconds), "mip_rel_gap": 0.3})
        print("H_d =", ld, "status", r.status, r.message[:60], f"{time.time() - t0:.0f} s", flush=True)
        if r.x is not None:
            s = sum(1 << i for i in range(nq) if r.x[nv + i] > 0.5)
            f = t.flat(s)
            print("   vevs", bin(s).count("1"), "flat part", bin(f).count("1"), se.evaluate(t, f) if f else None)
            print("   set", [t.keys[i] for i in range(nq) if s >> i & 1])
            print("   y", np.round(r.x[:nv], 4).tolist(), flush=True)


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
