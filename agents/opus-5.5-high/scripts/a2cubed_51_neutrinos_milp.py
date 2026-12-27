# ruff: noqa: E501
"""Content 51: exact programme for "the H_u of the cubic top has no mass term at any order and every extra pair has one".

Necessary conditions only. S = set of vevs (binaries), |v|^2 = x >= 0 on S with D = 0; the massless doublet with X = 1 is L_d.
No term H172 L_d at any order means (Farkas) a functional y with y.q >= 0 on S and y(H172 + L_d) = 1. Then every operator that
exists has y(O) <= 0: the masses of a perfect matching of all the other pairs must satisfy it. Infeasible for the five L_d =
impossible. Feasible = the set is then tested with real terms. Optional: bottom (some Q d L_d-mixing entry) is not imposed.
Run: python FILE MODE SECONDS OUT.jsonl
"""

import json
import sys
import time

import a2cubed_51_neutrinos_search as se
import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

YMAX, XMIN, XMAX = 40.0, 0.05, 400.0
NV, NQ = 14, 50


def programme(k, d, seconds, mode):
    """mode mu: only the mass term of H_u; nu: only the three neutrinos; one: both, one y; two: both, a y for each."""
    t = k.t
    c, g = t.c, t.g
    q = c.q.astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))
    pq, fi = q @ k.u, q.sum(0) @ k.u
    ny = 2 if mode == "two" else 1
    ymu, ynu = 0, ny - 1
    pairs, groups = [], []

    def block(rows, cols):
        """Each row matched to one column, each column at most once (rows are never more than columns after the swap)."""
        if len(rows) > len(cols):
            rows, cols = cols, rows
        ids = []
        for a, (ka, i) in enumerate(rows):
            for b, (kb, j) in enumerate(cols):
                if (t.x[ka] + t.x[kb]) % 3 == 0:
                    ids.append((a, b, len(pairs)))
                    pairs.append(pq[i] + pq[j])
        for a in range(len(rows)):
            groups.append(([p for r, _, p in ids if r == a], 1))
        for b in range(len(cols)):
            groups.append(([p for _, s, p in ids if s == b], 0))
    for o in ("db d", "ub u", "eb e"):
        block(*g[o][:2])
    hs, ls = g["H L"][0], g["H L"][1]
    block([hs[i] for i in t.hx[0]], [ls[j] for j in t.lx[0]])
    block([hs[i] for i in t.hx[1]], [ls[j] for j in t.lx[2]])
    block([hs[i] for i in t.hx[2] if i != k.top], [ls[j] for j in t.lx[1] if j != d])
    block(t.nb, t.nn)
    w, z = g["W3 W3"][:2]
    base = len(pairs)
    pairs.extend(pq[w[a][1]] + pq[z[b][1]] for a, b in ((0, 0), (1, 1), (0, 1)))   # both diagonal or the mixed one
    groups += [([base, base + 2], 1), ([base + 1, base + 2], 1)]
    npair = len(pairs)
    # zero block of the 45 x 45 matrix of the neutral fields: rows (H of X = 1 | L of X = 2), columns
    zero = mode != "mu"
    nr, nc = (len(t.lx[2]) + len(t.nb), len(t.hx[1]) + len(t.nn)) if zero else (0, 0)
    n = ny * NV + 2 * NQ + npair + nr + nc
    iy, is_, ix, ip, ir = 0, ny * NV, ny * NV + NQ, ny * NV + 2 * NQ, ny * NV + 2 * NQ + npair
    ri, ci, val, lo, hi = [], [], [], [], []

    def add(z, a, b):
        for i, v in z:
            ri.append(len(lo))
            ci.append(i)
            val.append(v)
        lo.append(a)
        hi.append(b)
    for i in range(NQ):
        m = YMAX * np.abs(k.v[i]).sum()
        for y in range(ny):
            add([*((iy + NV * y + j, k.v[i, j]) for j in range(NV)), (is_ + i, -m)], -m, np.inf)
        add([(ix + i, 1), (is_ + i, -XMAX)], -np.inf, 0)
        add([(ix + i, 1), (is_ + i, -XMIN)], 0, np.inf)
    for j in range(NV):
        add([(ix + i, k.v[i, j]) for i in range(NQ)], -fi[j], -fi[j])
    for v in t.twin:
        add([(is_ + i, 1) for i in v], 0, 1)
    if mode != "nu":
        ch = k.hu + pq[ls[d][1]]
        add([(iy + NV * ymu + j, ch[j]) for j in range(NV)], 1, 1)
    for a, p in enumerate(pairs):
        m = YMAX * np.abs(p).sum()
        for y in range(ny):
            add([*((iy + NV * y + j, p[j]) for j in range(NV)), (ip + a, m)], -np.inf, m)
    for ids, a in groups:
        add([(ip + i, 1) for i in ids], a, 1)
    if zero:
        # sizes 45 and 45; a zero block with rows + columns = 48 leaves rank 42 at most
        rows = [(1, pq[ls[j][1]]) for j in t.lx[2]] + [(0, pq[i]) for _, i in t.nb]
        cols = [(1, pq[hs[i][1]]) for i in t.hx[1]] + [(0, pq[i]) for _, i in t.nn]
        assert nr == nc == 45
        add([(ir + i, 1) for i in range(90)], 48, 90)
        for a, (la, qa) in enumerate(rows):
            for b, (hb, qb) in enumerate(cols):
                if not la and hb:
                    continue                                          # singlet times doublet: no such entry
                ch = qa + qb + (k.hu if la and not hb else 0)
                m = YMAX * np.abs(ch).sum() + 1
                add([*((iy + NV * ynu + j, ch[j]) for j in range(NV)), (ir + a, -m), (ir + 45 + b, -m)], 1 - 2 * m, np.inf)
    cost = np.zeros(n)
    cost[is_: is_ + NQ] = -1
    integ = np.ones(n)
    integ[:is_] = 0
    integ[ix: ix + NQ] = 0
    ub = np.ones(n)
    ub[:is_] = YMAX
    ub[ix: ix + NQ] = XMAX
    lb = np.zeros(n)
    lb[:is_] = -YMAX
    con = LinearConstraint(sparse.csr_matrix((val, (ri, ci)), shape=(len(lo), n)), lo, hi)
    r = milp(cost, integrality=integ, bounds=Bounds(lb, ub), constraints=con, options={"time_limit": float(seconds), "mip_rel_gap": 0.15})
    s = None if r.x is None else sum(1 << i for i in range(NQ) if r.x[is_ + i] > 0.5)
    return r, s, None if s is None else r.x[:is_].reshape(ny, NV)


def main(mode, seconds, out):
    from a2cubed_51_neutrinos_cone import Cone
    k = Cone()
    t = k.t
    with open(out, "a", encoding="utf8") as fo:
        for d in t.lx[1]:
            t0 = time.time()
            r, s, y = programme(k, d, seconds, mode)
            ld = t.g["H L"][1][d][0][0]
            print(mode, "H_d =", ld, "status", r.status, r.message[-60:], f"{time.time() - t0:.0f} s", flush=True)
            z = {"mode": mode, "Hd": ld, "status": int(r.status), "seconds": round(time.time() - t0)}
            if s is not None:
                f = t.flat(s)
                z |= {"vevs": bin(s).count("1"), "worst y.q": float(min(k.v[i] @ v for i in range(NQ) if s >> i & 1 for v in y)),
                      "set": [t.keys[i] for i in range(NQ) if s >> i & 1], "y": y.tolist(), "flat": bin(f).count("1"), "orders": se.evaluate(t, f) if f else None}
                print("  ", z["vevs"], "flat", z["flat"], "min y.q", z["worst y.q"], z["orders"], flush=True)
            fo.write(json.dumps(z) + "\n")
            fo.flush()


if __name__ == "__main__":
    main(*sys.argv[1:])
