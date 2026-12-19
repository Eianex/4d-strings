"""A23 Wilson MODEL_B (not the older shift Model B): exact D/F witness.

Read-only Opus 7b6e0c6. An independent support of 14 fields makes the
left-charge completion unique at every order, so no degree cutoff is
used for the F, mass, or Yukawa selection screens.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import log, pi, sqrt

import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from strings4d import front_a20 as B
from strings4d import front_a23 as a

VEVS = (5, 9, 18, 84, 85, 116, 118, 119, 136, 154, 171, 184, 192, 209)
NORM = (6, 3, 3, 3, 9, 9, 9, 3, 3, 6, 6, 3, 3, 3)
Y12 = (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 3, -9, -3, -3, -1, 3, 0, 12, 0, 0, 0, 0, 0, 12)
SCALE = 144


def integer(x):
    z = np.rint(x).astype(np.int64)
    assert np.max(abs(x - z)) < 1e-7
    return z


class Witness:
    def __init__(self, wm, fr, Y):
        self.wm, self.fr, self.Y = wm, fr, Y
        self.X = X = integer(np.array([f[2] for f in wm.fields]) * SCALE)
        self.sec = sec = [f[0] for f in wm.fields]
        self.H = H = np.array([[int(t * 6) for t in f[1]] for f in wm.fields])
        self.y = y = np.array(Y12)
        assert np.max(abs(12 * Y - y)) < 1e-8
        assert len(X) == 272 and np.all(H.sum(axis=1) == 6)
        self.R = R = integer(wm.rts * 2)
        self.vis = vis = integer(np.array([*fr.colour, fr.b]) * 2)
        assert len(R) == 18 and np.sum(y * y) == 408  # kY = 2*408/144
        self.roots = roots = set(map(tuple, R * 72))
        self.T = T = X.sum(axis=0)
        assert np.linalg.norm(T / np.linalg.norm(T) - wm.u_a) < 1e-7
        self.M = M = sp.Matrix(X[list(VEVS)].T)
        assert M.rank() == len(VEVS) == 14 and M * sp.Matrix(NORM) == -sp.Matrix(T)
        self.keys = keys = defaultdict(list)
        for i in range(len(X)):
            keys[sec[i], tuple(H[i]), tuple(X[i])].append(i)
        vrs = np.r_[vis, -vis, [vis[0] + vis[1], -vis[0] - vis[1]]] * 72
        cand = [
            i
            for i in range(len(X))
            if X[i] @ y == 0
            and not any(X[i] @ vis.T)
            and not any((sec[i], tuple(H[i]), tuple(X[i] + r)) in keys for r in vrs)
        ]
        assert len(cand) == 111 and set(VEVS) <= set(cand)
        assert not any(
            sec[i] == sec[j] and np.array_equal(H[i], H[j]) and tuple(X[i] - X[j]) in roots
            for i, j in combinations(VEVS, 2)
        )
        # Exact left-charge solutions: no homogeneous kernel, so every
        # monomial with prescribed external fields has at most one completion.
        rows = list(M.T.rref()[1])
        self.inv = M[rows, :].inv()
        self.coeff = self.inv * (-sp.Matrix(X.T)[rows, :])
        self.res = M * self.coeff + sp.Matrix(X.T)
        self.hmat = sp.Matrix(H[list(VEVS)].T)

    def completion(self, fixed, filter_h=True):
        c = sum((self.coeff[:, j] for j in fixed), sp.zeros(self.M.cols, 1))
        r = sum((self.res[:, j] for j in fixed), sp.zeros(self.M.rows, 1))
        if any(r) or not all(x.is_Integer and x >= 0 for x in c):
            return
        n = sum(c) + len(fixed)
        twist = (
            sum(int(self.sec[i]) * x for i, x in zip(VEVS, c, strict=True))
            + sum(int(self.sec[j]) for j in fixed)
        ) % 6
        hh = self.hmat * c + sum((sp.Matrix(self.H[j]) for j in fixed), sp.zeros(3, 1))
        ins = tuple(i for i, x in zip(VEVS, c, strict=True) for _ in range(int(x)))
        if not filter_h:
            return n, ins, twist, tuple(hh)
        # n-3 picture changes, each unit H in one plane; total H defect
        # has sum n-3. Thus integer nonnegative defect is necessary.
        if n < 3 or twist or any(x % 6 or x < 6 for x in hh):
            return
        return n, ins

    def flatness(self):
        fs = {j: r for j in range(len(self.X)) if (r := self.completion((j,), False)) is not None}
        assert fs == {144: (2, (119,), 0, (6, 0, 6)), 145: (2, (118,), 0, (6, 0, 6))}
        print("only gauge F candidates (quadratic, absent)", fs, flush=True)
        # Exact broken-root stabilizer: each root has a target outside
        # support reached by no other root. This rules out diagonal locks
        # of root generators. Cartan locks are counted separately.
        targets = defaultdict(list)
        broken = set()
        for r in self.roots:
            for i in VEVS:
                if np.dot(self.X[i], r) != -(SCALE**2):
                    continue
                js = self.keys[self.sec[i], tuple(self.H[i]), tuple(self.X[i] + r)]
                assert js and not set(js) & set(VEVS)
                broken.add(r)
                for j in js:
                    targets[j].append((r, i))
        assert {q[0][0] for q in targets.values() if len(q) == 1} == broken
        assert len(broken) == 6
        unbroken = self.roots - broken
        assert len(unbroken) == 12 and sp.Matrix(list(unbroken)).rank() == 5
        assert sp.Matrix.hstack(self.M, sp.Matrix(self.R.T)).rank() - sp.Matrix(self.R).rank() == 13
        print("D/F witness", VEVS, NORM, "residual SM x SU2^2 x U1^2 extra", flush=True)

    def multiplets(self):
        # Group by exact weight perpendicular to visible roots, sector, H.
        rr = sp.Matrix(self.vis)
        P = rr.T * (rr * rr.T).inv() * rr
        rest = sp.Matrix(self.X) * (sp.eye(24) - P)
        groups = defaultdict(list)
        for i in range(len(self.X)):
            groups[self.sec[i], tuple(self.H[i]), tuple(rest.row(i))].append(i)
        by = defaultdict(list)
        labels = {}
        for inds in groups.values():
            i = inds[0]
            cx = self.X[i] @ self.vis[:2].T // 288
            ww = max(int(self.X[j] @ self.vis[2] // 288) for j in inds)
            t = int((cx[0] + 2 * cx[1]) % 3)
            yy = F(int(self.X[i] @ self.y), 1728)
            if not (t or ww or yy):
                continue
            k = t, 2 if ww else 1, yy
            assert len(inds) == (3 if t else 1) * k[1]
            labels[tuple(inds)] = k
            by[k].append(tuple(inds))
        mult = B.sm_multiplets(self.wm, B.Reading(tuple(self.fr.colour), self.fr.b, []), self.Y)
        for groups0 in mult.values():
            nodes = [tuple(idx) for _, idx in groups0]
            if nodes:
                lab = labels[nodes[0]]
                assert set(by[lab]) == set(nodes)
                by[lab] = nodes
        return by, mult

    def masses(self, by, mult):
        hist = {}
        for k, vv in by.items():
            bar = ((-k[0]) % 3, k[1], -k[2])
            if k >= bar or bar not in by:
                continue
            ww = by[bar]
            edges = {}
            for i, v in enumerate(vv):
                for j, w in enumerate(ww):
                    z = [
                        (r, p, q)
                        for p, q in product(v, w)
                        if (r := self.completion((p, q))) is not None
                    ]
                    if z:
                        edges[i, j] = min(z)
            match = maximum_bipartite_matching(
                csr_matrix(
                    np.array(
                        [[int((i, j) in edges) for j in range(len(ww))] for i in range(len(vv))]
                    )
                ),
                perm_type="column",
            )
            hist[k] = len(vv), len(ww), int(sum(match >= 0)), len(edges)
            if k == (0, 1, F(-1)):
                rows = (5, 6, 10, 12, 17, 23)
                cols = (10, 5, 4, 15, 12, 25)
                matchings = [
                    p
                    for p in permutations(cols)
                    if all((i, j) in edges for i, j in zip(rows, p, strict=True))
                ]
                assert matchings == [cols]
                assert [edges[i, j][0][0] for i, j in zip(rows, cols, strict=True)] == [
                    3,
                    3,
                    5,
                    3,
                    3,
                    4,
                ]
            print("mass upper bound", k, hist[k], edges, flush=True)
        assert hist == {
            (0, 1, F(-1)): (24, 27, 6, 11),
            (1, 1, F(-1, 3)): (5, 8, 1, 1),
            (0, 2, F(-1, 2)): (11, 8, 0, 0),
            (1, 1, F(2, 3)): (1, 4, 0, 0),
        }
        yh = []
        for aa, bb, cc in [("Q", "uc", "Hu"), ("Q", "dc", "L"), ("L", "ec", "L")]:
            out = {}
            for i, (_, a0) in enumerate(mult[aa]):
                for j, (_, b0) in enumerate(mult[bb]):
                    for k, (_, c0) in enumerate(mult[cc]):
                        z = [
                            (r, p, q, s)
                            for p, q, s in product(a0, b0, c0)
                            if (r := self.completion((p, q, s))) is not None
                        ]
                        if z:
                            out[i, j, k] = min(z)
            print(
                "Yuk selection",
                aa,
                bb,
                cc,
                Counter(r[0] for r, *_ in out.values()),
                out,
                flush=True,
            )
            yh.append(out)
        assert set(yh[0]) == {(0, 2, 5), (1, 0, 2), (2, 0, 1)}
        assert yh[0][0, 2, 5] == ((4, (85,)), 23, 257, 199)
        assert {k[0] for k in yh[1]} == {1, 2}
        assert len(yh[1]) == 10 and len(yh[2]) == 22


def running(by):
    # Gross SM charged multiplets: no extra Q pair; all extras D,U,L,E.
    raw = {k: len(v) for k, v in by.items()}
    assert raw == {
        (0, 1, F(-1)): 24,
        (0, 1, F(1)): 27,
        (1, 1, F(-1, 3)): 5,
        (1, 2, F(1, 6)): 3,
        (0, 2, F(-1, 2)): 11,
        (2, 1, F(1, 3)): 8,
        (0, 2, F(1, 2)): 8,
        (2, 1, F(-2, 3)): 4,
        (1, 1, F(2, 3)): 1,
    }

    # C = alphaY^-1 - alpha2^-1 - 2/3 alpha3^-1.
    # Matter beta_C for one chiral superfield, vector/fermion/scalar
    # fractions follow standard one-loop Dynkin indices.
    def bc(d, w, y):
        return d * w * y * y - (F(d, 2) if w == 2 else 0) - F(2, 3) * (F(w, 2) if d == 3 else 0)

    assert [
        bc(3, 2, F(1, 6)),
        bc(3, 1, F(-2, 3)),
        bc(3, 1, F(1, 3)),
        bc(1, 2, F(-1, 2)),
        bc(1, 1, F(1)),
    ] == [-2, 1, 0, 0, 1]
    # Gauge+SM family fermions 44/3, both gauginos -8/3, 3 Q scalars -2.
    # All other individual thresholds nonnegative in C, even if split.
    assert F(44, 3) - F(8, 3) - 2 == 10
    C0 = 127.951 * (1 - 2 * 0.23122) - 2 / (3 * 0.1180)
    rho = 4
    Ms = 5.27e17 * sqrt(4 * pi / rho)
    u = log(Ms / 91.1876) / (2 * pi)
    # Delta_C <= (1+1+2/3)*Delta, and gap increases with rho>=4.
    split = (4 * rho - C0 + 10 * u) * 3 / 8
    common = (4 * rho - C0 + 12 * u) * 3 / 8
    assert split > 4.32 and common > 8.72
    print(
        "one-loop required threshold infinity norm (arbitrary split / complete multiplets)",
        split,
        common,
    )


def main():
    e, lift, s, grp, fr = a.base()
    kb = a.W.left_lattice(e)
    wm = a.build(e, lift, np.array([float(x) for x in a.MODEL_B]), "B")
    Y = a.minimal_hypercharge(wm, fr, kb, "all", anomaly_free=True)["ys"][0]
    assert a.exact_ky(Y) == F(17, 3) and a.sm_count(wm, fr, Y) == a.G.FAMILIES
    w = Witness(wm, fr, Y)
    w.flatness()
    by, mult = w.multiplets()
    w.masses(by, mult)
    running(by)


if __name__ == "__main__":
    main()
