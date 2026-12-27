# ruff: noqa: E501
r"""A D = 8 string whose internal plane is frozen (task origin-4, control of mechanism A).

Left lattice L = E6^3 with the glue word (1, 1, 1) (rank 18, determinant 3), right lattice A2 turned by 120 degrees, left shift s = lambda / 3 with
lambda in L, lambda^2 in 6 Z, breaking each E6 to SO(10) x U(1).  Untwisted currents: 3 x 16, only nilpotent, so c = 0 (origin4_planes.flat).
Sector k: left momenta L* + k s, one fixed point; fermions from origin_strings.spinors (the turn 2/3, without spacetime supersymmetry).
Printed: group, c, tachyons at tree level, net charged matter, and the charge-sum law of D = 8 (t1 = 0, t5 - x t3 = 0, x = z^2 / 24).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
from collections import Counter

import numpy as np
from origin4_planes import E6, Algebra, block, eigenspace, flat
from origin_strings import spinors, tachyon

INV = np.linalg.inv(E6)
CH = np.linalg.cholesky(E6.astype(float))
W = [INV[0] * k for k in range(3)]  # representatives of the three classes
def CLS(x):
    return int(round(3 * float(INV[0] @ E6 @ x))) % 3  # class of a weight by its product with the fundamental weight


def ball(off, top):
    """All x in Z^6 + off with norm <= top (simple-root coordinates of E6)."""
    r, out = CH.T, []

    def go(i, x, left):
        if i < 0:
            out.append(x.copy())
            return
        c = sum(r[i, j] * x[j] for j in range(i + 1, 6)) / r[i, i]
        w = max(left, 0) ** 0.5 / r[i, i]
        for z in range(int(np.ceil(-c - w - off[i] - 1e-9)), int(np.floor(-c + w - off[i] + 1e-9)) + 1):
            x[i] = z + off[i]
            go(i - 1, x, left - (r[i, i] * (x[i] + c)) ** 2 + 1e-12)

    go(5, np.zeros(6), top + 1e-9)
    return np.array(out).reshape(-1, 6)


def choose():
    """Three coweights lambda_i of the grading E6 -> SO(10) x U(1), in one class, with total norm in 6 Z (labels 0/1/2 on the two end nodes)."""
    opts = []
    for a, b in itertools.product(range(3), repeat=2):
        for i, j in ((0, 5),):
            lam = a * INV[i] + b * INV[j]
            g = Counter(np.round(E6_ROOTS @ E6 @ lam).astype(int) % 3)
            if g[0] == 40:
                opts.append(lam)
    for t in itertools.product(opts, repeat=3):
        q = sum(float(x @ E6 @ x) for x in t)
        if len({CLS(x) for x in t}) == 1 and CLS(t[0]) and abs(q / 6 - round(q / 6)) < 1e-9:
            return t
    return None


E6_ROOTS = np.array([x for x in ball(np.zeros(6), 2) if x.any()])


def left(lams, k, top, dual):
    """Vectors of L* + k s (dual) or of L (k = 0, dual False) with norm <= top."""
    out = []
    parts = [[ball(W[c] + k * lam / 3, top) for c in range(3)] for lam in lams]
    norm = [[np.einsum("ni,ij,nj->n", x, E6, x) for x in p] for p in parts]
    for c in itertools.product(range(3), repeat=3):
        if (sum(c) % 3 if dual else len(set(c)) > 1):
            continue
        for i, x in enumerate(parts[0][c[0]]):
            for j in np.nonzero(norm[0][c[0]][i] + norm[1][c[1]] <= top + 1e-9)[0]:
                n = norm[0][c[0]][i] + norm[1][c[1]][j]
                for m in np.nonzero(n + norm[2][c[2]] <= top + 1e-9)[0]:
                    out.append((n + norm[2][c[2]][m], np.r_[x, parts[1][c[1]][j], parts[2][c[2]][m]]))
    return out


def model():
    lams = choose()
    D, size = 8, 4
    g = block(E6, E6, E6)
    s = np.concatenate(lams) / 3
    alg = Algebra(g)
    rng = np.random.default_rng(1)
    th = alg.shift(s)
    g0 = eigenspace([th], [0])
    c = [flat(alg, g0, eigenspace([th], [f]), rng) for f in (1 / 3, -1 / 3)]
    fer = Counter()
    right = Counter((h, x) for h, x, e, _ in spinors(D, 0) if e == 0)
    roots = [p for n, p in left(lams, 0, 2, False) if abs(n - 2) < 1e-9]
    assert len(roots) == 216
    for (hand, x), m in right.items():
        for p in roots:
            if abs((p @ g @ s - float(x) + 0.5) % 1 - 0.5) < 1e-6:
                fer[hand, tuple(np.round(p * 18).astype(int))] += m // size
    tach = 0
    for k in (1, 2):
        ps = left(lams, k, 2, True)
        for er in tachyon(D, k):
            tach += sum(abs(n - 2 * float(er + 1)) < 1e-9 for n, _ in ps)
        got = Counter(h for h, _, e, _ in spinors(D, k) if e == 0)
        for hand, m in got.items():
            for n, p in ps:
                if abs(n - 2) < 1e-9:
                    fer[hand, tuple(np.round(p * 18).astype(int))] += m // size
    net = Counter()
    for (hand, p), m in fer.items():
        net[p] += hand * m
    net = {p: m for p, m in net.items() if m}
    q, m = np.array(list(net)) / 18, np.array(list(net.values()), float)
    y = rng.normal(size=(4, 18)) / 3
    z = q @ g @ y.T
    x = np.einsum("ai,ij,aj->a", y, g, y) / 24
    t1, t3, t5 = (m @ z, m @ z**3 / 6, m @ z**5 / 120)
    # irreducible pieces: orbits by highest weights, read with SO(10)^3 roots
    r0 = [p for p in roots if abs((p @ g @ s + 0.5) % 1 - 0.5) < 1e-6]
    d = rng.normal(size=18)
    pos = np.array([r for r in r0 if r @ d > 0])
    known = {tuple(np.round(v).astype(int)) for v in pos}
    simple = np.array([r for r in pos if not any(tuple(np.round(r - v).astype(int)) in known for v in pos)])
    hw = Counter()
    for p, k in net.items():
        lab = np.round(np.array(p) / 18 @ g @ simple.T).astype(int)
        if (lab >= 0).all():
            hw[tuple(lab), tuple(np.round([float(np.array(p) @ g @ np.r_[[u * v for u in (i == 0, i == 1, i == 2) for v in lams[i]]]) / 18 for i in range(3)], 3))] += k
    return {"lambda norms": [round(float(v @ E6 @ v), 4) for v in lams], "gauge roots": len(r0), "(dim V, c)": c, "tachyons": tach, "net states": int(np.abs(m).sum()),
            "t1": float(np.abs(t1).max()), "t3": float(np.abs(t3).max()), "t5 - x t3": float(np.abs(t5 - x * t3).max()), "t5": float(np.abs(t5).max()), "highest weights": dict(hw)}


if __name__ == "__main__":
    for k, v in model().items():
        print(k, ":", v)
