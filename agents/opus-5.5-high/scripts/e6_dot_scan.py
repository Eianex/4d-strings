"""All shifts of model dot's signed Golay lattices against the level-2 Standard Model reading.

For every class h = h2 + h3 of e6_dot_lattices (h3 up to the reflections that commute with theta,
h2 all of them) and every frame (a, b, w, F) of levels (2, 2, 10/3) that survives, up to the
reflections that fix h3: net left-handed content of the two lifts, N = 1 and dot's. A frame is
"three" if the net weights are exactly three families, "SM only" if there is no other net weight.
The Green-Schwarz identity sum n (q.v)^3 = v^2 sum n (q.v) / 4 (norm of the engine: 12 C = T G + ..)
is checked for each model along a random v.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE LOG NAME [NAME ...]
"""

import json
import sys
import time
from collections import Counter

import e6_dot_lattices as dl
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

EPS = 1e-6
L, Y = 3, 34                                                    # labels -3..3, 6 Y in -34..34
SHAPE = (2 * L + 1, 2 * L + 1, 2 * L + 1, 2 * Y + 1)
SIZE = int(np.prod(SHAPE))
FAM = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3),
       "e": (0, 0, 0, 6)}
TRIPLET = {(1, 0): [(1, 0), (-1, 1), (0, -1)], (0, 1): [(0, 1), (1, -1), (-1, 0)], (0, 0): [(0, 0)]}


def code(l1, l2, lw, y):
    return (((l1 + L) * SHAPE[1] + l2 + L) * SHAPE[2] + lw + L) * SHAPE[3] + y + Y


def family_weights():
    out = np.zeros((5, SIZE))
    for i, (l1, l2, lw, y) in enumerate(FAM.values()):
        for c in TRIPLET[l1, l2]:
            for w in {lw, -lw}:
                out[i, code(*c, w, y)] += 1
                out[i, code(-c[0], -c[1], -w, -y)] -= 1
    return out


FW = family_weights()
TOP = [code(*v) for v in FAM.values()]


def net_weights(q, n, fr):
    """(frames, SIZE) signed numbers of weights; fr = (a, b, w, F) as arrays (frames, 14)."""
    a, b, w, f = fr
    lab = [np.round(2 * q @ x.T).astype(int) for x in (a, b, w)]
    qf = q @ f.T
    assert np.abs(qf - np.round(qf)).max() < 1e-5, "F is not integer on a massless state"
    y = 6 * np.round(qf).astype(int) - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
    assert max(np.abs(t).max() for t in lab) <= L and np.abs(y).max() <= Y
    k = np.arange(len(a))[None] * SIZE
    size = SIZE * len(a)
    nn = np.repeat(n[:, None], len(a), 1).ravel()
    out = np.bincount((code(*lab, y) + k).ravel(), nn, size)
    out -= np.bincount((code(*[-x for x in lab], -y) + k).ravel(), nn, size)
    return out.reshape(len(a), SIZE)


class Frames:
    """All (a, b, w, F) of a lattice and the permutations induced by the reflections."""

    def __init__(self, x):
        ip = np.einsum("ni,ij,nj->n", x.roots, x.g, x.roots @ x.a)
        u = x.roots[np.abs(ip) < .5]
        u = (u + u @ x.a) / 2 @ x.co                             # coordinates on the basis of I
        self.u = np.unique(np.round(2 * u).astype(int), axis=0)   # twice the level-2 roots
        self.f = np.round(x.f_vectors() @ x.co).astype(int)
        g = np.round(x.gi).astype(int)
        uu, uf = self.u @ g @ self.u.T, self.u @ g @ self.f.T     # times 4, times 2
        out = []
        for i in range(len(self.u)):
            for j in np.flatnonzero(uu[i] == -2):
                for k in np.flatnonzero((uu[i] == 0) & (uu[j] == 0)):
                    t = np.flatnonzero((uf[i] == 2) & (uf[j] == 0) & (uf[k] == 2))
                    out += [(i, j, k, s) for s in t]
        self.fr = np.array(out, dtype=int).reshape(-1, 4)
        self.g = g
        iu = {t.tobytes(): i for i, t in enumerate(self.u)}
        jf = {t.tobytes(): i for i, t in enumerate(self.f)}
        self.pu = [np.array([iu[t.tobytes()] for t in self.u @ m]) for m in x.gens]
        self.pf = [np.array([jf[t.tobytes()] for t in self.f @ m]) for m in x.gens]

    def survivors(self, c, gens):
        """Orbit representatives of the frames unbroken by h3 = c.b/3; gens fix h3 modulo I*."""
        gc = self.g @ c
        ok = (self.u @ gc) % 3 == 0                              # 2 h3.a = (2a).c/3
        fr = self.fr[ok[self.fr[:, :3]].all(1) & ((self.f @ gc) % 3 == 0)[self.fr[:, 3]]]
        if not len(fr):
            return fr
        key = {tuple(t): i for i, t in enumerate(fr.tolist())}
        rows, cols = [], []
        for m in gens:
            im = np.column_stack([self.pu[m][fr[:, 0]], self.pu[m][fr[:, 1]], self.pu[m][fr[:, 2]],
                                  self.pf[m][fr[:, 3]]])
            rows.append(np.arange(len(fr)))
            cols.append(np.array([key[tuple(t)] for t in im.tolist()]))
        if not rows:
            return fr
        rows, cols = np.concatenate(rows), np.concatenate(cols)
        lab = connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(
            len(fr), len(fr))), directed=False)[1]
        return fr[np.unique(lab, return_index=True)[1]]


def scan(name, log):
    t0 = time.time()
    x = dl.Lattice(name)
    frames = Frames(x)
    eu = frames.u / 2 @ x.b @ x.ch
    ef = frames.f @ x.b @ x.ch
    reps, size, index = x.h3_orbits()
    two = x.h2_all()
    s3 = [x.sector3(u @ x.b / 2) for u in two]
    rng = np.random.default_rng(4)
    v = rng.normal(size=14)
    stat = Counter()
    kinds = {k: Counter() for k in dl.LIFT}
    qnum = {k: Counter() for k in dl.LIFT}
    print(json.dumps({"lattice": name, "det I": x.det, "level-2 roots": len(frames.u), "F": len(
        frames.f), "frames": len(frames.fr), "h3 orbits": len(reps), "h3 classes": int(size.sum()),
        "h2": len(two)}), round(time.time() - t0), "s", flush=True)
    for c, n3 in zip(reps, size, strict=True):
        i0 = index(c[None])[0]
        fix = [k for k, g in enumerate(x.gens) if index((c @ g)[None] % 3)[0] == i0]
        fr = frames.survivors(c, fix)
        stat["h3 orbits"] += 1
        stat["classes h"] += int(n3) * len(two)
        if not len(fr):
            continue
        stat["h3 orbits with a frame"] += 1
        s2 = x.sector2(c @ x.b / 3)
        f2 = (frames.f[fr[:, 3]] @ frames.g @ two.T) % 2 == 0      # F.h2 integer
        for j, u in enumerate(two):
            use = fr[f2[:, j]]
            if not len(use):
                continue
            h = (c / 3 + u / 2) @ x.b
            stat["models h"] += 1
            stat["models h, weighted"] += int(n3)
            stat["model x frame"] += len(use)
            tach = x.tachyons(h)
            stat["models h without tachyon, nosusy"] += tach == 0
            for lift in dl.LIFT:
                q, n = x.weyl(lift, h, s2, s3[j])
                y = q @ v
                assert abs(n @ y**3 - n @ y * (v @ v) / 4) < 1e-5 * (1 + n @ np.abs(y)**3), (
                    "Green-Schwarz", lift, c, u)
                for lo in range(0, len(use), 100):
                    part = use[lo:lo + 100]
                    w = net_weights(q, n, (*(eu[part[:, i]] for i in range(3)), ef[part[:, 3]]))
                    num = w[:, TOP]
                    clean = np.abs(w - num @ FW).max(1) < 1e-4
                    for t, (m, ok) in zip(part, zip(np.round(num, 3), clean, strict=True),
                                          strict=True):
                        m = tuple((m if m[0] > 0 or (m[0] == 0 and m.sum() >= 0) else -m) + 0.)
                        qnum[lift][abs(m[0])] += 1
                        if not ok:
                            continue
                        three = m == (3.,) * 5
                        kinds[lift][m, tach == 0] += 1
                        if three or kinds[lift][m, tach == 0] == 1:
                            with open(log, "a") as fo:
                                fo.write(json.dumps({"lattice": name, "lift": lift, "h3": c.tolist(
                                    ), "h2": u.tolist(), "net Q u d L e": m, "tachyons": tach,
                                    "2a": frames.u[t[0]].tolist(), "2b": frames.u[t[1]].tolist(),
                                    "2w": frames.u[t[2]].tolist(), "F": frames.f[t[3]].tolist()}
                                    ) + "\n")
                        if three:
                            stat[f"THREE {lift}, tachyons {tach > 0}"] += 1
    for lift in dl.LIFT:
        print(" ", lift, "net Q (highest weight count):", dict(sorted(qnum[lift].items())))
        print("   Standard Model content only, (Q u d L e), no tachyon:", {
            str(k): v for k, v in sorted(kinds[lift].items(), key=str)})
    print("  ", dict(stat), round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    for nm in sys.argv[2:]:
        scan(nm, sys.argv[1])
