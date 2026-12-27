"""All shifts of model dot's signed Golay lattices against the Standard Model reading.

For every class h = h2 + h3 of e6_dot_lattices (h3 up to the reflections that commute with theta,
h2 all of them) and every frame (a, b, w, F) of levels (2, 2, 10/3) that survives, up to the
reflections that fix h3: net left-handed content of the two lifts, N = 1 and dot's. A frame is
"three" if the net weights are exactly three families, "SM only" if there is no other net weight.
The Green-Schwarz identity sum n (q.v)^3 = v^2 sum n (q.v) / 4 (norm of the engine: 12 C = T G + ..)
is checked for each model along a random v.
The levels are an option: (1, 1) has k_Y = 17/3, (1, 2) 14/3 and (2, 1) 13/3 with the same F^2 = 4.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE LOG LEVELS NAME [NAME ...]   (22, 11..)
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
# F.a = 1, F.b = 0 make F = Y + (2 l1 + l2)/3 + lw/2 an integer on Q = (0, 1; 1), so the colour
# triplet of Q has Dynkin labels (0, 1) here
FAM = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3),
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
    """(frames, SIZE) signed weight numbers; fr = (coroots a, b, w; F), arrays (frames, 14)."""
    a, b, w, f = fr
    lab = [np.round(q @ x.T).astype(int) for x in (a, b, w)]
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
    """All (a, b, w, F) of a lattice for levels (k3, k2), as coroots, and the permutations induced
    by the reflections. Level 2: coroot p + theta(p), norm 4, survives if (p + theta p).h3 is an
    integer. Level 1: a root fixed by theta, norm 2, survives if p.h is an integer."""

    def __init__(self, x, k3=2, k2=2):
        ip = np.einsum("ni,ij,nj->n", x.roots, x.g, x.roots @ x.a)
        two = x.roots[np.abs(ip) < .5]
        two = np.unique(np.round((two + two @ x.a) @ x.co).astype(int), axis=0)
        one = np.round(x.roots[x.fix] @ x.co).astype(int)
        self.u = np.vstack([one, two])
        lev = np.repeat([1, 2], [len(one), len(two)])
        self.f = np.round(x.f_vectors() @ x.co).astype(int)
        self.g = g = np.round(x.gi).astype(int)
        uu, uf = self.u @ g @ self.u.T, self.u @ g @ self.f.T
        colour, weak = lev == k3, lev == k2
        out = []
        for i in np.flatnonzero(colour):
            for j in np.flatnonzero((uu[i] == -k3) & colour):
                for k in np.flatnonzero((uu[i] == 0) & (uu[j] == 0) & weak):
                    t = np.flatnonzero((uf[i] == k3) & (uf[j] == 0) & (uf[k] == k2))
                    out.append(np.column_stack([np.tile([i, j, k], (len(t), 1)), t]))
        self.fr = np.vstack(out).astype(np.int32) if out else np.zeros((0, 4), np.int32)
        self.lev = lev
        iu = {t.tobytes(): i for i, t in enumerate(self.u)}
        jf = {t.tobytes(): i for i, t in enumerate(self.f)}
        self.pu = [np.array([iu[t.tobytes()] for t in self.u @ m]) for m in x.gens]
        self.pf = [np.array([jf[t.tobytes()] for t in self.f @ m]) for m in x.gens]

    def survivors(self, c, gens):
        """Orbit representatives of the frames unbroken by h3 = c.b/3; gens fix h3 modulo I*."""
        gc = self.g @ c
        ok = (self.u @ gc) % 3 == 0
        fr = self.fr[ok[self.fr[:, :3]].all(1) & ((self.f @ gc) % 3 == 0)[self.fr[:, 3]]]
        if not len(fr) or not gens:
            return fr
        nu, nf = len(self.u), len(self.f)

        def key(t):
            return ((t[:, 0].astype(np.int64) * nu + t[:, 1]) * nu + t[:, 2]) * nf + t[:, 3]
        k0 = key(fr)
        order = np.argsort(k0)
        rows, cols = [], []
        for m in gens:
            im = np.column_stack([self.pu[m][fr[:, i]] for i in range(3)] + [self.pf[m][fr[:, 3]]])
            pos = np.searchsorted(k0[order], key(im))
            assert (k0[order][pos] == key(im)).all()
            rows.append(np.arange(len(fr)))
            cols.append(order[pos])
        rows, cols = np.concatenate(rows), np.concatenate(cols)
        lab = connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(
            len(fr), len(fr))), directed=False)[1]
        return fr[np.unique(lab, return_index=True)[1]]

    def with_h2(self, fr, two):
        """(frames, h2) table of the frames that also survive h2 = u/2 (basis of I)."""
        cu, cf = (self.u @ self.g @ two.T) % 2 == 0, (self.f @ self.g @ two.T) % 2 == 0
        cu |= (self.lev == 2)[:, None]                    # p.(2 h2) is an integer: 2 h2 is in Gamma
        return cf[fr[:, 3]] & cu[fr[:, 0]] & cu[fr[:, 1]] & cu[fr[:, 2]]


def scan(name, log, k3=2, k2=2):
    t0 = time.time()
    x = dl.Lattice(name)
    frames = Frames(x, k3, k2)
    eu = frames.u @ x.b @ x.ch
    ef = frames.f @ x.b @ x.ch
    reps, size, index = x.h3_orbits()
    two = x.h2_all()
    s3 = [x.sector3(u @ x.b / 2) for u in two]
    rng = np.random.default_rng(4)
    v = rng.normal(size=14)
    stat = Counter()
    kinds = {k: Counter() for k in dl.LIFT}
    qnum = {k: Counter() for k in dl.LIFT}
    print(json.dumps({"lattice": name, "levels": [k3, k2], "det I": x.det, "roots of level 1, 2":
        np.bincount(frames.lev)[1:].tolist(), "F": len(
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
        f2 = frames.with_h2(fr, two)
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
                        assert np.abs(m - np.round(m)).max() < 1e-4, "index not integer"
                        m = np.round(m).astype(int)
                        m = tuple((m if m[0] > 0 or (m[0] == 0 and m.sum() >= 0) else -m).tolist())
                        qnum[lift][abs(m[0])] += 1
                        if not ok:
                            continue
                        three = m == (3,) * 5
                        kinds[lift][m, tach == 0] += 1
                        if three or kinds[lift][m, tach == 0] == 1:
                            row = {"lattice": name, "levels": [k3, k2], "lift": lift,
                                   "h3": c.tolist(), "h2": u.tolist(), "net Q u d L e": m,
                                   "tachyons": tach, "F": frames.f[t[3]].tolist()}
                            row |= {f"coroot {z}": frames.u[t[i]].tolist()
                                    for i, z in enumerate("abw")}
                            with open(log, "a") as fo:
                                fo.write(json.dumps(row) + "\n")
                        if three:
                            stat[f"THREE {lift}, tachyons {tach > 0}"] += 1
    for lift in dl.LIFT:
        print(" ", lift, "net Q (highest weight count):", dict(sorted(qnum[lift].items())))
        print("   Standard Model content only, (Q u d L e), no tachyon:", {
            str(k): v for k, v in sorted(kinds[lift].items(), key=str)})
    print("  ", dict(stat), round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    for nm in sys.argv[3:]:
        scan(nm, sys.argv[1], *map(int, sys.argv[2]))
