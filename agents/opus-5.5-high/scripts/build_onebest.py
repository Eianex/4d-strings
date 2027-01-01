# ruff: noqa: E501, E731, E741, N803, N806
"""build-oneturn, part two: the strings of ONE generator with three families, one by one (report build-oneturn.md; needs local/six_E6E6E6A2A2_*.pkl of build_oneturn.py six)

data OUT             : the list as a file, with V and the boxes of the families; read back with V / 36
every                : the law in every state of every string, and planes of Q, u, e, twins and first-order tops in those without right-handed force
planes NUMBER ...    : box and plane of every family, first-order products of Q and u; forces with free masses
law NUMBER ...       : fraction of charge against the turn of the planes, state by state
list                 : contents that differ, with pairs, first-order tops, breaker, scalars of the odd sectors, half charges
"""
import collections
import glob
import pickle
import sys
import time

import build_oneturn as T
import numpy as np
from build_nolock import KIND, Place
from scipy.optimize import linprog
from scipy.sparse.csgraph import connected_components

C = collections.Counter


class One(T.Turn):
    """string with labels, as Place and Rule of the other programs read it"""
    def spectrum(self):
        out = {"f": [], "s": [], "v": []}
        for a in range(6):
            aa, memo = a if a < 4 else a - 6, None
            memo = self.left(aa, 2.)
            for kind, cl, g, h, lab in T.RT[0][a, a % 2]:
                if cl in memo:
                    X = memo[cl]
                    out[kind] += [(x, lab, (a, 0, a % 2)) for x in X[self.ok(aa, X, g + h)]]
        self.out = {k: (np.array([x[0] for x in v]).reshape(-1, 33), np.array([x[1] for x in v]).reshape(-1, 9), np.array([x[2] for x in v]).reshape(-1, 3)) for k, v in out.items()}
        assert len(self.out["v"][0]) == len(self.roots), "forces from turned sectors"
        return self


def load():
    """strings without tachyon or gravitino; one of each set of fermion and scalar norms under every force"""
    T.other("E6E6E6A2A2")
    L = []
    for f in sorted(glob.glob("local/six_E6E6E6A2A2_*_12.pkl"), key=lambda x: int(x.split("_")[-2])):
        L += pickle.load(open(f, "rb"))
    return L


def label(s, P):
    """multiplets of the rows P: {dimensions under the simple forces: number}, connected component of every row"""
    w = np.round(72 * P).astype(int)
    at = {}
    for i, x in enumerate(w):
        at.setdefault(tuple(x.tolist()), []).append(i)
    n = len(P)
    A = np.zeros((n, n), bool)
    for r in np.round(72 * s.roots).astype(int):
        for k, v in at.items():
            u = at.get(tuple((np.array(k) + r).tolist()))
            if u:
                for i, j in zip(v, u, strict=True):
                    A[i, j] = True
    return connected_components(A)[1]


def dims(s, P):
    return tuple(len({tuple(z) for z in np.round(P @ r.T, 2).tolist()}) for _, r, _ in s.G)


class Our:
    def __init__(self, z, s=None):
        vb, _pl, self.lk, _g, S = z
        self.s = s = s or One(vb=vb).spectrum()
        self.p = Place(s, S)
        self.i = _pl[0]
        a, b, x, c = np.array(S)
        # 3 (fraction of charge) mod 1, through V.x = 1/2: odd sectors are the half charges
        hid = [n for n, (_, _, w) in enumerate(s.G) if w != self.i + 1]
        self.lockers = [n for n in hid if self.lk and s.G[n][2] == self.lk[0][0] and s.G[n][0] in self.lk[0][1].split("+")]
        self.H = np.vstack([s.G[n][1] for n in self.lockers]) if self.lockers else np.zeros((1, 33))
        self.vis = s.roots[np.array([T.where(r[None]) for r in s.roots]) == self.i + 1]
        self.hand = self.p.br[:, 6:].sum(1)
        self.neutral = np.flatnonzero((self.p.lb == 0).all(1) & (np.abs(self.p.b @ self.H.T).max(1) < 1e-6))

    def breaker(self, ordinary=True):
        """neutral scalars, D = 0, as many on as possible: visible roots left (8 = ours alone), U(1) left apart from hypercharge; lock kept whole"""
        on = self.neutral[self.hand[self.neutral] != 0] if ordinary else self.neutral
        on = on[self.hand[on] > 0] if ordinary else on
        P, m = self.p.b[on], len(on)
        if not m:
            return 0, len(self.vis), None
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([P.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
        on = on[r.x[m:] > .5]
        P = self.p.b[on] if len(on) else np.zeros((1, 33))
        keep = np.vstack([self.p.S, self.H])
        return len(on), int((np.abs(self.vis @ P.T).max(1) < 1e-6).sum()), 22 - int(np.linalg.matrix_rank(np.vstack([P, keep]), tol=1e-6))

    def loose(self):
        """neutral complex scalars that feel the visible forces (would break the right-handed force): even, odd sectors; and those charged under the lock too"""
        q = np.flatnonzero((self.p.lb == 0).all(1) & (np.abs(self.p.b @ self.vis.T).max(1) > 1e-6))
        free = np.abs(self.p.b[q] @ self.H.T).max(1) < 1e-6
        return [int((free & (self.hand[q] != 0)).sum()) // 2, int((free & (self.hand[q] == 0)).sum()) // 2, int((~free).sum()) // 2]

    def summary(self):
        s, p = self.s, self.p
        n = p.n
        net = [n[k] - n["~" + k] for k in KIND]
        pairs = {k: n["~" + k] for k in KIND}
        t, rank, _ = p.tops()
        odd = s.out["s"][2][:, 2] == 1
        col, weak = (p.lb[:, :2] != 0).any(1), p.lb[:, 3] != 0
        half = s.out["f"][2][:, 2] == 1
        fc, fw = (p.lf[:, :2] != 0).any(1), p.lf[:, 3] != 0
        bare = bool(np.abs(p.f[half] @ self.H.T).max(1).min() < 1e-6) if half.any() and self.lk else None
        return dict(group="+".join(sorted(f"{a}@{c}" for a, _, c in s.G)), at=self.i + 1, lock=self.lk, net=net, pairs=pairs, tops=(t, rank), fermions=len(p.f), scalars=len(p.b), odd_scalars=int(odd.sum()), odd_coloured=int((odd & col).sum()), odd_weak=int((odd & weak).sum()), half=int(half.sum()), half_coloured=int((half & fc).sum()), half_weak=int((half & fw).sum()), half_without_lock=bare, breaker=self.breaker(), loose_breakers=self.loose())


def table(first="0", seconds="55"):
    L, t0 = load(), time.time()
    try:
        D = pickle.load(open("local/onebest.pkl", "rb"))
    except FileNotFoundError:
        D = {}
    for i, z in enumerate(L):
        if i in D or time.time() - t0 > float(seconds):
            continue
        D[i] = Our(z).summary()
    pickle.dump(D, open("local/onebest.pkl", "wb"))
    print("strings", len(L), "done", len(D), round(time.time() - t0), "s")
    by = collections.defaultdict(list)
    for i, d in sorted(D.items()):
        by[str(d)].append(i)
    print("different", len(by))
    c = C()
    for d in D.values():
        c[("lock", bool(d["lock"])), ("breaker", d["loose_breakers"][0] > 0, "flat", d["breaker"][1] == 8), ("coloured scalars of the odd sectors", d["odd_coloured"] > 0), ("lock on every half charge", d["half_without_lock"] is not None and not d["half_without_lock"]), ("tops", d["tops"][1] != [])] += 1
    for a, b in sorted(c.items(), key=str):
        print("   ", b, a)
    for d, v in sorted(by.items(), key=lambda x: str(x[0])):
        print(v[:4], len(v), d)


def boxes(o):
    """net Q, u, d, L, e of every sector"""
    a = o.s.out["f"][2][:, 0]
    return {int(q): [int((a[o.p.F[k]] == q).sum() - (a[o.p.F["~" + k]] == q).sum()) for k in KIND] for q in (0, 2, 4)}


def data(out):
    D = pickle.load(open("local/onebest.pkl", "rb"))
    cls, rows, c, t = {}, [], C(), C()
    for i, z in enumerate(load()):
        o, d = Our(z), D[i]
        w = np.round(36 * o.s.v).astype(int)
        assert np.abs(w / 36 - o.s.v).max() < 1e-5
        right = d["breaker"][1] > 8 or d["loose_breakers"][0] > 0 or len(o.vis) > 8
        k = cls.setdefault(str(d), len(cls))
        b = boxes(o)
        same = [q for q, v in b.items() if v == [3] * 5]
        c[("lock", bool(d["lock"])), ("only SU(3) x SU(2) on our side", not right), ("families whole in boxes", str(b))] += 1
        t["content", k] += 1
        rows.append(f"{i} | content {k} | lock {d['lock']} | our block {d['at']} | SU(3)xSU(2) alone {not right} | group {d['group']} | net {d['net']} pairs {d['pairs']} | boxes {b} same {same} | tops {d['tops']} | odd scalars coloured {d['odd_coloured']} weak {d['odd_weak']} | half charges {d['half']} | place36 {np.round(36 * np.array(z[4])).astype(int).tolist()} | V36 {w.tolist()}")
    with open(out, "w") as f:
        f.write("# strings of ONE generator: right turn (7,1,2)/6, left shift V = V36/36 (33 coordinates, blocks E6 E6 E6 A2 A2 of build_noexo.E, lattice N(E6^4) minus A2), k = 6 V.x = 3, no tachyon, no gravitino, three net families\n# read: build_onebest.One(vb=[V[OFF[i]:OFF[i+1]] ...]).spectrum(); place36/36 = roots a, b (colour), x (lost), c (weak)\n")
        f.write("\n".join(rows) + "\n")
    print("strings", len(rows), "contents", len(cls))
    for a, b in sorted(c.items(), key=str):
        print("   ", b, a)


def law(*num):
    """Q + colour / 3 of every massless state against the turn a (1, 1, 2) / 6 of the planes along the string; who has the half charge"""
    L = load()
    for i in map(int, num):
        o = Our(L[i])
        a, b, x, c = np.array(L[i][4])
        # charge: Q = T3 + Y; w = weight direction with Q + colour/3 = p.(projection of x) up to whole numbers
        col = (2 * a + b) / 3, (a + 2 * b) / 3
        y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
        t, bad = C(), 0
        for kind in ("f", "s", "v"):
            P, R, S = o.s.out[kind]
            Q = P @ (c / 2 + y * o.p.g * 1.)                                # electric charge, sign fixed below
            z = np.round(P @ x * 2).astype(int) % 2
            tri = np.round(P @ (a - b)).astype(int) % 3                     # colour: 0, 1, 2
            for q, zz, tr, s in zip(Q, z, tri, S[:, 0], strict=True):
                t[kind, int(s), f"turn of plane 1 = {s}/6, of plane 3 = {2 * s % 6}/6", "p.x whole" if zz == 0 else "p.x half", "three Q + colour: " + str(round(float(3 * q) * 2) % 6 / 2 if tr == 0 else "coloured")] += 1
                bad += zz != s % 2
        print("string", i, "states", sum(t.values()), "against the law", bad)
        for q, n in sorted(t.items(), key=str):
            print("   ", n, q)


def forces(o):
    """contents under the three forces, half charges included; pairs; miss with free masses"""
    from build_nofall import miss
    p = o.p
    # contents under the three forces, half charges included
    a, b, x, c = p.S
    col = (2 * a + b) / 3, (a + 2 * b) / 3
    y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
    l = np.round(p.f @ np.array([a, b, c]).T).astype(int)
    d = {(0, 0): 1, (1, 0): 3, (0, 1): -3, (1, 1): 8, (2, 0): 6, (0, 2): -6}
    n = C((d[tuple(v[:2].tolist())], int(v[2]) + 1, round(6 * float(q @ y)) + 0, bool(np.abs(o.H @ q).max() > 1e-6)) for v, q in zip(l, p.f, strict=True) if (v >= 0).all())
    pairs = {True: C(), False: C()}
    left = C()
    for (e, w, q, h), v in n.items():
        k = (-e if abs(e) in (3, 6) else e, w, -q, h)
        left[e, w, q, h] = v - n[k] if k != (e, w, q, h) else 0
        if k >= (e, w, q, h):
            pairs[h][abs(e), w, abs(q)] += min(v, n.get(k, 0)) / (1 if k != (e, w, q, h) else 2)
    o.pairs = pairs
    print("    k_Y", round(2 * float(y @ y), 4), "net (colour, weak, 6Y, feels the lock)", {k: v for k, v in left.items() if v > 0})
    print("    pairs without the lock", dict(pairs[False]), "with it", dict(pairs[True]))
    print("    forces, miss, 1 / alpha, pairs at work: without the lock", miss(pairs[False]), "| all", miss(pairs[False] + pairs[True]))


def planes(*num):
    """where every Q, u, d, L, e is born: box, plane (box 0: the plane whose label differs; box 2, 4: labels of E6), net contents for the forces, first-order tops"""
    L = load()
    for i in map(int, num):
        o = Our(L[i])
        p, sec = o.p, o.s.out["f"][2][:, 0]
        print("string", i, "+".join(sorted(f"{a}@{c}" for a, _, c in o.s.G)))
        for k in KIND:
            for g in ("", "~"):
                v = p.F[g + k]
                if len(v):
                    print("   ", g + k, dict(C((int(sec[j]), tuple(int(z) for z in p.fr[j][6:])) for j in v)))
        print("   ", "H_u", dict(C((int(o.s.out["s"][2][j, 0]), tuple(int(z) for z in p.br[j][6:])) for j in p.B["H_u"])))
        for a, b, h in p.tops()[2]:
            print("    product", "Q", p.fr[a][6:].tolist(), "u", p.fr[b][6:].tolist(), "H_u", h, p.br[h][6:].tolist(), "boxes", int(sec[a]), int(sec[b]), "| overlap Q.Q'", [round(float(p.f[a] @ p.f[z]), 2) for z in p.F["Q"]])
        forces(o)


def every():
    D, c, n = pickle.load(open("local/onebest.pkl", "rb")), C(), C()
    for i, z in enumerate(load()):
        o = Our(z)
        x = np.array(z[4][2])
        for kind in ("f", "s", "v"):
            P, _, S = o.s.out[kind]
            odd = np.round(2 * P @ x).astype(int) % 2
            n["states"] += len(P)
            n["fraction of charge different from the turn"] += int((odd != S[:, 0] % 2).sum())
        if i % 9 == 0:
            n["strings with an anomaly (every ninth looked at)"] += T.B.anomaly(T.Box(-o.p.f))[0] > 1e-4
        if not (D[i]["lock"] and D[i]["breaker"][1] == 8):
            continue
        p = o.p
        pl = {k: sorted(int(np.argmax(p.fr[j][6:] * np.sign(p.fr[j][6:].prod()))) + 1 for j in p.F[k]) for k in "Que"}
        q = {int(np.argmax(p.fr[j][6:] * np.sign(p.fr[j][6:].prod()))) + 1: j for j in p.F["Q"]}
        top = p.tops()[2]
        c["planes", str(pl), "Q1 and Q2 same charges", bool(np.abs(p.f[q[1]] - p.f[q[2]]).max() < 1e-6), "products (plane of Q, of u, of H)", str(sorted((int(np.argmax(p.fr[a][6:] * np.sign(p.fr[a][6:].prod()))) + 1, int(np.argmax(p.fr[b][6:] * np.sign(p.fr[b][6:].prod()))) + 1, int(np.argmax(np.abs(p.br[h][6:]))) + 1) for a, b, h in top))] += 1
        c["odd scalars that feel colour", D[i]["odd_coloured"], "weak", D[i]["odd_weak"], "half charges with colour", D[i]["half_coloured"], "weak", D[i]["half_weak"], "pairs", str(D[i]["pairs"])] += 1
    for a, b in [*n.items(), *c.items()]:
        print("   ", b, a)


def chance(seconds="45"):
    """tachyon and lock on random strings with a place k = 3, whatever their families"""
    T.other("E6E6E6A2A2")
    tl, hit = pickle.load(open("local/squares_E6E6E6A2A2_0.pkl", "rb"))
    rng, n, t0 = np.random.default_rng(7), C(), time.time()
    while time.time() - t0 < float(seconds):
        i, w, _ = hit[rng.integers(len(hit))]
        u = [tl[ty][z][0] for ty, z in zip(T.TYPES, i, strict=True)]
        vb = []
        for ty, x in zip(T.TYPES, u, strict=True):
            s = T.E.comp(ty)[1]
            vb.append(rng.integers(0, 2, len(s)) @ s / 2 - x)
        if not T.whole(3 * sum(x @ x for x in vb)):
            continue
        s = T.Turn(vb=vb).centre()
        S = next((S for k, S in s.places().items() if k[5] == 3 and k[0] == w - 1), None)
        if S is None:
            continue
        f = T.nets(s.fermions((0, 2, 4))[0], S)
        three, ok = len(set(f)) == 1 and abs(f[0]) == 3, s.tachyon() is None
        n["random with a place", "three" if three else "other", "no tachyon" if ok else "tachyon"] += 1
        n["lock", bool(s.lock(S[2]))] += 1
    print(sorted(n.items(), key=str))


if __name__ == "__main__":
    {"list": table, "data": data, "law": law, "every": every, "chance": chance, "planes": planes}[sys.argv[1]](*sys.argv[2:])
