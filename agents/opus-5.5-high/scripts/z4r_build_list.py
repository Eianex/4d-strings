# ruff: noqa: E501, E741
r"""Strings with right part A2^3 divided by ONE turn (1/6, 1/6, -1/3): all left turns on the 23 pairs (lattice, involution) of a2cubed_lattices.py  (task z4r-build, steps 1 and 2)

The left turn is nu (involution, -1 on the classes of planes 1 and 2) times a shift h, 6 h + chi in I.  Classes of h: affine labels of each orbit of blocks,
    fixed block T: labels of T^(1), sum m_i s_i = 6;      exchanged pair: labels of T^(1) with sum 3 (h = g / 2 on each block);      block flipped by nu: brute list,
glued by the code, modulo the translations P_I(L*) (rotations of the affine diagrams).  Level matching 3 h^2 + 6 n / 16 whole.
Half turn: g in Aut(L), g nu = nu g, det -1 on L*/L (R7380), g h = h modulo translations; colour and weak are simple factors that g leaves alone node by node.
Run: python FILE OUT.json
"""
import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_lattices as al
import numpy as np
from plane_exchange_test import Block, group, kind_of

MARK = {"2": (1, 1, 1), "6": (1, 1, 2, 2, 3, 2, 1), "8": (1, 2, 3, 4, 6, 5, 4, 3, 2)}          # affine node first, then Bourbaki
ROT = {"2": (2, 0, 1), "6": (6, 0, 5, 2, 4, 3, 1), "8": tuple(range(9))}                         # new[i] = old[ROT[i]]; checked in `check`
CLASS = {"2": (0, 1, 2), "6": (0, 1, 0, 2, 0, 1, 2), "8": (0,) * 9}
FLIPS = {"2": (0, 2, 1), "6": (0, 6, 2, 5, 4, 3, 1), "8": tuple(range(9))}
EDGE = {"2": [(0, 1), (1, 2), (0, 2)], "6": [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4), (0, 2)], "8": [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 0)]}
WEYL = {1: "A1", 2: "A2"}


def kac(kind, n):
    out = []

    def rec(i, left, s):
        if i == len(MARK[kind]):
            if not left:
                out.append(tuple(s))
            return
        for k in range(left // MARK[kind][i] + 1):
            rec(i + 1, left - k * MARK[kind][i], [*s, k])
    rec(0, n, [])
    return out


def pieces(kind, s):
    """Connected zero nodes: [tuple of nodes]."""
    z, out = {i for i, x in enumerate(s) if not x}, []
    if len(z) == len(s):
        raise ValueError
    while z:
        c, todo = set(), [z.pop()]
        while todo:
            i = todo.pop()
            c.add(i)
            for a, b in EDGE[kind]:
                j = b if a == i else a if b == i else None
                if j in z:
                    z.discard(j)
                    todo.append(j)
        out.append(tuple(sorted(c)))
    return out


def is_a2(kind, c):
    return len(c) == 2


class Orbit:
    """Options of one orbit of blocks: labels, vectors h (22 numbers), simple factors, tables of the moves."""

    def __init__(self, lat, orb):
        self.orb, i = orb, orb[0]
        self.kind, k = lat.kinds[i], lat.kinds[i]
        self.type = "s" if len(orb) == 2 else "o" if lat.sign[i] < 0 else "f"
        sl = slice(lat.off[i], lat.off[i + 1])
        W = np.linalg.inv(al.cartan(k))
        if self.type in "fs":
            n = 6 if self.type == "f" else 3
            self.lab = kac(k, n)
            v = np.zeros((len(self.lab), 22))
            v[:, sl] = np.array([s[1:] for s in self.lab]) @ W / n
            if self.type == "s":
                v = (v + v @ lat.nu) / 2
            self.h, at = v, {s: j for j, s in enumerate(self.lab)}
            self.rot = np.array([[at[self.turn(s, m)] for s in self.lab] for m in range(3)])
            self.flip = np.array([at[tuple(s[j] for j in FLIPS[k])] for s in self.lab])
            self.parts = [pieces(k, s) for s in self.lab]
        else:                                                                  # 6 h + chi in the fixed root lattice
            b = Block(lat, orb)
            x = b.X / 3                                                         # basis of the fixed root lattice
            chi = np.zeros(22)
            chi[sl] = lat.chi[sl]
            found = {}
            for m in itertools.product(range(6), repeat=len(x)):
                h = (np.array(m) @ x - chi) / 6
                f = b.fold(np.round(864 * h).astype(np.int64), np.zeros(22, np.int64))[0]
                found.setdefault(tuple(f), f / 864)
            self.lab, self.h = list(found), np.array(list(found.values()))
            self.rot, self.flip = np.tile(np.arange(len(self.lab)), (3, 1)), np.arange(len(self.lab))
            self.parts = [None] * len(self.lab)

    def turn(self, s, m):
        for _ in range(m):
            s = tuple(s[j] for j in ROT[self.kind])
        return s


def check():
    """ROT adds the weight of class 1 to h, up to the Weyl group; labels and classes agree."""
    for k in "26":
        c, W = al.cartan(k), np.linalg.inv(al.cartan(k))
        for s in kac(k, 3 if k == "6" else 6):
            n = 3 if k == "6" else 6
            h = np.array(s[1:]) @ W / n
            t = tuple(s[j] for j in ROT[k])
            x = np.array(t[1:]) @ W / n
            y = h + al.GEN[k]
            f = lambda z: np.sort(np.round(np.minimum((al.roots(k) @ c @ z) % 1, (-(al.roots(k) @ c @ z)) % 1), 6))   # noqa: E731, B023
            assert np.allclose(f(x), f(h))
            # same class modulo the affine Weyl group of the root lattice: compare characters of the weights of class 1
            p, cl = al.points(k, 4 / 3 if k == "6" else 2 / 3)
            p = p[cl == 1]
            e = lambda z: np.exp(2j * np.pi * (p @ c @ z)).sum()              # noqa: E731, B023
            assert abs(e(x) - e(y)) < 1e-6, (k, s)


def moves(lat, orbs):
    """Translations of the labels by P_I(L*), and the symmetries with det -1: [(kind, image orbit, flip)]."""
    tr = set()
    for w in al.span3(lat.dual):
        t = []
        for o in orbs:
            i = o.orb[0]
            t.append(0 if o.type == "o" else int(w[i]) % 3 if o.type == "f" else int(w[i] + lat.sign[i] * w[o.orb[1]]) % 3)
        tr.add(tuple(t))
    gs = set()
    where = {i: (n, k) for n, o in enumerate(orbs) for k, i in enumerate(o.orb)}
    for p, s, m in group(lat):
        if round(np.linalg.det(m)) != -1:
            continue
        to, fl = [], []
        for o in orbs:
            n, k = where[p[o.orb[0]]]
            to.append(n)
            sg = s[o.orb[0]]
            if o.type == "s" and k == 1:                                       # lands on the second block: read it on the first
                sg = sg * lat.sign[o.orb[0]]
            fl.append(int(sg < 0) if o.type != "o" else 0)
        gs.add((kind_of(m), tuple(to), tuple(fl)))
    return sorted(tr), sorted(gs)


def factor_kept(o, a, fl, rot):
    """Simple factors (pieces) of option a that flip and rotation leave alone node by node (the option itself being fixed)."""
    out = []
    n = len(MARK[o.kind])
    perm = list(range(n))                                                      # image of node j
    # new label at i = old label at FLIPS / ROT: node ROT[i] goes to i
    if fl:
        perm = [FLIPS[o.kind].index(j) for j in range(n)]
    for _ in range(rot):
        perm = [ROT[o.kind].index(j) for j in perm]
    for c in o.parts[a] or []:
        if all(perm[j] == j for j in c):
            out.append(c)
    return out


def study(lat, cap=4_000_000):
    orbs = [Orbit(lat, o) for o in lat.fixed_checks()[0]]
    order = sorted(range(len(orbs)), key=lambda i: -len(orbs[i].lab))
    orbs = [orbs[i] for i in order]
    G, D = lat.gram, lat.D
    tr, gs = moves(lat, orbs)
    chi0 = lat.ip(lat.chi, D)
    key = [np.round(12 * lat.ip(6 * o.h, D)).astype(int) for o in orbs]
    for o, k in zip(orbs, key, strict=True):
        assert np.abs(12 * lat.ip(6 * o.h, D) - k).max() < 1e-5
    nrm = [np.einsum("ni,ij,nj->n", o.h, G, o.h) for o in orbs]
    rng = np.random.default_rng(1).integers(1, 10**6, lat.r)
    # meet in the middle on 12 (6 h + chi).D = 0 mod 12 (random linear hash, checked afterwards)
    size = [len(o.lab) for o in orbs]
    half, prod = 0, 1
    while half < len(orbs) - 1 and prod * size[half] <= 60000:
        prod *= size[half]
        half += 1
    half = max(half, 1)

    def table(ix):
        rows = np.array(list(itertools.product(*[range(size[i]) for i in ix])), dtype=np.int32).reshape(-1, len(ix))
        k = sum((key[i][rows[:, t]] for t, i in enumerate(ix)), np.zeros((len(rows), lat.r), int)) % 12
        return rows, k, sum((nrm[i][rows[:, t]] for t, i in enumerate(ix)), np.zeros(len(rows)))
    A, B = table(range(half)), table(range(half, len(orbs)))
    c0 = np.round(12 * chi0).astype(int)
    need = (-B[1] - c0) % 12
    code = lambda k: k @ rng                                                  # noqa: E731
    ka, o = code(A[1]), None
    o = np.argsort(ka, kind="stable")
    ks, kb = ka[o], code(need)
    lo, hi = np.searchsorted(ks, kb), np.searchsorted(ks, kb, side="right")
    cnt, rows = Counter(), []
    tr_a = np.array(tr)
    hasA2 = [np.array([p is not None and any(len(c) == 2 for c in p) for p in o.parts]) for o in orbs]
    hasA1 = [np.array([p is None or any(len(c) == 1 for c in p) for p in o.parts]) for o in orbs]
    for j in np.flatnonzero(hi > lo):
        ia = o_ = o[lo[j]:hi[j]]
        n2 = A[2][ia] + B[2][j]
        lv = 3 * n2 + 6 * lat.n / 16
        cnt["glued"] += len(ia)
        ia = o_[np.abs(lv - np.round(lv)) < 1e-5]
        if not len(ia):
            continue
        R = np.hstack([A[0][ia], np.repeat(B[0][j][None], len(ia), 0)])
        cnt["level matched"] += len(R)
        a2 = np.any([hasA2[t][R[:, t]] for t in range(len(orbs))], 0)
        a1 = np.any([hasA1[t][R[:, t]] for t in range(len(orbs))], 0)
        R = R[a2 & a1]
        if len(R):
            rows.append(R)
    R = np.vstack(rows) if rows else np.zeros((0, len(orbs)), int)
    # one of each orbit of the translations
    code = np.zeros(len(R), np.int64)
    for t in range(len(orbs)):
        code = code * size[t] + R[:, t]
    best = code.copy()
    for w in tr_a:
        c = np.zeros(len(R), np.int64)
        for t in range(len(orbs)):
            c = c * size[t] + orbs[t].rot[w[t]][R[:, t]]
        best = np.minimum(best, c)
    R = R[best == code]
    cnt["with SU(3) and SU(2), classes of h"] = len(R)
    out = {}
    for kd, to, fl in gs:
        # image: orbit t goes to to[t] with the flip
        I = np.zeros_like(R)
        for t, o1 in enumerate(orbs):
            I[:, to[t]] = o1.flip[R[:, t]] if fl[t] else R[:, t]
        for w in tr:
            J = np.stack([orbs[t].rot[w[t]][I[:, t]] for t in range(len(orbs))], 1)
            for r in np.flatnonzero((J == R).all(1)):
                kept = []
                for t, o1 in enumerate(orbs):
                    if to[t] == t:
                        if o1.type == "o":
                            kept.append((t, "o"))
                        else:
                            kept += [(t, c) for c in factor_kept(o1, R[r, t], fl[t], w[t])]
                out.setdefault(tuple(R[r].tolist()), {}).setdefault(kd, set()).add(frozenset(kept))
    return orbs, R, out, cnt, len(gs), len(tr)


def main(path, first="0", last="23"):
    check()
    res = []
    for ic, (k, lat) in enumerate(al.cases().items()):
        if not int(first) <= ic < int(last):
            continue
        t0 = time.time()
        orbs, R, out, cnt, ng, nt = study(lat)
        c = Counter()
        rows = []
        for r in R.tolist():
            s = out.get(tuple(r), {})
            h = sum(o.h[a] for o, a in zip(orbs, r, strict=True))
            good = set()
            for kd, ks in s.items():
                c["half turn " + kd] += 1
                ok = any(any(x[1] != "o" and len(x[1]) == 2 for x in f) and any(x[1] == "o" or len(x[1]) == 1 for x in f) for f in ks)
                if ok:
                    c["keeps an SU(3) and an SU(2), " + kd] += 1
                    good.add(kd)
            c["half turn"] += bool(s)
            c["half turn that keeps SU(3) and SU(2)"] += bool(good)
            rows.append({"h": np.round(144 * h).astype(int).tolist(), "kinds": sorted(good), "any": sorted(s)})
        cnt.update(c)
        print(ic, k[0], [o.type + o.kind for o in orbs], "group", ng, "translations", nt, dict(cnt), round(time.time() - t0, 1), "s", flush=True)
        res.append({"case": ic, "blocks": k[0], "count": dict(cnt), "rows": rows})
        json.dump(res, open(path, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
