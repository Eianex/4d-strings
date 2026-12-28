# ruff: noqa: E501, E741
r"""Finite list of the order-6 vectors V on L = N(E6^4) minus an A2, up to symmetry  (task nosusy-e6).

Conditions: 6V in L, V^2 in Z/3.  Equivalences: Weyl group (Kac labels), V -> V + l with l in L* (rotations of the labels), automorphisms of L (exchange of components and conjugation).
Run: python FILE count | python FILE scan OUT.json
"""
import itertools
import json
import sys
import time

import numpy as np
from nosusy_e6_engine import Left, comp, klass, lattice


def alcove(t, x):
    """Kac label (index) of x."""
    r, s, m, w, lab = comp(t)
    hi = r[(r @ w.T @ np.ones(len(s))).argmax()]
    x = x.copy()
    for _ in range(10000):
        a = s @ x
        i = int(a.argmin())
        if a[i] < -1e-9:
            x = x - a[i] * s[i]
            continue
        b = hi @ x
        if b > 1 + 1e-9:
            x = x - (b - 1) * hi
            continue
        k = np.round(6 * a).astype(int)
        assert np.abs(6 * a - k).max() < 1e-6
        return next(i for i, y in enumerate(lab) if y[0][1:] == tuple(k))
    raise ValueError


def moves(t):
    """(rotation by the class g = 0, 1, 2; conjugation) as maps of label indices."""
    lab = comp(t)[4]
    rot = []
    for g in range(3):
        y = lattice(t, g)
        y = y[(y * y).sum(1).argmin()]
        rot.append(np.array([alcove(t, x[1] + y) for x in lab]))
    return rot, np.array([alcove(t, -x[1]) for x in lab])


def group(L):
    """Permutations with signs of the components that keep the words of L (same type only)."""
    n = len(L.types)
    out = []
    for p in itertools.permutations(range(n)):
        if any(L.types[p[i]] != L.types[i] for i in range(n)):
            continue
        for s in itertools.product((1, -1), repeat=n):
            if all(tuple(s[i] * w[p[i]] % 3 for i in range(n)) in L.words for w in L.words):
                out.append((p, s))
    return out


def enumerate_(L):
    lab = {t: comp(t)[4] for t in set(L.types)}
    mv = {t: moves(t) for t in lab}
    sq = {t: np.array([x[1] @ x[1] for x in lab[t]]) for t in lab}
    cl = {t: np.array([x[2] for x in lab[t]]) for t in lab}
    n6, n2 = len(lab["E6"]), len(lab["A2"])
    rep = [i for i in range(n6) if i == min(r[i] for r in mv["E6"][0])]
    print("labels E6, A2:", n6, n2, "E6 up to rotation", len(rep), flush=True)
    i4, i5 = (x.ravel() for x in np.meshgrid(range(n2), range(n2), indexing="ij"))
    aa = np.array([[(a, b) in {w[3:] for w in L.words if w[:3] == g} for a, b in zip(cl["A2"][i4], cl["A2"][i5], strict=True)] for g in itertools.product(range(3), repeat=3)])
    gid = {g: k for k, g in enumerate(itertools.product(range(3), repeat=3))}
    s45 = sq["A2"][i4] + sq["A2"][i5]
    rows = []
    for i, j in itertools.product(rep, rep):
        for k in range(n6):
            ok = aa[gid[cl["E6"][i], cl["E6"][j], cl["E6"][k]]]
            if not ok.any():
                continue
            x = 3 * (sq["E6"][i] + sq["E6"][j] + sq["E6"][k] + s45)
            q = np.flatnonzero(ok & (np.abs(x - np.round(x)) < 1e-6))
            rows.append(np.c_[np.full((len(q), 3), (i, j, k)), i4[q], i5[q]])
    rows = np.vstack(rows).astype(np.int64)
    print("level-matched, two E6 reduced:", len(rows), flush=True)
    base = np.array([n6 * n6 * n2 * n2, n6 * n2 * n2, n2 * n2, n2, 1])
    best = None
    gr = group(L)
    print("automorphisms", len(gr), "translations", len(L.star), flush=True)
    for p, s in gr:
        x = np.stack([rows[:, p[c]] if s[c] == 1 else mv[t][1][rows[:, p[c]]] for c, t in enumerate(L.types)], 1)
        for w, _ in L.star:
            c = sum(mv[t][0][w[i]][x[:, i]] * base[i] for i, t in enumerate(L.types))
            best = c if best is None else np.minimum(best, c)
    u = np.unique(best)
    out = np.stack([u // b % m for b, m in zip(base, (n6, n6, n6, n2, n2), strict=True)], 1)
    print("inequivalent:", len(out), flush=True)
    return out


def zeros(t, i):
    """Simple factors (as (type, rank)) of the zero nodes of the affine diagram: only their names."""
    from nosusy_z3_class import algebra
    r = comp(t)[0]
    x = r @ comp(t)[4][i][1]
    return [n for n, _ in algebra(r[np.abs(x - np.round(x)) < 1e-6])]


if __name__ == "__main__":
    L = Left("E6E6E6A2A2")
    t0 = time.time()
    m = enumerate_(L)
    nm = {t: [zeros(t, i) for i in range(len(comp(t)[4]))] for t in ("E6", "A2")}
    rk = {"E6": 6, "A2": 2}
    keep = []
    for v in m:
        a = sum((nm[t][i] for t, i in zip(L.types, v, strict=True)), [])
        ab = 22 - sum(int(x[1:]) for x in a)
        if "A2" in a and "A1" in a and ab:
            keep.append(v)
    print("with SU(3) x SU(2) x U(1):", len(keep), round(time.time() - t0), "s")
    assert klass("E6", comp("E6")[4][0][1]) == 0
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w") as f:
            json.dump({"all": m.tolist(), "sm": np.array(keep).tolist()}, f)
