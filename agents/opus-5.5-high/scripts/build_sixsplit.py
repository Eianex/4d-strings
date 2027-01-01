# ruff: noqa: E501, E731, E741, N803, N806
"""build-sixsplit: our forces inside SU(6) x SU(2) of one E6 block, hypercharge Y' = diag(1/6, 1/6, 1/6, 0, 0, -1/2) + T3 (report build-sixsplit.md)
Strings of build_freeweak.py with the exact masses of build_exact24.py (env FW = folder with exact_0_1.pkl and exact24_NUM.txt).

read NUM I,J,..   : Y' in each block SU(6) x SU(2): net families, charges, what carries half charges, what the group I,J,.. leaves
fields NUM W      : scalars under SU(6) x SU(2) of block W: hand, box, exact mass^2; the entries that break it to our forces
"""
import collections
import sys

import build_exact24 as X
import numpy as np
from scipy.optimize import linprog
from scipy.sparse.csgraph import connected_components

T, C = X.T, collections.Counter


def frame(s, w):
    """(e, r, R6, R2): e[i] - e[j] the roots of the SU(6) of block w, e traceless; r the root of its SU(2)"""
    R6 = next(r for n, r, b in s.raw if b == w and n == "A5")
    R2 = next(r for n, r, b in s.raw if b == w and n == "A1")
    S = list(R6)                                                          # the program gives simple roots
    assert len(S) == 5
    ch = [next(p for p in S if sum(abs(p @ q) > 1e-6 for q in S) == 2)]
    while len(ch) < 5:
        ch.append(next(p for p in S if abs(p @ ch[-1] + 1) < 1e-6 and not any(p is q for q in ch)))
    e = -np.cumsum([np.zeros(33), *ch], 0)
    return e - e.mean(0), R2[0], R6, R2


def ours(s, w):
    """a, b, c, Y' with colour on 1, 2, 3 and the weak force on 4, 5; the last index is joined to T3 = + 1/2"""
    e, r, R6, R2 = frame(s, w)
    f = s.out["f"][0]
    n = C(np.round(f @ e[0] * 6).astype(int).tolist())
    k = np.round(f @ np.array([e[0] - e[1], e[1] - e[2], e[3] - e[4]]).T).astype(int)
    q = int((k == (1, 0, 1)).all(1).sum() - (k == (0, 1, 1)).all(1).sum())
    y = np.array([1, 1, 1, 0, 0, -3]) / 6 @ e + r / 2
    return e, r, e[0] - e[1], e[1] - e[2], e[3] - e[4], y, q, R6, R2, n


def net(f, a, b, c, y, sg=1):
    k = np.round(f @ np.array([a, b, c]).T).astype(int)
    top, n = (k >= 0).all(1), C()
    for (i, j, l), h in zip(k[top].tolist(), f[top] @ y * sg, strict=True):
        h = round(float(h), 3) + 0.
        if sg < 0:
            i, j = j, i
        if i < j or (i == j and h < 0):
            n[j, i, l, -h + 0.] -= 1
        else:
            n[i, j, l, h] += 1
    return {k_: v for k_, v in sorted(n.items()) if v and not (k_[0] == k_[1] and k_[3] == 0)}


def read(num, group=""):
    s, Q, m, e_, _, _ = X.load(num)
    on = Q.p[[int(x) for x in group.split(",")]] if group else np.zeros((0, 33))
    f, sc = s.out["f"], s.out["s"]
    for w in (1, 2, 3):
        if not any(n == "A5" and b == w for n, _, b in s.raw):
            continue
        e, r, a, b, c, y, q, R6, R2, _ = ours(s, w)
        sg = 1 if q > 0 else -1
        print(f"STRING {num} block {w} net (3,2) {q} | k_Y {2 * y @ y:.4f} | Y'.trace {float(y @ f[0].sum(0)):.4f} | group on, charges under Y', largest {np.abs(on @ y).max() if len(on) else 0:.4f}, under SU(6) x SU(2) {np.abs(on @ np.vstack([R6, R2]).T).max() if len(on) else 0:.4f}")
        print("  net content (colour, 2 T3, Y'):", net(f[0], a, b, c, y, sg))
        H = np.vstack([x for _, x, _ in s.raw])
        for nm, (p, lab, sec) in (("fermions", f), ("scalars", sc)):
            el, tri = p @ y + p @ c / 2, p @ (a + 2 * b) / 3
            ok = max((np.abs(x - np.round(x)) < 1e-4 for x in (el + tri, el - tri)), key=lambda x: x.sum())
            L = C()
            for u, x in X.multiplets(p, np.c_[np.round(12 * lab).astype(int), sec[:, :1]], H):
                if not ok[u].all():
                    L[tuple(f"{n}@{b_}:{len({tuple(np.round(72 * p[i] @ np.linalg.pinv(r_) @ r_).astype(int)) for i in u})}" for n, r_, b_ in s.raw if np.abs(p[u] @ r_.T).max() > 1e-6)] += x
            print(f"  {nm} {len(p)} with the usual charges {int(ok.sum())} | largest charge off the grid is a multiple of 1/2: {np.abs(2 * (el + tri) - np.round(2 * (el + tri))).max() < 1e-4 or np.abs(2 * (el - tri) - np.round(2 * (el - tri))).max() < 1e-4} | multiplets off the grid (force@block:dimension): number", dict(L), flush=True)


def fields(num, w="2"):
    s, Q, m, e_, _, _ = X.load(num)
    e, r, a, b, c, y, q, R6, R2, _ = ours(s, int(w))
    _, comp = connected_components(Q.root)
    U = np.vstack([R6, R2])
    P6, P2 = (np.linalg.pinv(x) @ x for x in (R6, R2))
    rows = collections.defaultdict(list)
    for k in range(comp.max() + 1):
        v = np.flatnonzero(comp == k)
        d6, d2 = (len({tuple(x) for x in np.round(72 * Q.p[v] @ P).astype(int)}) for P in (P6, P2))
        if d6 == 1 and d2 == 1:
            continue
        x6 = Q.p[v] @ e.T
        t = "" if d6 == 1 else "" if d6 == 20 else "bar" if x6.max() < (.5 if d6 == 6 else .6) else ""
        other = [f"{n}@{b_}" for n, r_, b_ in s.raw if np.abs(r_ @ U.T).max() < 1e-6 and not any(np.abs(r_[0] - z).max() < 1e-6 for z in U) and np.abs(Q.p[v] @ r_.T).max() > 1e-6]
        sm = v[(np.abs(Q.p[v] @ np.array([a, b, c, y]).T).max(1) < 1e-6) & (np.abs(Q.p[v] @ U.T).max(1) > 1e-6)]
        rows[f"({d6}{t},{d2})", "odd" if Q.hand[v[0]] == 0 else "field" if Q.hand[v[0]] > 0 else "conjugate"].append((round(float(e_[v[0]]), 4), int(Q.sec[v[0]][0]), other, sm.tolist()))
    print("STRING", num, "block", w, "net", q)
    for k, x in sorted(rows.items()):
        print("  ", *k, len(x), "| (exact mass^2, box, other forces, neutral entries):", sorted(x, key=str))


def cancel(num, w="2"):
    """D = 0 of the block by linear programming over every neutral entry, for the two places of the weak force (inside SU(6), or the SU(2) outside)"""
    s, Q, m, e_, _, _ = X.load(num)
    e, r, R6, R2 = frame(s, int(w))
    U, f = np.vstack([R6, R2]), np.flatnonzero(Q.hand >= 0)
    p6 = np.linalg.pinv(R6) @ R6
    for name, W in (("weak inside SU(6)", e[3] - e[4]), ("weak outside", r)):
        g = np.array([e[0] - e[1], e[1] - e[2], W])
        v = f[(np.abs(Q.p[f] @ g.T).max(1) < 1e-6) & (np.abs(Q.p[f] @ U.T).max(1) > 1e-6)]
        show = lambda i: (tuple(np.round(Q.p[i] @ e.T * 6).astype(int).tolist()), round(float(Q.p[i] @ r)))
        print("STRING", num, "block", w, "|", name, "| singlet entries (hand, (6 x weight under SU(6), 2 T3)): number", dict(C(("odd" if Q.hand[i] == 0 else "field", show(i)) for i in v)))
        A = np.array([R6 @ p6 @ Q.p[i] for i in v]).T if len(v) else np.zeros((5, 0))
        live = []
        for j, i in enumerate(v):
            if np.abs(A[:, j]).max() > 1e-6 and linprog(np.zeros(len(v)), A_eq=np.vstack([A, np.eye(len(v))[j]]), b_eq=np.r_[np.zeros(len(A)), 1.], bounds=(0, None), method="highs").status == 0:
                live.append(int(i))
        print("   can be on with D = 0 of SU(6) (field, exact mass^2, weight):", [(i, round(float(e_[i]), 4), *show(i)) for i in live], "| rank taken off SU(6):", int(np.linalg.matrix_rank(np.array([p6 @ Q.p[i] for i in live]), 1e-6)) if live else 0)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
