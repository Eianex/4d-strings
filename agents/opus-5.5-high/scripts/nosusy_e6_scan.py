# ruff: noqa: E501, E741
r"""SU(3) x SU(2) x U(1)_Y with three net families, Y inside the U(1) factors, for a list of vectors V  (task nosusy-e6).

For every choice of colour and weak factor: net number of left-handed states by U(1) charge vector q, then all linear functions Y(q) with exactly
3 [(3,2)_1/6 + (3b,1)_-2/3 + (3b,1)_1/3 + (1,2)_-1/2 + (1,1)_1].  Complete search: a class of charges with net number either sits at the target value or cancels against another class.
Afterwards: electric charges of every massless state (fermions, scalars) without colour.
Run: python FILE LATTICE LIST.json OUT.json
"""
import json
import sys
import time

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_z3_class import algebra

GOAL = {"Q": {1 / 6: 3}, "T": {-2 / 3: 3, 1 / 3: 3}, "L": {-1 / 2: 3}, "E": {1.: 3}}      # T: (3b, 1)


def basis(al, L):
    """Orthonormal basis of the U(1)s."""
    n = L.off[-1]
    J = np.zeros((n // 3, n))
    for k in range(n // 3):
        J[k, 3 * k:3 * k + 3] = 1
    s = np.vstack([J, *[t for _, t in al]])
    _, d, vt = np.linalg.svd(s)
    return vt[(d > 1e-8).sum():]


def species(p, c, w, B):
    """{species: [(q, net)]} with q the U(1) charges; highest weights of SU(3) x SU(2) only."""
    a, b = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
    q = p @ B.T
    out = {}
    pick = {"Q": ((1, 0), (0, 1), 1), "T": ((0, 1), (1, 0), 0), "L": ((0, 0), (0, 0), 1), "E": ((0, 0), (0, 0), 0)}
    for k, (x, y, z) in pick.items():
        if k in "QT":
            i, j = (a == x).all(1) & (b == z), (a == y).all(1) & (b == z)
            v = np.vstack([q[i], -q[j]])
            n = np.r_[np.ones(i.sum()), -np.ones(j.sum())]
        else:
            i = (a == 0).all(1) & (b == z)
            v, n = q[i], np.ones(i.sum())
            if len(v):                                                  # q and -q are the same species: orient
                f = np.round(v @ np.random.default_rng(2).normal(size=v.shape[1]), 5)
                g = np.where(f < 0, -1, 1)
                v, n = v * g[:, None], n * g * (f != 0)
        if not len(v):
            out[k] = []
            continue
        key = np.round(v @ np.random.default_rng(5).normal(size=v.shape[1]), 4) + 0.
        _, i, inv = np.unique(key, return_index=True, return_inverse=True)
        m = np.zeros(len(i))
        np.add.at(m, inv, n)
        out[k] = [(v[i[t]], int(m[t])) for t in range(len(i)) if m[t]]
    return out


def solve(sp, n, t, order="QTLE", cap=6000, kmax=None):
    """kmax: only 2 Y^2 <= kmax (y is always the shortest point of its space, so the cut loses nothing).  All affine spaces of Y: list of (particular solution, free directions).  t = sum of the charges of all the fermions: Y.t = 0 for three exact families (Green-Schwarz relation)."""
    data = {k: (np.array([v for v, _ in sp[k]]).reshape(-1, n), np.array([m for _, m in sp[k]], int)) for k in order}
    out, seen, count = [], set(), [0]

    def values(k, y, F):
        v, m = data[k]
        return v @ y, v @ F.T, m

    def classes(k, y, F):
        """Merge charges with the same function; conjugates included for L and E."""
        c, f, m = values(k, y, F)
        cl = {}
        for a, b, x in zip(c, f, m, strict=True):
            if k in "LE":
                t = np.r_[b, a]
                i = np.flatnonzero(np.abs(t) > 1e-5)
                if not len(i):
                    continue
                if t[i[0]] < 0:
                    a, b, x = -a, -b, -x
            key = (*np.round(b, 4) + 0., round(a, 4) + 0.)
            e = cl.setdefault(key, [a, b, 0])
            e[2] += x
        return [e for e in cl.values() if e[2]]

    def rec(y, F):
        if kmax and 2 * y @ y > kmax + 1e-6:
            return
        count[0] += 1
        if count[0] > cap:
            return
        key = tuple(np.round(np.r_[y, (F.T @ F).ravel()], 4) + 0.)
        if key in seen:
            return
        seen.add(key)
        best = None
        for k in order:
            cl = classes(k, y, F)
            fixed, exact = {}, {}
            mov = []
            for a, b, x in cl:
                if np.abs(b).max(initial=0) < 1e-5:
                    a, x = (-a, -x) if k in "LE" and a < 0 else (a, x)
                    h = round(a, 3) + 0.
                    fixed[h], exact[h] = fixed.get(h, 0) + x, a
                else:
                    mov.append((a, b, x))
            goal = {round(abs(a) if k in "LE" else a, 3): (-x if k in "LE" and a < 0 else x) for a, x in GOAL[k].items()}
            exact.update({round(abs(a) if k in "LE" else a, 3): abs(a) if k in "LE" else a for a in GOAL[k]})
            miss = {a: fixed.get(a, 0) - goal.get(a, 0) for a in {*fixed, *goal}}
            miss = {a: x for a, x in miss.items() if x}
            if not mov:
                if miss:
                    return
                continue
            opt = []
            # first a missing value that has to be supplied, then a moving class that has to go somewhere
            if miss:
                a0, x0 = min(miss.items())
                a0 = exact[a0]
                opt = [(b, a, s * a0) for a, b, x in mov for s in ((1, -1) if k in "LE" else (1,)) if s * x * x0 < 0]
            else:
                a1, b1, x1 = mov[0]
                for a, b, _ in mov[1:]:
                    for s in (1, -1) if k in "LE" else (1,):
                        opt.append((b1 - s * b, a1 - s * a, 0.))
                for t in {*fixed, *goal}:
                    for s in (1, -1) if k in "LE" else (1,):
                        opt.append((b1, a1, s * exact[t]))
                if k in "LE":
                    opt.append((b1, a1, 0.))
            if best is None or len(opt) < len(best):
                best = opt
            if k == "L" or not best:                                    # the singlets come last: many classes
                break
        if best is None:
            out.append((y, F))
            return
        for b, a, val in best:
            # condition a + b.t = val with Y = y + t F
            g = np.linalg.norm(b)
            if g < 1e-6:
                if abs(a - val) < 1e-5:
                    pass
                continue
            y2 = y + ((val - a) / g**2) * (b @ F)
            _, _, vt = np.linalg.svd(b[None])
            rec(y2, vt[1:] @ F)

    F = np.eye(n)
    if np.linalg.norm(t) > 1e-5:
        F = np.linalg.svd(t[None])[2][1:]
    rec(np.zeros(n), F)
    return out, count[0] > cap


def orient(p, c, w):
    """Orientation of colour with positive net (3,2)."""
    a, b = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
    n = int(((a == (1, 0)).all(1) & (b == 1)).sum() - ((a == (0, 1)).all(1) & (b == 1)).sum())
    return (c, n) if n >= 0 else (c[::-1], -n)


def fractional(p, c, w, Y):
    """Number of states whose electric charge does not fit their colour (integer for colour singlets), and the distance."""
    tri = p @ (c[0] + 2 * c[1]) / 3                                     # 3: 1/3, 3b: 2/3 mod 1
    Q = p @ w[0] / 2 + p @ Y
    x = Q - 2 * tri                                                     # 3 has Q = 2/3 mod 1
    return np.abs(x - np.round(x)) > 1e-3


def study(L, v):
    s = states(L, v)
    al = algebra(s["gauge"])
    B = basis(al, L)
    p = s["fermion"][1]
    out = {"V": [int(i) for i in v], "algebra": [n for n, _ in al], "u1": len(B), "tachyons": s["tachyon"], "fermions": len(p), "scalars": len(s["scalar"][1]) // 2, "sm": []}
    for i, (a, c) in enumerate(al):
        if a != "A2":
            continue
        for j, (b, w) in enumerate(al):
            if b != "A1":
                continue
            c2, n = orient(p, c, w)
            r = {"c": i, "w": j, "nQ": n}
            if n == 3 and len(B):
                sp = species(p, c2, w, B)
                r["T"], r["Lkinds"] = sum(m for _, m in sp["T"]), {k: len(x) for k, x in sp.items()}
                t = p.sum(0) @ B.T
                r["stage"] = [len(solve(sp, len(B), t, o)[0]) for o in ("Q", "QT", "QTL")]
                sol, cut = solve(sp, len(B), t) if r["stage"][2] else ([], False)
                r["cut"] = cut
                r["sol"] = [{"Y": (y @ B).round(6).tolist(), "free": (F @ B).round(6).tolist(), "kY": round(float(2 * y @ y), 4)} for y, F in sol]
                for q in r["sol"]:
                    if not q["free"]:
                        Y = np.array(q["Y"])
                        q["fracF"] = int(fractional(p, c2, w, Y).sum())
                        q["fracS"] = int(fractional(s["scalar"][1], c2, w, Y).sum())
            out["sm"].append(r)
    return out


if __name__ == "__main__":
    L = Left(sys.argv[1])
    todo = json.loads(open(sys.argv[2]).read())["sm"]
    out, t0 = [], time.time()
    for i, v in enumerate(todo):
        out.append(study(L, v))
        if i % 500 == 0:
            z = [r for o in out for r in o["sm"]]
            print(i, round(time.time() - t0), "s; index 3:", sum(r["nQ"] == 3 for r in z), "with Y:", sum(bool(r.get("sol")) for r in z), "cut", sum(bool(r.get("cut")) for r in z), flush=True)
    with open(sys.argv[3], "w") as f:
        json.dump(out, f)
