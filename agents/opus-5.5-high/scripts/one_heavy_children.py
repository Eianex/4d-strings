# ruff: noqa: E501, E741
r"""Table for one_heavy_child.cpp and reader of its output  (task one-heavy-lowky, step 2)

table: one parent (tag, V, colour, weak); every class l of L / 3 L up to the reflections that keep V, with colour and weak kept.  Only glue words of order 1 or 3 are needed: a word of order prime to 3 is in 3 L plus the root lattice.
check: spectrum of random children against one_heavy_shifts.Child (separate code) and anomalies.
Run: python one_heavy_children.py table PARENT.json INDEX OUT.tab   |   check PARENT.json INDEX CHILD.out N
PARENT.json: list of {tag, V, c, w, y, kY}
"""
import json
import sys

import numpy as np
from one_heavy_shifts import Child, E, orbits
from sixth_lattices_tests import model
from sixth_shifts_engine import short
from sixth_susy_engine import RIGHT, ST


def frames(L):
    return [np.linalg.svd(E.comp(t)[1], full_matrices=False)[2] for t in L.types]


def variants(t, V, l):
    """l and l + 3 r with l^2 / 9 changed by 2/3 and 4/3 (mod 2), so that some choice makes d^2 even."""
    out, seen, R = [l], {0}, E.comp(t)[0]
    for r in R if len(R) else ():
        x = l + 3 * r
        k = int(round((x @ x - l @ l) / 6)) % 3
        if k not in seen:
            seen.add(k)
            out.append(x)
    return out


def table(o, path):
    M = model(o["tag"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    L, V, keep = M.L, tuple(o["V"]), np.vstack([M.c, M.w])
    F, v = frames(L), E.vec(L, V)
    ids = []
    f3 = lambda w: all(any(np.abs(3 * x - np.round(3 * x)).max() < 1e-6 for x in [np.linalg.lstsq(E.comp(t)[1].T, E.lattice(t, g)[0], rcond=None)[0]]) for t, g in zip(L.types, w, strict=True))   # noqa: E731
    words = [w for w in sorted(L.words) if f3(w)]
    with open(path, "w") as f:
        rows = [(a, c, ph) for a in range(6) for c, k, r, b, e, ph in RIGHT[a] if abs(e) < 1e-6 and not b and r[0] > 0 and not (a == 0 and (r + np.array([-.5, .5, .5, .5]))[1:].sum() > 2.9)]
        print(ST.x @ ST.x + ST.s @ ST.s, len(rows), file=f)
        for x in rows:
            print(*x, file=f)
        print(len(L.types), v @ v, *[len(x) for x in F], file=f)
        U = np.zeros((sum(len(x) for x in F), L.off[-1]))
        k = 0
        for i, x in enumerate(F):
            U[k:k + len(x), L.off[i]:L.off[i + 1]] = x
            k += len(x)
        for x in keep:
            print(*(U @ x).tolist(), file=f)
        print(0, file=f)
        for i, t in enumerate(L.types):
            s = slice(L.off[i], L.off[i + 1])
            ks = tuple(tuple(r[s].tolist()) for r in keep if np.abs(r[s]).max() > 1e-6)
            G = 1 + max(w[i] for w, _ in L.star)
            reps = [(g, x) for g in sorted({w[i] for w in words}) for x, _ in orbits(t, V[i], g, 3, ks)]
            print(len(reps), G, file=f)
            ids.append([])
            R = E.comp(t)[0]
            for g, l in reps:
                X = variants(t, V[i], l)
                print(g, len(X), file=f)
                for x in X:
                    d = x / 3
                    u = next((e * r for r in R for e in (1,) if round(r @ x) % 3 == 1), None) if len(R) else None
                    print(len(ids[i]), d @ d, v[s] @ d, int(u is not None), 0 if u is None else v[s] @ u, file=f)
                    ids[i].append(x.tolist())
                    for b in range(3):
                        for a in range(6):
                            q = a * v[s] + b * d
                            q0 = short(t, q) if t[0] != "J" else nearest(t, q)
                            for h in range(G):
                                p = E.lattice(t, h) + q0
                                n = (p * p).sum(1)
                                j = np.argsort(n, kind="stable")
                                j = j[n[j] < 2 + 1e-6]
                                p, n = p[j], n[j]
                                print(len(p), file=f)
                                y = p @ F[i].T
                                fl = np.ones(len(p), int)
                                if np.abs(M.c[:, s]).max() > 1e-6:
                                    c = np.round(p @ M.c[:, s].T).astype(int)
                                    fl &= ((c == (1, 0)).all(1) | (c == (0, 1)).all(1)).astype(int)
                                if np.abs(M.w[0, s]).max() > 1e-6:
                                    fl &= (np.round(p @ M.w[0, s]).astype(int) == 1).astype(int)
                                for z in range(len(p)):
                                    print(*y[z].tolist(), n[z], p[z] @ v[s], p[z] @ d, fl[z], file=f)
        print(len(L.star), file=f)
        for w, j in L.star:
            print(*w, j, file=f)
        print(len(words), file=f)
        for w in words:
            print(*w, file=f)
    json.dump({"ids": ids, "U": U.tolist()}, open(path + ".json", "w"))
    print(o["V"], "representatives", [len(x) for x in ids], "words", len(words))


def nearest(t, q):
    s = E.comp(t)[1]
    q = q - np.round(np.linalg.pinv(s).T @ q) @ s
    x = E.lattice(t, 0) + q
    return x[(x * x).sum(1).argmin()]


def read(path, meta):
    """Rows of the C++ output with l and Y in the coordinates of the lattice."""
    U = np.array(meta["U"])
    for line in open(path):
        f = [x.split() for x in line.split("|")]
        if len(f) < 5 or len(f[4]) != len(U):
            continue
        yield {"l": np.concatenate([meta["ids"][i][int(j)] for i, j in enumerate(f[0])]), "k": int(f[1][0]), "kY": float(f[2][0]), "free": int(f[2][1]) % 10, "chirals": int(f[3][0]), "Y": np.array(f[4], float) @ U}


if __name__ == "__main__":
    o = json.load(open(sys.argv[2]))[int(sys.argv[3])]
    if sys.argv[1] == "table":
        table(o, sys.argv[4])
        sys.exit()
    from low_ky2_best import anomaly
    from sixth_shifts_scan import SModel
    M = model(o["tag"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    rows = list(read(sys.argv[4], json.load(open(sys.argv[5]))))
    for i in np.random.default_rng(1).choice(len(rows), min(len(rows), int(sys.argv[6])), replace=False):
        r = rows[i]
        S = Child(M.L, tuple(o["V"]), r["l"] / 3, 3, r["k"])
        m = SModel(S)
        print(i, r["k"], "chirals", len(m.ch), r["chirals"], "anomaly", anomaly(m), "Y on roots", float(np.abs(m.g @ r["Y"]).max()))
