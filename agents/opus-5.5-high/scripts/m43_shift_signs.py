# ruff: noqa: E501, E741
r"""Sixth argument of one_heavy_child.cpp for M43: the classes that keep one hidden factor whole, and the class of -l  (task m43-shift, step 2)

Run: python FILE PARENT.json INDEX TABLE.json OUT.txt FACTOR   (FACTOR: name in M.al whose roots stay whole, e.g. D4; none: all classes)
"""
import json
import sys

import numpy as np
from one_heavy_shifts import E, code, orbits
from sixth_lattices_tests import model


def negative(t, i, L):
    """Index of the class of -l for every l of L: reflections that keep V, found by closing the orbit of -l."""
    R, V = E.comp(t)[0], E.comp(t)[4][i][1]
    q = R @ V if len(R) else np.zeros(0)
    G = R[np.abs(q - np.round(q)) < 1e-6] if len(R) else []
    key = lambda x: tuple(code(t, x[None], 3)[0].tolist())              # noqa: E731
    at = {key(x): j for j, x in enumerate(L)}
    out = []
    for x in L:
        todo, seen = [-x], {key(-x)}
        for y in todo:
            if key(y) in at:
                out.append(at[key(y)])
                break
            for a in G:
                z = y - (y @ a) * a
                if key(z) not in seen:
                    seen.add(key(z))
                    todo.append(z)
        else:
            raise ValueError("no class for -l")
    return out


if __name__ == "__main__":
    o = json.load(open(sys.argv[1]))[int(sys.argv[2])]
    M = model(o["tag"], o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    L, ids = M.L, json.load(open(sys.argv[3]))["ids"]
    H = [x for n, x in M.al if n == sys.argv[5]]
    with open(sys.argv[4], "w") as f:
        for c, t in enumerate(L.types):
            s = slice(L.off[c], L.off[c + 1])
            ks = tuple(tuple(r[s].tolist()) for r in np.vstack([M.c, M.w]) if np.abs(r[s]).max() > 1e-6)
            X = [np.array(x) for x, _ in orbits(t, o["V"][c], 0, 3, ks)]
            flat = np.array(ids[c])                                     # variants included; the first one of every class is the representative
            assert all(any(np.abs(x - y).max() < 1e-6 for y in flat) for x in X)
            n = negative(t, o["V"][c], X)
            whole = [all(np.abs((h[:, s] @ x) / 3 - np.round(h[:, s] @ x / 3)).max() < 1e-6 for h in H) for x in X]
            print(*[k if w else -1 for k, w in zip(n, whole, strict=True)], file=f)
            print(t, len(X), "kept", sum(whole), "own negative", sum(k == j for j, k in enumerate(n)))
