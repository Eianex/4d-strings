# ruff: noqa: E501, E731, E741
r"""Split models (colour and weak in different E8), step 2: cubic top possible for some hypercharge, one representative of each spectrum, input for order6hyper_tree.cpp (task order6-hyper).
order6_close.T (the colour and weak roots shared by all the programmes) is rewritten in place for every model.
Run: python FILE SPLIT.pkl OUT.pkl OUT.txt
"""

import pickle
import sys
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_full as f
import order6_hyper as h6
import order6_z3z3 as z
import order6hyper_tree as tree
import wminus_flags as W
from origin8_twist import SIMPLE

T = K.T
h6.T = T                                                               # forms() keeps its own copy
f.embed = lambda: (*T, None)                                          # flat() pads and cuts to 16


def model(t, u, c, r):
    """(P1, P2, A) in E8 x E8 for the triples of labels t, u; sets the colour roots c (first E8) and the weak root r (second E8)."""
    T[:] = 0
    T[:2, :8] = c
    T[2, 8:] = np.reshape(r, 8)
    return [np.r_[W.ALL[x] @ SIMPLE, W.ALL[y] @ SIMPLE] for x, y in zip(t, u, strict=True)]


def signature(w, I, S):
    d = np.rint(w @ T.T / 6).astype(int)
    m = I[:, 2] * I[:, 6]
    s = np.sign((((d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1)) * m).sum())
    w, d = w * s, d * s
    t = (w * m[:, None]).sum(0) / 6
    M = (w * m[:, None]).T @ w / 36
    ev = np.round(np.linalg.eigvalsh(M), 4) + 0.0
    p1 = np.isin(I[:, 0], (1, 2))
    q = np.c_[d, p1, np.rint(w @ t * 4), np.rint(np.einsum("ij,ij->i", w @ M, w) * 10), m].astype(int)
    return hash((ev.tobytes(), q[np.lexsort(q.T)].tobytes(), len(f.gauge_roots(S))))


if __name__ == "__main__":
    if sys.argv[1] == "forms":                                        # forms OUT.pkl OUT.txt: only the tree input again for the stored representatives
        with open(sys.argv[2], "rb") as fh:
            reps = pickle.load(fh)
        with open(sys.argv[3], "w") as out:
            for n, (t, u, c, r, a, b) in enumerate(reps):
                P = model(t, u, c, r)
                w, I = z.chiral(*P, a, b)
                out.write(tree.block(n, w, I, [2 * p for p in P]) + "\n")
        sys.exit()
    with open(sys.argv[1], "rb") as fh:
        L = pickle.load(fh)
    with open(sys.argv[1] + ".tables", "rb") as fh:
        tr = pickle.load(fh)[0]
    t0, C, seen, reps = time.time(), Counter(), set(), []
    with open(sys.argv[3], "w") as out:
        for k, (l, m, a, b) in enumerate(L):
            for i, c in l:
                for j, r in m:
                    P = model(tr[i], tr[j], c, r)
                    w, I = z.chiral(*P, a, b)
                    S = [2 * p for p in P]
                    C["models"] += 1
                    h = signature(w, I, S)
                    if h in seen:
                        continue
                    seen.add(h)
                    C["spectra"] += 1
                    s = tree.block(len(reps), w, I, S)
                    if s is None:
                        C["no U1"] += 1
                    elif s.split("\n", 1)[0].split()[3] == "0":
                        C["no top"] += 1
                    else:
                        C["top"] += 1
                        reps.append((tr[i], tr[j], c, r, a, b))
                        out.write(s + "\n")
            if k % 5000 == 0:
                print(k, dict(C), round(time.time() - t0), flush=True)
    print(dict(C), round(time.time() - t0))
    with open(sys.argv[2], "wb") as fh:
        pickle.dump(reps, fh)
