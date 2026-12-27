# ruff: noqa: E501, E731, E741
r"""Split models (colour and weak in different E8), step 3: every hypercharge (tree; and whole charges at k_Y = 17/3 and 29/3 also inside hidden non-abelian groups), then the judge of order6hyper_judge.py (task order6-hyper).
Run: python FILE REPS.pkl ANSWER.txt OUT.pkl
"""

import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import order6_hyper as h
import order6_z3z3 as z
import order6hyper_judge as J
import order6hyper_lattice as lat
import order6hyper_tree as tree
import wminus_hyper_all as HA
from order6hyper_split_top import T, model

E = lat.lattice(4)


def pick(P):
    """lambda = (l1, l2), both different from zero, norm 4 or 6, lambda.P = 0 mod 3."""
    out = []
    l1 = {n: E[n][(np.rint(E[n] @ T[:2, :8].T) == [-1, 0]).all(1)] for n in (2, 4)}
    l2 = {n: E[n][np.rint(E[n] @ T[2, 8:]) == 1] for n in (2, 4)}
    A = np.array(P).T
    for a, b in ((2, 2), (2, 4), (4, 2)):
        r, s = np.rint(l1[a] @ A[:8]).astype(int) % 3 @ [1, 3, 9], (-np.rint(l2[b] @ A[8:]).astype(int)) % 3 @ [1, 3, 9]
        i, j = np.nonzero(r[:, None] == s[None])
        out.append(np.c_[l1[a][i], l2[b][j]])
    return np.concatenate(out)


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as fh:
        reps = pickle.load(fh)
    ans, C, out, t0 = {}, Counter(), [], time.time()
    with open(sys.argv[2]) as fh:
        for line in fh:
            n, _, c, k = map(int, line.split())
            C["tree complete" if c else "tree cut"] += 1
            ans[n] = [np.array(list(map(int, fh.readline().split()))[1:]) for _ in range(k)]
    for n, (t, u, c, r, a, b) in enumerate(reps):
        P = model(t, u, c, r)
        S = [2 * p for p in P]
        w, I = z.chiral(*P, a, b)
        F, sg = lat.fields(w, I[:, 2] * I[:, 6])
        L = lat.dominant(pick(P), S)
        y, L = lat.exact(F, L)
        Ys = [("lattice", y[j]) for j in lat.order(y, w, sg)]
        if ans.get(n):
            B = tree.basis(S)
            h.BASIS = B
            assert h.forms(w, I)[1] == sg
            for s in ans[n]:
                yq, _ = HA.least(B, [tuple(x) for x in s.reshape(-1, len(B) + 1).tolist()])
                Ys.append(("tree", np.array([float(v) for v in yq])))
        done = set()
        for src, Y in Ys:
            q = np.rint(w @ Y * 60).astype(int).tobytes()
            if q in done:
                continue
            done.add(q)
            ky = Fr(2 * float(Y @ Y)).limit_denominator(1000)
            r2 = J.judge(P, a, b, Y, 10_000_000)
            C[src, str(ky), r2[0]] += 1
            out.append((n, (t, u, c, r, a, b), src, ky, Y, r2))
            if r2[0].startswith(("LIVE", "passes", "vacuum", "class: size")):
                print(n, src, ky, r2, flush=True)
        if n % 1000 == 0:
            print(n, "of", len(reps), len(out), {q: v for q, v in C.items() if "LIVE" in q}, round(time.time() - t0), flush=True)
            with open(sys.argv[3], "wb") as fh:
                pickle.dump(out, fh)
    for q, v in sorted(C.items(), key=str):
        print(v, q)
    with open(sys.argv[3], "wb") as fh:
        pickle.dump(out, fh)
