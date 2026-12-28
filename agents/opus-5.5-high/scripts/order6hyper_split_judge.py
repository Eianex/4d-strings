# ruff: noqa: E501, E731, E741
r"""Split models (colour and weak in different E8), step 3: every hypercharge (tree; and whole charges at k_Y = 17/3 also inside hidden non-abelian groups), then the judge of order6hyper_judge.py (task order6-hyper).
Run: python FILE REPS.pkl ANSWER.txt OUT.pkl [lattice | tree [STEP]]     only one of the two sources; only one model of every STEP (sample)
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
TOP = 4


def pick(P):
    """lambda = (l1, l2), both different from zero, norm 4 (or up to 6 with TOP = 6), lambda.P = 0 mod 3."""
    out = []
    l1 = {n: E[n][(np.rint(E[n] @ T[:2, :8].T) == [-1, 0]).all(1)] for n in (2, 4)}
    l2 = {n: E[n][np.rint(E[n] @ T[2, 8:]) == 1] for n in (2, 4)}
    A = np.array(P).T
    for a, b in ((2, 2), (2, 4), (4, 2))[:1 if TOP == 4 else 3]:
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
    only = sys.argv[4] if len(sys.argv) > 4 else ""
    step, seen = int(sys.argv[5]) if len(sys.argv) > 5 else 1, 0
    for n, (t, u, c, r, a, b) in enumerate(reps):
        if n % step:
            continue
        if only == "tree" and not ans.get(n):
            continue
        P = model(t, u, c, r)
        S = [2 * p for p in P]
        w, I = z.chiral(*P, a, b)
        F, sg = lat.fields(w, I[:, 2] * I[:, 6])
        Ys = []
        if only != "tree":
            L = lat.dominant(pick(P), S)
            y, L = lat.exact(F, L)
            Ys = [("lattice", y[j]) for j in lat.order(y, w, sg)]
        if ans.get(n) and only != "lattice":
            B = tree.basis(S)
            h.BASIS = B
            assert h.forms(w, I)[1] == sg
            C["tree hypercharges not judged (more than 100 in one model)"] += max(0, len(ans[n]) - 100)
            for s in ans[n][:100]:
                yq, _ = HA.least(B, [tuple(x) for x in s.reshape(-1, len(B) + 1).tolist()])
                Ys.append(("tree", np.array([float(v) for v in yq])))
        done = set()
        for src, Y in Ys:
            q = np.sort(np.abs(np.rint(w @ Y * 60).astype(int))).tobytes() if src == "tree" else np.rint(w @ Y * 60).astype(int).tobytes()
            if q in done:
                continue
            done.add(q)
            ky = Fr(2 * float(Y @ Y)).limit_denominator(1000)
            r2 = J.judge(P, a, b, Y, 10_000_000)
            C[src, str(ky), r2[0]] += 1
            out.append((n, (t, u, c, r, a, b), src, ky, Y, r2))
            if r2[0].startswith(("LIVE", "passes", "vacuum", "class: size")):
                print(n, src, ky, r2, flush=True)
        seen += 1
        if seen % 25 == 0:
            print(n, "of", len(reps), "models", seen, len(out), {str(q): v for q, v in C.items()}, round(time.time() - t0), flush=True)
            with open(sys.argv[3], "wb") as fh:
                pickle.dump(out, fh)
    print("done", seen, len(out), round(time.time() - t0))
    for q, v in sorted(C.items(), key=str):
        print(v, q)
    with open(sys.argv[3], "wb") as fh:
        pickle.dump(out, fh)
