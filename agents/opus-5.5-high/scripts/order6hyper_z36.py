# ruff: noqa: E501, E731, E741
r"""Z3 x Z6 without line: every hypercharge of the 2573 models with the families at the points and a cubic top (task order6-hyper).
write OUT.txt           input of order6hyper_tree.cpp
judge ANSWER.txt OUT.pkl   whole charges at k_Y = 17/3, 29/3 and 41/3 from the lattice, the rest from the tree; then D = 0 and the class test with the half turn of plane 2 or 3
"""

import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import order6_close as K
import order6_full as f
import order6_hyper as h
import order6_more as M
import order6hyper_class as solver
import order6hyper_lattice as lat
import order6hyper_tree as tree
import wminus_hyper_all as HA
from order6_z36_end import prep

T = K.T
SK = np.array([(0, 0)] + [s[0] for s in M.SECT["z3z6"]])


def allowed(J):
    k, e = SK[J[:, 0]].sum(0), J[:, 3:6].sum(0) - 6
    return k[0] % 3 == 0 and k[1] % 6 == 0 and e[0] % 18 == 0 and e[1] % 36 == 0 and e[2] % 36 == 0


def models():
    eps = f.embed()[3]
    vecs = [(M.lift(c[:, 0], 6) @ eps, M.lift(c[:, 1], 3) / 2 @ eps) for c in M.visible(6, 3, [])]
    hid = M.hidden()
    with open("/tmp/order6/z36top.pkl", "rb") as fh:
        for i, x, t in pickle.load(fh):
            yield np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]], t


def spectrum(P, A, t, plane):
    m = (round(P @ A) - 1) // 3
    return M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t, pl=plane)


def top(w, I, Y, sg):
    d, y = np.rint(w @ T.T / 6).astype(int) * sg, np.rint(w @ Y).astype(int) * sg
    hw = {}
    for i in np.nonzero((d[:, :2] == 0).all(1) & (np.abs(d[:, 2]) == 1) & (y == 3))[0]:
        hw.setdefault(tuple(np.rint(2 * w[i]).astype(int).tolist()), []).append(i)
    for i in np.nonzero((d == [1, 0, 1]).all(1) & (y == 1))[0]:
        for j in np.nonzero((d == [-1, 0, 0]).all(1) & (y == -4))[0]:
            if any(allowed(I[[i, j, g]]) for g in hw.get(tuple(np.rint(-2 * (w[i] + w[j])).astype(int).tolist()), ())):
                return True
    return False


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "write":
        with open(sys.argv[2], "w") as fh:
            for n, (P, A, t) in enumerate(models()):
                w, I, _ = spectrum(P, A, t, 1)
                s = tree.block(n, w, I, [P, 2 * A], allowed)
                if s:
                    fh.write(s + "\n")
        print(n + 1, round(time.time() - t0))
        sys.exit()
    ans, C, out = {}, Counter(), []
    with open(sys.argv[2]) as fh:
        for line in fh:
            n, _, c, k = map(int, line.split())
            C["tree complete" if c else "tree cut"] += 1
            ans[n] = [np.array(list(map(int, fh.readline().split()))[1:]) for _ in range(k)]
    tab = lat.Table(8)
    for n, (P, A, t) in enumerate(models()):
        S = [P, 2 * A]
        w, I, _ = spectrum(P, A, t, 1)
        F, sg = lat.fields(w, I[:, 6])
        y, L = lat.exact(F, lat.dominant(tab.pick([P, 2 * A], 6), S))
        Ys = [("lattice", y[j]) for j in lat.order(y, w, sg)]
        if ans.get(n):
            B = tree.basis(S)
            h.BASIS = B
            assert h.forms(w, I)[1] == sg
            for s in ans[n]:
                yq, _ = HA.least(B, [tuple(r) for r in s.reshape(-1, len(B) + 1).tolist()])
                Ys.append(("tree", np.array([float(v) for v in yq])))
        done = set()
        for src, Y in Ys:
            q = np.rint(w @ Y * 60).astype(int).tobytes()
            if q in done:
                continue
            done.add(q)
            ky = str(Fr(2 * float(Y @ Y)).limit_denominator(1000))
            if not top(w, I, Y, sg):
                C[src, ky, "no cubic top"] += 1
                continue
            _, fi, un, rk = f.flat(w, I, S, Y)
            ex = len(K.extra(un, Y))
            if not fi or ex:
                C[src, ky, "D = 0 fails"] += 1
                continue
            for pl in (1, 2):
                w2, I2, c2 = spectrum(P, A, t, pl)
                v = w2 @ Y
                den = next(d for d in range(1, 2000) if np.abs(v * d - np.rint(v * d)).max() < 1e-7)
                so, st = solver.solve(*prep(w2 * sg, I2, c2, S, Y * den, den), work=30_000_000)
                r = "class: size" if so == "work" else "class: " + str(st[-1][0]) if not so else "PASSES"
                C[src, ky, r] += 1
                if so:
                    print(n, t, src, ky, pl, r, None if so == "work" else K.exact_vacua(so, w2 * sg, I2, S, Y), [str(Fr(float(z)).limit_denominator(100)) for z in Y], flush=True)
                    out.append((n, t, src, ky, pl, r, Y))
        if n % 200 == 0:
            print(n, {str(k): v for k, v in C.items()}, round(time.time() - t0), flush=True)
    for k, v in sorted(C.items(), key=str):
        print(v, k)
    with open(sys.argv[3], "wb") as fh:
        pickle.dump(out, fh)
