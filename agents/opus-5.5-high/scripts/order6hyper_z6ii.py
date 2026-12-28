# ruff: noqa: E501, E731, E741
r"""Z6-II without order 3 line: the 92 models with families in T1, cubic top and an unbroken (3,2) boson, with every hypercharge (task order6-hyper).
write OUT.txt | judge ANSWER.txt OUT.pkl     as in order6hyper_z36.py; the half turn is the one of the third plane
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
import order6hyper_class as solver
import order6hyper_lattice as lat
import order6hyper_tree as tree
import wminus_hyper_all as HA
from order6_z6ii import NS
from order6_z36_end import prep

T = K.T


def models():
    with open("/tmp/order6/z6ii.pkl", "rb") as fh:
        vis, _, hid, _ = pickle.load(fh)
    with open("/tmp/order6/three3.pkl", "rb") as fh:
        three = pickle.load(fh)
    for i, g, r in three:
        if r[1] and (vis[i] == 0).all(1).any():
            for x in g:
                yield i, x, *f.model(vis[i], hid[x])


def spectrum(S, A, B):
    P, A, B = f.strong(S[0], A, B)
    S = [P + 3 * (x * A + y * B) for x, y in NS]
    w, I = f.chiral(S)
    return S, w, I, f.half_turn(w, I, P, A, B)


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "write":
        with open(sys.argv[2], "w") as fh:
            for n, (_, _, S, A, B0) in enumerate(models()):
                S, w, I, _ = spectrum(S, A, B0)
                B = tree.basis(S)
                if not len(B):
                    continue
                h.BASIS = B
                F, sg = h.forms(w, I)
                st = h.tops(w, I, sg)
                an = np.rint(B @ (w * (I[:, 2] * I[:, 6])[:, None]).sum(0)).astype(int).tolist()
                t = [f"{n} {len(B)} {len(F)} {len(st)}"]
                t += [" ".join(map(str, (tree.CODE[k], v, *c))) for (k, c), v in F.items()]
                t += ["3\n" + "\n".join(" ".join(map(str, r)) for r in ((*p, -1), (*q, 4), (*an, 0))) for p, q in st]
                t += [" ".join(map(str, r)) for r in (B @ B.T).tolist()]
                fh.write("\n".join(t) + "\n")
        print(n + 1, round(time.time() - t0))
        sys.exit()
    ans, C, out = {}, Counter(), []
    with open(sys.argv[2]) as fh:
        for line in fh:
            n, _, c, k = map(int, line.split())
            C["tree complete" if c else "tree cut"] += 1
            ans[n] = [np.array(list(map(int, fh.readline().split()))[1:]) for _ in range(k)]
    tab = lat.Table(8)
    for n, (i, x, S, A, B0) in enumerate(models()):
        S, w, I, c = spectrum(S, A, B0)
        m = I[:, 2] * I[:, 6]
        J = I.copy()
        J[:, 6] = m
        F, sg = lat.fields(w, m)
        y, L = lat.exact(F, lat.dominant(tab.pick(S, 6), S))
        Ys = [("lattice", y[j]) for j in lat.order(y, w, sg)]
        if ans.get(n):
            h.BASIS = B = tree.basis(S)
            assert h.forms(w, I)[1] == sg
            for s in ans[n]:
                yq, _ = HA.least(B, [tuple(r) for r in s.reshape(-1, len(B) + 1).tolist()])
                Ys.append(("tree", np.array([float(v) for v in yq])))
        h.BASIS = np.array(h.Hy.null_int(T))
        tp = h.tops(w, I, sg)
        done = set()
        for src, Y in Ys:
            q = np.rint(w @ Y * 60).astype(int).tobytes()
            if q in done:
                continue
            done.add(q)
            ky = str(Fr(2 * float(Y @ Y)).limit_denominator(2000))
            e = np.linalg.lstsq(h.BASIS.T.astype(float), Y, rcond=None)[0]
            if not any(abs(e @ a - 1) < 1e-6 and abs(e @ b + 4) < 1e-6 for a, b in tp):
                C[src, ky, "no cubic top"] += 1
                continue
            _, fi, un, rk = f.flat(w, I, S, Y)
            ex = len(K.extra(un, Y))
            if not fi or ex:
                C[src, ky, "D = 0 fails"] += 1
                continue
            v = w @ Y
            den = next(d for d in range(1, 5000) if np.abs(v * d - np.rint(v * d)).max() < 1e-7)
            so, st = solver.solve(*prep(w * sg, J, c, S, Y * den, den), work=30_000_000)
            r = "class: size" if so == "work" else "class: " + str(st[-1][0]) if not so else "PASSES"
            C[src, ky, r] += 1
            if so:
                print(n, i, x, src, ky, r, None if so == "work" else K.exact_vacua(so, w * sg, J, S, Y), [str(Fr(float(z)).limit_denominator(100)) for z in Y], flush=True)
                out.append((n, src, ky, r, Y))
        if n % 10 == 0:
            print(n, len(done), round(time.time() - t0), flush=True)
    for k, v in sorted(C.items(), key=str):
        print(v, k)
    with open(sys.argv[3], "wb") as fh:
        pickle.dump(out, fh)
