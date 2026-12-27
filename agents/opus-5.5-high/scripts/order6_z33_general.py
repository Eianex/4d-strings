# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z3, step 3: class test without hypercharge, every hypercharge along the U(1), D = 0 and class test (task order6; working files in /tmp/order6). Arguments: steps, first (to resume)."""

import pickle
import sys
import time
from collections import Counter

import numpy as np
import order6_class as cl
import order6_close as K
import order6_full as f
import order6_hyper as h
import wminus_hyper as Hy
import wminus_hyper_all as HA
from order6_z33_top import spec, z
from order6_z36_end import prep

T = K.T
stop = int(sys.argv[1])
G = pickle.load(open("/tmp/order6/z33sig.pkl", "rb"))
reps = [v[0] for v in G.values()]
C = Counter()
res = []
t0 = time.time()
n0 = int(sys.argv[2]) if len(sys.argv) > 2 else 0
if n0:
    n1, C, res = pickle.load(open("/tmp/order6/z33run.pkl", "rb"))
    assert n1 == n0


def basis(S):
    s = f.simple(f.gauge_roots(S))
    oth = []
    for comp in f.components(s):
        r = np.linalg.matrix_rank(s[comp])
        if not any(np.linalg.matrix_rank(np.r_[s[comp], [v]]) == r for v in T):
            oth += [s[k] for k in comp]
    return Hy.null_int(np.array([*T, *oth]))


def tops(w, I, X, sg, sel):
    d = np.rint(w @ T.T / 6).astype(int) * sg
    q = (d == [1, 0, 1]).all(1)
    u = (d == [-1, 0, 0]).all(1)
    hw = {}
    for y in np.nonzero((d[:, :2] == 0).all(1) & (np.abs(d[:, 2]) == 1))[0]:
        hw.setdefault(tuple(np.rint(2 * w[y]).astype(int).tolist()), []).append(y)
    out = set()
    for y in np.nonzero(q)[0]:
        for v in np.nonzero(u)[0]:
            for g in hw.get(tuple(np.rint(-2 * (w[y] + w[v])).astype(int).tolist()), ()):
                if sel(I[[y, v, g]]):
                    out.add((tuple((sg * X[y]).tolist()), tuple((sg * X[v]).tolist())))
    return out


sel33 = lambda J: ((J[:, 3:6].sum(0) - 3) % 9 == 0).all() and (np.array([((0, 0), *z.SEC)[r] for r in J[:, 0]]).sum(0) % 3 == 0).all()
for n, (i, x, a, b, e) in enumerate(reps):
    if n < n0:
        continue
    if n % 100 == 0:
        print(n, {k: v for k, v in C.items() if k[0] != "end"}, round(time.time() - t0), flush=True)
        pickle.dump((n, C, res), open("/tmp/order6/z33run.pkl", "wb"))
    P, (w, I) = spec(i, x, a, b, e)
    S = [2 * p for p in P]
    w2, I2, c = z.half_turn(w, I)
    d0 = np.rint(w @ T.T / 6).astype(int)
    if (((d0 == [1, 0, 1]).all(1).astype(int) - (d0 == [0, 1, 1]).all(1)) * I[:, 2] * I[:, 6]).sum() < 0:
        w, w2 = -w, -w2
    try:
        s, st = cl.solve_free(w2, I2, c, S, cap=300_000)
    except RuntimeError:
        C["free", "cap"] += 1
        s = 1
    if not s:
        C["free", "fail " + st[-1][0]] += 1
        continue
    if s != 1:
        C["free", "pass"] += 1
    B = basis(S)
    if not len(B):
        C["hy", "no U1"] += 1
        continue
    h.BASIS = B
    F, sg = h.forms(w, I)
    assert sg == 1
    X = np.rint(w @ B.T).astype(int)
    tp = tops(w, I, X, sg, sel33)
    an = np.rint(B @ (w * (I[:, 2] * I[:, 6])[:, None]).sum(0)).astype(int).tolist()
    sols = set()
    comp = True
    for p, q in tp:
        fd, okk, _ = h.search(F, [(*p, -1), (*q, 4), (*an, 0)], stop)
        comp &= okk
        sols |= set(fd)
    C["hy", "sol" if sols else "none", "complete" if comp else "cut"] += 1
    for k in sols:
        y, ky = HA.least(B, k)
        Y = np.array([float(v) for v in y]) * sg
        v = w @ Y
        den = next(q for q in range(1, 2000) if np.abs(v * q - np.rint(v * q)).max() < 1e-7)
        _, fi, un, rk = f.flat(w, I, S, Y)
        ex = len(K.extra(un, Y))
        W, cc = (w2, c)
        J = I2.copy()
        J[:, 6] = I2[:, 2] * I2[:, 6]
        rows, sing, base = prep(W, J, cc, S, Y * den, den)
        try:
            so, st = cl.solve(rows, sing, base, cap=3_000_000, e_last=True)
            r = (len(so["G"]) if so else 0, str(st[-1][0]), str(K.exact_vacua(so, W, J, S, Y)) if so else None)
        except RuntimeError as err:
            r = ("cap", str(err)[:80], None)
        res.append((i, x, a, b, e, [str(v) for v in y], sg, str(ky), len(B) - len(k), fi, ex, rk, r, f.group(S)))
        C["end", str(ky), bool(fi), ex == 0, str(r[0]) if r[0] in ("cap", 0) else "PASS", r[1] if r[0] == 0 else ""] += 1
        if r[0] == "cap" or r[0] > 0:
            print(res[-1], flush=True)
pickle.dump((n, C, res), open("/tmp/order6/z33run.pkl", "wb"))
print("done", round(time.time() - t0))
for k, v in sorted(C.items(), key=str):
    print(v, k)
