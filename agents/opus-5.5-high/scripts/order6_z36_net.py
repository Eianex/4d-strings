# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6 without line, step 1: net number of Q for all pairs of shifts and the three torsions, as a product of a visible and a hidden table (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter

import numpy as np
import order6_more as M
from order6_full import embed
from order6_z6ii import coset

geo = "z3z6"
n1, n2, v = M.GROUPS[geo]
vv = v @ v.T
eps = embed()[3]
a1, a2, b, _ = embed()
T = np.array([a1, a2, b])
hid = M.hidden()


def swap(x, y):  # planes 2 and 3 exchanged: g1' = g1 g2^-2, g2' = g2^-1
    return ((x - 0) % 3, y)


C0 = M.visible(6, 3, [])
vis = C0
vecs = [(M.lift(c[:, 0], 6) @ eps, M.lift(c[:, 1], 3) / 2 @ eps) for c in vis]
S = M.SECT[geo]


def half(P, A, Q):
    """{(sector): Counter{(norm,f1,f2): net}}; M0 = 2A, M1 = P; the lift term 2 P.A (k0 l - k1 (1-l)) is additive"""
    L = [2 * A, P]
    out = []
    for k, q0 in S:
        g = k[0] * L[0] + k[1] * L[1]
        w, nw = coset(g, M.top(q0))
        if Q:
            d = np.rint(w @ T.T / 6).astype(int)
            s = (d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1).astype(int)
            w, nw, s = w[s != 0], nw[s != 0], s[s != 0]
        else:
            s = np.ones(len(w), int)
        pa = 2 * round(P @ A)
        f = [(2 * np.rint(w @ L[l]).astype(int) - round(float(g @ L[l])) + pa * (k[0] * l - k[1] * (1 - l))) % 72 for l in range(2)]
        c = Counter()
        for a, x, y, z in zip(np.rint(nw).astype(int).tolist(), f[0].tolist(), f[1].tolist(), s.tolist()):
            c[a, x, y] += z
        out.append(c)
    return out


t0 = time.time()
Vt = [half(p, a, True) for p, a in vecs]
Ht = [half(p, a, False) for p, a in hid]
print("tables", time.time() - t0, flush=True)
# untwisted Q

R8 = M.E8[M.E8N == 2]
d = np.rint(R8 @ T.T).astype(int)
sg = (d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1).astype(int)


def unt(p, a):
    f = np.array([np.rint(R8 @ x).astype(int) % 6 for x in (2 * a, p)])
    return sum(int(sg[(f == (v[:, i] % 6)[:, None]).all(0)].sum()) for i in range(3))


U = np.array([unt(p, a) for p, a in vecs])
net = [np.repeat(U[:, None], len(hid), 1).astype(np.int32) for _ in range(3)]
for si, (k, q0) in enumerate(S):
    kv = sorted({x for c in Vt for x in c[si]})
    kh = sorted({x for c in Ht for x in c[si]})
    if not kv:
        continue
    iv = {x: i for i, x in enumerate(kv)}
    ih = {x: i for i, x in enumerate(kh)}
    A = np.zeros((len(vecs), len(kv)), np.float32)
    B = np.zeros((len(hid), len(kh)), np.float32)
    for i, c in enumerate(Vt):
        for x, z in c[si].items():
            A[i, iv[x]] = z
    for i, c in enumerate(Ht):
        for x, z in c[si].items():
            B[i, ih[x]] = z
    for t in range(3):
        K = np.zeros((len(kv), len(kh)), np.float32)
        for e, dd in M.osc(q0):
            q = np.array(q0) + 6 * np.array(dd)
            con = [int(-2 * (q @ v[l]) + np.array(k) @ vv[:, l] + (24 * t - 2) * (k[0] * l - k[1] * (1 - l))) for l in range(2)]
            for x in kv:
                for y in kh:
                    if x[0] + y[0] != M.top(q0) - 12 * e:
                        continue
                    try:
                        r = M.copies(geo, k, (x[1] + y[1] + con[0]) % 72, (x[2] + y[2] + con[1]) % 72, 1)
                    except AssertionError:
                        r = None
                    if r:
                        K[iv[x], ih[y]] += sum(r)
        net[t] += np.rint(A @ K @ B.T).astype(np.int32)
    print(k, q0, A.shape, B.shape, time.time() - t0, flush=True)
key = lambda p, a: (round(p @ p) % 12, round(p @ a) % 3, round(a @ a) % 3)
kV = np.array([key(p, a) for p, a in vecs])
kH = np.array([key(p, a) for p, a in hid])
ok = ((kV[:, None] + kH[None] - np.array((2, 1, 2))) % np.array((12, 3, 3)) == 0).all(-1)
print("pairs", ok.sum(), "net", [sorted(Counter(np.abs(n[ok]).tolist()).items()) for n in net])
pickle.dump((vis, vecs, hid, ok, net), open("/tmp/order6/z36net.pkl", "wb"))
rng = np.random.default_rng(1)
I = np.argwhere(ok)
for i, x in I[rng.choice(len(I), 12)]:
    P, Aa = np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]]
    m = (round(P @ Aa) - 1) // 3
    for t in range(3):
        w, J, _ = M.chiral(geo, (2 * Aa, P), None, 6 * m + 24 * t)
        dd = np.rint(w[:, :8] @ T.T / 6).astype(int)
        q = int((J[:, 6] * ((dd == [1, 0, 1]).all(1).astype(int) - (dd == [0, 1, 1]).all(1).astype(int))).sum())
        print(q, net[t][i, x], end=" | ")
print(time.time() - t0)
