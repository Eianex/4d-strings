# ruff: noqa: E501, E741
r"""Points with every fractional charge confinable, k_Y < 5/3, on the hypercharges found by sixth_lattices_scan.cpp ... free  (task low-ky, step 3)

A row of the scan is an isolated hypercharge Y0 or a family Y0 + t.F with the same three net families for every t (Y0 = its shortest point).  A point is kept when some element h of the centre of the hidden groups makes
charge + h.p whole for EVERY massless p.  For each h, f independent weights fix t up to whole numbers, and k_Y < 5/3 bounds them: the search is complete.
Run: python FILE a2|d4|a5|e6 SCAN OUT.json
"""
import itertools
import json
import sys
from fractions import Fraction

import numpy as np
import sixth_lattices_engine as Q
from sixth_lattices_tests import NAMES, hidden, model

KMAX = 5 / 3 - 1e-6


def read(path):
    for l in open(path):
        f = [x.split() for x in l.split("|")]
        if len(f) < 10:
            continue
        r = {"V": tuple(map(int, f[0])), "c": tuple(map(int, f[1])), "w": tuple(map(int, f[2])), "kY": float(f[4][0]), "y": np.array(f[9], float), "F": [np.array(x, float) for x in f[10:]]}
        yield r | dict(zip(NAMES, map(int, f[5] + f[6] + f[7] + f[8]), strict=True))


def roots(tag):
    L = Q.E.Left(Q.SCAN.NAME[tag])
    S, k = np.zeros((22, L.off[-1])), 0
    for i, t in enumerate(L.types):
        s = Q.E.comp(t)[1]
        S[k:k + len(s), L.off[i]:L.off[i + 1]] = s
        k += len(s)
    assert k == 22
    return S


def centres(M):
    """[[(name, centre weight)]] of every hidden simple factor, the zero first."""
    out = []
    for i, (n, s) in enumerate(M.al):
        if i in (M.ic, M.iw):
            continue
        own = M.g[np.linalg.norm(M.g - M.g @ np.linalg.pinv(s) @ s, axis=1) < 1e-6]
        out.append([(None, np.zeros(M.P.shape[1])), *[(f"{n}:{i}", v) for v in np.linalg.pinv(s).T if np.abs(own @ v).max() < 1.001]])
    return out


def points(M, Y0, F):
    """{(k_Y, Y)}: [names of the confining factors], for the family Y0 + t.F."""
    P = M.P
    q0 = P @ M.w[0] / 2 + P @ Y0 - 2 * P @ (M.c[0] + 2 * M.c[1]) / 3
    d = P @ F.T if len(F) else np.zeros((len(P), 0))
    f = d.shape[1]
    G = centres(M)
    X = [[P @ v for _, v in g] for g in G]
    lim = np.sqrt(max(0, KMAX - 2 * Y0 @ Y0) / 2)                         # |t| (F orthonormal, orthogonal to Y0)
    if f:
        o, B = np.argsort(np.abs(d).sum(1)), []
        for i in o:
            if np.linalg.matrix_rank(d[[*B, i]], tol=1e-6) > len(B):
                B.append(int(i))
        inv = np.linalg.inv(d[B])
        top = [int(np.ceil(np.linalg.norm(d[i]) * lim)) + 1 for i in B]
    out = {}
    for ch in itertools.product(*[range(len(g)) for g in G]):
        z = q0 + sum(X[i][j] for i, j in enumerate(ch) if j)
        if f:
            n = np.array(list(itertools.product(*[range(-k - 1, k + 2) for k in top])))
            t = (np.round(z[B]) + n - z[B]) @ inv.T
            t = t[(t * t).sum(1) < lim**2 + 1e-9]
        else:
            t = np.zeros((1, 0))
        for x in t:
            v = z + d @ x
            if np.abs(v - np.round(v)).max() < 1e-3:
                Y = Y0 + x @ F if f else Y0
                k = (round(float(2 * Y @ Y), 6), tuple(np.round(Y, 5) + 0.))
                out.setdefault(k, []).append(([G[i][j][0] for i, j in enumerate(ch) if j], Y))
    return out


if __name__ == "__main__":
    S, res = roots(sys.argv[1]), []
    Si, seen = np.linalg.pinv(S), set()
    for r in read(sys.argv[2]):
        M = model(sys.argv[1], r)
        F = np.array([x @ S for x in r["F"]]).reshape(len(r["F"]), S.shape[1])
        p = points(M, r["y"] @ S, F)
        for (k, _), c in sorted(p.items()):
            c.sort(key=lambda x: len(x[0]))
            q = {**{x: r[x] for x in ("V", "c", "w")}, "kY": k, "y": (c[0][1] @ Si).tolist()}
            M.set(c[0][1])
            a = M.at
            n = {x: len(a["~" + x]) for x in "ude"} | {"Q": len(a["~Q+"]), "H": len(a["Hu-"])}
            e = (r["V"], r["c"], r["w"], tuple(np.round(q["y"], 5)))
            if e in seen:
                continue
            seen.add(e)
            q |= {"fraction": str(Fraction(k).limit_denominator(400)), "from family": len(F), "hidden": hidden(M), "extra": n, "confining": [x[0] for x in c[:8]], "up1 etc at Y0": [r[x] for x in ("up", "down", "lep")]}
            res.append(q)
            print(q["fraction"], r["V"], r["c"], r["w"], "free", len(F), q["hidden"], n, q["confining"][:2], q["up1 etc at Y0"], flush=True)
        if not p:
            print("   none", r["V"], r["c"], r["w"], round(r["kY"], 4), "free", len(F))
    json.dump(res, open(sys.argv[3], "w"))
