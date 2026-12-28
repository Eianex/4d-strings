# ruff: noqa: E501, E741
r"""Vectors, fermions and Higgs doublets in the vacua of nosusy_nine_vacuum  (task nosusy-nine).

Masses squared in g^2 M_s^2 / (96 pi^2).  Vectors: 2 x (Gram matrix of the tangent vectors of unit generators).  Fermions: 2 x (singular values of the Yukawa matrices with sqrt(t))^2.
Run: python FILE SCAN9.json POINTS.npz OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from higgs_zero_list import COEF
from nosusy_e6_engine import Left
from nosusy_htypes_flat import Mass
from nosusy_nine_model import String, key, ladder
from nosusy_nine_vacuum import NINE


def conjugate_signs(s, i):
    """Signs t_x with phi'_{-x} = t_x phi_x^*, phi' in the cocycle frame of the h half; one free sign for each gauge multiplet (returned as a list of multiplets)."""
    idx = s.idx[i]
    C0, C1, g0, g1 = s.co[0, i], s.co[1, i], s.gen[0, i], s.gen[1, i]
    simple = [r for r, a, _ in s.rec if a is None]
    t, groups = {}, []
    for st in idx:
        if st in t:
            continue
        t[st], todo, grp = 1, [st], [st]
        while todo:
            y = todo.pop()
            for r in [z for u in simple for z in (u, -u)]:
                x = s.at.get((i, key(s.W[y] + r)))
                if x is None:
                    continue
                a = ladder(C0, g0, r, s.W[y])                         # E_r: y -> x
                b = ladder(C1, g1, r, -s.W[x])                         # E_r: -x -> -y
                n = -a * b * t[y]
                if x in t:
                    assert t[x] == n
                else:
                    t[x] = n
                    todo.append(x)
                    grp.append(x)
        groups.append(grp)
    return t, groups


EPS = np.zeros((3, 3, 3))
for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[a, b, c], EPS[b, a, c] = 1, -1


def fermion_matrix(s, f, a, flip=None):
    """(weights, class (-1: gaugino), copy, symmetric matrix) of one half with the fields f on."""
    P = [s.gaugino[a]] + [np.repeat(x, 3, 0) for x in s.matter[a]]
    cl = np.concatenate([np.full(len(p), i - 1) for i, p in enumerate(P)])
    off = np.cumsum([0] + [len(p) for p in P])
    N = off[-1]
    M = np.zeros((N, N), complex)
    ga = {key(r): j for j, r in enumerate(s.gaugino[a])}
    for i in range(4):
        X, C, g = s.matter[a][i], s.co[a, i], s.gen[a, i]
        if a == 0:
            field = {key(s.W[x]): (f[x], 1) for x in s.idx[i]}
        else:
            t, gr = conjugate_signs(s, i)
            if flip is not None:
                for q in gr:
                    z = flip.choice([1, -1])
                    for x in q:
                        t[x] *= z
            field = {key(-s.W[x]): (f[x].conj(), t[x]) for x in s.idx[i]}
        o = off[i + 1]
        for m, x in enumerate(X):
            for n in range(m + 1, len(X)):
                z = field.get(key(-(x + X[n])))
                if z is not None:
                    b = C(x, X[n]) * C(x + X[n], -x - X[n]) * z[1] * np.einsum("ijk,k", EPS, z[0])
                    M[o + 3 * m:o + 3 * m + 3, o + 3 * n:o + 3 * n + 3] += b
                    M[o + 3 * n:o + 3 * n + 3, o + 3 * m:o + 3 * m + 3] += b.T
        for w, (v, t1) in field.items():
            for m, x in enumerate(X):
                j = ga.get(key(np.array(w) / 18 - x))
                if j is not None:
                    b = ladder(C, g, s.gaugino[a][j], x) * t1 * np.conj(v)
                    M[j, o + 3 * m:o + 3 * m + 3] += b
                    M[o + 3 * m:o + 3 * m + 3, j] += b
    return np.vstack(P), cl, M


def vectors(s, f):
    """(masses squared, orthonormal basis of the unbroken generators as (Cartan part, root part))."""
    n = s.W.shape[1]
    J = np.kron(np.eye(n // 3), np.ones(3)) / np.sqrt(3)
    B = np.linalg.svd(J)[2][n // 3:]                                     # unit Cartan directions
    rows = [1j * f * (s.W @ b)[:, None] for b in B]
    names = [("H", b) for b in B]
    P = {key(r): p for r, p in zip([r for r, _, _ in s.rec if any((i, key(y + r)) in s.at for i in range(4) for y in s.W[s.idx[i]])], s.pairs, strict=True)}
    for r, _, _ in s.rec:
        A, Bm = np.zeros_like(f), np.zeros_like(f)
        if key(r) in P:
            x, y, z = P[key(r)].T
            np.add.at(A, x, z[:, None] * f[y])
            np.add.at(Bm, y, z[:, None] * f[x])
        rows += [1j * (A + Bm) / np.sqrt(2), (A - Bm) / np.sqrt(2)]
        names += [("+", r), ("-", r)]
    T = np.array([np.r_[g.real.ravel(), g.imag.ravel()] for g in rows])
    e, U = np.linalg.eigh(2 * T @ T.T)
    return e, U, names, B


if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(COEF)
    scan = {tuple(o["V"]): o for o in json.loads(open(sys.argv[1]).read())}
    pts = np.load(sys.argv[2])
    out = []
    for V in NINE:
        s = String(L, V, mass)
        f = pts["_".join(map(str, V))]
        e, U, names, B = vectors(s, f)
        r = {"V": list(V), "gauge": len(s.roots) + 22, "unbroken": int((e < 1e-6).sum()), "vector masses": np.unique(np.round(e[e > 1e-6], 3)).tolist()}
        nH = len(B)
        k = e < 1e-6
        K = U[:, k]
        # unbroken Cartan directions
        CB = K[:nH] @ K[:nH].T
        ee, uu = np.linalg.eigh(CB)
        r["Cartan directions unbroken"] = int((ee > 1 - 1e-6).sum())
        r["roots unbroken"] = int(sum(np.linalg.norm(K[j])**2 > 1 - 1e-6 for j in range(nH, len(names))))
        for a in (0, 1):
            P, cl, M = fermion_matrix(s, f, a)
            sv = np.linalg.svd(M, compute_uv=False)
            q = [len(P), int((sv > 1e-6).sum())]
            if a:
                q += [int((np.linalg.svd(fermion_matrix(s, f, a, np.random.default_rng(z))[2], compute_uv=False) > 1e-6).sum()) for z in range(3)]
            r[f"half {a}: fermions, with mass at first order"] = q
            r[f"half {a}: masses squared"] = [[float(x), n] for x, n in sorted(Counter(np.round(2 * sv[sv > 1e-6]**2, 2)).items())]
        print(json.dumps(r), flush=True)
        out.append(r)
    with open(sys.argv[3], "w") as h:
        json.dump(out, h)
