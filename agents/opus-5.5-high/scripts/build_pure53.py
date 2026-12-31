# ruff: noqa: E501, E731, E741, N803, N806
r"""build-pure53: a pure hidden force, k_Y = 5/3 and a Higgs in two copies (report build-pure53.md)

half TAG SCAN [SECS] : readings with k_Y = 5/3: is there a root X = (3b,2)_{+-5/6} of the left lattice, its phase X.V, and the number of up masses at first order
grade TAG SCAN [N]   : third-turn fields: number of copies against the phase of 3V on them, relative to one field of the same string
"""
import collections
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings("ignore")
C = collections.Counter


def rows(tag, path, k=5 / 3):
    import sixth_lattices_tests as T
    return [r for r in T.read(path) if abs(r["kY"] - k) < 1e-3]


def half(tag, path, secs="100"):
    import sixth_lattices_engine as Q
    import sixth_lattices_tests as T
    E, L, t0, out, n = Q.E, Q.E.Left(Q.SCAN.NAME[tag]), time.time(), C(), 0
    for r in rows(tag, path):
        if time.time() - t0 > float(secs):
            break
        n += 1
        ph = "none"
        if r["c"][0] == r["w"][0]:
            t = L.types[r["c"][0]]
            R, S = E.comp(t)[:2]
            v = E.comp(t)[4][r["V"][r["c"][0]]][1]
            o = sum(len(E.comp(x)[1]) for x in L.types[:r["c"][0]])
            Y = r["y"][o:o + len(S)] @ S
            g = T.model(tag, r)
            z = slice(L.off[r["c"][0]], L.off[r["c"][0] + 1])
            c, w = g.c[:, z], g.w[:, z]
            X = [x for x in R if np.abs(x @ c.T).max() > .5 and np.abs(x @ w.T).max() > .5 and abs(abs(x @ Y) - 5 / 6) < 1e-3]
            ph = str(sorted({round(6 * abs(x @ v)) % 6 for x in X}))
        out[ph, r["up"]] += 1
    print(tag, "readings", n, "of", len(rows(tag, path)))
    for (ph, u), m in sorted(out.items()):
        print("   6 X.V =", ph, "| up masses at first order", u, "| readings", m)


def grade(tag, path, most="40"):
    import sixth_lattices_tests as T
    from nosusy_e6_engine import vec
    out = C()
    for r in rows(tag, path)[:int(most)]:
        M = T.model(tag, r)
        V, I = vec(M.L, M.V), np.flatnonzero(M.K == 2)
        g = collections.defaultdict(int)
        for i in I:
            g[tuple(np.round(M.P[i] * 720).astype(int).tolist())] += 1
        p = np.array([M.P[i] for i in I])
        n = np.array([g[tuple(np.round(x * 720).astype(int).tolist())] for x in p])
        for x, m in zip(p, n, strict=True):
            out[int(m), round(6 * float(x @ V) % 6, 2) % 6] += 1
    print(tag, "third-turn fields: (copies, 6 p.V mod 6): number", dict(sorted(out.items())))


if __name__ == "__main__":
    print("==", *sys.argv[1:3])
    dict(half=half, grade=grade)[sys.argv[1]](*sys.argv[2:])
