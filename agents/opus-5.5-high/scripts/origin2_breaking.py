# ruff: noqa: E501
r"""D = 8, SU(9) x SU(9)' x U(1)^2 string without tachyons: do its massless scalars allow the breaking to colour SU(3)_2 x weak SU(2)_2 with the exotic set?  Group theory only, no potential (task origin-2).

Scalars, counted from the lattice: p of norm 2 with p.V = +-1/3 (untwisted, one right oscillator of the turned plane) and p^2 = 2 in the twisted sectors (one right oscillator): the weights of 84, 84' and 3 (9,9).
H: 9 = (3,1) + 2 (1,2) + 2 (1,1), 9' = (3b,1) + d (1,2) + singlets, d = 0 (weak level 2) or 1 (weak level 3).  Generic vevs invariant under H in 84 + 84' + 3 (9,9); stabiliser inside su(9) + su(9)'.   Run: python FILE
"""

import itertools
from collections import Counter

import numpy as np


def gens(n):
    """Basis of sl(n)."""
    out = []
    for i, j in itertools.product(range(n), repeat=2):
        if i != j:
            e = np.zeros((n, n))
            e[i, j] = 1
            out.append(e)
    for i in range(n - 1):
        e = np.zeros((n, n))
        e[i, i], e[i + 1, i + 1] = 1, -1
        out.append(e)
    return out


def three(x, t):
    """Action of x on an antisymmetric tensor of rank 3."""
    return np.einsum("ai,ijk->ajk", x, t) + np.einsum("ai,jik->jak", x, t) + np.einsum("ai,jki->jka", x, t)


def null(m):
    _, s, v = np.linalg.svd(m)
    r = int((s > 1e-9 * s[0]).sum())
    return v[r:]


def h_basis(d):
    """(x, x') for H: colour on the first three of 9, minus transpose on the first three of 9'; weak on indices 3-4 and 5-6 of 9 and, for d = 1, 3-4 of 9'."""
    out = []
    for g in gens(3):
        x, y = np.zeros((9, 9)), np.zeros((9, 9))
        x[:3, :3], y[:3, :3] = g, -g.T
        out.append((x, y))
    for g in gens(2):
        x = np.zeros((9, 9))
        x[3:5, 3:5] = x[5:7, 5:7] = g
        y = np.zeros((9, 9))
        if d:
            y[3:5, 3:5] = g
        out.append((x, y))
    return out


def invariants(kind, h):
    if kind == "bi":
        eye = np.eye(9)
        return null(np.concatenate([np.kron(x, eye) + np.kron(eye, y) for x, y in h])).reshape(-1, 9, 9)
    idx = list(itertools.combinations(range(9), 3))
    bas = []
    for c in idx:
        t = np.zeros((9, 9, 9))
        for p, s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((1, 0, 2), -1), ((0, 2, 1), -1), ((2, 1, 0), -1)):
            t[c[p[0]], c[p[1]], c[p[2]]] = s
        bas.append(t)
    k = 0 if kind == "84" else 1
    m = np.concatenate([np.array([three(z[k], t)[tuple(np.array(idx).T)] for t in bas]).T for z in h])
    return np.einsum("ab,bijk->aijk", null(m), np.array(bas))


def stabiliser(d, seed=0):
    rng, h = np.random.default_rng(seed), h_basis(d)
    vev = {k: invariants(k, h) for k in ("84", "84'", "bi")}
    a, b = (np.tensordot(rng.normal(size=len(vev[k])), vev[k], 1) for k in ("84", "84'"))
    ms = [np.tensordot(rng.normal(size=len(vev["bi"])), vev["bi"], 1) for _ in range(3)]
    full = [(g, np.zeros((9, 9))) for g in gens(9)] + [(np.zeros((9, 9)), g) for g in gens(9)]
    cols = [np.concatenate([three(x, a).ravel(), three(y, b).ravel(), *((x @ m + m @ y.T).ravel() for m in ms)]) for x, y in full]
    m = np.array(cols).T
    s = np.linalg.eigvalsh(m.T @ m)
    return {k: len(v) for k, v in vev.items()}, int((s < 1e-9 * s[-1]).sum()), "smallest non-zero / largest", float(s[s > 1e-9 * s[-1]][0] / s[-1])


def net(d):
    """Net matter (84,1) + (1,84) + 3 (9,9) under H from characters: {(Dynkin labels of SU(3), 2 x spin): number}, by peeling with the Weyl numerator."""
    tri = [(1, 0, 0), (-1, 1, 0), (0, -1, 0)]
    nine = [*tri, (0, 0, 1), (0, 0, -1), (0, 0, 1), (0, 0, -1), (0, 0, 0), (0, 0, 0)]
    other = [*[tuple(-x for x in t) for t in tri], *([(0, 0, 1), (0, 0, -1)] * d), *([(0, 0, 0)] * (6 - 2 * d))]
    ch = Counter()
    for f in (nine, other):
        for c in itertools.combinations(f, 3):
            ch[tuple(map(sum, zip(*c, strict=True)))] += 1
    for u, v in itertools.product(nine, other):
        ch[tuple(x + y for x, y in zip(u, v, strict=True))] += 3
    out = Counter()
    for (x, y, z), m in ch.items():
        for (u, v), sg in (((0, 0), 1), ((-2, 1), -1), ((1, -2), -1), ((-3, 0), 1), ((0, -3), 1), ((-2, -2), -1)):
            out[x + u, y + v, z] += sg * m
            out[x + u, y + v, z - 2] -= sg * m
    return {k: v - out[k[1], k[0], k[2]] for k, v in sorted(out.items()) if min(k) >= 0 and k[0] > k[1] and v != out[k[1], k[0], k[2]]}


def scalars():
    """Left weights of the massless complex scalars by sector: numbers against 84 + 84' and 3 (9,9)."""
    import origin_strings as st

    e, a = (8, 8), (1,)
    v = np.concatenate([3 * st.REP[x] for x in e] + [6 * np.array([1, -1, 0]) * t for t in a])
    r = st.left((e, a), 8, k=0, dual=False)
    r = r[(r**2).sum(1) == 648]
    ph = (r @ v) // 108 % 3
    tw = st.left((e, a), 8, k=1)
    tw = tw[(tw**2).sum(1) == 648]
    w = np.array([[np.any(p[:8] != 0), np.any(p[8:16] != 0)] for p in tw])
    return {"untwisted, p.V = 1/3": int((ph == 1).sum()), "twisted, p^2 = 2": len(tw), "of them with charge under both E8": int(w.all(1).sum())}


if __name__ == "__main__":
    print("scalar weights:", scalars())
    for d in (0, 1):
        for s in range(3):
            print(f"weak level {2 + d}: H-invariant directions, dimension of the stabiliser (H has 11):", stabiliser(d, s))
        print("   net coloured matter under H:", net(d))
