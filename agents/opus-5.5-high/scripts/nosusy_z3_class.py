# ruff: noqa: E501, E741
r"""All strings E8 x E8 x E6 (left), E6 (right) divided by g = turn of order 3 x h, h = (-1)^F e(p.delta)  (task nosusy-z3).

A pure left shift V of order 6 fixes everything: v = 4V (order 3), delta = 3V (order 2).  Classes of V: Kac labels, sum m_i s_i = 6 in each factor, 6V in the root lattice.
No draws: finite list.  Tachyons: only delta decides (turned sectors have none).
For each model: gauge algebra, tachyons, N_b - N_f, and the net number of every representation (chiral states minus conjugates, hidden multiplicity included).
Run: python FILE list | python FILE scan OUT
"""
import itertools
import json
import sys
import time

import numpy as np
from nosusy_z3_model import AL, E8, WL, Model, plane


def simple(roots, rng):
    """A positive root x is simple if no smaller positive root y has x.y = 1 (then x - y would be a positive root)."""
    f = roots @ rng
    pos, f = roots[f > 0], f[f > 0]
    bad = (np.abs(pos @ pos.T - 1) < .01) & (f[None] < f[:, None])
    return pos[~bad.any(1)]


def algebra(roots, seed=8):
    """[(name, simple roots)] of the simple factors."""
    if not len(roots):
        return []
    s = simple(roots, np.random.default_rng(seed).normal(size=roots.shape[1]))
    a = np.abs(s @ s.T) > .5
    left, out = set(range(len(s))), []
    while left:
        c = {left.pop()}
        while True:
            n = {j for i in c for j in range(len(s)) if a[i, j]} - c
            if not n:
                break
            c |= n
        left -= c
        t = s[sorted(c)]
        sp = np.linalg.lstsq(t.T, roots.T, rcond=None)[0]
        n = int((np.abs(t.T @ sp - roots.T).max(0) < 1e-4).sum())
        k = len(t)
        name = {k * (k + 1): f"A{k}", 2 * k * (k - 1): f"D{k}"}.get(n) or {72: "E6", 126: "E7", 240: "E8"}[n]
        out.append((name, t))
    return sorted(out, key=lambda x: x[0])


def e6_roots():
    out = []
    for c in range(3):
        for t in itertools.product(*[plane(AL, WL, c, 2.1)] * 3):
            x = np.concatenate(t)
            if abs(x @ x - 2) < 1e-6:
                out.append(x)
    return np.array(out)


def kac(roots, n):
    """Representatives V of the alcove with sum m_i s_i = n and n V in the root lattice."""
    s = simple(roots, np.random.default_rng(3).normal(size=roots.shape[1]))
    w = np.linalg.pinv(s).T                                            # fundamental coweights
    co = np.round(np.linalg.lstsq(s.T, roots.T, rcond=None)[0].T).astype(int)
    m = co[co.sum(1).argmax()]
    out = []
    for t in itertools.product(*[range(n // k + 1) for k in m]):
        if np.dot(t, m) <= n:
            V = np.array(t) @ w / n
            c = np.linalg.lstsq(s.T, n * V, rcond=None)[0]
            if np.abs(c - np.round(c)).max() < 1e-6:
                out.append((V, (n - int(np.dot(t, m)), *t)))
    return out


def shift(V):
    """v, delta (even v.delta) from V, moving delta by a root of E8 + E8 or E6."""
    v, d = 4 * V, 3 * V
    x = v @ d
    if abs(x / 2 - round(x / 2)) < 1e-6:
        return v, d
    r8, r6 = E8[(E8 * E8).sum(1) < 2.1], E6R
    for o, r in ((0, r8), (8, r8), (16, r6)):
        y = x + r @ v[o:o + r.shape[1]]
        k = np.flatnonzero(np.abs(y / 2 - np.round(y / 2)) < 1e-6)
        if len(k):
            d = d.copy()
            d[o:o + r.shape[1]] += r[k[0]]
            return v, d
    c = [(o, x_) for o, r in ((0, r8), (8, r8), (16, r6)) for x_ in r]
    for (o, a), (p, b) in itertools.combinations(c, 2):
        y = x + a @ v[o:o + len(a)] + b @ v[p:p + len(b)]
        if abs(y / 2 - round(y / 2)) < 1e-6:
            d = d.copy()
            d[o:o + len(a)] += a
            d[p:p + len(b)] += b
            return v, d
    raise ValueError("v.delta")


E6R = e6_roots()


def triples():
    k8, k6 = kac(E8[(E8 * E8).sum(1) < 2.1], 6), kac(E6R, 6)
    out = []
    for i, j in itertools.combinations_with_replacement(range(len(k8)), 2):
        for l in range(len(k6)):
            V = np.r_[k8[i][0], k8[j][0], k6[l][0]]
            a, b = 3 * (16 * V @ V - 4 / 3) / 2, 9 * V @ V
            if abs(a - round(a)) < 1e-6 and abs(b - round(b)) < 1e-6:
                out.append(((k8[i][1], k8[j][1], k6[l][1]), V))
    return out, len(k8), len(k6)


def nets(p, al):
    """Chiral minus conjugate states.  single: {factor: {norm of the fundamental weight x 60: net}}, pairs: {"i,j": net matrix} for the pairs of small factors.
    A highest weight e_i counts +1 for the representation i, a lowest weight -e_i counts +1 for its conjugate."""
    lab = [np.round(p @ s.T).astype(int) for _, s in al]
    single, pair = {}, {}
    for i, (_, s) in enumerate(al):
        w = np.linalg.inv(s @ s.T).diagonal()
        for k in range(len(s)):
            e = np.eye(len(s), dtype=int)[k]
            n = int((lab[i] == e).all(1).sum() - (lab[i] == -e).all(1).sum())
            if n:
                single.setdefault(str(i), {})[str(int(round(60 * w[k])))] = n
    small = [i for i, (n, _) in enumerate(al) if n in ("A1", "A2", "A3", "D3")]
    for i, j in itertools.permutations(small, 2):
        if len(al[i][1]) < len(al[j][1]) or (len(al[i][1]) == len(al[j][1]) and i > j) or len(al[i][1]) == 1:
            continue
        a, b = np.eye(len(al[i][1]), dtype=int), np.eye(len(al[j][1]), dtype=int)
        m = [[int(((lab[i] == x).all(1) & (lab[j] == y).all(1)).sum() - ((lab[i] == -x).all(1) & (lab[j] == -y).all(1)).sum()) for y in b] for x in a]
        if np.any(m):
            pair[f"{i},{j}"] = m
    return single, pair


def analyse(V):
    v, d = shift(V)
    m = Model("E", v, d)
    st = m.massless()
    al = algebra(st["roots"])
    a, p, r = st["fe"]
    p = p[r[:, 0] > 0]
    single, pair = nets(p, al)
    zz = np.random.default_rng(1).normal(size=(3, 25))
    zz[:, 16:] -= np.repeat(zz[:, 16:].reshape(3, 3, 3).mean(2), 3, 1)
    ab = [((p @ z)**3).sum() - (p @ z).sum() * (z @ z) / 4 for z in zz]
    return {"algebra": [x[0] for x in al], "tachyons": st["tachyons"], "n": st["n"], "scalars": len(st["sc"][0]), "fermions": len(p), "single": single, "pair": pair, "anomaly": float(np.abs(ab).max()), "T2": float((p.sum(0)**2).sum()), "v": v.tolist(), "delta": d.tolist()}


R8 = E8[np.abs((E8 * E8).sum(1) - 2) < .1]


if __name__ == "__main__":
    t, n8, n6 = triples()
    print("classes of E8, E6:", n8, n6, "level-matched triples", len(t), flush=True)
    if sys.argv[1] == "scan":
        out, t0 = [], time.time()
        for i, (k, V) in enumerate(t):
            out.append({"kac": k, **analyse(V)})
            if i % 50 == 0:
                print(i, round(time.time() - t0), "s", flush=True)
                with open(sys.argv[2], "w") as f:
                    json.dump(out, f)
        with open(sys.argv[2], "w") as f:
            json.dump(out, f)
