# ruff: noqa: B007, E501, E731, E741
r"""Symmetric Z3 x Z3 orbifolds of E8 x E8 on SU(3)^3 with at most ONE Wilson line, complete list with colour and weak SU(2) inside one E8 (task order6).

Twists v1 = (1/3, 0, -1/3), v2 = (0, 1/3, -1/3); shifts P1 / 3, P2 / 3; line A / 3 on the third plane (all planes are alike).  The three points n of that plane see P1 + n A, P2 + n A.
Generalised discrete torsion: a + b n in Z3 at the point n (nine brothers of every class of shifts).
Everything has order 3, so the factor 1/2 of the vacuum phase is replaced by 2 = 1/2 mod 3; other lifts of the shifts only move (a, b).
Left-chiral sectors: U, (1,0), (2,0), (0,1), (0,2), (1,2), (2,1) with two turned planes and (1,1) with three.  Coordinates of vectors times 3, norms in 1/9, phases in 1/9.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
import pickle
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import wminus_flags as W
from order6_full import embed
from origin8_twist import E8, E8N, SHORT, SIMPLE, SMALL

VV = np.array([[1, 0, -1], [0, 1, -1]])                               # 3 v
SEC = [(1, 0), (2, 0), (0, 1), (0, 2), (1, 2), (2, 1), (1, 1)]
XS = {s: tuple(int(x) % 3 for x in np.array(s) @ VV) for s in SEC}    # 3 q of the left-chiral boson
TOP = {s: 12 if s == (1, 1) else 14 for s in SEC}                     # 9 p^2 without oscillators
MUL = {(1, 0): 3, (2, 0): 3, (0, 1): 3, (0, 2): 3, (1, 2): 9, (2, 1): 9, (1, 1): 9}
R16 = np.r_[np.c_[E8[E8N == 2], np.zeros((240, 8))], np.c_[np.zeros((240, 8)), E8[E8N == 2]]]
CACHE = Path("/tmp/order6")


def oscillators(s):
    """(energy in thirds, N* - N of each plane), energy up to TOP / 6."""
    out = [(0, (0, 0, 0))]
    top = TOP[s] // 6
    for i, x in enumerate(XS[s]):
        if x:
            for e, d in ((x, -1), (3 - x, 1)):
                new = []
                for a, z in out:
                    for j in range((top - a) // e + 1):
                        y = list(z)
                        y[i] += j * d
                        new.append((a + j * e, tuple(y)))
                out = new
    return out


OSC = {s: oscillators(s) for s in SEC}


def tests(s):
    """Which local generators must be asked in a sector: (index of the generator, all points or the own one)."""
    return 1 if s[1] == 0 else 0


# ---- visible side --------------------------------------------------------------------------------
def lift(v):
    v = np.array(v) % 3
    t = v.sum() // 3
    v[np.argsort(-v)[:t]] -= 3
    return v


def visible():
    cols = list(itertools.product(range(3), repeat=3))
    C = np.array(cols)
    idx = {c: i for i, c in enumerate(cols)}
    gens = [lambda p, q, a: (p + a, q + a, a), lambda p, q, a: (p, q, -a), lambda p, q, a: (q, p, a)]
    maps = {tuple(range(27))}
    front = list(maps)
    G = [[idx[tuple(x % 3 for x in g(*c))] for c in cols] for g in gens]
    while front:
        m = front.pop()
        for g in G:
            x = tuple(g[i] for i in m)
            if x not in maps:
                maps.add(x)
                front.append(x)
    m = np.array(list(itertools.combinations_with_replacement(range(27), 6)))
    m = m[(C[m].sum(1) % 3 == 0).all(1)]
    w = 27 ** np.arange(6)
    keep = np.unique(np.min([np.sort(np.array(g)[m], 1) @ w for g in maps], 0))
    return C[(keep[:, None] // w) % 27]


def small(kv, sign, top):
    """Z = 3 n + kv (integers), sum n = sign: y = Z/3 - sign/6; returns Z with 9 |y|^2 <= top, and that norm."""
    base = [[z for z in range(-6, 7) if (z - x) % 3 == 0 and (z - sign / 2) ** 2 <= top + 1e-9] for x in kv]
    out = []

    def go(i, z, n):
        if i == 6:
            if sum(z) == 3 * sign:
                out.append((z, round(n)))
            return
        for t in base[i]:
            m = n + (t - sign / 2) ** 2
            if m <= top + 1e-9:
                go(i + 1, (*z, t), m)

    go(0, (), 0.0)
    return out


def local(P1, P2, A, n):
    return P1 + n * A, P2 + n * A


def phase_parts(s, L, l):
    """V_g and V_h (times 3) of the sector s and the generator l at a point."""
    return s[0] * L[0] + s[1] * L[1], L[l]


def vis_signature(c):
    P1, P2, A = (lift(c[:, i]) for i in range(3))
    g = tuple(int(x) % 9 for x in (P1 @ P1, P2 @ P2, P1 @ P2, A @ A, A @ P1, A @ P2))
    u = Counter(tuple(x) for x in c.tolist())
    uu = u[1, 0, 0] + u[0, 1, 0] + u[2, 2, 0] - u[2, 0, 0] - u[0, 2, 0] - u[1, 1, 0]
    L = [local(P1, P2, A, n) for n in range(3)]
    out = Counter()
    for sg in (1, -1):
        for s in SEC:
            l = tests(s)
            pts = [None] if s in ((1, 2), (2, 1)) else range(3)
            for n in pts:
                vg = phase_parts(s, L[n or 0], l)[0]
                for z, m in small(vg, sg, TOP[s] - 10.5 + 1e-6):
                    ph = tuple((int(np.dot(z, L[k][l])) - 2 * int(phase_parts(s, L[k], l)[0] @ L[k][l])) % 9 for k in (range(3) if n is None else [n]))
                    out[s, n, int(round(TOP[s] - 10.5 - m)), ph] += sg
    return g, uu, tuple(sorted((k, v) for k, v in out.items() if v)) if False else tuple((k, v) for k, v in sorted(out.items(), key=str) if v)


# ---- hidden side ---------------------------------------------------------------------------------
def reduce3(w):
    while True:
        n = ((w - 3 * SHORT) ** 2).sum(1)
        i = int(np.argmin(n))
        if n[i] > w @ w - 1e-9:
            return w
        w = w - 3 * SHORT[i]


def coset(p, top):
    q = 3 * SMALL + reduce3(p)
    n = np.rint((q**2).sum(1)).astype(int)
    return q[n <= top], n[n <= top]


def hid_signature(t):
    P1, P2, A = (W.ALL[x] @ SIMPLE for x in t)
    g = tuple(int(round(x)) % 9 for x in (P1 @ P1, P2 @ P2, P1 @ P2, A @ A, A @ P1, A @ P2))
    L = [local(P1, P2, A, n) for n in range(3)]
    out = Counter()
    for s in SEC:
        l = tests(s)
        for n in [None] if s in ((1, 2), (2, 1)) else range(3):
            q, m = coset(phase_parts(s, L[n or 0], l)[0], 3)
            for z, x in zip(q, m.tolist(), strict=True):
                ph = tuple((round(float(z @ L[k][l])) - 2 * round(float(phase_parts(s, L[k], l)[0] @ L[k][l]))) % 9 for k in (range(3) if n is None else [n]))
                out[s, n, x, ph] += 1
    return g, tuple(sorted(out.items(), key=str))


def const(s, l):
    """9 (-q.v_h + 2 v_g.v_h)."""
    vg = np.array(s) @ VV
    return int(-np.array(XS[s]) @ VV[l] + 2 * vg @ VV[l])


def tors(s, l, t):
    h = (1, 0) if l == 0 else (0, 1)
    return 3 * t * (s[0] * h[1] - s[1] * h[0])


def net(vs, hd, a, b):
    """(U, sector -> net number of quark doublets divided by the number of points of the free planes)."""
    out = Counter()
    for (s, n, x, f), sg in vs[2]:
        l = tests(s)
        for g, c in hd.get((s, n, x), ()):
            k0 = const(s, l)
            ok = all((i + j + k0 + tors(s, l, a + b * (k if n is None else n))) % 9 == 0 for k, (i, j) in enumerate(zip(f, g, strict=True)))
            if ok:
                out[s] += sg * c
    return vs[1], out


# ---- full spectrum -------------------------------------------------------------------------------
def model(c, t):
    eps = embed()[3]
    return [np.r_[lift(c[:, i]) @ eps, W.ALL[t[i]] @ SIMPLE] for i in range(3)]


def chiral(P1, P2, A, a, b):
    """Rows: weight times 6; info = (sector index (0 = U, i + 1), point n of plane 3 or -1, 1, 3 (q + dN) of each plane, copies)."""
    assert all(round(x) % 3 == y for x, y in ((P1 @ P1, 2), (P2 @ P2, 2), (P1 @ P2, 1), (A @ A, 0), (A @ P1, 0), (A @ P2, 0)))
    Wt, I = [], []
    f = np.array([np.rint(R16 @ x).astype(int) % 3 for x in (P1, P2, A)])
    for i in range(3):
        r = R16[(f == np.array([[VV[0, i] % 3], [VV[1, i] % 3], [0]])).all(0)]
        Wt.append(6 * r)
        I += [(0, -1, 1, *(3 * int(i == j) for j in range(3)), 1)] * len(r)
    L = [local(P1, P2, A, n) for n in range(3)]
    for si, s in enumerate(SEC):
        l = tests(s)
        for n in [None] if s in ((1, 2), (2, 1)) else range(3):
            vg = phase_parts(s, L[n or 0], l)[0]
            x, nx = coset(vg[:8], TOP[s])
            y, ny = coset(vg[8:], TOP[s])
            tot = nx[:, None] + ny[None]
            for e, d in OSC[s]:
                i, j = np.nonzero(tot == TOP[s] - 6 * e)
                if not len(i):
                    continue
                p = np.c_[x[i], y[j]]
                q = np.array(XS[s]) + 3 * np.array(d)
                ok = np.ones(len(p), bool)
                for k in range(3) if n is None else [n]:
                    g = np.array(s) @ VV
                    ph = np.rint(p @ L[k][l]).astype(int) - 2 * round(phase_parts(s, L[k], l)[0] @ L[k][l]) - int(q @ VV[l]) + 2 * int(g @ VV[l]) + tors(s, l, a + b * k)
                    assert (ph % 3 == 0).all()
                    ok &= ph % 9 == 0
                p = p[ok]
                Wt.append(2 * p)
                I += [(si + 1, -1 if n is None else n, 1, *map(int, q), MUL[s])] * len(p)
    return np.concatenate(Wt), np.array(I)


def half_turn(w, info):
    """Half turn of plane 2: (weights, info, class in Z4 with W = 2).  c = 6 (q + dN)_2 (a turn by 540 degrees: order 4 also on twisted states);
    the points of plane 2 are 0 and a swapped pair, so a state twisted there is split as 2 (class c) + 1 (class c + 2)."""
    c = 2 * info[:, 4] % 4
    tw = np.array([info[i, 0] > 0 and XS[SEC[info[i, 0] - 1]][1] > 0 for i in range(len(info))])
    big, small_ = info.copy(), info[tw].copy()
    big[tw, 6] = info[tw, 6] * 2 // 3
    small_[:, 6] //= 3
    return np.r_[w, w[tw]], np.r_[big, small_], np.r_[c, (c[tw] + 2) % 4]


def gauge_roots3(P1, P2, A):
    return R16[np.all([np.rint(R16 @ s).astype(int) % 3 == 0 for s in (P1, P2, A)], 0)]


if __name__ == "__main__":
    t0 = time.time()
    vis = visible()
    V = defaultdict(list)
    for i, c in enumerate(vis):
        if not (c == 0).all(1).any():                                 # no (3,2) gauge boson
            V[vis_signature(c)].append(i)
    print("visible", len(vis), "signatures without (3,2) bosons", len(V), round(time.time() - t0), flush=True)
    tr = [t[:3] for t in W.orbits()["triples"]]
    H = defaultdict(list)
    for i, t in enumerate(tr):
        H[hid_signature(t)].append(i)
    print("hidden", len(tr), "signatures", len(H), round(time.time() - t0), flush=True)
    by = defaultdict(list)
    for (g, h), l in H.items():
        d = defaultdict(list)
        for (s, n, x, f), c in h:
            d[s, n, x].append((f, c))
        by[tuple(x % 3 for x in g)].append((dict(d), l))
    want = (2, 2, 1, 0, 0, 0)
    C, three, pairs = Counter(), [], 0
    for vs, vl in V.items():
        for hd, hl in by.get(tuple((w - x) % 3 for w, x in zip(want, vs[0], strict=True)), []):
            pairs += len(vl) * len(hl)
            for a, b in itertools.product(range(3), repeat=2):
                u, o = net(vs, hd, a, b)
                q = u + sum(v * MUL[s] for s, v in o.items())
                C[abs(q)] += len(vl) * len(hl)
                if abs(q) == 3:
                    three.append((vl, hl, a, b, u, dict(o)))
    print("pairs", pairs, "net Q", sorted(C.items()), round(time.time() - t0))
    D = Counter()
    for vl, hl, a, b, u, o in three:
        s = 1 if u + sum(v * MUL[k] for k, v in o.items()) > 0 else -1
        D[s * u, tuple(sorted((k, s * v) for k, v in o.items() if v))] += len(vl) * len(hl)
    for k, v in D.most_common(30):
        print(v, k)
    pickle.dump((vis, tr, three), open(CACHE / "z3z3.pkl", "wb"))
