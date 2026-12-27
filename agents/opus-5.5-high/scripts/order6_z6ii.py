# ruff: noqa: B007, E501, E731, E741
r"""Symmetric Z6-II orbifolds of E8 x E8 on G2 x SU(3) x SO(4) with NO order 3 line: complete list with colour and weak SU(2) inside one E8 (task order6).

Twist v = (1/6, 1/3, -1/2); shift V = P/6, two order 2 lines A/2, B/2 on the third plane.  The four points of that plane see the shifts P_n = P + 3 (n5 A + n6 B).
A state of theta^k, k odd, sits at one n and is projected with P_n alone; for k even it must be invariant under the four theta_n.  Exact integers: p = Y/6, norms in 1/36, phases in 1/72.
Left-chiral superfields have q = (unit vector) in U, (1/6,1/3,1/2) in T1, (1/3,2/3,0) in T2, (1/2,0,1/2) in T3, (2/3,1/3,0) in T4, none in T5.
visible(): the commutant of colour x weak in E8 is SU(6): six columns (v, a, b) in Z6 x Z2 x Z2 with zero sums, up to order and to the affine group of the plane.
hidden(): orbits of (P, A, B) in the other E8 under the Weyl group.   net(): net number of quark doublets of a pair.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from origin8_twist import E8, E8N, SHORT, SIMPLE, SMALL, kac

NS = [(0, 0), (1, 0), (0, 1), (1, 1)]
AFF = []
for perm in itertools.permutations(range(4)):                       # affine maps of Z2^2 = all permutations of the four points
    o = perm[0]
    AFF.append((NS[o], [tuple((x - y) % 2 for x, y in zip(NS[perm[i]], NS[o], strict=True)) for i in (1, 2)]))
BUDGET = {1: 50, 2: 56, 3: 54, 4: 56}                                # largest p^2, in 1/36
QV = {1: 8, 2: -20, 3: 12, 4: -16}                                   # -72 q.v
CACHE = Path("/tmp/order6")


def mult(k, f):
    """Copies with theta phase f (in 1/72): (1/6) sum over m of fixed points x phase; the third plane is counted apart."""
    if f % 12:
        return 0
    f = f % 72 // 12
    chi = {0: [1] * 6, 1: [3] * 6, 3: [4, 1, 1] * 2, 2: [9, 3] * 3, 4: [9, 3] * 3}[k]
    s = sum(c * np.exp(2j * np.pi * m * f / 6) for m, c in enumerate(chi)) / 6
    assert abs(s - round(s.real)) < 1e-9
    return round(s.real)


M = {k: [mult(k, f) for f in range(72)] for k in (0, 1, 2, 3, 4)}


def visible():
    """All sextuples of columns up to the order of the columns and the 24 affine maps of the four points."""
    cols = [(v, a, b) for v in range(6) for a in range(2) for b in range(2)]
    idx = {c: i for i, c in enumerate(cols)}
    maps = np.array([[idx[(v + 3 * (o[0] * a + o[1] * b)) % 6, (l[0][0] * a + l[0][1] * b) % 2, (l[1][0] * a + l[1][1] * b) % 2] for v, a, b in cols] for o, l in AFF])
    C = np.array(cols)
    m = np.array(list(itertools.combinations_with_replacement(range(24), 6)))
    s = C[m].sum(1)
    m = m[(s[:, 0] % 6 == 0) & (s[:, 1] % 2 == 0) & (s[:, 2] % 2 == 0)]
    w = 24 ** np.arange(6)
    best = np.min([np.sort(g[m], 1) @ w for g in maps], 0)
    keep = np.unique(best)
    return C[(keep[:, None] // w) % 24]


def lift(v, n):
    """Traceless integer lift of n v / 6 (units 1/6) for a sextuple with sum 0 mod n."""
    v = np.array(v) % n * (6 // n)
    t = v.sum() // 6
    v[np.argsort(-v)[:t]] -= 6
    assert v.sum() == 0
    return v


def shifts(c):
    v, a, b = lift(c[:, 0], 6), lift(c[:, 1], 2), lift(c[:, 2], 2)
    return [v + x * a + y * b for x, y in NS]


def small_y(kv, sign, top):
    """Y = 6 n + k v - sign with sum 0 and |Y|^2 <= top: SU(6) parts of (3,2) (sign 1) or (3bar,2) (sign -1)."""
    base = [[y for y in range(-6, 7) if (y - x + sign) % 6 == 0 and y * y <= top] for x in kv]
    out = []

    def go(i, y, n, s):
        if i == 6:
            if s == 0:
                out.append(y)
            return
        for z in base[i]:
            if n + z * z <= top:
                go(i + 1, (*y, z), n + z * z, s + z)

    go(0, (), 0, 0)
    return out


def vis_signature(c):
    """(residues of |P_n|^2, U part, T1 list, T2/T4 list, T3 list): each entry sign, norm wanted from the hidden side, phases."""
    P = shifts(c)
    N = [int(p @ p) for p in P]
    u = 0
    for v, a, b in c:
        if a == 0 and b == 0:
            u += {1: 1, 2: 1, 4: -1, 5: -1}.get(int(v), 0)
    t1, t24, t3 = Counter(), Counter(), Counter()
    for sg in (1, -1):
        for n in range(4):
            for y in small_y(P[n], sg, 8):
                t1[n, 8 - int(np.dot(y, y))] += sg
            for y in small_y(3 * P[n], sg, 12):
                t3[n, 12 - int(np.dot(y, y)), int(2 * np.dot(y, P[n]) - 3 * (N[n] - 14) + 12) % 72] += sg
        for k in (2, 4):
            for y in small_y(k * P[0], sg, 14):
                t24[k, 14 - int(np.dot(y, y)), tuple(int(2 * np.dot(y, P[n]) - k * (N[n] - 14) + QV[k]) % 72 for n in range(4))] += sg
    f = lambda t: tuple(sorted((k, v) for k, v in t.items() if v))
    return tuple(x % 12 for x in N), u, f(t1), f(t24), f(t3)


# ---- the other E8 --------------------------------------------------------------------------------
G = np.rint(SIMPLE @ SIMPLE.T).astype(int)
ROOTS = E8[E8N == 2]
BITS = 1 << np.arange(8)


def reduce6(w):
    while True:
        n = ((w - 6 * SHORT) ** 2).sum(1)
        i = int(np.argmin(n))
        if n[i] > w @ w - 1e-9:
            return w
        w = w - 6 * SHORT[i]


def coset(p, top):
    q = 6 * SMALL + reduce6(p)
    n = np.rint((q**2).sum(1)).astype(int)
    return q[n <= top], n[n <= top]


def hidden():
    """[(P, A, B, size)] with A, B in E8 / 2 E8, all orbits."""
    out = []
    dig = (np.arange(256)[:, None] // BITS) % 2                       # coefficients on simple roots
    for P in kac(6):
        P = np.array(P, float)
        r = ROOTS[np.rint(ROOTS @ P).astype(int) % 6 == 0]
        rc = np.rint(np.linalg.solve(SIMPLE.T, r.T).T).astype(int)
        gens = [((dig - ((dig @ G @ a)[:, None] * a)) % 2) @ BITS for a in rc if (a >= 0).all() or (a <= 0).all()]
        gens = [np.array(g) for g in {tuple(g) for g in gens}]
        lab = np.arange(65536)
        a0, b0 = lab // 256, lab % 256
        imgs = [g[a0] * 256 + g[b0] for g in gens]
        while True:
            new = lab
            for im in imgs:
                new = np.minimum(new, new[im])
            if (new == lab).all():
                break
            lab = new
        reps, size = np.unique(lab, return_counts=True)
        for x, s in zip(reps.tolist(), size.tolist(), strict=True):
            out.append((P, dig[x // 256] @ SIMPLE, dig[x % 256] @ SIMPLE, s))
    return out


def hid_signature(P, A, B):
    S = [P + 3 * (x * A + y * B) for x, y in NS]
    N = [int(round(s @ s)) for s in S]
    t1, t24, t3 = Counter(), Counter(), Counter()
    for n in range(4):
        _, m = coset(S[n], 8)
        for x in m.tolist():
            t1[n, x] += 1
        q, m = coset(3 * S[n], 12)
        for f, x in zip(np.rint(2 * q @ S[n]).astype(int) - 3 * N[n], m.tolist(), strict=True):
            t3[n, x, int(f) % 72] += 1
    for k in (2, 4):
        q, m = coset(k * P, 14)
        f = np.array([np.rint(2 * q @ S[n]).astype(int) - k * N[n] for n in range(4)]).reshape(4, -1).T % 72
        for x, g in zip(m.tolist(), f.tolist(), strict=True):
            t24[k, x, tuple(g)] += 1
    f = lambda t: tuple(sorted(t.items()))
    return tuple(x % 12 for x in N), f(t1), f(t24), f(t3)


def net(vs, hs):
    """(U + T3, T1 / 3, (T2 + T4) / 3) of quark doublets."""
    _, u, t1, t24, t3 = vs
    _, h1, h24, h3 = hs
    h1 = dict(h1)
    n1 = sum(s * h1.get((n, x), 0) for (n, x), s in t1)
    n3 = u
    for (n, x, f), s in t3:
        for (m, y, g), c in h3:
            if m == n and x == y:
                n3 += s * c * M[3][(f + g) % 72]
    n24 = 0
    for (k, x, f), s in t24:
        for (l, y, g), c in h24:
            if k == l and x == y:
                e = {(i + j) % 72 for i, j in zip(f, g, strict=True)}
                if len(e) == 1:
                    n24 += s * c * M[k][e.pop()] // 3
    return n3, n1, n24


if __name__ == "__main__":
    vis = visible()
    print("visible", len(vis), flush=True)
    V = defaultdict(list)
    for i, c in enumerate(vis):
        V[vis_signature(c)].append(i)
    print("visible signatures", len(V), flush=True)
    hid = hidden()
    print("hidden", len(hid), sum(h[3] for h in hid), flush=True)
    H = defaultdict(list)
    for i, h in enumerate(hid):
        H[hid_signature(*h[:3])].append(i)
    print("hidden signatures", len(H), flush=True)
    pickle.dump((vis, dict(V), hid, dict(H)), open(CACHE / "z6ii.pkl", "wb"))
    sys.exit()
