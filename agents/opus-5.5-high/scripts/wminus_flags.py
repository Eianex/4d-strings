# ruff: noqa: E501, E741
r"""Every symmetric Z3 orbifold of E8 x E8 on SU(3)^3 with at most two independent Wilson lines, without drawing (task w-minus).

A model is a flag A = <a1, a2> inside S = <V, a1, a2>, totally isotropic for q(x) = x.x/2 mod 3 on (E8 + E8)/3.  Weyl elements act on each E8 alone.
orbits(): all orbits of W(E8) on triples (V, a1, a2) of (E8/3)^3; the orbit sizes must add to 3^24.
flags(): pairs of orbits with opposite values of q and of the products, joined under V -> V + a, changes of basis of A, V -> -V and the exchange of the two E8.
Coordinates: simple roots of E8, integers mod 3; a label is the number written with those digits.
"""

import itertools
import pickle
import sys
from pathlib import Path

import numpy as np
from origin8_twist import SIMPLE

G = np.rint(SIMPLE @ SIMPLE.T).astype(np.int64)
P3 = 3 ** np.arange(8)
ALL = np.array(list(itertools.product(range(3), repeat=8)))[:, ::-1].astype(np.int64)          # label -> digits
CACHE = Path("/tmp/w-minus/orbits.pkl")


def lab(x):
    return (np.asarray(x) % 3) @ P3


def roots():
    """The 240 roots in simple-root coordinates (integers)."""
    out = {tuple(r) for r in np.eye(8, dtype=int)}
    new = list(out)
    while new:
        nxt = []
        for r in new:
            for j in range(8):
                s = np.array(r)
                s[j] -= s @ G[j]
                if tuple(s) not in out:
                    out.add(tuple(s))
                    nxt.append(tuple(s))
        new = nxt
    return np.array(sorted(out))


R = roots()


def refl(a):
    """Matrix m with x -> x m, the reflection in the root a."""
    return np.eye(8, dtype=np.int64) - np.outer(G @ a, a)


def orbit_table(gens, points=None):
    """(representative label of every label, matrix from the representative to it, representatives with sizes)."""
    rep = np.full(6561, -1)
    mat = np.zeros((6561, 8, 8), np.int8)
    imgs = [lab(ALL @ g) for g in gens]
    reps = []
    for x in range(6561):
        if rep[x] >= 0:
            continue
        rep[x], mat[x] = x, np.eye(8)
        front, size = [x], 1
        while front:
            nxt = []
            for y in front:
                for g, im in zip(gens, imgs, strict=True):
                    z = im[y]
                    if rep[z] < 0:
                        rep[z] = x
                        mat[z] = (mat[y].astype(np.int64) @ g + 1) % 3 - 1
                        nxt.append(z)
                        size += 1
            front = nxt
        reps.append((x, size))
    return rep, mat, reps


def inv(m):
    """Inverse of an isometry (mod 3): G m^T G^-1."""
    gi = np.rint(np.linalg.inv(G)).astype(np.int64)
    return (G @ m.T @ gi + 1) % 3 - 1


def stab(gens, table, x, rng, n=40):
    """Generators of the stabiliser of the label x (random Schreier elements), entries mod 3."""
    if not gens:
        return []
    out, seen = [], {np.eye(8, dtype=np.int64).tobytes()}
    g = np.eye(8, dtype=np.int64)
    for _ in range(n):
        for _ in range(40 + rng.integers(2)):
            g = (g @ gens[rng.integers(len(gens))] + 1) % 3 - 1
        y = lab(ALL[x] @ g)
        s = (g @ inv(table[1][y].astype(np.int64)) + 1) % 3 - 1
        assert lab(ALL[x] @ s) == x
        if s.tobytes() not in seen:
            seen.add(s.tobytes())
            out.append(s)
    return out


def orbits():
    """{'V': table, 'a': {V: table}, 'b': {(V, a): table}, 'triples': [(V, a, b, size)]}."""
    if CACHE.exists():
        return pickle.load(CACHE.open("rb"))
    rng = np.random.default_rng(0)
    simple = [(refl(r) + 1) % 3 - 1 for r in np.eye(8, dtype=np.int64)]
    o = {"V": orbit_table(simple), "a": {}, "b": {}, "triples": []}
    for v, nv in o["V"][2]:
        fix = [(refl(r) + 1) % 3 - 1 for r in R[:120] if (r @ G @ ALL[v]) % 3 == 0]                 # the stabiliser of one element is a reflection group
        o["a"][v] = orbit_table(fix)
        for a, na in o["a"][v][2]:
            o["b"][v, a] = orbit_table(stab(fix, o["a"][v], a, rng))
            o["triples"] += [(v, a, b, nv * na * nb) for b, nb in o["b"][v, a][2]]
    CACHE.parent.mkdir(exist_ok=True)
    pickle.dump(o, CACHE.open("wb"))
    return o


def canon(o, v, a, b):
    """(representative triple, matrix m with rep . m = triple); arguments are digit vectors."""
    lv = lab(v)
    rv, m = o["V"][0][lv], o["V"][1][lv].astype(np.int64)
    mi = inv(m)
    a, b = a @ mi, b @ mi
    la = lab(a)
    t = o["a"][rv]
    ra, n = t[0][la], t[1][la].astype(np.int64)
    b = b @ inv(n)
    lb = lab(b)
    t = o["b"][rv, ra]
    return (int(rv), int(ra), int(t[0][lb])), (t[1][lb].astype(np.int64) @ n @ m + 1) % 3 - 1


def gram(t):
    x = ALL[list(t)]
    g = x @ G @ x.T
    return tuple(int(k) % 3 for k in (g[0, 0] // 2, g[1, 1] // 2, g[2, 2] // 2, g[0, 1], g[0, 2], g[1, 2]))


MOVES = {"V+a": ((1, 1, 0), (0, 1, 0), (0, 0, 1)), "-V": ((-1, 0, 0), (0, 1, 0), (0, 0, 1)), "a+b": ((1, 0, 0), (0, 1, 1), (0, 0, 1)), "-a": ((1, 0, 0), (0, -1, 0), (0, 0, 1)), "ab": ((1, 0, 0), (0, 0, 1), (0, 1, 0))}


def flags(o):
    """Classes of models: list of lists of (triple, triple); V not in A is not asked."""
    trip = [t[:3] for t in o["triples"]]
    num = {t: i for i, t in enumerate(trip)}
    gr = [gram(t) for t in trip]
    by = {}
    for i, g in enumerate(gr):
        by.setdefault(g, []).append(i)
    act = {k: [num[canon(o, *(np.array(m) @ ALL[list(t)]))[0]] for t in trip] for k, m in MOVES.items()}
    left = {(i, j) for i, g in enumerate(gr) for j in by.get(tuple(-x % 3 for x in g), [])}
    total, out = len(left), []
    while left:
        x = min(left)
        left.discard(x)
        cls, front = [x], [x]
        while front:
            i, j = front.pop()
            for y in [(j, i)] + [(p[i], p[j]) for p in act.values()]:
                if y in left:
                    left.discard(y)
                    cls.append(y)
                    front.append(y)
        out.append(cls)
    return trip, num, act, total, out


if __name__ == "__main__":
    o = orbits()
    print("orbits on V", o["V"][2], "| pairs", sum(len(t[2]) for t in o["a"].values()), "| triples", len(o["triples"]), "| sizes add to 3^24:", sum(t[3] for t in o["triples"]) == 3**24)
    trip, num, act, total, cls = flags(o)
    print("pairs of triples", total, "| classes of flags", len(cls))
    sys.stdout.flush()
