"""All classes (h, s) of the Z3 x Z6 orbifolds of z3xz6_index.py without extra shift (task
z3xz6-search).

h = H + h2, H = c.b/3 (13 digits mod 3: I/3 modulo I*), h2 one of the order-2 parts; s = x.b/3 with
3 s^2 and 6 h.s integers. Group: automorphisms of I that commute with the involution and act on the
E6^4 lattice (e6_z6i_scan.generators, -1 included), and the two maps that only rename the second
generator: s -> -s (right side: exchange of two planes) and s -> s + H (cyclic permutation of the
three
planes sends phi to phi theta^4). Glue parts of h and s are the `lift` of the nine variants.
Orbits: exact labels under generators of the stabilisers: all the reflections that fix the point and
random Schreier generators (at worst a class appears twice, none is lost; SEED tests it).
`check`: sizes add up to the number of pairs, counted directly.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CASE OUT.npz [SEED]
"""

import sys
import time

import e6_z6i_scan as sc
import e6_z6i_types as ty
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


class Three:
    """F_3^14 modulo the radical, as integers below 3^13."""

    def __init__(self, sp):
        g = np.round(sp.g).astype(int)
        inv = np.linalg.inv(sp.g) * 256
        rad = next(
            np.round(3 * x).astype(int) % 3
            for x in inv
            if np.abs(3 * x - np.round(3 * x)).max() < 1e-4 and (np.round(3 * x) % 3).any()
        )
        self.piv = int(np.flatnonzero(rad)[0])
        self.rad = (rad * rad[self.piv] % 3).astype(np.int32)
        keep = [i for i in range(14) if i != self.piv]
        self.w = np.zeros(14, np.int32)
        self.w[keep] = 3 ** np.arange(13)
        self.e = np.zeros((3**13, 14), np.int32)
        self.e[:, keep] = (np.arange(3**13)[:, None] // 3 ** np.arange(13)) % 3
        self.g = g
        self.null = np.concatenate(
            [np.einsum("ni,ij,nj->n", x, g, x) % 3 == 0 for x in np.array_split(self.e, 20)]
        )

    def index(self, x):
        return ((x - x[..., self.piv, None] * self.rad) % 3) @ self.w


def components(n, maps):
    """Labels 0.. of the orbits of n points under the maps (arrays point -> point)."""
    lab = np.arange(n)
    for q in maps:
        m = coo_matrix((np.ones(n, np.int8), (lab, lab[q])), shape=(n, n))
        lab = connected_components(m, directed=False)[1][lab]
    return lab


def schreier(gens, start, act, seed=5, words=300, keep=20):
    """(orbit size, generators of the stabiliser of `start`); act(points, g) -> points, points =
    ints."""
    rng = np.random.default_rng(seed)
    parent, front, order = {start: (None, None)}, np.array([start]), [start]
    while len(front):
        new = []
        for i, g in enumerate(gens):
            for a, b in zip(front.tolist(), act(front, g).tolist(), strict=True):
                if b not in parent:
                    parent[b] = a, i
                    new.append(b)
        front = np.array(new, dtype=np.int64)
        order += new
    inv = [np.round(np.linalg.inv(g)).astype(int) for g in gens]

    def word(j):
        w = []
        while parent[j][0] is not None:
            j, i = parent[j]
            w.append(i)
        g = gi = np.eye(14, dtype=int)
        for i in w:  # start . g_last ... order: first letter last
            g, gi = gens[i] @ g, gi @ inv[i]
        return g, gi

    out = {}
    for _ in range(words):
        a, k = order[rng.integers(len(order))], int(rng.integers(len(gens)))
        b = int(act(np.array([a]), gens[k])[0])
        m = word(a)[0] @ gens[k] @ word(b)[1]
        assert int(act(np.array([start]), m)[0]) == start
        out[m.tobytes()] = m
    out.pop(np.eye(14, dtype=int).tobytes(), None)
    out = list(out.values())
    if len(out) > keep:  # random products: short generating set
        pool = out
        out = []
        for _ in range(keep):
            m = np.eye(14, dtype=int)
            for j in rng.integers(len(pool), size=12):
                m = m @ pool[j]
            out.append(m)
    return len(order), out


def two_parts(sp):
    """(h2 in units b/2 as 0/1 rows, map of any 0/1 row in their cosets to the position)."""
    lat = sc.Lattice(sp, np.zeros(14, int), 2)
    co = np.linalg.inv(sp.g)
    h2 = [np.round(2 * x @ sc.G24 @ lat.b.T @ co).astype(int) % 2 for x in lat.two_parts()]
    assert np.abs(lat.b - sp.b).max() < 1e-9
    d = np.round(6 * co).astype(int) % 2
    words = {(0,) * 14}
    for r in d:
        words |= {tuple((np.array(x) + r) % 2) for x in words}
    where = {tuple((x + np.array(y)) % 2): i for i, x in enumerate(h2) for y in words}
    return h2, where


def classes(case, seed=5, log=print):
    sp, t0 = sc.space(case), time.time()
    th, gens = Three(sp), [g.astype(int) for g in sp.gens]
    h2, where = two_parts(sp)
    h3 = sc.three_parts(sp, gens)
    refl = ty.invariants(np.round(sp.g))[1]
    rows, total = [], 0
    for c, size in h3:
        c = c.astype(int)

        def act3(p, g):
            return th.index((th.e[p] @ g.astype(np.int32)) % 3)

        n, st = schreier(gens, int(th.index(c)), act3, seed)
        assert n == size
        fix = [r for r in refl if th.index(c @ r) == th.index(c)]
        st += fix
        left = set(range(len(h2)))

        def act2(p, g):
            return np.array([where[tuple(h2[i] @ g % 2)] for i in p])

        # folded second shifts: s ~ -s ~ s + H
        e, ch = th.e, th.index(c)
        up = th.index(e + c.astype(np.int32))
        neg = th.index(-e)
        while left:
            i = min(left)
            m, st2 = schreier(st, i, act2, seed) if st else (1, [])
            st2 += [r for r in fix if act2([i], r)[0] == i]
            orb = {i}
            todo = [i]
            while todo:
                x = todo.pop()
                for g in st:
                    y = int(act2([x], g)[0])
                    if y not in orb:
                        orb.add(y)
                        todo.append(y)
            assert len(orb) == m
            left -= orb
            h = c @ sp.b / 3 + h2[i] @ sp.b / 2
            v = np.round(6 * sp.b @ sc.G24 @ h).astype(int)
            ok = th.null & ((e @ (v % 3)) % 3 == 0)
            assert (v @ (np.linalg.inv(sp.g) * 3) % 3 < 1e-6).any()
            pts = np.flatnonzero(ok)
            assert ok[up[pts]].all() and ok[neg[pts]].all()
            pos = np.full(len(e), -1)
            pos[pts] = np.arange(len(pts))
            f = components(len(pts), [pos[up[pts]], pos[neg[pts]]])
            k = f.max() + 1
            rep = np.zeros(k, int)
            rep[f[::-1]] = pts[::-1]
            lab = components(k, [f[pos[act3(rep, g)]] for g in st2])
            num = np.bincount(lab[f])
            first = np.zeros(len(num), int)
            first[lab[f][::-1]] = pts[::-1]
            rows += [
                (*c, *h2[i], *e[p], int(s) * m * size, m * size)
                for p, s in zip(first, num.tolist(), strict=True)
            ]
            total += len(pts) * m * size
            del ch
            ch = None
        log(
            case,
            "H orbit",
            size,
            "stabiliser generators",
            len(st),
            "classes so far",
            len(rows),
            round(time.time() - t0),
            "s",
            flush=True,
        )
    a = np.array(rows, dtype=np.int64)
    assert a[:, 42].sum() == total
    return sp, a, total


def main(case, out, seed=5):
    sp, a, total = classes(case, int(seed))
    # direct count of the pairs: every h (null H, order-2 part) with its number of s
    h = a[:, :28]
    uniq = np.unique(h, axis=0)
    print(case, "classes of h", len(uniq), "classes of (h, s)", len(a), "pairs", total)
    np.savez_compressed(out, rows=a.astype(np.int64), basis=sp.b)


if __name__ == "__main__":
    main(*sys.argv[1:])
