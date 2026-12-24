# ruff: noqa: E501
"""Classes (h, s) of one invariant lattice I' and a fast colour test (task z3xz6-delta).

Vectors are rows of integers in the basis b of I' (Frame.b). h = c.b/3 + d.b/2, s = x.b/3.
`Orbits`   the null vectors c of I'/3 I' modulo the radical (531441 or so) under the Weyl group of
           I', -1 and the diagram automorphisms that preserve I': label and parent of each one.
`Tables`   short vectors of the sectors. The set of a sector g depends only on its shift a_g (and on
           the order-2 part d in the sectors with nu), and a Weyl image of a shift gives the image of
           the set: so it is enumerated once per orbit, with zx.Model.points.
`Family`   the nine models (lift, torsion) of a class: sums of the net numbers over given weights.
"""

import itertools

import e6_z6i_index as zi
import e6_z6i_scan as sc
import numpy as np
import z3xz6_delta_model as dm
import z3xz6_index as zx
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def automorphisms(fr):
    """Automorphisms of I' that permute the simple roots (and are +-1 on their complement)."""
    g = fr.g
    gi = np.linalg.inv(g)
    # simple roots as coordinate rows, from the reflections: m = 1 - 2 g x x^T / x^2
    sim = []
    for m in fr.simple:
        a = np.eye(14) - m
        k = np.argmax(np.abs(a).sum(1))
        x = a[k] / np.gcd.reduce(np.round(a[k]).astype(int))
        n = x @ g @ x
        for t in (1.0, 0.5):  # norm 2, or norm 1 (half of a norm 4 vector)
            y = x * t
            if abs(y @ g @ y - 2) < 1e-6 or abs(y @ g @ y - 1) < 1e-6:
                break
        assert abs(n * t * t - 2) < 1e-6 or abs(n * t * t - 1) < 1e-6
        sim.append(y)
    # signs so that the products are <= 0
    r = np.array(sim)
    e = r @ np.linalg.cholesky(g)
    done, todo = {0}, [0]
    left = set(range(1, len(r)))
    while todo or left:
        if not todo:
            i = left.pop()
            done.add(i)
            todo.append(i)
        i = todo.pop()
        for j in list(left):
            t = e[i] @ e[j]
            if abs(t) > 1e-6:
                if t > 0:
                    e[j], r[j] = -e[j], -r[j]
                left.discard(j)
                done.add(j)
                todo.append(j)
    ip = np.round(4 * r @ g @ r.T).astype(int)
    assert (ip[~np.eye(len(r), dtype=bool)] <= 0).all()
    # complement
    _, s, v = np.linalg.svd(e)
    k = int((s > 1e-6).sum())
    assert k == len(r)
    comp = v[k:]
    out = []

    def extend(perm):
        i = len(perm)
        if i == len(r):
            yield tuple(perm)
            return
        for j in range(len(r)):
            if (
                j not in perm
                and ip[i, i] == ip[j, j]
                and all(ip[i, a] == ip[j, b] for a, b in enumerate(perm))
            ):
                yield from extend([*perm, j])

    ch = np.linalg.cholesky(g)
    for perm in extend([]):
        for sg in itertools.product((1, -1), repeat=len(comp)):
            src = np.vstack([e, comp])
            to = np.vstack([e[list(perm)], comp * np.array(sg)[:, None] if len(comp) else comp])
            t = np.linalg.solve(src, to)  # row vectors: x -> x t
            m = ch @ t @ np.linalg.inv(ch)
            if np.abs(m - np.round(m)).max() < 1e-6:
                m = np.round(m).astype(int)
                assert (m @ g @ m.T == g).all()
                if (m != np.eye(14, dtype=int)).any():
                    out.append(m)
    assert np.abs(gi @ g - np.eye(14)).max() < 1e-6
    return out


class Orbits:
    def __init__(self, fr, outer=True):
        self.fr, self.g = fr, fr.g
        self.outer = automorphisms(fr) if outer and len(fr.simple) >= 13 else []
        gens = [*fr.simple, *self.outer[:40], -np.eye(14, dtype=int)]
        self.gens = [np.round(m).astype(int) for m in gens]
        self.inv = [np.round(np.linalg.inv(m)).astype(int) for m in self.gens]
        rad = fr.rad
        self.piv = int(np.flatnonzero(rad)[0])
        self.rad = rad * rad[self.piv] % 3
        keep = [i for i in range(14) if i != self.piv]
        self.pw = np.zeros(14, np.int64)
        self.pw[keep] = 3 ** np.arange(13)
        self.keep = keep
        null = []
        for lo in range(0, 3**13, 30000):
            k = np.arange(lo, min(lo + 30000, 3**13))
            e = self.digits(k)
            null.append(k[np.einsum("ni,ni->n", e @ self.g, e) % 3 == 0])
        self.code = np.concatenate(null).astype(np.int32)  # sorted
        self.where = np.full(3**13, -1, np.int32)
        self.where[self.code] = np.arange(len(self.code))
        self.bfs()

    def digits(self, k):
        e = np.zeros((len(k), 14), np.int64)
        e[:, self.keep] = (np.asarray(k)[:, None] // 3 ** np.arange(13)) % 3
        return e

    def index(self, x):
        """Code (0 .. 3^13 - 1) of integer rows x, modulo 3 and the radical."""
        x = np.asarray(x)
        return ((x - x[..., self.piv, None] * self.rad) % 3) @ self.pw

    def image(self, pos, m):
        out = np.empty(len(pos), np.int32)
        for i in range(0, len(pos), 30000):
            out[i : i + 30000] = self.where[
                self.index(self.digits(self.code[pos[i : i + 30000]]) @ m)
            ]
        return out

    def bfs(self):
        n = len(self.code)
        self.label = np.full(n, -1, np.int32)
        self.parent = np.full(n, -1, np.int32)
        self.step = np.full(n, -1, np.int16)
        self.reps, self.size = [], []
        seed = 0
        while True:
            while seed < n and self.label[seed] >= 0:
                seed += 1
            if seed == n:
                break
            k = len(self.reps)
            self.label[seed], front, size = k, np.array([seed], np.int32), 1
            while len(front):
                new = []
                for i, m in enumerate(self.gens):
                    j = self.image(front, m)
                    ok = self.label[j] < 0
                    j, f = j[ok], front[ok]
                    self.label[j], self.parent[j], self.step[j] = k, f, i
                    new.append(np.unique(j))
                front = np.concatenate(new)
                size += len(front)
            self.reps.append(seed)
            self.size.append(size)
        assert sum(self.size) == n

    def word(self, pos):
        """(m, m^-1): representative @ m = the vector number pos (mod 3 and radical)."""
        path = []
        while self.parent[pos] >= 0:
            path.append(self.step[pos])
            pos = self.parent[pos]
        m = mi = np.eye(14, dtype=int)
        for i in reversed(path):
            m, mi = m @ self.gens[i], self.inv[i] @ mi
        return m, mi

    def stabiliser(self, k, seed=5, words=60):
        """Generators of the stabiliser of representative k: reflections and Schreier elements."""
        rep = self.digits(self.code[[self.reps[k]]])[0]
        code = self.code[self.reps[k]]
        out = {m.tobytes(): m for m in self.fr.refl if self.index(rep @ m) == code}
        fixed = len(out)
        pos, rng = np.flatnonzero(self.label == k), np.random.default_rng(seed)
        for _ in range(words):
            a, i = int(rng.choice(pos)), int(rng.integers(len(self.gens)))
            b = int(self.image(np.array([a]), self.gens[i])[0])
            m = self.word(a)[0] @ self.gens[i] @ self.word(b)[1]
            assert self.index(rep @ m) == code
            out[m.tobytes()] = m
        out.pop(np.eye(14, dtype=int).tobytes(), None)
        return list(out.values()), fixed


class TwoParts:
    """The 28 order-2 parts d (0/1 rows) and the class of any 0/1 row."""

    def __init__(self, fr):
        co = np.linalg.inv(fr.g)
        self.rows = [
            np.round(2 * x @ sc.G24 @ fr.b.T @ co).astype(int) % 2 for x in fr.lat.two_parts()
        ]
        dual = np.round(6 * co).astype(int) % 2  # 2-part of I'*
        words = {(0,) * 14}
        for r in dual:
            words |= {tuple((np.array(x) + r) % 2) for x in words}
        self.where = {
            tuple((x + np.array(y)) % 2): i for i, x in enumerate(self.rows) for y in words
        }

    def __call__(self, x):
        return self.where[tuple(np.asarray(x) % 2)]


class Tables:
    def __init__(self, orb, two, limit=30000):
        self.orb, self.two, self.fr = orb, two, orb.fr
        z = np.zeros(24)
        self.plain = dm.Model(self.fr, z, z)
        self.back = self.fr.eb.T @ np.linalg.inv(self.fr.g)
        self.store, self.limit = {}, limit

    def make(self, kind, c, d):
        shift = zx.vec(c @ self.fr.b / 3 + 3 * d @ self.fr.b / 2)
        q, fx = self.plain.points(kind, shift)
        e = sc.euclid(q) if len(q) else np.zeros((0, 18))
        x = 6 * e @ self.back
        y = np.round(x).astype(np.int8)
        assert np.abs(x - y).max(initial=0) < 1e-3 and np.abs(x).max(initial=0) < 127
        return y, fx

    def get(self, trivial, pos, d=None):
        """(6 x coordinates of the points, fixed) of a sector with shift number pos (position in
        orb.code), order-2 part number d (None: no nu); trivial: g = 1."""
        k = self.orb.label[pos]
        m, mi = self.orb.word(pos)
        rep = self.orb.digits(self.orb.code[[self.orb.reps[k]]])[0]
        if d is None:
            key, kind, dd = (k, trivial), "U" if trivial else "2", np.zeros(14, int)
        else:
            i = self.two(self.two.rows[d] @ mi)
            key, kind, dd = (k, trivial, i), "3" if trivial else "1", self.two.rows[i]
        if key not in self.store:
            if len(self.store) > self.limit:
                self.store.clear()
            self.store[key] = self.make(kind, rep, dd)
            if sum(len(x.cache) for x in vars(zi).values() if isinstance(x, zi.Coset)) > 4000:
                zx.free_memory()
        y, fx = self.store[key]
        return y.astype(np.int64) @ m, fx


class Family:
    """One class: c, d (number), x with h = c.b/3 + d.b/2, s = x.b/3."""

    def __init__(self, tab, c, d, x, cache=None):
        self.tab, self.c, self.d, self.x = tab, np.asarray(c), d, np.asarray(x)
        self.cache = {} if cache is None else cache
        fr, dd = tab.fr, tab.two.rows[d]
        self.h, self.s = self.c / 3 + dd / 2, self.x / 3
        # coordinates of h, s, H, S of the three lifts
        self.lifts = []
        for e in (0, 1, -1):
            h = self.h + e * 4 * fr.rad / 3
            hh, ss = 4 * h, 4 * self.s
            ip = [3 * a @ fr.g @ b for a, b in ((hh, hh), (hh, ss), (ss, ss))]
            assert np.abs(np.array(ip) / 2 - np.round(np.array(ip) / 2)).max() < 1e-6
            # the tables depend on ip mod 6 only (test: reduced)
            tabs = [zx.tables(*[round(t) % 6 for t in ip], k) for k in range(3)]
            self.lifts.append((h, hh, ss, tabs))

    def ambient(self, lift):
        return self.lifts[lift][0] @ self.tab.fr.b, self.s @ self.tab.fr.b

    def points(self, g, eps):
        key = g, eps
        if key not in self.cache:
            orb = self.tab.orb
            pos = orb.where[orb.index(g[0] * self.c + g[1] * self.x)]
            out = self.tab.get(g == (0, 0), pos, self.d if eps else None)
            if g[1]:
                return out
            self.cache[key] = out
        return self.cache[key]

    def counts(self, pick):
        """Array (3 lifts, 3 torsions, k): sum over the charges of n(q) pick(q); pick: 6 x
        coordinates -> (n, k), odd in q."""
        out, gm = 0.0, self.tab.fr.g
        r1 = 4 * self.tab.fr.rad / 3
        for g in zx.HALF:
            for eps in (0, 1):
                q, fx = self.points(g, eps)
                if not len(q):
                    continue
                w = pick(q)
                use = (w != 0).any(1)
                if not use.any():
                    continue
                w, qg, fx = w[use], q[use] @ gm / 6, fx[use]
                res = np.zeros((3, 3, w.shape[1]))
                for i, (h, hh, ss, tabs) in enumerate(self.lifts):
                    a = g[0] * hh + g[1] * ss
                    sh = (a + 3 * eps * h) @ gm
                    n3 = []
                    for v, off in (
                        (r1, sh @ r1),
                        (hh, (a + 1.5 * eps * h) @ gm @ hh),
                        (ss, (a + 1.5 * eps * h) @ gm @ ss),
                    ):
                        t = 3 * (qg @ v - off)
                        u = np.round(t)
                        assert np.abs(t - u).max() < 1e-4, "phase not a cube root"
                        n3.append(u.astype(int) % 3)
                    f = np.full(len(w), 0.5 if g == (0, 0) else 1.0)
                    if not eps:
                        nu = qg @ (3 * h)
                        f *= np.where(fx, np.abs(nu - np.round(nu)) < 1e-4, 0.5)
                    for k in range(3):
                        res[i, k] = (tabs[k][g][n3[0], n3[1], n3[2]] * f) @ w
                out = out + res
        return out if np.ndim(out) else np.zeros((3, 3, 1))


def components(n, maps):
    lab = np.arange(n)
    for q in maps:
        m = coo_matrix((np.ones(n, np.int8), (lab, lab[q])), shape=(n, n))
        lab = connected_components(m, directed=False)[1][lab]
    return lab


def h_classes(orb, two):
    """[(number of the c orbit, c, d, size of the h orbit, stabiliser generators)]."""
    out = []
    for k, r in enumerate(orb.reps):
        st, _ = orb.stabiliser(k)
        c = orb.digits(orb.code[[r]])[0]
        perm = [np.array([two(x @ m) for x in two.rows]) for m in st]
        lab = components(len(two.rows), perm)
        for t in range(lab.max() + 1):
            orbit = np.flatnonzero(lab == t)
            i = int(orbit[0])
            # Schreier generators of the stabiliser of i inside <st>
            par = {i: np.eye(14, dtype=int)}
            todo = [i]
            while todo:
                a = todo.pop()
                for m, p in zip(st, perm, strict=True):
                    if int(p[a]) not in par:
                        par[int(p[a])] = par[a] @ m
                        todo.append(int(p[a]))
            gen = {}
            for a in par:
                for m, p in zip(st, perm, strict=True):
                    x = par[a] @ m @ np.round(np.linalg.inv(par[int(p[a])])).astype(int)
                    gen[x.tobytes()] = x
            gen.pop(np.eye(14, dtype=int).tobytes(), None)
            gen = list(gen.values())
            fix = (
                [m for m in orb.fr.refl if any((m == x).all() for x in gen)]
                if len(gen) > 60
                else []
            )
            rng = np.random.default_rng(3)
            if len(gen) > 60:
                gen = fix + [gen[j] for j in rng.choice(len(gen), 40, replace=False)]
            out.append((k, c, i, orb.size[k] * len(orbit), gen))
    return out


def s_classes(orb, two, c, d, gens):
    """(representatives x (rows), numbers of s in each class) for h = c.b/3 + d.b/2."""
    hc = 2 * c + 3 * two.rows[d]  # 6 h
    if not hasattr(orb, "all"):
        orb.all = np.empty((len(orb.code), 14), np.int8)
        for i in range(0, len(orb.code), 30000):
            orb.all[i : i + 30000] = orb.digits(orb.code[i : i + 30000])
    ok = np.zeros(len(orb.code), bool)
    v = orb.g @ hc % 3  # 6 h.s = hc g x / 3
    for i in range(0, len(ok), 30000):
        ok[i : i + 30000] = orb.all[i : i + 30000] @ v % 3 == 0
    pts = np.flatnonzero(ok).astype(np.int32)
    pos = np.full(len(orb.code), -1, np.int32)
    pos[pts] = np.arange(len(pts))

    def act(p, f):
        out = np.empty(len(p), np.int32)
        for i in range(0, len(p), 30000):
            out[i : i + 30000] = pos[orb.where[orb.index(f(orb.all[p[i : i + 30000]].astype(int)))]]
        assert out.min(initial=0) >= 0
        return out

    f = components(len(pts), [act(pts, lambda e: e + c), act(pts, lambda e: -e)])
    rep = np.zeros(f.max() + 1, np.int64)
    rep[f[::-1]] = pts[::-1]
    lab = np.arange(len(rep))
    for m in gens:
        lab = lab_join(lab, f[act(rep, lambda e, m=m: e @ m)])
    num = np.bincount(lab[f])
    first = np.zeros(len(num), np.int64)
    first[lab[f][::-1]] = pts[::-1]
    return orb.all[first].astype(int), num


def lab_join(lab, q):
    """Joins i with q[i]; lab: labels so far."""
    n = len(lab)
    m = coo_matrix((np.ones(n, np.int8), (lab, lab[q])), shape=(n, n))
    return connected_components(m, directed=False)[1][lab]
