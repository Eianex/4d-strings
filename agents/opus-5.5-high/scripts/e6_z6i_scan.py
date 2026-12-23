"""Classification of the Z6-I models with two exchanged E6 blocks (task z6i-class).

A model is (case, delta, h2, h3): case A or B (plane K in block 2 or 3), an extra order-2 shift delta
in I/2 (or none), and h = h2 + h3 with h2 in I'/2 and h3 in I/3, I' = invariant lattice after delta.
Two shifts h that differ by v in I'* with 2 v in L'* give the same twist. The 3-part h3 lives in
F_3^14 modulo one direction and the 2-parts in finite sets, so orbits are found by exact label
propagation under G = {diagonal W(E6), Weyl elements of the blocks that commute with the twist, -1}
and the stabiliser of delta in it (random Schreier generators: at worst some orbit is split).
For each class: roots, F with F^2 = 4 and F.h integer, readings (colour a, b; weak r; F), net index
from e6_z6i_index and the Green-Schwarz identity
    sum n (q.v)^3 = v^2 sum n (q.v) / 4   for a random v.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CASE LOG [index of delta class ...]
"""

import json
import sys
import time
from collections import Counter
from functools import lru_cache

import e6_next_class as nc
import e6_z6i_index as zi
import numpy as np

C = zi.C
CH = np.linalg.cholesky(C)
G24 = np.kron(np.eye(4), C)
EPS = 1e-6


def euclid(q):
    """Charges (exchanged sum | block 2 | block 3) -> orthonormal coordinates."""
    return np.hstack([q[:, :6] @ CH / np.sqrt(2), q[:, 6:12] @ CH, q[:, 12:] @ CH])


def proj(x):
    """Ambient 24 -> (sum, block 2, block 3 averaged)."""
    x = np.atleast_2d(x)
    return np.hstack([x[:, :6] + x[:, 6:12], x[:, 12:18], x[:, 18:] @ zi.HF])


def reflection(r):
    """Matrix of the reflection in the root r (rows = images)."""
    return np.eye(6) - np.outer(C @ r, r)


def generators(case):
    """24 x 24 matrices that commute with sigma, fix or reverse K, and preserve N."""
    out, one = [], np.eye(6)

    def add(*bl):
        m = np.zeros((24, 24))
        for i, b in enumerate(bl):
            m[6 * i:6 * i + 6, 6 * i:6 * i + 6] = b
        out.append(m)
    for i in range(6):
        s = reflection(np.eye(6)[i])
        add(s, s, one, one)
    roots = nc.ROOTS.astype(float)
    perp = np.abs(roots @ C @ zi.K.T).max(1) < EPS
    two, three = (perp, np.ones(72, bool)) if case == "A" else (np.ones(72, bool), perp)
    for r in roots[two]:
        add(one, one, reflection(r), one)
    for r in roots[three]:
        t = r @ zi.FLIP
        ip = r @ C @ t
        s = reflection(r)
        if ip > 1.5:
            add(one, one, one, s)
        elif abs(ip) < EPS:
            add(one, one, one, s @ reflection(t))
        else:
            add(one, one, one, s @ reflection(t) @ s)
    add(-one, -one, -one, -one)
    add(*[zi.FLIP] * 4)
    f = zi.FLIP
    for g in out:
        assert np.abs(g[18:, 18:] @ f - f @ g[18:, 18:]).max() < EPS
    return out


class Space:
    """I of a case, its basis, the generators in that basis, and I/p modulo the radical."""

    def __init__(self, case):
        self.case = case
        self.b, self.g = nc.lattice_i(nc.model(case), "Z6-I")
        self.co = G24 @ self.b.T @ np.linalg.inv(self.g)
        self.gens = []
        for m in generators(case):
            a = self.b @ m @ self.co
            r = np.round(a)
            if np.abs(a - r).max() < EPS and np.abs(self.b @ m - r @ self.b).max() < EPS:
                self.gens.append(r.astype(int))
        self.gens = [g for g in {g.tobytes(): g for g in self.gens}.values()]
        assert all((g @ np.round(self.g) @ g.T == np.round(self.g)).all() for g in self.gens)

    def digits(self, p):
        n = 14
        return (np.arange(p**n)[:, None] // p**np.arange(n)) % p


def orbits(elems, index, gens, p):
    """Labels of the orbits of vectors mod p (rows elems) under gens; index: rows -> position."""
    lab = np.arange(len(elems))
    perms = [index((elems @ g) % p) for g in gens]
    while True:
        old = lab
        for q in perms:
            lab = np.minimum(lab, lab[q])
            new = lab.copy()
            np.minimum.at(new, q, lab)
            lab = new
        if (lab == old).all():
            return lab


def delta_classes(sp):
    """Orbits of delta = c . b / 2, delta^2 even: [(c, orbit size, generators of the stabiliser)]."""
    e = sp.digits(2).astype(np.int32)
    w = 2 ** np.arange(14)
    lab = orbits(e, lambda x: x @ w, sp.gens, 2)
    norm = np.round(np.einsum("ni,ij,nj->n", e, sp.g, e)).astype(int) % 8
    out = []
    rng = np.random.default_rng(5)
    for r, size in zip(*np.unique(lab, return_counts=True), strict=True):
        if norm[r] % 4:
            continue
        even = e[r] * 1
        if norm[r]:                                        # another representative mod 2, if any
            cg = np.round(sp.g @ e[r]).astype(int) % 2
            if not cg.any():
                continue
            even[np.flatnonzero(cg)[0]] += 2
            assert np.round(even @ sp.g @ even) % 8 == 0
        # Schreier generators from random walks
        rep, word, todo = e[r], {int(r): np.eye(14, dtype=int)}, [int(r)]
        while todo:
            i = todo.pop()
            for g in sp.gens:
                j = int(((e[i] @ g) % 2) @ w)
                if j not in word:
                    word[j] = word[i] @ g
                    todo.append(j)
        st = {}
        for _ in range(400):
            i = list(word)[rng.integers(len(word))]
            g = sp.gens[rng.integers(len(sp.gens))]
            j = int(((e[i] @ g) % 2) @ w)
            s = word[i] @ g @ np.round(np.linalg.inv(word[j])).astype(int)
            st[s.tobytes()] = s
        gens = list(st.values())[:60]
        assert all(((rep @ s - rep) % 2 == 0).all() for s in gens)
        out.append((even, int(size), gens))
    return out


def three_parts(sp, gens):
    """Orbit representatives of h3 = c . b / 3 modulo I*, with 3 h3^2 integer: [(c, size)]."""
    inv = np.linalg.inv(sp.g)
    rad = next(np.round(3 * x).astype(int) % 3 for x in inv * 256 if np.abs(3 * x - np.round(3 * x)
               ).max() < 1e-4 and (np.round(3 * x) % 3).any())
    piv = int(np.flatnonzero(rad)[0])
    rad = rad * rad[piv] % 3                                       # rad[piv] = 1
    keep = [i for i in range(14) if i != piv]
    n = 3**13
    e = np.zeros((n, 14), np.int32)
    e[:, keep] = (np.arange(n)[:, None] // 3 ** np.arange(13)) % 3
    w = np.zeros(14, int)
    w[keep] = 3 ** np.arange(13)

    def index(x):
        return ((x - x[:, piv:piv + 1] * rad) % 3) @ w
    lab = orbits(e, index, gens, 3)
    g = np.round(sp.g).astype(int)
    out = []
    for r, size in zip(*np.unique(lab, return_counts=True), strict=True):
        if (e[r] @ g @ e[r]) % 3 == 0:
            out.append((e[r], int(size)))
    return out


class Lattice:
    """I', L' for a delta: 2-parts of h, F vectors, untwisted roots."""

    def __init__(self, sp, c):
        self.sp = sp
        self.delta = c @ sp.b / 2
        self.m = 2 if c.any() else 1
        b = sp.b
        if self.m == 2:
            odd = np.round(2 * b @ G24 @ self.delta).astype(int) % 2
            if odd.any():
                k = int(np.flatnonzero(odd)[0])
                b = np.array([x + b[k] * (o and i != k) for i, (x, o) in
                              enumerate(zip(b, odd, strict=True))])
                b[k] = 2 * sp.b[k]
            b = zi.hnf_basis(np.vstack([b, self.delta]), 18)
        self.b = b
        self.g = b @ G24 @ b.T
        self.det = round(np.linalg.det(self.g))
        self.dual = np.linalg.inv(self.g) @ b                      # basis of I'*
        self.model = zi.Model(sp.case, np.zeros(24), self.delta, self.m)
        self.d1 = round(np.sqrt(768 / self.det), 6)
        q, _, fx = zip(*[self.model.sector(0, k) for k in range(self.m)], strict=True)
        self.x, self.fixed = euclid(np.vstack(q)), np.concatenate(fx)
        self.qx = np.vstack(q)

    def two_parts(self):
        """h2 in I'/2 modulo {v in I'*: 2 v in L'*}, with 3 p^2 integer on I'* + h2."""
        out, seen = [], []
        g = np.round(self.g).astype(int)
        # v in I'* and v in I'/2: 2 v is in I', a sublattice of L'*. So the quotient is by I'* only.
        dual2 = np.linalg.inv(self.g) * 3                          # 2-part of I'* in basis b
        d = np.round(2 * dual2).astype(int) % 2 if np.abs(2 * dual2 - np.round(2 * dual2)
                                                          ).max() < 1e-6 else None
        assert d is not None, "I'* is not 2-elementary"
        # row-reduce d over F2
        rows = []
        for r in d:
            for t in rows:
                if r[np.flatnonzero(t)[0]]:
                    r = (r + t) % 2
            if r.any():
                p = np.flatnonzero(r)[0]
                rows = [(t + r) % 2 if t[p] else t for t in rows]
                rows.append(r)
        piv = [int(np.flatnonzero(t)[0]) for t in rows]
        free = [i for i in range(14) if i not in piv]
        for k in range(2 ** len(free)):
            c = np.zeros(14, int)
            c[free] = (k >> np.arange(len(free))) & 1
            # 3 (g + h2)^2 for g in the 2-part of I'*: enough on 0, generators and pairs
            t = [c] + [c + r for r in rows]
            if all((3 * x @ g @ x) % 4 == 0 for x in t) and all(
                    (6 * r @ g @ s) % 4 == 0 for r in rows for s in rows):
                out.append(c @ self.b / 2)
        self.free = len(free)
        return out

    def f_vectors(self):
        """All F in I' with F^2 = 4, orthonormal coordinates and ambient ones."""
        from strings4d.front_a3 import _lll
        u = np.array(_lll(self.g).tolist(), float)
        v = zi.short(u @ self.g @ u.T, np.zeros(14), 4.0) @ u
        n = np.einsum("ni,ij,nj->n", v, self.g, v)
        amb = v[np.abs(n - 4) < 1e-6] @ self.b
        return amb, euclid(proj(amb))


def unbroken(lat, h):
    """Charges (orthonormal) of the massless gauge bosons."""
    ph = lat.qx_h @ h if hasattr(lat, "qx_h") else phase(lat.qx, h)
    ok = np.where(lat.fixed, np.abs(ph - np.round(ph)), np.abs(2 * ph - np.round(2 * ph)) / 2) < EPS
    return np.unique(np.round(lat.x[ok], 7), axis=0)


def phase(q, h):
    s, y, z = h[:6], h[12:18], h[18:] @ zi.HF
    return q[:, :6] @ C @ s + q[:, 6:12] @ C @ y + q[:, 12:] @ C @ z


def label(rank, n):
    return "E6" if (rank, n) == (6, 72) else nc.name(rank, n)


def components(r):
    left, out = set(range(len(r))), []
    ip = r @ r.T
    while left:
        grp = [left.pop()]
        for i in grp:
            near = {j for j in left if abs(ip[i, j]) > EPS}
            left -= near
            grp += near
        x = r[sorted(grp)]
        top = max(np.einsum("ni,ni->n", x, x))
        out.append((np.linalg.matrix_rank(x, tol=1e-6), len(x), round(2 / top), x))
    return sorted(out, key=lambda t: t[:3])


def dominant(f, r):
    """Unique images of the rows f in the chamber of the root system r (orthonormal)."""
    if not len(r):
        return f
    v = np.random.default_rng(8).normal(size=18)
    pos = r[r @ v > 0]
    size = np.einsum("ni,ni->n", pos, pos)
    f = f.copy()
    while True:
        ip = f @ pos.T
        k = np.argmin(ip, 1)
        bad = np.flatnonzero(ip[np.arange(len(f)), k] < -EPS)
        if not len(bad):
            return np.unique(np.round(f, 6) + 0., axis=0)
        t = k[bad]
        f[bad] -= (2 * ip[bad, t] / size[t])[:, None] * pos[t]


def frames(r, f):
    """[(a, b, w, F)]: colour roots a, b and weak root w of level 2, one per orbit of the unbroken
    Weyl group: F dominant, a dominant for the stabiliser of F, b for that of F, a, and so on."""
    pos = r[r @ np.random.default_rng(8).normal(size=18) > 0]
    two = r[np.abs(np.einsum("ni,ni->n", r, r) - 1) < EPS]
    out = []

    def lead(x, sub):
        return x[(x @ sub.T > -EPS).all(1)] if len(sub) and len(x) else x
    for t in dominant(f, r) if len(two) > 7 else ():
        s0, tf = pos[np.abs(pos @ t) < EPS], two @ t
        one, zero = two[np.abs(tf - 1) < 1e-5], two[np.abs(tf) < 1e-5]
        for a in lead(one, s0):
            s1 = s0[np.abs(s0 @ a) < EPS]
            for b in lead(zero[np.abs(zero @ a + .5) < EPS], s1):
                s2 = s1[np.abs(s1 @ b) < EPS]
                ws = one[(np.abs(one @ a) < EPS) & (np.abs(one @ b) < EPS)]
                out += [(a, b, w, t) for w in lead(ws, s2)]
    return out


def net_index(m):
    """Unique charges (one of each pair +-q) and net left-handed number."""
    q, n = m.net()
    q = np.round(euclid(q), 6) + 0.
    u, inv = np.unique(np.vstack([q, -q]), axis=0, return_inverse=True)
    w = np.zeros(len(u))
    np.add.at(w, inv.ravel(), np.concatenate([n, -n]))
    keep = w > 1e-6
    assert np.abs(w - np.round(w)).max() < 1e-6, "index not integer"
    return u[keep], w[keep]


def gs_defect(q, n, basis):
    """Green-Schwarz defect along a random direction of the span of I (rows of basis, ambient)."""
    v = np.random.default_rng(3).normal(size=14) @ euclid(proj(basis))
    v = v / np.linalg.norm(v)
    y = q @ v
    return abs(n @ y**3 - n @ y / 4)


FAM = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L",
       (0, 0, 0, 6): "e"}


def reading(q, n, fr):
    a, b, r, f = fr
    lab = np.stack([2 * q @ a, 2 * q @ b, 2 * q @ r], 1)
    y = 6 * q @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
    return zi.content(np.round(lab).astype(int), y, n)


def bar(d):
    return {(k[1], k[0], k[2], -k[3] + 0): v for k, v in d.items()}


def canon(d):
    return min(tuple(sorted(d.items())), tuple(sorted(bar(d).items())))


@lru_cache(None)
def space(case):
    return Space(case)


def scan(case, log, only=None):
    sp = space(case)
    t0 = time.time()
    dcl = delta_classes(sp)
    print(case, len(sp.gens), "generators;", len(dcl), "classes of delta, sizes",
          [s for _, s, _ in dcl], round(time.time() - t0), "s", flush=True)
    for i, (c, size, stab) in enumerate(dcl):
        if only and i not in only:
            continue
        lat = Lattice(sp, c)
        h2 = lat.two_parts()
        h3 = three_parts(sp, stab)
        famb, feu = lat.f_vectors()
        stat = Counter()
        head = {"case": case, "delta class": i, "18 delta": np.round(18 * lat.delta).astype(int
                ).tolist(), "orbit": size, "det I": lat.det, "D1": lat.d1, "h2": len(h2),
                "h3 orbits": len(h3), "F": len(famb), "classes": len(h2) * len(h3)}
        print(json.dumps(head), round(time.time() - t0), "s", flush=True)
        seen = Counter()
        for c3, n3 in h3:
            for x2 in h2:
                h = x2 + c3 @ sp.b / 3
                r = unbroken(lat, h)
                fh = famb @ G24 @ h
                good = np.abs(fh - np.round(fh)) < EPS
                stat["F"] += bool(good.any())
                fr = frames(r, feu[good]) if good.any() else []
                if not fr:
                    continue
                stat["SM frame"] += 1
                m = zi.Model(case, h, lat.delta, lat.m)
                m.d1 = lambda: lat.d1
                q, n = net_index(m)
                if gs_defect(q, n, sp.b) > 1e-6 * max(1, n.sum()):
                    stat["GS fails"] += 1
                    continue
                comp = components(r)
                name = " x ".join(f"{label(*t[:2])}_{t[2]}" for t in comp)
                rows = {}
                for w in fr:
                    kind = tuple(next(label(*t[:2]) for t in comp
                                      if np.abs(t[3] - z).max(1).min() < 1e-5) for z in (w[0], w[2]))
                    key = (kind, canon(reading(q, n, w)))
                    rows.setdefault(key, w)
                for (kind, con), _ in rows.items():
                    d = dict(con)
                    sm = [d.get(k, 0) - bar(d).get(k, 0) for k in FAM]
                    exact = set(abs(x) for x in sm) == {3.} and set(d) <= {*FAM, *bar(FAM)}
                    stat["readings"] += 1
                    stat["exact 3"] += exact
                    stat[f"Q {int(abs(sm[0]))}"] += 1
                    if (kind, con, name) in seen:
                        continue
                    seen[kind, con, name] += 1
                    with open(log, "a") as fo:
                        fo.write(json.dumps({"case": case, "delta": i, "18 h": np.round(18 * h * 2
                                 ).astype(int).tolist(), "18 delta": head["18 delta"],
                                 "group": name, "kind": kind, "net": [[list(k), v] for k, v in con],
                                 "3 families": exact, "D1": lat.d1}) + "\n")
                    if exact:
                        print("  THREE", kind, name, flush=True)
        print("  ", dict(stat), "distinct", len(seen), round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    scan(sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3:]])
