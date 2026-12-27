# ruff: noqa: E501
r"""Exact test for a geometric symmetry with W -> -W in the A2^3 class (task plane-exchange).

Right rotations that send the point group <theta, phi> to itself and keep the supercharge up to a phase: (Z6)^3 (turns of the planes) and the
exchange of planes 1 and 2. The 120-degree turns act trivially on L*/L; a half turn of plane i sends r_i -> -r_i; the exchange sends
r1 <-> r2 and phi -> 1/phi. dz1 dz2 dz3 gets det(action on L*/L) up to cube roots of 1. So W -> -W needs g in Aut(L), g nu = nu g, with
determinant -1 on L*/L = F3^3 and

    u g h = h  mod P_I(L*),     u g s = e s  mod I,     e = -1 if g exchanges r1, r2, else +1,     u in W^nu.

(u: Weyl elements that commute with nu.) Every g is a permutation of the blocks with diagram automorphisms, up to u. The test is exact: integers
over 864. For each orbit of blocks h is folded into the alcove of W^nu x T (T: projected roots), s follows, and the orbit of s mod Q
(Q: fixed roots) under the stabiliser of h is listed; its least element is the label of the pair.
Run: python FILE group | known OUT.json FILE.json...
"""

import itertools
import json
import sys
import time

import a2cubed_lattices as al
import numpy as np

U = 864
CAP = 180


def guard():
    if al.memory() > CAP:
        raise MemoryError(f"{al.memory():.0f} MB")


def whole(x, tol=1e-6):
    k = np.round(x)
    assert np.abs(x - k).max(initial=0) < tol
    return k.astype(np.int64)


def reduce_mod(v, m):
    """v modulo the integer lattice m (upper triangular, positive diagonal)."""
    v = v.copy()
    for i in range(len(m)):
        v = v - np.outer(v[:, i] // m[i, i], m[i]) if v.ndim == 2 else v - (v[i] // m[i, i]) * m[i]
    return v


def hnf(rows):
    b = al.lattice_basis(rows)
    b = np.array([r if r[i] > 0 else -r for i, r in enumerate(b)])
    assert b.shape[0] == b.shape[1]
    return b


class Block:
    """Pairs (h, s) on one orbit of blocks."""

    def __init__(self, lat, orb):
        self.orb, i, self.kind = orb, orb[0], lat.kinds[orb[0]]
        n, sl = al.RANK[self.kind], slice(lat.off[orb[0]], lat.off[orb[0] + 1])
        self.type = self.kind + ("s" if len(orb) == 2 else "o" if lat.sign[i] < 0 else "f")
        r = np.zeros((len(al.roots(self.kind)), 22))
        r[:, sl] = al.roots(self.kind)
        p = np.unique(np.round(2 * r @ lat.PI).astype(np.int64), axis=0)  # twice the projected roots
        c = np.random.default_rng(5).random(22) @ lat.gram
        self.v = p[p @ c > 0]
        self.gram = np.round(lat.gram).astype(np.int64)
        n2 = np.einsum("ni,ij,nj->n", self.v, self.gram, self.v)  # 4 v^2: 8, 4 or 2
        assert set(n2.tolist()) <= {8, 4, 2}
        self.co = self.v @ self.gram * (4 // (n2 // 2))[:, None] // 2  # x . (2 v / v^2) = x @ co
        assert np.array_equal(np.einsum("ni,ni->n", self.v, self.co), np.full(len(self.v), 4))
        rows = [r @ lat.PI] if len(orb) == 1 and lat.sign[i] < 0 else []
        fixed = r if self.type[1] == "f" else (r + r @ lat.nu if self.type[1] == "s" else r[np.abs(r @ lat.nu - r).max(1) < 1e-9])
        if self.type[1] == "o":  # the fixed sublattice of the root lattice, not only the fixed roots
            ker = al.kernel(np.round((lat.nu - np.eye(22))[sl, sl]).astype(int))
            z = np.zeros((len(ker), 22))
            z[:, sl] = ker
            fixed = z
        del rows
        # coordinates of the fixed weights: s = y X / 3 with X a basis of the dual side
        w = np.zeros((n, 22))
        w[:, sl] = np.linalg.inv(al.cartan(self.kind))
        w = fixed if self.type[1] == "o" else w if self.type[1] == "f" else w + w @ lat.nu
        self.X = whole(3 * w)  # 3 X
        self.pin = np.linalg.pinv(self.X.astype(float))
        self.Q = hnf(whole(3 * whole(3 * fixed) @ self.pin))  # Q in units of X / 3
        self.memo = {}

    def fold(self, h, s):
        """h, s in units 1/U."""
        for _ in range(100000):
            t = h @ self.co.T
            lo, hi = np.flatnonzero(t < 0), np.flatnonzero(t > U)
            if len(lo):
                j, k = lo[0], 0
            elif len(hi):
                j, k = hi[0], U
            else:
                return h, s, t
            h, s = h - self.half((t[j] - k) * self.v[j]), s - self.half((s @ self.co[j]) * self.v[j])
        raise RuntimeError("no alcove")

    @staticmethod
    def half(x):
        assert not (x % 2).any()
        return x // 2

    def label(self, h, s):
        key = h.tobytes() + s.tobytes()
        if key in self.memo:
            return self.memo[key]
        h, s, t = self.fold(h, s)
        wall = np.flatnonzero((t == 0) | (t == U))
        # reflections of the stabiliser on y (s = y X / 3): y -> y - (y . co) v
        y = whole(3 * s / U @ (3 * self.pin))
        mats = []
        for j in wall:
            m = self.X - np.outer(self.X @ self.co[j], self.v[j]) // 2
            assert not (np.outer(self.X @ self.co[j], self.v[j]) % 2).any()
            mats.append(whole(m @ self.pin))
        x = reduce_mod(y[None], self.Q)
        seen, x = {x[0].tobytes()}, x
        best = tuple(x[0].tolist())
        while len(x):
            new = []
            for m in mats:
                for z in reduce_mod(x @ m, self.Q):
                    b = z.tobytes()
                    if b not in seen:
                        seen.add(b)
                        new.append(z)
                        best = min(best, tuple(z.tolist()))
            x = np.array(new) if new else x[:0]
        self.memo[key] = tuple(h.tolist()), best
        if len(self.memo) > 15000:
            self.memo = {}
        guard()
        return tuple(h.tolist()), best


def _orbit(self, h, s, vs, one=False):
    """(folded h, all images of (s mod Q, vectors) under the stabiliser of h), or only the first image."""
    h, s, vs = h.copy(), s.copy(), [v.copy() for v in vs]
    while True:
        t = h @ self.co.T
        lo, hi = np.flatnonzero(t < 0), np.flatnonzero(t > U)
        if len(lo):
            j, k = lo[0], 0
        elif len(hi):
            j, k = hi[0], U
        else:
            break
        h = h - self.half((t[j] - k) * self.v[j])
        s, *vs = (x - self.half((x @ self.co[j]) * self.v[j]) for x in (s, *vs))
    wall = np.flatnonzero((t == 0) | (t == U))
    key = h.tobytes()

    def state(s, vs):
        y = reduce_mod(whole(3 * s / U @ (3 * self.pin))[None], self.Q)[0]
        return key + y.tobytes() + b"".join(v.tobytes() for v in vs)

    first = state(s, vs)
    if one:
        return first
    seen, todo = {first}, [(s, vs)]
    while todo:
        s, vs = todo.pop()
        for j in wall:
            x = [z - self.half((z @ self.co[j]) * self.v[j]) for z in (s, *vs)]
            b = state(x[0], x[1:])
            if b not in seen:
                seen.add(b)
                todo.append((x[0], x[1:]))
        if len(seen) % 512 == 0:
            guard()
    return seen


Block.orbit = _orbit


def group(lat):
    """All permutations of the simple roots by blocks that preserve L and commute with nu: (perm, sign, matrix on L*/L)."""
    n, perm, sign = len(lat.kinds), lat.perm, np.array(lat.sign)
    words = {tuple(x) for x in al.span3(lat.code).tolist()} if len(lat.code) else {(0,) * n}
    orbs, _ = lat.fixed_checks()
    kind = [(lat.kinds[o[0]], len(o), sign[o[0]] if len(o) == 1 else 0) for o in orbs]
    supp = {tuple(x > 0 for x in w) for w in words}
    out = []

    def signs(p):
        free = [o[0] for o in orbs]
        for e in itertools.product((1, -1), repeat=len(free)):
            s = np.ones(n, int)
            for i, x in zip(free, e, strict=True):
                s[i] = x
                if perm[i] != i:  # g nu = nu g on the pair
                    s[perm[i]] = x * sign[i] * sign[p[i]]
            if any(lat.kinds[i] == "8" and s[i] < 0 for i in range(n)):
                continue
            yield s

    for q in itertools.permutations(range(len(orbs))):
        if any(kind[i] != kind[j] for i, j in enumerate(q)):
            continue
        two = [i for i, o in enumerate(orbs) if len(o) == 2]
        for sw in itertools.product((0, 1), repeat=len(two)):
            t, p = dict(zip(two, sw, strict=True)), [0] * n
            for i, a in enumerate(orbs):
                b = orbs[q[i]]
                for x, y in zip(a, b[::-1] if t.get(i) else b, strict=True):
                    p[x] = y
            if any(tuple(w[p.index(i)] > 0 for i in range(n)) not in supp for w in lat.code):
                continue
            for s in signs(p):
                im = np.zeros_like(lat.code)
                for x in range(n):
                    im[:, p[x]] = s[x] * lat.code[:, x] % 3
                if all(tuple(w) in words for w in im.tolist()):
                    g = matrix(lat, p, s)
                    m = lat.cls(lat.R @ g)
                    m = np.where(m == 2, -1, m)
                    out.append((p, s, m))
    return out


def matrix(lat, p, s):
    g = np.zeros((22, 22), np.int64)
    for x, k in enumerate(lat.kinds):
        for u, v in enumerate(range(al.RANK[k]) if s[x] == 1 else al.FLIP[k]):
            g[lat.off[x] + u, lat.off[p[x]] + v] = 1
    assert np.array_equal(g @ lat.nu, lat.nu @ g)
    return g


def kind_of(m):
    """(exchange, half turns of planes 1, 2, 3) from the action on L*/L."""
    swap = m[0, 0] == 0
    a = (m[0, 1], m[1, 0]) if swap else (m[0, 0], m[1, 1])
    assert abs(m).sum() == 3 and all(a) and m[2, 2]
    return ("X" if swap else "1") + "".join("-" if x < 0 else "+" for x in (*a, m[2, 2]))


class Case:
    def __init__(self, c):
        d = c.get("432 delta")
        self.lat = lat = al.Lat(c["blocks"], c["code"], c["perm"], c["sign"], None if d is None else np.array(d) / 432)
        orbs, fixed = lat.fixed_checks()
        self.blocks = [Block(lat, o) for o in orbs]
        self.g = [(p, s, m, round(np.linalg.det(m)), matrix(lat, p, s)) for p, s, m in group(lat)]
        hg = {tuple(whole(U * 6 * lat.word(w) @ lat.PI)) for w in (al.span3(lat.dual))}
        keep, seen = [], set()
        for w in hg:  # one vector for each pattern of labels: P_I(w) modulo T
            v = np.array(w) // 6
            k = self.classes(v)
            if k not in seen:
                seen.add(k)
                keep.append(v)
        self.hg = keep
        self.sg = [np.zeros(22, np.int64)] + [whole(U * self.lift(w)) for w in fixed]

    def classes(self, v):
        """Label of a translation of h: h + v against h, on the origin (T acts trivially)."""
        z = np.zeros(22, np.int64)
        return tuple(b.fold(self.part(b, v), z)[0].tobytes() for b in self.blocks) if v.any() else ()

    def lift(self, w):
        """A vector of I with glue word w."""
        v = np.zeros(22)
        for b in self.blocks:
            i = b.orb[0]
            x = np.zeros(len(w), int)
            x[i] = w[i]
            y = self.lat.word(x)
            if len(b.orb) == 2:
                y = y + y @ self.lat.nu
            elif self.lat.sign[i] < 0:
                assert w[i] == 0
            v = v + y
        return v

    def part(self, b, v):
        z = np.zeros(22, np.int64)
        for i in b.orb:
            a = slice(self.lat.off[i], self.lat.off[i + 1])
            z[a] = v[a]
        return z

    def label(self, h, s):
        return tuple(b.label(self.part(b, h), self.part(b, s)) for b in self.blocks)

    def keeps(self, h, s, frame, found):
        """Of the symmetries found, those for which one u works for (h, s) and also fixes the vectors of `frame` (a, b, w, F): Y kept, colour not conjugated."""
        h, s = np.array(h) * (U // 432), np.array(s) * (U // 432)
        fr = np.array(frame) * (U // 432)
        want, out = [b.orbit(self.part(b, h), self.part(b, s), [self.part(b, v) for v in fr]) for b in self.blocks], []
        for k, p, sg, a, c in found:
            g = matrix(self.lat, p, sg)
            e = -1 if k[0] == "X" else 1
            h1, s1, f1 = h @ g + self.hg[a], e * (s @ g) + self.sg[c], fr @ g
            if all(b.orbit(self.part(b, h1), self.part(b, s1), [self.part(b, v) for v in f1], one=True) in w for b, w in zip(self.blocks, want, strict=True)):
                out.append((k, p, sg, a, c))
        return out

    def symmetries(self, h, s, dets=(-1,)):
        """All (g, e, glue of h, glue of s) that send (h, s) to itself. h, s in units 1/432. For dets = (1,) the identity must come out."""
        h, s = np.array(h) * (U // 432), np.array(s) * (U // 432)
        assert np.array_equal(h @ whole(self.lat.nu), h) and np.array_equal(s @ whole(self.lat.nu), s)
        me, out = self.label(h, s), []
        # s mod I does not see h: cheap pass first, block by block
        for p, sg, m, det, g in self.g:
            if det not in dets:
                continue
            e = -1 if m[0, 0] == 0 else 1
            h1, s1 = h @ g, e * (s @ g)
            for a, x in enumerate(self.hg):
                for c, y in enumerate(self.sg):
                    ok = True
                    for b, want in zip(self.blocks, me, strict=True):
                        if b.label(self.part(b, h1 + x), self.part(b, s1 + y)) != want:
                            ok = False
                            break
                    if ok:
                        out.append((kind_of(m), p, sg.tolist(), a, c))
        return out


def models(path, cases):
    d = json.load(open(path, encoding="utf8"))
    for x in d["models"]:
        key = x.get("key", f"content {x.get('content row')}")
        yield key, str(x["case"]), x["432 h"], x["432 s"], x


def load_cases():
    c = json.load(open("data/a2cubed_wide.json", encoding="utf8"))["cases"]
    b = json.load(open("data/a2cubed_definitions.json", encoding="utf8"))["cases"]
    for k in b.keys() & c.keys():
        assert all(b[k][t] == c[k][t] for t in ("blocks", "code", "perm", "sign")), k
    return b | c


def main_group():
    from collections import Counter

    for k, c in sorted(load_cases().items(), key=lambda t: int(t[0])):
        t = time.time()
        case = Case(c)
        n = Counter(kind_of(m) for _, _, m, _, _ in case.g)
        print(k, c["blocks"], [b.type for b in case.blocks], "r", case.lat.r, "group", len(case.g), "det -1:", sum(x[3] == -1 for x in case.g), dict(n),
              "glue h, s", len(case.hg), len(case.sg), f"{time.time() - t:.1f} s {al.memory():.0f} MB", flush=True)  # fmt: skip


def main_known(out, *files):
    from pathlib import Path

    cs, done, res = load_cases(), {}, json.load(open(out, encoding="utf8")) if Path(out).exists() else []
    for f in files:
        for key, ic, h, s, x0 in models(f, cs):
            if any(x["file"] == f.split("/")[-1] and x["key"] == key and x["h, s"] == [h, s] for x in res):
                continue
            if ic not in done:
                done = {ic: Case(cs[ic])}
            t = time.time()
            case = done[ic]
            one = case.symmetries(h, s, (1,))
            assert any(k == "1+++" for k, *_ in one)
            r = case.symmetries(h, s)
            fr = x0.get("432 frame a, b, w, F")
            sm = sorted({k for k, *_ in case.keeps(h, s, fr, r)}) if r and fr else []
            res.append({"file": f.split("/")[-1], "key": key, "case": ic, "h, s": [h, s], "det -1": len(r), "kinds": sorted({k for k, *_ in r}), "SM frame kept": sm if fr else None, "det +1": len(one), "det +1 kinds": sorted({k for k, *_ in one})})
            print(key, ic, "W -> -W:", len(r), sorted({k for k, *_ in r}), "SM frame:", sm if fr else None, "| det +1:", len(one), res[-1]["det +1 kinds"], f"{time.time() - t:.1f} s {al.memory():.0f} MB", flush=True)
            json.dump(res, open(out, "w", encoding="utf8"))


if __name__ == "__main__":
    main_group() if sys.argv[1] == "group" else main_known(*sys.argv[2:])
