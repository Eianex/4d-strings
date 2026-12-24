"""Z6-I models on the invariant lattices of det 192: spectrum with all 22 left charges.

There the twist sends eight mutually orthogonal roots +-a_i of the left lattice L' to minus themselves
and nothing else is reversed: on the left it is the pure shift V = h + sum a_i / 4. So the gauge group
has rank 22 and level 1, and the rank-14 index of e6_z6i_index.py sees only part of the Cartan.
L' = N' without the plane K, L'* its projection. A charge is p = (p_I, y) with p_I in orthonormal
coordinates of the invariant space (14) and y_i = p.a_i, p^2 = p_I^2 + y^2 / 2. All in p^2 = 2:

    U    p in L',          p.V = 1/6 (two), -1/3 (one); p.V integer: gauge boson
    T1   p in L'* + V      one
    T2   p in L'* + 2V     1.5 - cos(6 pi p.V) / 2
    T3   p in L' + 3V      by p.V - 3 V^2 / 2 = 0, 1/3, 2/3 (table M3)

Class.spectrum(h) lifts the points of rank 14; `direct` enumerates in rank 22 without them.

prepare DIR            classes of h of each lattice (once), with e6_z6i_types.h_classes
check DIR STEP         comparison with e6_z6i_index, Green-Schwarz along 22 directions, `direct`
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODE ...
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import e6_z6i_index as zi
import e6_z6i_levels as lv
import e6_z6i_scan as sc
import e6_z6i_types as ty
import numpy as np

from strings4d import niemeier_e6 as ne
from strings4d.front_a3 import _lll
from strings4d.leech import _int_row_reduce

EPS = 1e-5
G24 = sc.G24
M3 = {0: 1, 1: 1, 2: 0}               # left-handed in T3 by 3 phi: the only table that passes `check`
TYPES = json.loads((Path(__file__).resolve().parents[1] / "data/e6_z6i_class.json").read_text())[
    "invariant lattices"]


def orbits(elems, index, gens, p):
    """e6_z6i_scan.orbits with less memory: same labels (least position of the orbit)."""
    n = len(elems)
    lab = np.arange(n, dtype=np.int32)
    for g in gens:
        q = np.empty(n, np.int32)
        for i in range(0, n, 40000):
            q[i:i + 40000] = index((elems[i:i + 40000] @ g.astype(np.int32)) % p)
        lab = link(lab, lab[q])
    return lab


def link(a, b):
    """Join the labels a and b position by position; each label is the least of its set."""
    root = np.arange(len(a), dtype=np.int32)
    while True:
        x, y = root[a], root[b]
        np.minimum.at(root, np.maximum(x, y), np.minimum(x, y))
        while True:
            r = root[root]
            if (r == root).all():
                break
            root = r
        if (root[a] == root[b]).all():
            return root[a]


sc.orbits = orbits


def reduce(b):
    u = np.array(_lll(b @ G24 @ b.T).tolist(), float)
    return u @ b


def kernel(m):
    """Integer rows x with x m = 0 (a primitive basis)."""
    _, u, r = _int_row_reduce(m.astype(int).astype(object).tolist())
    return np.array(u[r:], float)


def twist():
    t = np.zeros((24, 24))
    t[:6, 6:12] = t[6:12, :6] = t[12:18, 12:18] = np.eye(6)
    t[18:, 18:] = zi.FLIP
    return t


def whole(x):
    r = np.round(x)
    assert np.abs(x - r).max(initial=0) < 1e-4, "not integer"
    return r.astype(int)


def left_lattice(lat, case):
    """Basis of L' = N' without the plane K, from N and the extra shift alone."""
    n1, m = np.array(ne.niemeier_e6_basis().tolist(), float)[:, :24], lat.m
    if m > 1:                                                   # {n : n.delta integer} + Z delta
        v = whole(m * n1 @ G24 @ lat.delta)
        n1 = kernel(np.vstack([v[:, None], [[m]]]))[:, :24] @ n1
    nn = reduce(zi.hnf_basis(np.vstack([n1, lat.delta]), 36))
    assert round(np.linalg.det(nn @ G24 @ nn.T)) == 1
    k = np.zeros((2, 24))
    k[:, slice(12, 18) if case == "A" else slice(18, 24)] = zi.K
    big = reduce(kernel(whole(nn @ G24 @ k.T)) @ nn)
    assert big.shape == (22, 24) and round(np.linalg.det(big @ G24 @ big.T)) == 3
    return big


class Lift:
    """The lattices L', L'* of one type, split in 14 + 8."""

    def __init__(self, t):
        _, self.lat, self.case = lv.lattice(TYPES[t])
        lat = self.lat
        self.big = left_lattice(lat, self.case)
        self.dual = np.linalg.inv(self.big @ G24 @ self.big.T) @ self.big
        th = twist()
        j = reduce(kernel(whole((self.big @ th + self.big) @ G24 @ self.dual.T)) @ self.big)
        x = zi.short(j @ G24 @ j.T, np.zeros(8), 2.) @ j
        x = x[np.abs(np.einsum("ni,ij,nj->n", x, G24, x) - 2) < EPS]
        w = x @ np.random.default_rng(1).normal(size=24)
        self.al = x[w > 0]
        assert len(self.al) == 8, len(x)
        assert np.abs(self.al @ G24 @ self.al.T - 2 * np.eye(8)).max() < EPS
        self.rho = self.al.sum(0) / 4
        ey = whole(j @ G24 @ self.al.T)
        assert (((ey % 2 == 0).all(1)) | ((ey % 2 == 1).all(1))).all()
        assert round(np.linalg.det(j @ G24 @ j.T)) == 64             # so J = 2 D8* / sqrt 2
        # orthonormal coordinates of the invariant space
        ch = np.linalg.cholesky(G24)
        qi = np.linalg.qr((lat.b @ ch).T)[0]                         # 24 x 14
        self.to14 = ch @ qi
        self.basis = np.vstack([self.to14.T @ np.linalg.inv(G24), self.al / 2])  # back to 24
        self.proj22 = np.hstack([self.to14, G24 @ self.al.T])
        # basis d of I'* with the class of y mod J and the class modulo L' of a lift
        low = self.dual @ self.proj22
        self.keys = 36 * metric(low).T
        d = np.linalg.inv(lat.g) @ lat.b @ self.to14                  # rows: basis of I'*
        c = whole(low[:, :14] @ np.linalg.pinv(d))                    # projections in this basis
        h, u, r = _int_row_reduce(c.astype(object).tolist())
        assert r == 14
        h, u = np.array(h[:14], float), np.array(u[:14], float)
        assert abs(abs(np.linalg.det(h)) - 1) < EPS                   # I'* = projection of L'*
        lift = np.linalg.inv(h) @ u @ low                             # rows: lifts of d
        assert np.abs(lift[:, :14] - d).max() < EPS
        w = np.array(_lll(d @ d.T).tolist(), float)
        self.d, self.y = w @ d, whole(w @ lift[:, 14:])
        self.gd = self.d @ self.d.T
        self.di = np.linalg.pinv(self.d)
        zz = next(x for x in low if np.abs(low @ (metric(x)) - np.round(low @ metric(x))).max() > .1)
        self.z = zz                                                  # generator of L'* / L'
        self.cache = {}
        e = [(y,) for y in [np.zeros(8, int)]]
        ys = [y for (y,) in e]
        for i, k in itertools.combinations(range(8), 2):
            for s, t in itertools.product((1, -1), repeat=2):
                y = np.zeros(8, int)
                y[i], y[k] = s, t
                ys.append(y)
        for i in range(8):
            for s in (2, -2):
                ys.append(s * np.eye(8, dtype=int)[i])
        for i in itertools.combinations(range(8), 4):
            for s in itertools.product((1, -1), repeat=4):
                y = np.zeros(8, int)
                y[list(i)] = s
                ys.append(y)
        self.full = self.table(np.array(ys, float), 0.)
        hs = [np.array(s) / 2 for s in itertools.product((1, -1), repeat=8)]
        hs += [x * np.where(np.arange(8) == i, 3, 1) for x in hs for i in range(8)]
        self.half = self.table(np.array(hs), .5)

    @staticmethod
    def code(y):
        """Class of integer y modulo J: y mod 2 up to the complement."""
        b = (y % 2) @ (1 << np.arange(8))
        return np.minimum(b, 255 - b)

    def table(self, ys, off):
        """{y^2: {class of y - off: rows}}."""
        z = whole(ys - off)
        even = z.sum(1) % 2 == 0                                     # y in D8 (+ 1/2)
        out = {}
        for y, k in zip(ys[even], self.code(z[even]).tolist(), strict=True):
            out.setdefault(round(2 * float(y @ y)), {}).setdefault(k, []).append(y)
        return {n: {k: np.array(v) for k, v in t.items()} for n, t in out.items()}

    def points(self, a, h14):
        """p in L'* + a V with p^2 = 2."""
        c = (a * h14) @ self.di
        n = zi.short(self.gd, c - np.floor(c + 1e-7), 2.)
        p = n @ self.d
        k = whole(n - c)
        code = self.code(k @ self.y)
        left = np.round(4 * (2 - (p**2).sum(1)), 4)                  # 2 y^2 = 4 (2 - p_I^2)
        tab, out = self.half if a % 2 else self.full, []
        for x, z, s in zip(p, code.tolist(), left.tolist(), strict=True):
            y = tab.get(round(s), {}).get(z) if abs(s - round(s)) < 1e-3 else None
            if y is not None:
                out.append(np.hstack([np.repeat(x[None], len(y), 0), y]))
        return np.vstack(out) if out else np.zeros((0, 22))

    def inside(self, p, a, v):
        """p - a V in L', not only in L'*."""
        t = (p - a * v) @ metric(self.z)
        return np.abs(t - np.round(t)) < EPS

    def shift(self, h):
        """V in (14 | y) coordinates."""
        v = np.concatenate([h @ self.to14, np.full(8, .5)])
        back = h @ self.proj22
        assert np.abs(back[14:]).max() < EPS
        return v

    def states(self, v, pts):
        """{sector: (charges, left-handed fermions without gauginos)} and gauge roots."""
        q = v @ metric(v)
        vm = metric(v)
        u = pts[0]
        t = u @ vm % 1
        roots = u[np.minimum(t, 1 - t) < EPS]
        n = 2. * (np.abs(t - 1 / 6) < EPS) + (np.abs(t - 2 / 3) < EPS)
        out = {"U": (u[n > 0], n[n > 0]), "T1": (pts[1], np.ones(len(pts[1])))}
        out["T2"] = pts[2], np.round(1.5 - np.cos(6 * np.pi * (pts[2] @ vm)) / 2, 6)
        f = whole(3 * (pts[3] @ vm - 1.5 * q)) % 3
        n = np.array([M3[k] for k in f.tolist()], float)
        out["T3"] = pts[3][n > 0], n[n > 0]
        return out, roots

    def spectrum(self, h):
        h14 = h @ self.to14
        v, pts = self.shift(h), []
        for a in range(4):
            c = np.round(((a * h14) @ self.di) * 432).astype(int) % 432
            key = (a, c.tobytes())
            if a == 1 or key not in self.cache:
                p = self.points(a, h14)
                if a in (0, 3):
                    p = p[self.inside(p, a, v)]
                if a != 1:
                    if len(self.cache) > 40:
                        self.cache = {k: x for k, x in self.cache.items() if k[0] == 0}
                    self.cache[key] = p
            pts.append(p if a == 1 else self.cache[key])
        return self.states(v, pts)

    def direct(self, h):
        """The same by enumeration in rank 22, no splitting."""
        v = self.shift(h)
        low = self.dual @ self.proj22
        g = low @ np.diag([1.] * 14 + [.5] * 8) @ low.T
        w = np.array(_lll(g).tolist(), float)
        low, g = w @ low, w @ g @ w.T
        pts = []
        for a in range(4):
            c = a * v @ np.linalg.inv(low)
            n = zi.short(g, c - np.floor(c + 1e-7), 2.)
            p = n @ low
            p = p[np.abs((p @ np.diag([1.] * 14 + [.5] * 8) * p).sum(1) - 2) < EPS]
            pts.append(p[self.inside(p, a, v)] if a in (0, 3) else p)
        return self.states(v, pts)


def metric(x):
    """x -> x G for the coordinates (14 | y), G = (1, 1/2)."""
    return np.concatenate([x[..., :14], x[..., 14:] / 2], -1)


def net(sp, bas):
    """(charges, net left-handed number > 0) over all sectors; bas = Lift.keys: 36 p.b integer, so
    equal charges are never split by rounding."""
    q = np.vstack([a for a, _ in sp.values()])
    n = np.concatenate([b for _, b in sp.values()])
    if not len(q):
        return q, n
    k = whole(q @ bas) @ np.random.default_rng(4).integers(1, 2**40, 22)
    s = np.where(k < 0, -1, 1)                                     # one of each pair +-q
    q, n = q * s[:, None], n * s
    _, first, inv = np.unique(k * s, return_index=True, return_inverse=True)
    w = np.zeros(len(first))
    np.add.at(w, inv.ravel(), n)
    q, ok = q[first], np.abs(w) > EPS
    q, w = q[ok], w[ok]
    return q * np.sign(w)[:, None], np.abs(w)


def classes(d, t):
    return np.load(Path(d) / f"h{t}.npy") / 216


def prepare(d, which):
    Path(d).mkdir(exist_ok=True)
    for t in which:
        f = Path(d) / f"h{t}.npy"
        if f.exists():
            continue
        t0 = time.time()
        sp, lat, _ = lv.lattice(TYPES[t])
        hs = np.array([h for h, _ in ty.h_classes(sp, lat)])
        r = np.round(216 * hs)
        assert np.abs(216 * hs - r).max() < 1e-4
        assert len(hs) == TYPES[t]["classes of h"], (len(hs), TYPES[t])
        np.save(f, r.astype(np.int32))
        print(t, len(hs), round(time.time() - t0), "s", flush=True)


def check(d, step, deep=5):
    done, bad, gs, dirs = 0, Counter(), 0., 0
    for t in range(25, 46):
        if not (Path(d) / f"h{t}.npy").exists():
            continue
        x, t0 = Lift(t), time.time()
        hs = classes(d, t)
        for i in range(0, len(hs), step):
            h = hs[i]
            s, roots = x.spectrum(h)
            m = zi.Model(x.case, h, x.lat.delta, x.lat.m)
            m.dd = x.lat.d1
            old = m.chiral()
            for k in s:
                a = Counter()
                for v, n in zip(np.round(s[k][0][:, :14], 4).tolist(), s[k][1], strict=True):
                    a[tuple(z + 0. for z in v)] += n
                e = (old[k][0] @ np.eye(18)) if len(old[k][0]) else np.zeros((0, 18))
                # projected ambient charge (sum | block 2 | block 3) -> ambient invariant vector
                amb = np.hstack([e[:, :6] / 2, e[:, :6] / 2, e[:, 6:]]) @ x.to14
                b = Counter()
                for v, n in zip(np.round(amb, 4).tolist(), old[k][1], strict=True):
                    b[tuple(z + 0. for z in v)] += n
                near(a, b)
                bad[k] += sum(abs(v) for v in a.values())
            r14 = len(np.unique(np.round(roots[:, :14], 4), axis=0)) - bool(
                (np.abs(roots[:, :14]).max(1) < EPS).any())
            bad["roots"] += r14 != len(sc.unbroken(x.lat, h))
            q, n = net(s, x.keys)
            v = np.random.default_rng(i).normal(size=22)
            y = q @ metric(v)
            gs = max(gs, abs(n @ y**3 - n @ y * (v @ metric(v)) / 4) / max(1, n.sum()))
            done += 1
            if i == 0 and dirs < deep:
                dirs += 1
                s2, r2 = x.direct(h)
                same = len(r2) == len(roots) and all(sorted_rows(*s[k]) == sorted_rows(*s2[k])
                                                     for k in s)
                print("  direct rank-22 enumeration equal:", same, flush=True)
        print(t, "models so far", done, "differences by sector", dict(bad), "Green-Schwarz",
              f"{gs:.1e}", round(time.time() - t0), "s", flush=True)


def near(a, b):
    """a -= b with keys equal up to the last digit."""
    ka = np.array(list(a)) if a else np.zeros((0, 14))
    keys = list(a)
    for k, n in b.items():
        d = np.abs(ka - np.array(k)).max(1) if len(ka) else np.array([9.])
        if d.min() < 1e-3:
            a[keys[int(d.argmin())]] -= n
        else:
            a["missing"] = a.get("missing", 0) + (n if max(map(abs, k)) > 1e-3 else 0)
    for k in keys:
        if max(map(abs, k)) < 1e-3:                            # neutral in rank 14: not in the old one
            a[k] = 0


def sorted_rows(q, n):
    z = np.round(np.column_stack([q, n]), 3) + 0.
    return sorted(map(tuple, z.tolist()))


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare(sys.argv[2], [int(x) for x in sys.argv[3:]] or range(25, 46))
    else:
        check(sys.argv[2], int(sys.argv[3]))
