# ruff: noqa: E501
"""Complete list of the R-symmetric sets inside every proton-protecting Z2 (task m1-m4-lists), faster than generic_count_protect.py and with the same tests.

For each Z2 of the protected list: every R character of order 3 inside it (generic_count_sets.level1), one representative under the hidden Weyl group, then D = 0 in the Cartan
charges.  A linear programme without solution gives a functional w (w.q >= 0 on the set, w.(-trace) < 0) that rules out at once every other set on its positive side.
Sets that a previous Z2 already gave are skipped.  Resumes from OUT.
Run: python FILE LABELS.pkl PROTECTED.pkl OUT.pkl WORST [SECONDS]
"""

import os
import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count, level1
from scipy.optimize import linprog


class Cuts:
    """Functionals that prove that a set has no D = 0."""

    def __init__(self, ct):
        self.q, self.t = ct.dq, ct.dt
        self.w, self.side = np.zeros((0, 22)), np.zeros((0, len(ct.neu)), bool)
        self.bad, self.off = self.side.copy(), self.side.copy()

    def new(self, on):
        """w with w.t = -1 and w.q >= 0 on the set, if there is one; among them, few fields on the wrong side (least sum of -w.q there): it then rules out many sets."""
        off = np.setdiff1d(np.arange(len(self.q)), on)
        k = len(off)
        a = np.r_[np.c_[-self.q[on], np.zeros((len(on), k))], np.c_[-self.q[off], -np.eye(k)]]
        o = linprog(np.r_[np.zeros(22), np.ones(k)], A_ub=a, b_ub=np.zeros(len(a)), A_eq=np.r_[self.t, np.zeros(k)][None], b_eq=[-1], bounds=[(None, None)] * 22 + [(0, None)] * k, method="highs")
        if o.status:
            return False
        o.x = o.x[:22]
        bad = self.q @ o.x < -1e-9  # fields on the wrong side: a set without them is ruled out
        self.w, self.side = np.vstack([self.w, o.x]), np.vstack([self.side, bad])
        return True

    def face(self, s0, s):
        """The set S0 has its largest D = 0 part S: w with w.t = 0, w.q = 0 on S and w.q > 0 on the rest of S0. It empties the same fields in every other set on its side."""
        rest = np.setdiff1d(s0, s)
        o = linprog(-self.q[rest].sum(0), A_ub=np.r_[-self.q[rest], self.q[rest]], b_ub=np.r_[np.zeros(len(rest)), np.ones(len(rest))], A_eq=np.r_[self.q[s], self.t[None]], b_eq=np.zeros(len(s) + 1), bounds=(None, None), method="highs")
        if o.status:
            return
        v = self.q @ o.x
        self.bad, self.off = np.vstack([self.bad, v < -1e-7]), np.vstack([self.off, v > 1e-7])

    def shrink(self, z, first=0):
        """Fields that cannot be on taken out of every row, with the faces from FIRST on."""
        z = z.copy()
        while True:
            n = 0
            for b, f in zip(self.bad[first:], self.off[first:], strict=True):
                hit = ~z[:, b].any(1)
                hit[hit] = z[np.ix_(hit, f)].any(1)
                if hit.any():
                    z[np.ix_(hit, f)] = False
                    n += 1
            if not n:
                return z

    def out(self, z, first=0):
        """Rows of the boolean table z ruled out by the functionals known (from FIRST on)."""
        r = np.zeros(len(z), bool)
        for s in range(first, len(self.side), 256):
            left = np.flatnonzero(~r)
            r[left] = ((z[left].astype(np.float32) @ self.side[s : s + 256].T.astype(np.float32)) == 0).any(1)
        return r


def weyl(ct, z):
    """Representative under the hidden Weyl group of every row: packed bits."""
    out = []
    for s in range(0, len(z), 20000):
        c = np.stack([np.packbits(z[s : s + 20000, w], axis=1) for w in ct.weyl], 1)
        assert c.shape[2] == 16
        c = c.reshape(-1, 16).copy().view(">u8").astype(np.uint64).reshape(-1, len(ct.weyl), 2)  # two numbers, first the larger digits: same order as the bytes
        hi = c[:, :, 0].min(1)
        lo = np.where(c[:, :, 0] == hi[:, None], c[:, :, 1], np.uint64(2**64 - 1)).min(1)
        out += [r.tobytes() for r in np.c_[hi, lo].astype(">u8")]
    return out


def broken(ct, z):
    """Rows of z that leave no U(1) acting on the matter (Count.leftover(on)[0] == 0), many at once with Gram matrices."""
    if not len(z):
        return np.zeros(0, bool)
    m = ct.m
    g = m.gauge.astype(float)
    g = g @ np.linalg.svd(g, full_matrices=False)[2][: np.linalg.matrix_rank(g, tol=1e-6)].T
    g = g / np.abs(g).max()
    ch = g[[j for j, t in enumerate(m.type) if t != "1"]]
    a = np.einsum("ni,nj->nij", g[ct.neu], g[ct.neu]).reshape(len(ct.neu), -1)
    out = []
    for s in range(0, len(z), 20000):
        k = (z[s : s + 20000].astype(float) @ a).reshape(-1, g.shape[1], g.shape[1])
        r = [(np.linalg.eigvalsh(x) > 1e-9).sum(1) for x in (k, k + ch.T @ ch)]
        out.append(r[1] - r[0] == 1)
    return np.concatenate(out)


def inside(ct, cuts, on, worst, done, stat):
    """The sets with D = 0 and no U(1) left of one Z2, not seen before."""
    n, bits = len(ct.neu), []
    for pos, on_ in level1(ct, worst, False, on, bulk=True):
        z = np.zeros((len(on_), n), bool)
        z[:, pos] = on_
        bits.append(np.packbits(z, axis=1))
    bits = np.concatenate(bits) if bits else bits
    stat["characters"] += len(bits)
    if not len(bits):
        return
    z = np.unpackbits(np.unique(bits.copy().view("V16").ravel()).view(np.uint8).reshape(-1, 16), axis=1)[:, :n].astype(bool)
    z = z[~cuts.out(z)]
    new = {}
    for k in weyl(ct, z):
        if k not in done:
            new[k] = 1
    stat["different"] += len(new)
    done |= set(new)
    if not new:
        return
    z = np.unpackbits(np.array([np.frombuffer(k, np.uint8) for k in new]), axis=1)[:, :n].astype(bool)
    if len(cuts.bad):
        y = cuts.shrink(z)
        same = (y == z).all(1)
        z, new = z[same], {}
        for k in weyl(ct, y[~same]):
            if k not in done:
                new[k] = 1
        done |= set(new)
        if new:
            z = np.vstack([z, np.unpackbits(np.array([np.frombuffer(k, np.uint8) for k in new]), axis=1)[:, :n].astype(bool)])
    few = broken(ct, z)
    stat["no U(1) left"] += int(few.sum())
    z = z[few]
    z = z[np.argsort(-z.sum(1), kind="stable")]  # large sets first: their functionals rule out the small ones
    while len(z):
        some, z = z[:200], z[200:]
        faces, sides = len(cuts.bad), len(cuts.side)
        for r in some:
            if len(cuts.side) > sides and cuts.out(r[None], sides)[0]:
                continue
            s0 = np.flatnonzero(r)
            if len(cuts.bad) > faces:
                s0 = np.flatnonzero(cuts.shrink(r[None], faces)[0])
            if len(s0) < r.sum() and ct.leftover(s0)[0]:
                continue
            stat["programmes"] += 1
            s = ct.cone(s0)
            if s is None:
                stat["no D = 0"] += 1
                cuts.new(s0)
                continue
            if len(s) < len(s0):
                cuts.face(s0, s)
                if ct.leftover(s)[0]:
                    continue
            if len(s) < r.sum():
                b = np.zeros((1, n), bool)
                b[0, s] = True
                k = weyl(ct, b)[0]
                if k in done:
                    continue
                done.add(k)
            stat["D = 0"] += 1
            yield [int(i) for i in s]
        if len(z):
            z = z[~cuts.out(z, sides)]
            if len(cuts.bad) > faces and len(z):
                y = cuts.shrink(z, faces)
                ch = (y != z).any(1)
                y = y[ch][np.array([k not in done and not done.add(k) for k in weyl(ct, y[ch])], bool)]
                z = np.vstack([z[~ch], y[broken(ct, y)]])


class Fast:
    """Count.massless and Count.count with all classes found in one go."""

    def __init__(self, ct):
        self.ct, m = ct, ct.m
        self.n, self.gen = len(m.x), ct.generators()
        gr = [np.array(r) for g in ct.gold.values() for r in g]
        at, self.gold = 2 * self.n, {}
        for k, g in ct.gold.items():
            self.gold[k] = np.arange(at, at + len(g))
            at += len(g)
        self.ng = len(gr)
        roots = [np.array(r) for r, _ in self.gen]
        self.rows = np.array([*m.x, *(m.t - m.x), *gr, *(m.t - g for g in gr), *roots, 0 * m.t, m.t], dtype=np.int64)
        self.root = np.arange(len(self.rows) - 2 - len(roots), len(self.rows) - 2)
        g = m.gauge[ct.neu].astype(float)
        g = g[:, np.abs(g).any(0)]
        self.g = g / np.abs(g).max()
        self.e = np.array([e for _, e in self.gen])

    def ids(self, b):
        a = self.rows.copy()
        for c, p in b:
            a -= (a[:, c] // p[c])[:, None] * np.array(p, dtype=np.int64)
        assert np.abs(a).max() < 1 << 40
        key = np.random.default_rng(3).integers(-(2**62), 2**62, a.shape[1], dtype=np.int64)
        with np.errstate(over="ignore"):
            return a @ key

    def massless(self, h):
        """{kind: pairs without mass at every degree}."""
        m, out = self.ct.m, {}
        for k, (a, c) in self.ct.blocks.items():
            a, c = np.array(a), np.array(c)
            ga, gc = (self.gold.get(m.type[z[0]], np.zeros(0, int)) for z in (a, c))
            v, first = np.unique(h[a], return_index=True)
            rank = 0
            for x, i in zip(v, first, strict=True):
                w = h[self.n + a[i]]
                rank += min(max((h[a] == x).sum() - (h[ga] == x).sum(), 0), max((h[c] == w).sum() - (h[gc] == w).sum(), 0))
            left = sum(max((h[a] == x).sum() - (h[ga] == x).sum(), 0) for x in v)
            out[k] = int(left - rank)
        return out

    def count(self, on, h):
        ct = self.ct
        z, t, cls = h[-2], h[-1], h[ct.neu]
        rng = np.random.default_rng(0)
        x = np.zeros(len(ct.neu), complex)
        x[list(on)] = np.exp(rng.normal(0, 0.3, len(on)) + 1j * rng.uniform(-np.pi, np.pi, len(on)))
        vt = cls == t
        n = int(vt.sum())
        hr = h[self.root]
        span, left, rank0 = [np.zeros((1, n), complex)], 0, 0
        for k in {int(z), *hr.tolist()}:
            es = self.e[hr == k]
            v = es @ x
            if k == z:
                v = np.vstack([(self.g * x[:, None]).T, v]) if len(v) else (self.g * x[:, None]).T
            u, s, _ = np.linalg.svd(v, full_matrices=True)
            r = int((s > 1e-8).sum())
            if k == z:
                rank0 = r
            if k == t:
                span.append(v[:, vt])
            for q in u[:, r:].T.conj():
                nc = self.g.shape[1] if k == z else 0
                e = np.tensordot(q[nc:], es, 1) if len(es) else np.zeros((len(x), len(x)), complex)
                if nc:
                    e = e + np.diag(self.g @ q[:nc])
                if np.abs(e).max() > 1e-7:
                    left += 1
                    span.append((e / np.abs(e).max()).T[:, vt])
        rel = int(np.linalg.matrix_rank(np.vstack(span), tol=1e-7)) if n else 0
        return {"F": n, "relations": rel, "D-flat": len(on) - rank0, "W": bool(z == t), "unbroken": left}


def main(path, prot, out, worst=1, most=1e9):
    t0, worst = time.time(), int(worst)
    ct = Count(Model(path))
    m, fast = ct.m, Fast(ct)
    sets = {}
    with open(prot, "rb") as h:
        for r in pickle.load(h):
            sets.setdefault(tuple(r["on"]), []).append(r)
    todo = sorted(sets.items(), key=lambda z: (min(r["safe"][2] for r in z[1]), -len(z[0])))
    res, done, first, cuts = [], set(), 0, Cuts(ct)
    if os.path.exists(out):
        with open(out, "rb") as h:
            res, done, first, cuts.w, cuts.side, cuts.bad, cuts.off = pickle.load(h)
    print(len(todo), "Z2, starting at", first, flush=True)
    for i, (on, rs) in enumerate(todo):
        if i < first:
            continue
        if time.time() - t0 > float(most):
            print("stopped by the clock at", i)
            return
        n = Counter()
        if sum(v for k, v in rs[0]["massless"].items() if k != "L") + max(rs[0]["massless"]["L"] - 1, 0) > worst:
            n["skipped: this Z2 alone already forbids more masses"] = 1  # fewer fields never allow more masses
            print("  ", i, len(on), rs[0]["massless"], "skipped", flush=True)
            continue
        for s in inside(ct, cuts, on, worst, done, n):
            b = m.lattice(ct.neu[s])
            h = fast.ids(b)
            k = fast.count(s, h)
            e = k["D-flat"] - k["F"] + k["relations"]
            n["excess >= 0"] += e >= 0
            if e < -8:
                continue
            res.append({"on": s, "massless": fast.massless(h), **k, "excess": e, "protector": i})
        print("  ", i, len(on), rs[0]["massless"], rs[0]["safe"], dict(n), "| functionals", len(cuts.w), len(cuts.bad), "sets kept", len(res), f"{time.time() - t0:.0f} s", flush=True)
        with open(out + ".tmp", "wb") as h:
            pickle.dump((res, done, i + 1, cuts.w, cuts.side, cuts.bad, cuts.off), h)
        os.replace(out + ".tmp", out)
    print("finished", f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
