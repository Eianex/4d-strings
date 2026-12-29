# ruff: noqa: E501, E741
r"""One more order-3 shift s on the five strings of z4r-build with the three families alike: every s, every torsion, net number of quark doublets  (task z4r-shift, step 1)

Added element phi = (shift s | right turn (1/3, -1/3, 0)) ("turn", the class of M6) or (shift s | no turn) ("pure").  Spectrum: a2cubed_index.py; the sum over momenta is done by z4r_shift_count.cpp, orbit by orbit of blocks.
Output: the (h, s, kappa) where some pair SU(3) x SU(2) of simple factors of equal level has three net families for some Y with k_Y / k_2 <= 2.75.
Run: python FILE PARENTS.json LIB.so OUT.npz-prefix turn|pure [parent numbers]
"""
import ctypes
import inspect
import itertools
import json
import sys
import textwrap
import time

import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np
import z4r_shift_list as zl
from z4r_build_index import algebra

SEC = [(*g, e) for g in ai.HALF for e in (0, 1)]
ANG = ai.ANG.copy()


KMAX = 2.75                                                                   # largest k_Y / k_2: above it the forces ask for 1/alpha < 14 (table of forces-filter.md)
SOLVE = ai.Index.solve
PURE = 1                                                                      # power of e(s.chi) in the one phase that is not derived; fixed by real whole numbers and by the 18-element engine


def turn(kind):
    """"turn": phi as in a2cubed_index.py.  "pure": phi does not move the right side; then theta^3 phi has other angles in planes 1 and 2 and its first constant is the plain product of sines."""
    ai.ANG, ai.Index.solve = ANG.copy(), SOLVE
    if kind == "pure":
        ai.ANG[1] = 0
        src = textwrap.dedent(inspect.getsource(SOLVE))
        x = "f[0][0] * f[1][0] * f[2] * ph * sign"
        assert src.count(x) == 1
        src = src.replace(x, "np.array([np.prod([2j * np.sin(np.pi * z) for z in np.array([m, 0, 1]) @ ANG]), 0, 0]) * ph * PHASE(self)")
        space = ai.__dict__
        space["PHASE"] = lambda s: ai.e(PURE * float(s.lat.ip(s.s, s.lat.chi)))
        exec(src.replace("def solve(", "def solve_pure("), space)
        ai.Index.solve = space["solve_pure"]


class Fake(ai.Index):
    """Constants only, from the inner products."""

    def check(self):
        pass


class Scan:
    def __init__(self, lat, h, lib):
        self.lat, self.h, self.lib = lat, np.array(h, float), lib
        self.bl, opt = zl.shifts(lat, h)
        self.opt = [o[0] for o in opt]
        self.no = len(self.bl)
        self.orbs, self.fixed = lat.fixed_checks()
        self.form = np.array([{"8": 0, "6": 4, "2": 2}[k] for k in lat.kinds])
        self.items()
        self.combos()

    def blockwise(self, o, a, eps):
        """All vectors of the weight lattice (eps = 0) or of its projection on orbit o, plus a, of norm <= 2 (or 2 - n / 8): vectors, classes per block."""
        lat, orb = self.lat, self.orbs[o]
        if eps:
            top = 2 - lat.n / 8
            t = np.zeros(22)
            for i in orb:
                sl = slice(lat.off[i], lat.off[i + 1])
                t[sl] = a[sl]
            red = lat.reduce_orbit(orb, t)
            size = float(lat.ip(red, red))
            x, c = lat.proj_points(orb, al.grid((top**0.5 + size**0.5) ** 2))
            y = x + red
            n2 = np.einsum("ni,ij,nj->n", y, lat.gram, y)
            k = n2 <= top + 1e-6
            cl = np.zeros((k.sum(), len(lat.kinds)), int)
            cl[:, orb[0]] = c[k]
            return y[k], n2[k], cl
        acc, n2, cl = np.zeros((1, 22)), np.zeros(1), np.zeros((1, len(lat.kinds)), int)
        for i in orb:
            sl = slice(lat.off[i], lat.off[i + 1])
            y, m, c = lat.block(i, tuple(np.round(a[sl] * 1e9).astype(np.int64)), 2.0)
            u, v = np.nonzero(n2[:, None] + m[None] <= 2 + 1e-6)
            z = acc[u].copy()
            z[:, sl] = y[v]
            cl = cl[u].copy()
            cl[:, i] = c[v]
            acc, n2 = z, n2[u] + m[v]
        return acc, n2, cl

    def items(self):
        lat, h = self.lat, self.h
        A0, A2 = 4 * h + 2 * lat.chi, 3 * h + lat.chi
        P = {k: [] for k in ("nrm", "glue", "cls", "fix", "w", "s", "n", "l3", "l2", "u", "qn")}
        self.start, self.n3, self.n2, self.name, self.B, lev3, lev2 = [0], [], [], [], [], [], []
        rt = ai.static_roots(lat)
        fx = np.abs(rt @ lat.nu - rt).max(1) < 1e-6
        t = np.where(fx, lat.ip(rt, h), lat.ip(rt, 2 * h + lat.chi))
        rt = rt[np.abs(t - np.round(t)) < 1e-5]
        code = lat.code
        back = np.linalg.inv(lat.chol)
        for o, orb in enumerate(self.orbs):
            mask = np.zeros(22, bool)
            for i in orb:
                mask[lat.off[i]:lat.off[i + 1]] = True
            r0 = rt[np.abs(rt[:, ~mask]).max(1) < 1e-9]
            for s in self.opt[o]:
                u = lat.ip(r0, s)
                r = np.unique(np.round(r0[np.abs(u - np.round(u)) < 1e-5] @ lat.PI, 7) + 0.0, axis=0)
                f3, f2 = [], []
                al_ = algebra(lat.euclid(r)) if len(r) else []
                self.name.append("+".join(f"{x[0]}_{x[1]}" for x in al_))
                for nm, lv, c in al_:
                    if nm == "A2":
                        f3.append((lv, c @ back * lv))
                    if nm == "A1":
                        f2.append((lv, c @ back * lv))
                # U(1)s of this orbit: complement of the roots in its fixed space
                X = lat.euclid(self.bl[o].X.astype(float))
                X = np.linalg.svd(X, full_matrices=False)[2]
                P0 = X
                for _, _, c in al_:
                    P0 = P0 - P0 @ np.linalg.pinv(c) @ c
                dd, vv = np.linalg.svd(P0)[1:]
                B = vv[:len(dd)][dd > 1e-6]
                self.B.append(B)
                lev3.append(np.pad([x[0] for x in f3], (0, 6 - len(f3))))
                lev2.append(np.pad([x[0] for x in f2], (0, 10 - len(f2))))
                self.n3.append(len(f3))
                self.n2.append(len(f2))
                for a, b, e in SEC:
                    v = a * A0 + b * 4 * s + e * A2
                    v = np.where(mask, v, 0)
                    x, n2, cl = self.blockwise(o, v, e)
                    k = np.argsort(n2, kind="stable")
                    x, n2, cl = x[k], n2[k], cl[k]
                    chk = self.fixed * self.form if e else code * self.form
                    if e:
                        g = np.zeros(len(x), int)
                        for q, wd in enumerate(self.fixed):
                            g += (cl[:, orb[0]] * wd[orb[0]] * self.form[orb[0]] % 3) * 3**q
                    else:
                        g = sum(((cl @ w) % 3 * 3**q for q, w in enumerate(chk)), np.zeros(len(x), int))
                    # class of p - a on the three glue vectors, additive over the blocks
                    d = 3 * lat.ip(x - v, lat.R)
                    if e:                                                      # only the third class exists on the projection
                        d[:, :2] = 0
                    P["glue"].append(g)
                    P["cls"].append(d)
                    P["nrm"].append(n2)
                    P["fix"].append(np.abs(x @ lat.nu - x).max(1, initial=0) < 1e-6)
                    for nn, y in (("w", A0), ("s", 4 * s), ("n", A2)):
                        P[nn].append(lat.ip(x, np.where(mask, y, 0)) - lat.ip(v, np.where(mask, y, 0)) / 2)
                    q = x @ lat.PI
                    P["qn"].append(np.einsum("ni,ij,nj->n", q, lat.gram, q))   # length of the charge in this orbit, for the signature
                    P["u"].append(np.pad(lat.euclid(q) @ B.T, ((0, 0), (0, 20 - len(B)))))
                    l3, l2 = np.zeros((len(x), 6), np.int8), np.zeros((len(x), 10), np.int8)
                    for j, (_, c) in enumerate(f3):
                        l = np.round(lat.ip(q, c)).astype(int)
                        l3[:, j] = np.where((l == (0, 1)).all(1), 1, np.where((l == (1, 0)).all(1), -1, np.where((l == 0).all(1), 0, 9)))
                    for j, (_, c) in enumerate(f2):
                        l2[:, j] = np.round(lat.ip(q, c[0]))
                    P["l3"].append(l3)
                    P["l2"].append(l2)
                    self.start.append(self.start[-1] + len(x))
        self.P = {k: np.concatenate(v) for k, v in P.items()}
        self.lev = np.array(lev3), np.array(lev2)
        self.check_cls()

    def check_cls(self):
        """The class is an integer only for the sum over the blocks: checked here to be so block by block."""
        c = self.P["cls"]
        self.frac = np.abs(c - np.round(c)).max(initial=0)
        assert self.frac < 1e-4, "class of one block not whole"
        c = -np.round(c).astype(int) % 3
        self.P["cls"] = c @ np.array([9, 3, 1])

    def combos(self):
        lat, h = self.lat, self.h
        size = [len(o) for o in self.opt]
        # glue of 3 s: class of each block
        w = []
        for o, orb in enumerate(self.orbs):
            i = orb[0]
            sl = slice(lat.off[i], lat.off[i + 1])
            k = lat.kinds[i]
            if k == "8":
                w.append(np.zeros(size[o], int))
                continue
            x = 3 * self.opt[o][:, sl]
            g = al.cartan(k) @ al.GEN[k]
            den = {"6": 4, "2": 2}[k]                                           # g.g = den / 3
            c = np.round(3 * x @ g * (1 if den == 4 else -1)).astype(int) % 3
            assert np.abs((x - c[:, None] * al.GEN[k]) - np.round(x - c[:, None] * al.GEN[k])).max() < 1e-6
            w.append(c)
        words = {tuple(int(x[o[0]]) for o in self.orbs) for x in ([np.zeros(len(lat.kinds), int), *self.fixed])}
        hs = [lat.ip(o, h) for o in self.opt]
        ss = [np.einsum("ni,ij,nj->n", o, lat.gram, o) for o in self.opt]
        out = []
        for wd in sorted(words):
            ix = [np.flatnonzero(w[o] == wd[o]) for o in range(self.no)]
            for j0 in ix[0]:
                g = np.stack(np.meshgrid(*ix[1:], indexing="ij"), -1).reshape(-1, self.no - 1)
                a = 6 * (hs[0][j0] + sum(hs[o][g[:, o - 1]] for o in range(1, self.no)))
                b = 1.5 * (ss[0][j0] + sum(ss[o][g[:, o - 1]] for o in range(1, self.no)))
                g = g[(np.abs(a - np.round(a)) < 1e-5) & (np.abs(b - np.round(b)) < 1e-5)]
                out.append(np.c_[np.full(len(g), j0), g].astype(np.int32))
        c = np.vstack(out)
        n3 = [np.array(self.n3[sum(size[:o]):sum(size[:o + 1])]) for o in range(self.no)]
        n2 = [np.array(self.n2[sum(size[:o]):sum(size[:o + 1])]) for o in range(self.no)]
        self.all = len(c)
        k = (sum(n3[o][c[:, o]] for o in range(self.no)) > 0) & (sum(n2[o][c[:, o]] for o in range(self.no)) > 0)
        self.combo = c[k]
        self.keys()

    def s_of(self, c):
        return sum(self.opt[o][c[..., o]] for o in range(self.no))

    def keys(self):
        lat, h = self.lat, self.h
        A0, A2 = 4 * h + 2 * lat.chi, 3 * h + lat.chi
        f = np.zeros((len(self.combo), 3))                                     # s.h, s.s, s.chi
        for o in range(self.no):
            x = self.opt[o]
            f += np.stack([lat.ip(x, h), np.einsum("ni,ij,nj->n", x, lat.gram, x), lat.ip(x, lat.chi)], 1)[self.combo[:, o]]
        del A0, A2
        # la, ll, ax depend on 12 s.(..), 48 s.s, 4 s.chi ...: everything modulo 2
        sh, ss, sc = f.T
        q = np.stack([12 * (4 * sh + 2 * sc), 48 * ss, 12 * (3 * sh + sc), 4 * (12 * sh + 6 * sc), 4 * (6 * sh + 3 * sc), 144 * ss, 12 * (12 * sh + 6 * sc), 12 * (6 * sh + 3 * sc), 4 * sc, sc], 1)
        q = np.round(q * 1e4).astype(np.int64) % 20000
        _, self.first, self.key = np.unique(q, axis=0, return_index=True, return_inverse=True)
        self.key = self.key.ravel().astype(np.int32)

    def tables(self):
        t = np.zeros((len(self.first), 3, 10, 9, 30), complex)
        for i, j in enumerate(self.first):
            s = self.s_of(self.combo[j])
            for kp in range(3):
                m = Fake(self.lat, self.h, s, kp)
                for q, (a, b, e) in enumerate(SEC):
                    for u, k in enumerate(ai.G3):
                        v = m.tab[(a, b, e), (*k, 0)]
                        t[i, kp, q, u, :len(v)] = v
                        if not e:
                            t[i, kp, q, u, 27:30] = m.tab[(a, b, 0), (*k, 1)]
        return t

    def run(self, sel=None, kappa=-1, kmax=KMAX, steps=200_000, cap=2_000_000, same=False):
        """{res: [string, kappa, SU(3), SU(2), free directions, net fields], k: k_Y, Y (Euclidean)}, [models with a pair of net 3, searches cut, too many U(1)s, different signatures]"""
        c = self.combo if sel is None else self.combo[sel]
        k = self.key if sel is None else self.key[sel]
        p = lambda x, t: np.ascontiguousarray(x, dtype=t)                     # noqa: E731
        T = np.ascontiguousarray(self.tables()).view(np.float64)
        n, P = self.lat.n, self.P
        res, y, st = np.zeros((cap, 6), np.int32), np.zeros((cap, 21)), np.zeros(4, np.int64)
        I = p([len(o) for o in self.opt], np.int32)
        arr = [I, p(self.start, np.int64), p(P["nrm"], float), p(P["glue"], np.int32), p(P["cls"], np.int32), p(P["fix"], np.int32), p(P["w"], float), p(P["s"], float), p(P["n"], float), p(P["l3"], np.int8), p(P["l2"], np.int8), 6, 10,
               p(self.n3, np.int32), p(self.n2, np.int32), len(c), p(c, np.int32), p(k, np.int32), T, p([2, 0, 2 - n / 8, 1 - n / 8], float), p([n], np.int32), p(P["u"], float), p([len(b) for b in self.B], np.int32), 20,
               p(self.lev[0], np.int32), p(self.lev[1], np.int32), kmax, steps, cap, res, y, st, kappa, p(P["qn"], float), p(np.unique(self.name, return_inverse=True)[1], np.int32), int(same)]
        f = ctypes.CDLL(self.lib).scan
        f.restype = ctypes.c_long
        long = {15, 27, 28}
        hit = f(self.no, *[x.ctypes.data_as(ctypes.c_void_p) if isinstance(x, np.ndarray) else ctypes.c_double(x) if isinstance(x, float) else ctypes.c_long(x) if i in long else ctypes.c_int(x) for i, x in enumerate(arr)])
        assert hit <= cap
        res, y = res[:hit], y[:hit]
        Y, off = np.zeros((hit, 22)), np.cumsum([0] + [len(o) for o in self.opt])
        for i in range(hit):
            t = 1
            for o in range(self.no):
                b = self.B[off[o] + c[res[i, 0], o]]
                Y[i] += y[i, t:t + len(b)] @ b
                t += len(b)
        return {"res": res, "k": y[:, 0], "Y": Y}, st


def verify(sc, rng, k=12):
    """Number of pairs of equal level with net 3 quark doublets, all three torsions, against a2cubed_index.Index.net on random shifts."""
    bad = tot = 0
    for j in rng.choice(len(sc.combo), k, replace=False):
        s = sc.s_of(sc.combo[j])
        for kp in range(3):
            _, st = sc.run(np.array([j]), kp, cap=1000)
            m = ai.Index(sc.lat, sc.h, s, kp)
            q, n = m.net()
            assert ai.gs(sc.lat, q, n) < 1e-6
            c = False
            alg = [(nm, lv, t @ np.linalg.inv(sc.lat.chol) * lv) for nm, lv, t in algebra(sc.lat.euclid(m.roots()))]
            for (a, u, x), (b, v, y) in itertools.product(alg, alg):
                if a == "A2" and b == "A1" and u == v:
                    l = np.round(sc.lat.ip(q, np.vstack([x, y]))).astype(int)
                    c |= abs(abs(n[(l == (0, 1, 1)).all(1)].sum() - n[(l == (1, 0, 1)).all(1)].sum()) - 3) < 1e-4
            bad += c != st[0]
            tot += c
    return bad, tot


def main(parents, lib, out, kind, *which):
    turn(kind)
    lats = list(al.cases().values())
    for i, r in enumerate(json.load(open(parents))):
        if which and str(i) not in which:
            continue
        t0 = time.time()
        sc = Scan(lats[r["case"]], np.array(r["h"]) / 144, lib)
        print(i, r["algebra"], "options", [len(o) for o in sc.opt], "level matched", sc.all, "with SU(3) and SU(2)", len(sc.combo), "keys", len(sc.first), "items", sc.start[-1], round(time.time() - t0), "s", flush=True)
        print("   control against the index: (mismatches, positives) of 36:", verify(sc, np.random.default_rng(3)), round(time.time() - t0), "s", flush=True)
        r, st = sc.run(same=True)
        rs = r["res"]
        print("   models with a pair of equal level and net 3 quark doublets", st[0], "searches cut", st[1], "too many U(1)", st[2], "different", st[3], "| three families, k_Y / k_2 small:", len(rs), "in", len(np.unique(rs[:, :2], axis=0)), "models",
              round(time.time() - t0), "s", flush=True)
        np.savez_compressed(f"{out}{i}.npz", combo=sc.combo[rs[:, 0]], s=np.round(432 * sc.s_of(sc.combo[rs[:, 0]])).astype(int), k=r["k"], Y=r["Y"], res=rs, count=[sc.all, len(sc.combo), *st])


if __name__ == "__main__":
    main(*sys.argv[1:])
