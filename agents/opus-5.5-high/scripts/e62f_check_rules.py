# ruff: noqa: E501, E741, B007
r"""Fields, selection rules and group invariants of W for one a2cubed model (task e62f-check). Own code.

A chiral field is a state of e62f_check_spectrum.py: P = (P_L; P_R, R), R = -r (sum R = 1). A term of W with n fields needs
  charge   sum of the N-even part of P_L = 0 (all charges, the weights included)
  sector   sum of (theta, phi) = (0, 0) mod (6, 3)
  H        sum R = (1, 1, 1) + m, m_i >= 0 integers (then sum m = n - 3): m_i picture changes dbar X_i
  right    sum P_R + (m_i roots of S_i) = 0, S_i = {a : (0; a in plane i, r = e_i) in p0 + Lam}; N-even part if a twist field is present
  odd      without twist fields the N-odd part of (P_L; P_R) closes too, for some choice of the images P or N P
Group: every field is in 1, 3 or 3bar of three SU(3) (two of level 2 with colour and weak SU(2), one hidden) and 1 or 2 of a hidden SU(2). The
coefficients of one product of multiplets are c = sum over contractions (delta, epsilon) x one free number each, so W is invariant by construction.
"""

import itertools
import pickle
from collections import defaultdict
from functools import lru_cache

import numpy as np
from e62f_check_spectrum import D, build

M64 = (1 << 64) - 1


def simple_roots(r, seed=1):
    v = np.random.default_rng(seed).normal(size=r.shape[1])
    pos = [x for x in r if x @ v > 0]
    have = {tuple(x) for x in pos}
    return np.array([x for x in pos if not any(tuple(x - y) in have for y in pos)])


class Model:
    def __init__(self, key="E62FC0CF2572", planes=(0, 1), torsion=1, names="/tmp/e62f-check/names.pkl"):
        o, st = build(key, planes, torsion)
        self.o, gl = o, o.gl
        with open(names, "rb") as h:
            nm = pickle.load(h)
        one = np.eye(32, dtype=np.int64)
        rows = []
        gauge = set()
        for g, p, lev, n in st:
            if p[28] == -D // 2 and lev >= 0 and not (p[28:] == -D // 2).all():
                assert n == 1
                rows.append((g, p, lev))
            if abs(p[28]) == D and lev == 0:
                e = p @ (one + o.N) // 2
                gauge.add(tuple((e[:22] // 2).tolist()))
        self.g = np.array([r[0] for r in rows])
        p = np.array([r[1] for r in rows])
        ev, od = p + p @ o.N, p - p @ o.N  # twice, over D
        self.q = ev[:, :22] // 4  # charge over 432
        assert (4 * self.q == ev[:, :22]).all()
        self.gl = gl
        self.pr = ev[:, 22:28] // 2 * 12 // D * 2  # placeholder, fixed below
        self.pr = np.round(ev[:, 22:28] * 12 / D).astype(int)  # P_R even part in 1/24
        self.odd = np.hstack([od[:, :22], od[:, 22:28]])  # over 2 D
        rs = p[:, 29:32] + D // 2  # fermion r -> scalar r = r + 1/2
        self.R = -(np.round((rs - D) * 6 / D).astype(int))  # sixths
        assert (self.R.sum(1) == 6).all() and (self.R >= 0).all(), self.R[:3]
        self.tw = self.g[:, 0] % 2 == 1
        self.n = len(p)
        # roots
        r = np.array(sorted(x for x in gauge if any(x)))
        self.roots = r
        a, b, w, f = (np.array(x) for x in nm["frame"])
        self.frame = (a, b, w, f)
        s = simple_roots(r)
        cm = np.round(2 * (s @ gl @ s.T) / np.diag(s @ gl @ s.T)[:, None]).astype(int)
        left, fac = list(range(len(s))), []
        while left:
            c = [left.pop(0)]
            for i in c:
                nb = [j for j in left if cm[i, j]]
                c += nb
                left = [j for j in left if j not in nb]
            fac.append(s[c])
        name = {}
        for x in fac:
            nn = int(x[0] @ gl @ x[0]) / 432**2
            t = "s2" if len(x) == 1 else ("h3" if nn == 2 else ("c3" if any(int(y @ gl @ a) for y in x) else "w3"))
            name[t] = x
        assert set(name) == {"s2", "h3", "c3", "w3"}
        # weak: simple roots chosen so that the third weight is the SU(2) singlet: a1 = +-w
        wr = [x for x in r if all(int(x @ gl @ y) == 0 for y in (*name["c3"], *name["h3"], *name["s2"]))]
        a2 = next(x for x in wr if round(2 * (x @ gl @ w) / (w @ gl @ w)) == -1)
        name["w3"] = np.array([w, a2])
        name["c3"] = np.array([a, b]) if round(2 * (a @ gl @ b) / (a @ gl @ a)) == -1 else np.array([a, -b])
        self.simple = name
        self.dyn = {k: np.round(2 * (self.q @ gl @ x.T) / np.diag(x @ gl @ x.T)).astype(int) for k, x in name.items()}
        self.idx = {}  # factor -> (kind 0 singlet, 1 fundamental, -1 anti; index)
        up = {(1, 0): 0, (-1, 1): 1, (0, -1): 2}
        for k, x in self.dyn.items():
            v = []
            for d in x.tolist():
                d = tuple(d)
                if k == "s2":
                    v.append((abs(d[0]), 0 if d[0] >= 0 else 1))
                elif d == (0, 0):
                    v.append((0, 0))
                elif d in up:
                    v.append((1, up[d]))
                else:
                    v.append((-1, up[-d[0], -d[1]]))
            self.idx[k] = np.array(v)
        # Standard Model labels: 2T, 6Y in the convention Q = 1
        y = f - (4 * a + 2 * b) / 3 - w
        yy = 6 * (self.q @ gl @ y) / 432**2
        self.t3 = np.round(2 * (self.q @ gl @ w) / (w @ gl @ w)).astype(int)
        self.y6 = np.round(yy).astype(int) * (-1 if nm["flip"] else 1)
        assert np.abs(yy - np.round(yy)).max() < 1e-5
        self.col = self.idx["c3"][:, 0] * (-1 if nm["flip"] else 1)
        self.y = y
        # multiplets under the full group
        at = defaultdict(list)
        for i in range(self.n):
            at[tuple(self.g[i]), tuple(self.R[i]), tuple(self.pr[i]), tuple(self.q[i])].append(i)
        self.mult = -np.ones(self.n, dtype=int)
        m = 0
        for i in range(self.n):
            if self.mult[i] >= 0:
                continue
            todo = [i]
            self.mult[i] = m
            for j in todo:
                for x in r:
                    for k in at.get((tuple(self.g[j]), tuple(self.R[j]), tuple(self.pr[j]), tuple(self.q[j] + x)), []):
                        if self.mult[k] < 0:
                            self.mult[k] = m
                            todo.append(k)
            m += 1
        self.nm = m
        # names of the published list: highest weights; two fields with the same labels are matched in order
        same = defaultdict(list)
        for i in range(self.n):
            same[tuple(self.g[i]), tuple(self.q[i]), tuple(self.R[i])].append(i)
        self.name, self.at = {}, {}
        amb = []
        for x in nm["names"]:
            k = tuple(x["g"]), x["q"], tuple(3 - v for v in x["rF"][1:])
            c = [i for i in same[k] if i not in self.name]
            if len(same[k]) > 1:
                amb.append(x["name"])
            i = c[0]
            self.name[i], self.at[x["name"]] = x["name"], i
            assert (self.t3[i], self.y6[i]) == (x["sm"][2], x["sm"][3]), (x, self.t3[i], self.y6[i])
        self.ambiguous = amb
        self.neutral = np.array([i for i in range(self.n) if self.t3[i] == 0 and self.y6[i] == 0 and self.col[i] == 0 and not any(self.dyn["c3"][i]) and i in self.name])
        self.right_roots()
        rng = np.random.default_rng(11)
        self.hw = rng.integers(-(2**62), 2**62, 22)
        with np.errstate(over="ignore"):
            self.h = self.q @ self.hw

    def right_roots(self):
        o = self.o
        inv = o.lam @ o.g
        rt = np.array([[1, 0], [0, 1], [-1, -1], [-1, 0], [0, -1], [1, 1]])
        self.S = []
        for i in range(3):
            s = []
            for a in rt:
                v = np.zeros(32, dtype=np.int64)
                v[22 + 2 * i : 24 + 2 * i] = a * D
                v[29 + i] = D
                if ((inv @ (v - o.p0)) % D**2 == 0).all():  # Lam is unimodular
                    s.append(a)
            assert len(s) == 3 and not np.sum(s, 0).any(), (i, s)
            z = np.zeros((3, 6), dtype=int)
            z[:, 2 * i : 2 * i + 2] = s
            m = z @ o.N[22:28, 22:28]
            self.S.append((12 * (z + m), D * (z - m)))  # even in 1/24, odd over 2 D
        self.sets = [[{(0,) * 6}] for _ in range(3)]
        for i in range(3):
            for _ in range(14):
                self.sets[i].append({tuple(np.add(x, y).tolist()) for x in self.sets[i][-1] for y in self.S[i][0]})

    @lru_cache(None)  # noqa: B019
    def reach(self, m):
        """Goals for (P_R even, P_R odd) with m roots."""
        have = {((0,) * 6, (0,) * 6)}
        for i in range(3):
            e, o = self.S[i]
            for _ in range(m[i]):
                have = {(tuple(np.add(x, a).tolist()), tuple(np.add(y, b).tolist())) for x, y in have for a, b in zip(e, o, strict=True)}
        return have

    # ------------------------------------------------------------ rules
    def filter(self, t):
        """Rows of t (field indices, charge already closed) that pass sector, H and right rules."""
        n = t.shape[1]
        s = self.g[t].sum(1)
        ok = (s[:, 0] % 6 == 0) & (s[:, 1] % 3 == 0)
        t = t[ok]
        m = self.R[t].sum(1) - 6
        ok = (m >= 0).all(1) & (m % 6 == 0).all(1)
        t, m = t[ok], m[ok] // 6
        assert (m.sum(1) == n - 3).all()
        p = -self.pr[t].sum(1)
        keep = np.ones(len(t), bool)
        for i in range(3):
            z = np.zeros_like(p)
            z[:, 2 * i : 2 * i + 2] = p[:, 2 * i : 2 * i + 2]
            memo = {}
            key = [(int(a), int(b), int(c)) for a, b, c in zip(m[:, i], p[:, 2 * i], p[:, 2 * i + 1], strict=True)]
            for j, k in enumerate(key):
                if k not in memo:
                    v = [0] * 6
                    v[2 * i], v[2 * i + 1] = k[1], k[2]
                    memo[k] = tuple(v) in self.sets[i][k[0]]
                keep[j] &= memo[k]
        t, m = t[keep], m[keep]
        ev = ~self.tw[t].any(1)
        for j in np.flatnonzero(ev):
            ev[j] = not self.closes(tuple(t[j].tolist()), tuple(m[j].tolist()))
        return t[~ev]

    @lru_cache(None)  # noqa: B019
    def closes(self, ids, m):
        pe = tuple((-self.pr[list(ids)].sum(0)).tolist())
        goal = {y for x, y in self.reach(m) if x == pe}
        have = {(0,) * 28}
        for i in ids:
            v = self.odd[i]
            if v.any():
                have = {tuple(z) for x in have for z in ((np.array(x) + v).tolist(), (np.array(x) - v).tolist())}
        return any(not any(x[:22]) and tuple(-a for a in x[22:]) in goal for x in have)

    def terms(self, on, n, extra=((),)):
        """All allowed monomials with n fields: `extra` tuples (fixed fields) times fields of `on`. {extra: rows of the on part}."""
        on = np.array(sorted(on))
        out = {}
        by = defaultdict(list)
        for x in extra:
            by[len(x)].append(tuple(x))
        for e, xs in by.items():
            k = n - e
            if k < 0:
                continue
            a = self.multi(on, k // 2)
            b = self.multi(on, k - k // 2)
            with np.errstate(over="ignore"):
                ha, hb = self.h[a].sum(1), self.h[b].sum(1)
            o = np.argsort(hb)
            hs = hb[o]
            for x in xs:
                with np.errstate(over="ignore"):
                    hx = self.h[list(x)].sum() if x else np.int64(0)
                    want = -(ha + hx)
                lo, hi = np.searchsorted(hs, want), np.searchsorted(hs, want, "right")
                c = hi - lo
                i = np.repeat(np.arange(len(a)), c)
                j = o[np.repeat(lo, c) + np.arange(len(i)) - np.repeat(np.cumsum(c) - c, c)]
                if not len(i):
                    continue
                t = np.unique(np.sort(np.hstack([a[i], b[j]]), 1), axis=0)
                full = np.hstack([np.tile(np.array(x, dtype=int), (len(t), 1)), t]) if x else t
                assert not self.q[full].sum(1).any()
                t = self.filter(full)[:, e:]
                if len(t):
                    out[x] = t
        return out

    @staticmethod
    def multi(on, k):
        if k == 0:
            return np.zeros((1, 0), dtype=int)
        r = np.arange(len(on))[:, None]
        for _ in range(k - 1):
            c = len(on) - r[:, -1]
            i = np.repeat(np.arange(len(r)), c)
            j = np.arange(len(i)) - np.repeat(np.cumsum(c) - c, c)
            r = np.hstack([r[i], (r[i, -1] + j)[:, None]])
        return on[r]

    # ------------------------------------------------------------ invariants
    @staticmethod
    @lru_cache(None)
    def patterns(kinds, su2):
        """Contractions of a list of kinds (1, -1, 0): tuples of blocks of positions."""
        up = [i for i, k in enumerate(kinds) if k == 1]
        dn = [i for i, k in enumerate(kinds) if k == -1]
        if su2:
            if len(up) % 2:
                return ()

            def pair(x):
                if not x:
                    return [()]
                r = []
                for j in range(1, len(x), 2):  # non-crossing pairings are a basis
                    r += [((x[0], x[j]), *u, *v) for u in pair(x[1:j]) for v in pair(x[j + 1 :])]
                return r

            return tuple(pair(up))
        if (len(up) - len(dn)) % 3:
            return ()
        big, small = (up, dn) if len(up) >= len(dn) else (dn, up)

        def trip(x):
            if not x:
                return [()]
            return [((x[0], a, b), *t) for a, b in itertools.combinations(x[1:], 2) for t in trip([z for z in x[1:] if z not in (a, b)])]

        out = []
        for c in itertools.permutations(big, len(small)):
            rest = [z for z in big if z not in c]
            out += [(*((a, b) for a, b in zip(small, c, strict=True)), *t) for t in trip(rest)]
        return tuple(out)

    @staticmethod
    def symbol(block, ix, su2):
        if len(block) == 3:
            a, b, c = (ix[i] for i in block)
            return (b - a) * (c - b) * (c - a) // 2 if {a, b, c} == {0, 1, 2} else 0
        a, b = (ix[i] for i in block)
        if su2:
            return (1 if a == 0 else -1) if a != b else 0
        return 1 if a == b else 0

    def coefficients(self, mono, rng, cache):
        """Coefficients of component monomials (list of index tuples) with one free number per contraction and product of multiplets."""
        out = np.zeros(len(mono), dtype=complex)
        for z, t in enumerate(mono):
            t = sorted(t, key=lambda i: self.mult[i])
            ms = tuple(int(self.mult[i]) for i in t)
            if ms not in cache:
                pats = []
                for f in ("c3", "w3", "h3", "s2"):
                    pats.append(self.patterns(tuple(int(self.idx[f][i][0]) for i in t), f == "s2"))
                k = [len(p) for p in pats]
                r = rng.normal(size=k) + 1j * rng.normal(size=k)
                cache[ms] = (pats, r / max(1.0, np.prod(k)) ** 0.5 if min(k) else r)
            pats, r = cache[ms]
            if not r.size:
                continue
            groups = [list(g) for _, g in itertools.groupby(range(len(t)), key=lambda i: ms[i])]
            tot = 0
            perms = [set(itertools.permutations([t[i] for i in g])) for g in groups]
            for c in itertools.product(*perms):
                s = [x for y in c for x in y]
                v = r
                for f, p in zip(("c3", "w3", "h3", "s2"), pats, strict=True):
                    ix = [int(self.idx[f][i][1]) for i in s]
                    w = np.array([np.prod([self.symbol(b, ix, f == "s2") for b in q]) if q else 1 for q in p], dtype=float)
                    v = np.tensordot(w, v, (0, 0))
                tot = tot + v
            out[z] = tot
        return out

    def symmetric(self, mono, rng, cache):
        """The same coefficients with W -> -W imposed: c(t) = (c(t) - conj(phase of S on t) c(S t)) / 2. Needs self.im, self.sp."""
        mono = [tuple(int(i) for i in t) for t in mono]
        im = [tuple(int(self.im[i]) for i in t) for t in mono]
        c = self.coefficients([x for y in zip(mono, im, strict=True) for x in y], rng, cache)
        ph = np.array([np.exp(-2j * np.pi * float(sum(self.sp[self.mult[i]] for i in t))) for t in mono])
        return (c[::2] - ph * c[1::2]) / 2

    def exact(self, mono, cache):
        """`symmetric` in multiple precision for monomials already drawn: the stored free numbers are taken as exact."""
        from mpmath import mp, mpc, mpf

        def one(t):
            t = sorted(t, key=lambda i: self.mult[i])
            ms = tuple(int(self.mult[i]) for i in t)
            pats, r = cache[ms]
            groups = [[t[i] for i in g] for _, g in itertools.groupby(range(len(t)), key=lambda i: ms[i])]
            tot = np.zeros(r.shape, dtype=np.int64)
            for c in itertools.product(*[set(itertools.permutations(g)) for g in groups]):
                s = [x for y in c for x in y]
                w = np.ones((), dtype=np.int64)
                for f, p in zip(("c3", "w3", "h3", "s2"), pats, strict=True):
                    ix = [int(self.idx[f][i][1]) for i in s]
                    w = np.multiply.outer(w, np.array([int(np.prod([self.symbol(b, ix, f == "s2") for b in q])) if q else 1 for q in p], dtype=np.int64))
                tot += w
            return sum((int(a) * mpc(complex(b)) for a, b in zip(tot.ravel(), r.ravel(), strict=True) if a), mpc(0))

        out = []
        for t in mono:
            x = sum(self.sp[self.mult[i]] for i in t)
            out.append((one(t) - mp.expjpi(-2 * mpf(x.numerator) / x.denominator) * one([int(self.im[i]) for i in t])) / 2)
        return out

    def load_sign(self, path="/tmp/e62f-check/phases.npz"):
        from fractions import Fraction as Fr

        z = np.load(path)
        self.im = z["image"]
        self.sp = [Fr(int(a), int(b)) for a, b in z["phase"]]


if __name__ == "__main__":
    from collections import Counter

    m = Model()
    print("fields", m.n, "multiplets of the full group", m.nm, "neutral", len(m.neutral), "names not unique", m.ambiguous)
    print("S", [s[0].tolist() for s in m.S])
    print(Counter(tuple(int(m.idx[f][i][0]) for f in ("c3", "w3", "h3", "s2")) for i in range(m.n)))
    r = m.terms(range(m.n), 3)
    print("cubic terms", {k: len(v) for k, v in r.items()})
    for t in m.terms(range(m.n), 3)[()]:
        l = sorted((int(m.y6[i]), int(m.col[i]), int(m.t3[i])) for i in t)
        nn = [m.name.get(int(i)) for i in t]
        if "33.0" in nn and any(x in ("21.0", "92.0") for x in nn):
            print(nn, l)
