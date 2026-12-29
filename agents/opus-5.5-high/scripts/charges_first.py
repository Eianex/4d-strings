# ruff: noqa: E501
"""One charge test for the stored A2^3 strings, before any vacuum (task charges-first).

For every symmetry class (a character of order 3 that forbids udd, QQQL and uude and is equal for the three families; al.characters) the neutral fields it
leaves invariant are the only vevs.  One set S of them must do everything at once:
  1  D = 0 in the Cartan directions, every field of S on;                 2  no U(1) left beyond hypercharge;
  3  no F equation of a neutral field with exactly one cubic product on;  4  every extra pair (all kinds; pairs eaten by broken vectors taken off) has a mass
     term at some order, one doublet pair apart;                          5  up, down and lepton matrices of the light states of rank three at some order.
"At some order": the entry lies in the integer lattice of the vevs and of the picture changes (gauge charges, right momentum, sectors, H-momentum: the complete
rule for sets with a field of an exchange sector) and a linear programme finds non-negative numbers of vevs.  Ranks: one random number per entry.
Search: integer programme for S (1 and 3 inside, largest S); a set that fails 2, 4 or 5 is enlarged as long as it fails and gives a cut (4 and 5 only get worse
with fewer fields).  'none' is therefore complete for the class, 'time' is not.
Run: python FILE OUT.json KEY,KEY,... [seconds per class] [order 3 or 2] [yes: also a set where mu is absent at every order]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import a2cubed_filters as af
import a2cubed_filters_all as al
import a2cubed_rank_tests as rt
import numpy as np
import top_recheck_second as se
import top_recheck_vacua as tv
import top_recheck_z3 as tz
from generic_count_lib import hnf, inside
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

D = se.D
KINDS = {"d": ((1, 0, 0, 2), (-1, 0, 0, -2)), "u": ((1, 0, 0, -4), (-1, 0, 0, 4)), "Q": ((0, 1, 1, 1), (0, -1, -1, -1)), "L": ((0, 0, 1, 3), (0, 0, -1, -3)), "e": ((0, 0, 0, 6), (0, 0, 0, -6)),
         "8": ((1, 1, 0, 0), (-1, -1, 0, 0)), "W": ((0, 0, 2, 0), (0, 0, -2, 0))}
# families: Q = (0,1,1,1), u = (0,1,0,-4), d = (0,1,0,2) in the labels of the string; the pairs list the partner first
YUK = {"up": ("Q", (0, 1, 1, 1), "u", (0, -1, 0, -4), (0, 0, -1, 3)), "down": ("Q", (0, 1, 1, 1), "d", (0, -1, 0, 2), (0, 0, -1, -3)), "lepton": ("L", (0, 0, 1, -3), "e", (0, 0, 0, 6), (0, 0, -1, -3))}


class String:
    def __init__(self, key):
        self.case = c = tz.case(key)
        tv.KEY["ALL"], self.key = key, key
        tv.support = lambda name: [f"{k[0]}.{k[1]}" for k, _ in c.neutral]
        self.s = s = tv.Set("ALL")
        back = {b: a for a, b in s.name.items()}
        self.names = [f"{k[0]}.{k[1]}" for k, _ in c.neutral]
        self.id = [back[x] for x in self.names]
        r = s.c
        self.v = np.concatenate([2 * r.even, r.g, r.r[:, 1:] - D // 2], 1).astype(np.int64)     # rows of all states
        pic = []
        for i, roots in enumerate(r.roots):
            for y in roots:
                e = np.zeros(3, int)
                e[i] = D
                pic.append([*(y + y @ r.N).tolist(), 0, 0, 0, *e.tolist()])
        self.pic = np.array(pic, dtype=np.int64)
        self.mod = [[0] * 28 + [m if t == k else 0 for t in range(3)] + [0] * 3 for k, m in enumerate((2, 3, 3))]
        self.w = np.array([0] * 31 + [D] * 3)                            # sum of the rows of a term + pictures + w = 0
        lab = r.c.lab.tolist()
        g = r.c.sign
        self.at = defaultdict(list)
        for i, x in enumerate(lab):
            self.at[tuple(g * z for z in x)].append(i)
        self.x = self.charges()
        self.lower = []                                                  # the lower component of every upper one of the L
        for i in self.at[0, 0, 1, -3]:
            self.lower.append(next(j for j in self.at[0, 0, -1, -3] if j not in self.lower and np.abs(self.x[i] - self.x[j]).max() < 1e-7 and r.c.st[i]["r"] == r.c.st[j]["r"]))
        self.kinds = dict(KINDS)
        for x in list(self.at):                                          # any other charged kind, by its highest weight
            low = tuple(-z for z in x)
            if min(x[:3]) >= 0 and any(x) and not any(x in p or low in p for p in KINDS.values()) and not self.known(x):
                self.kinds.setdefault(str(max(x, self.dual(x))), (max(x, self.dual(x)), tuple(-z for z in max(x, self.dual(x)))))
        self.eaten = self.vectors()
        self.cub = self.neutral_cubics()

    def charges(self):
        """Charges orthogonal to colour and weak isospin of every state, in the coordinates of case.a."""
        c, gm = self.case, self.case.m.f.lat.gram
        sm = np.array(c.m.f.sm, float)
        q = self.s.c.q / (2 * self.s.c.sign)
        w = [2 * (q @ gm @ r) / float(r @ gm @ r) for r in sm]
        co = (2 * w[0] + w[1]) / 3, (w[0] + 2 * w[1]) / 3, w[2] / 2
        p = q - sum(np.outer(k, r) for k, r in zip(co, sm, strict=True))
        m = np.linalg.lstsq(c.q.astype(float), c.a, rcond=None)[0]
        assert np.abs(c.q.astype(float) @ m - c.a).max() < 1e-8
        for n, i in zip(self.names, self.id, strict=True):
            assert np.abs(p[i] @ m - c.a[c.top[tuple(int(z) for z in n.split("."))]]).max() < 1e-8
        return p @ m

    @staticmethod
    def dual(x):
        return x[1], x[0], x[2], -x[3]

    @staticmethod
    def known(x):
        """Highest weights of the seven usual kinds, both orientations."""
        k = {(0, 1, 1, 1), (0, 1, 0, -2), (0, 1, 0, 4), (0, 0, 1, 3), (0, 0, 0, 6), (1, 1, 0, 0), (0, 0, 2, 0)}
        return x in k or String.dual(x) in k

    def vectors(self):
        """Pairs eaten by the broken vectors with Standard Model charge, by kind."""
        f = self.case.m.f
        gm, y = f.lat.gram, np.round(36 * f.y)
        n = Counter()
        for r in f.roots:
            w = [int(round(2 * float(r @ gm @ z) / float(z @ gm @ z))) for z in f.sm]
            q = int(round(6 * float(r @ gm @ y) / 36 / 432))
            if any(w) or q:
                n[(*w, q)] += 1
        out = {}
        for k, (a, _) in KINDS.items():
            m = max(n.get(a, 0), n.get(tuple(-z for z in a), 0)) - (k in "8W")
            if m > 0:
                out[k] = m
        return out

    def neutral_cubics(self):
        """[(a, b, c)] positions in self.id, by the complete rule."""
        by, out = defaultdict(list), []
        q = self.s.c.q
        for k, i in enumerate(self.id):
            by[tuple(q[i].tolist())].append(k)
        for a, b in itertools.combinations_with_replacement(range(len(self.id)), 2):
            for k in by.get(tuple((-q[self.id[a]] - q[self.id[b]]).tolist()), ()):
                if k >= b and self.s.c.term((self.id[a], self.id[b], self.id[k])):
                    out.append((a, b, k))
        return out


class Test:
    """Which entries exist at some order with the vevs `on` (positions in String.id)."""

    def __init__(self, st, on):
        self.st, self.on = st, list(on)
        self.basis = hnf([*st.v[[st.id[i] for i in on]].tolist(), *st.pic.tolist(), *st.mod])
        self.A = np.concatenate([st.v[[st.id[i] for i in on]], st.pic]).T.astype(float)
        self.keep = [k for k in range(34) if not 28 <= k < 31]
        self.memo = {}

    def can(self, ids):
        key = tuple((self.st.v[list(ids)].sum(0) + self.st.w).tolist())
        if key not in self.memo:
            b = -np.array(key)
            self.memo[key] = inside(self.basis, key) and linprog(np.zeros(self.A.shape[1]), A_eq=self.A[self.keep], b_eq=b[self.keep].astype(float), bounds=(0, None), method="highs").status == 0
        return self.memo[key]

    def matrix(self, rows, cols, rng, third=None):
        m = np.zeros((len(rows), len(cols)))
        for a, i in enumerate(rows):
            for b, j in enumerate(cols):
                for h in third or [None]:
                    if self.can((i, j) if h is None else (i, j, h)):
                        m[a, b] += rng.uniform(0.5, 1.5) * rng.choice((1, -1))
        return m

    def pairs(self, only=None):
        """{kind: pairs without a mass at any order}; None entries are complete."""
        st, out = self.st, {}
        for k, (a, b) in st.kinds.items():
            if only and k != only:
                continue
            A, B = st.at.get(a, []), st.at.get(b, [])
            if not A and not B:
                continue
            n = len(A) if k in "8W" else min(len(A), len(B)) if k in KINDS else max(len(A), len(B))
            r = int(np.linalg.matrix_rank(self.matrix(A, B, np.random.default_rng(1)))) if A and B else 0
            n -= r + st.eaten.get(k, 0) + (k == "L")
            if n > 0:
                out[k] = n
        return out

    def yukawa(self, name):
        """Rank of the light matrix (generic light Higgs): rank of [[Y, M], [M', 0]] minus the heavy partners."""
        st = self.st
        ka, a, kb, b, h = YUK[name]
        neg = lambda x: tuple(-z for z in x)  # noqa: E731
        rng = np.random.default_rng(2)
        A, B, Ab, Bb = st.at[a], st.at[b], st.at.get(neg(a), []), st.at.get(neg(b), [])
        # orientation of the second factor of a mass: the opposite weight
        H = st.at[h]
        y = self.matrix(A, B, rng, H)
        ma, mb = self.matrix(A, Ab, rng), self.matrix(Bb, B, rng)
        top = np.concatenate([y, ma], 1)
        low = np.concatenate([mb, np.zeros((len(Bb), len(Ab)))], 1)
        m = np.concatenate([top, low])
        return min(3, int(np.linalg.matrix_rank(m)) - int(np.linalg.matrix_rank(ma)) - int(np.linalg.matrix_rank(mb)))

    def doublets(self):
        """(rank missing in the doublet mass matrix, matrix rows L, columns H; upper components of L, lower of H)."""
        st = self.st
        m = self.matrix(st.at[0, 0, 1, -3], st.at[0, 0, -1, 3], np.random.default_rng(3))
        return min(m.shape) - st.eaten.get("L", 0) - int(np.linalg.matrix_rank(m)), m

    def light(self, name):
        """Rank of the light matrix with the light Higgs fields that a missing mu leaves (null vectors of the doublet matrix)."""
        st, (_, m) = self.st, self.doublets()
        ka, a, kb, b, h = YUK[name]
        u, sv, vh = np.linalg.svd(m)
        r, rng = int((sv > 1e-9).sum()), np.random.default_rng(4)
        wt = (rng.normal(size=vh.shape[0] - r) @ vh[r:]) if h[3] == 3 else (rng.normal(size=u.shape[1] - r) @ u[:, r:].T)
        # the lower components of L come in the same order as the upper ones (Set gives both one name)
        neg = lambda x: tuple(-z for z in x)  # noqa: E731
        A, B, Ab, Bb = st.at[a], st.at[b], st.at.get(neg(a), []), st.at.get(neg(b), [])
        H = st.at[h] if h[3] == 3 else st.lower
        y = np.zeros((len(A), len(B)))
        for z, j in zip(wt, H, strict=True):
            if abs(z) > 1e-9:
                y += z * self.matrix(A, B, rng, [j])
        ma, mb = self.matrix(A, Ab, rng), self.matrix(Bb, B, rng)
        full = np.concatenate([np.concatenate([y, ma], 1), np.concatenate([mb, np.zeros((len(Bb), len(Ab)))], 1)])
        k = [int(np.linalg.matrix_rank(x, tol=1e-9)) if x.size else 0 for x in (full, ma, mb)]
        return min(3, k[0] - k[1] - k[2])

    def fails(self, only=None, mu=False):
        """First failure among masses and Yukawas (masses first), or None.  mu: the doublet pair without mass is the Higgs pair of the Yukawas."""
        if only is None or only in self.st.kinds:
            p = self.pairs(only)
            if p:
                return next(iter(p))
        zero = mu and self.doublets()[0] == 1
        for y in YUK if only is None else [only] if only in YUK else []:
            if self.yukawa(y) < 3 or (zero and self.light(y) < 3):
                return y
        return None

    def mu(self):
        return self.doublets()[0] <= 0


def grow(st, on, pool, what, mu):
    """Enlarge a failing set while the same failure stays."""
    on = list(on)
    for i in pool:
        if i not in on and Test(st, [*on, i]).fails(what, mu):
            on.append(i)
    return on


def grow_entry(st, on, pool, ids):
    """Enlarge a set as long as the entry `ids` does not exist."""
    on = list(on)
    for i in pool:
        if i not in on and not Test(st, [*on, i]).can(ids):
            on.append(i)
    return on


def search(st, pool, limit, mu=False, cubic=True):
    """(verdict, set, statistics) for the vevs of `pool`; mu: one doublet pair has no mass term at any order, because
    some grading X (real numbers, zero or more on every vev and picture change) is positive on every complete set of doublet masses."""
    c, t0 = st.case, time.time()
    pool = list(pool)
    pos = {i: k for k, i in enumerate(pool)}
    n, a = len(pool), c.a[[c.neutral[i][1] for i in pool]].T
    p0 = np.linalg.norm(c.t) / np.mean(np.linalg.norm(a, axis=0) ** 2) if np.linalg.norm(c.t) > 1e-9 else 1.0
    prod = defaultdict(set)
    for t in st.cub:
        for k in range(3):
            rest = tuple(sorted(t[:k] + t[k + 1 :]))
            if all(i in pos for i in rest):
                prod[t[k]].add(rest)
    every = sorted({r for v in prod.values() for r in v}) if cubic else []
    y = {r: 2 * n + k for k, r in enumerate(every)}
    N0 = N = 2 * n + len(every)
    if mu:                                                               # a grading X: 31 numbers, a threshold, one slack per L
        k0 = st.at[0, 0, 1, -3], st.at[0, 0, -1, 3]
        N += 31 + 1 + len(k0[0])
    A, lo, hi = [], [], []

    def row(d, a0, b0):
        r = np.zeros(N)
        for k, v in d.items():
            r[k] += v
        A.append(r)
        lo.append(a0)
        hi.append(b0)
    for j in range(len(a)):
        row({n + k: a[j, k] for k in range(n)}, -c.t[j] / p0, -c.t[j] / p0)
    for k in range(n):
        row({n + k: 1, k: -0.003}, 0, np.inf)
        row({n + k: 1, k: -300}, -np.inf, 0)
    for r, k in y.items():
        for i in set(r):
            row({k: 1, pos[i]: -1}, -np.inf, 0)
        d = Counter()
        for i in set(r):
            d[pos[i]] -= 1
        row({k: 1, **d}, 1 - len(set(r)), np.inf)
    if cubic:
        for v in prod.values():                                          # never exactly one product
            for r in v:
                row({y[r]: 1, **{y[o]: -1 for o in v if o != r}}, -np.inf, 0)
    integ = np.r_[np.ones(n), np.zeros(n), np.ones(len(every)), np.zeros(N - N0)]
    ub = np.r_[np.ones(n), np.full(n, 300.0), np.ones(len(every)), np.ones(31 if mu else 0), np.full(N - N0 - 31 if mu else 0, 99.0)]
    lb = np.r_[np.zeros(N0), -np.ones(31 if mu else 0), [-99.0] if mu else [], np.zeros(N - N0 - 32 if mu else 0)]
    if mu:
        keep = [k for k in range(34) if not 28 <= k < 31]
        V = st.v[:, keep] / D
        x0, th, sl = N0, N0 + 31, N0 + 32
        grade = lambda u, f=1.0: {x0 + k: f * float(z) for k, z in enumerate(u) if z}  # noqa: E731
        for k, i in enumerate(pool):                                     # X >= 0 on the vevs and on the picture changes
            u = V[st.id[i]]
            row({**grade(u), k: -float(np.abs(u).sum())}, -float(np.abs(u).sum()), np.inf)
        for u in st.pic[:, keep] / D:
            row(grade(u), 0, np.inf)
        L, H = k0
        size = min(len(L), len(H)) - st.eaten.get("L", 0)
        assert len(H) <= len(L) and not st.eaten.get("L", 0)
        for j, i in enumerate(L):                                        # slack >= threshold - X(L)
            row({sl + j: 1, th: -1, **grade(V[i])}, 0, np.inf)
        row({**grade(V[H].sum(0) + size * st.w[keep] / D), th: size, **{sl + j: -1 for j in range(len(L))}}, 0.02, np.inf)
    st_ = Counter()
    while True:
        left = limit - (time.time() - t0)
        if left <= 0:
            return "time", None, dict(st_)
        z = milp(np.r_[-np.ones(n), np.zeros(N - n)], constraints=LinearConstraint(np.array(A), lo, hi), bounds=Bounds(lb, ub), integrality=integ, options={"time_limit": left, "mip_rel_gap": 0.1})
        if z.status == 2:
            return "none", None, dict(st_)
        if z.x is None:
            return "time", None, dict(st_)
        on = [pool[k] for k in range(n) if z.x[k] > 0.5]
        st_["sets"] += 1
        q = c.a[[c.neutral[i][1] for i in on]]
        need = c.rk - 4
        u, sv, vh = np.linalg.svd(q)
        if int((sv > 1e-8).sum()) < need:                                # some charge X (not Y) is not broken: another field with X must be on
            full = c.a[[c.neutral[i][1] for i in pool]]
            _, _, vv = np.linalg.svd(full)
            P = vh[int((sv > 1e-8).sum()) :]
            res = np.linalg.norm(full @ P.T, axis=1)
            d = {k: 1 for k in range(n) if res[k] > 1e-7}
            st_["a U(1) left"] += 1
            if not d:
                return "none", None, dict(st_)
            row(d, 1, np.inf)
            continue
        if mu and Test(st, on).mu():
            raise AssertionError("the grading does not forbid mu")
        w = Test(st, on).fails(None, mu)
        if not w:
            return "yes", on, dict(st_)
        st_[f"short of {w}"] += 1
        big = grow(st, on, pool, w, mu)
        row({pos[i]: 1 for i in pool if i not in big}, 1, np.inf)


def classes(st, p):
    """One entry per (kind, net N, fields that D = 0 allows): first character, number of characters."""
    c, out = st.case, {}
    y = af.yukawas(rt.Study(c.m.f))
    y["down"] = []
    stat = Counter()
    for chi, h, el in al.characters(c, p):
        kind = al.TYPE.get((p, h, el))
        if not kind:
            continue
        stat["characters"] += 1
        v, ev = al.even(c, chi, p)
        z = Counter(int(v[i]) for _, i in c.neutral)
        net = z[el] - z[-el % 3] if p == 3 else 0
        if not al.tops(c, y, v, p, h, el)[0]:
            stat["no cubic top with the light phases"] += 1
            continue
        a = c.a[[i for _, i in ev]].T
        bad = linprog(np.zeros(len(ev)), A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs").status
        if bad:
            stat["no D = 0"] += 1
            continue
        can = [linprog(-np.eye(len(ev))[j], A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs") for j in range(len(ev))]
        ix = {k: j for j, (k, _) in enumerate(c.neutral)}
        on = tuple(ix[x[0]] for x, w in zip(ev, can, strict=True) if w.status == 3 or (w.status == 0 and -w.fun > 1e-7))
        left = c.rk - 4 - int(np.linalg.matrix_rank(c.a[[c.neutral[i][1] for i in on]], 1e-8))
        if left:
            stat["a U(1) left"] += 1
            continue
        stat["D = 0 and no U(1) left"] += 1
        q = c.a[[c.neutral[i][1] for i in on]]
        sig = hash(tuple(sorted((round(float(x @ x), 3), round(float(x @ c.t), 3)) for x in q)))
        cubs = sum(all(i in on for i in t) for t in st.cub)
        out.setdefault((kind, net, len(on), cubs, sig), [on, 0])[1] += 1
    return out, dict(stat)


def main(out, keys, limit="300", p="3", zero="yes"):
    path = Path(out)
    res = json.loads(path.read_text()) if path.exists() else {}
    for key in keys.split(","):
        if key in res:
            continue
        t0 = time.time()
        try:
            st = String(key)
            cl, stat = classes(st, int(p))
        except Exception as e:                                           # reported, never silent
            print(key, "FAILED", repr(e), flush=True)
            continue
        r = res[key] = {"characters": stat, "eaten": st.eaten, "kinds": {k: [len(st.at.get(a, [])), len(st.at.get(b, []))] for k, (a, b) in st.kinds.items() if st.at.get(a) or st.at.get(b)}, "classes": []}
        print(key, stat, r["kinds"], "eaten", st.eaten, f"{time.time() - t0:.0f} s", flush=True)
        for (kind, net, size, cubs, _), (on, many) in sorted(cl.items(), key=lambda z: (z[0][0], abs(z[0][1]), z[0][2])):
            t = Test(st, on)
            e = {"kind": kind, "net N": net, "fields": size, "cubics": cubs, "characters": many, "all on, short of": t.pairs(), "all on, ranks": {y: t.yukawa(y) for y in YUK}}
            if e["all on, short of"] or min(e["all on, ranks"].values()) < 3:
                e["mu allowed"] = "fails with every field on"
            else:
                for n, mu in (("mu allowed", False), ("mu forbidden", True))[: 1 + (zero == "yes")]:
                    if mu and e["mu allowed"] == "none":
                        e[n] = "none"
                        continue
                    e[n], s, e[n + ", search"] = search(st, on, float(limit), mu)
                    if s:
                        e[n + ", set"] = [st.names[i] for i in s]
            e["seconds"] = round(time.time() - t0)
            r["classes"].append(e)
            print("  ", json.dumps({k: len(v) if k.endswith("set") else v for k, v in e.items()}), flush=True)
            path.write_text(json.dumps(res) + "\n")
        path.write_text(json.dumps(res) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
