# ruff: noqa: E501
r"""D-flat sets of a Z2 x Z6-II content with a light H_u protected at every order: one mixed integer programme (task z6ii-forces).

Input: field list of z6ii_forces_fields.py. Unknowns: a covector y on the 14 charges, the set S of vevs (|v|^2 = x_v), a set A of H_u components
that contains the one of the cubic top, a set B of L components, and one matching for each type of pair.
  D-terms (Cartan, Fayet-Iliopoulos): sum x_v q_v = -z T, z > 0, T = sum of all charges; no two vevs of one multiplet differ by a root.
  Protection: y.q_v >= 0 on S; y.(h + l) >= delta for h in A, l not in B; |A| - |B| >= 1. Then the rows A of the H_u-L matrix only reach B at
      every order, so |A| - |B| combinations of A stay massless. A = {h}, B = {} is the test of a2cubed-flat.
  Masses, necessary at every order: each type has a complete matching of entries with y.(q_i + q_j) <= 0 (an entry with y > 0 is never allowed).
"no" is the answer of the floating point solver for the given delta, bounds and time.

`theorem`: the exact identities that close the case A = {h} for content 16.
Run: python FILE FIELDS.json
"""

import itertools
import json
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

W = {"Q": ((0, 1, 1, 1), (0, -1, -1, -1)), "u": ((1, 0, 0, -4), (-1, 0, 0, 4)), "d": ((1, 0, 0, 2), (-1, 0, 0, -2)), "L": ((0, 0, 1, -3), (0, 0, -1, 3)),
     "e": ((0, 0, 0, 6), (0, 0, 0, -6)), "X": ((1, 0, 1, 5), (-1, 0, -1, -5)), "triplet": ((0, 0, 2, 0), (0, 0, -2, 0))}
TYPES = tuple(W)
E4 = [(1, 0, 0), (-1, 1, 0), (0, -1, 1), (0, 0, -1)]
# weight vevs of 4, 4', 4bar, 4bar', 6 that break SU(4) completely with vanishing SU(4) D-terms, up to the Weyl group (see `patterns`)
SU4 = [((0, 1, 0, 1), ((0, 2), (1, 3))), ((0, 1, 1, 0), ((0, 2), (1, 3))), ((0, 1, 2, 3), ((2, 3),)), ((0, 1, 2, 3), ((0, 1), (2, 3)))]


class Fields:
    def __init__(self, path):
        with open(path, encoding="utf8") as fo:
            d = json.load(fo)
        self.d, self.f = d, d["fields"]
        self.q = np.array([s["q"] for s in self.f], dtype=np.int64)
        self.g = np.array(d["metric x 1296"])
        self.hid = {tuple(r) for r in d["hidden roots"]}
        self.weak = np.array(d["weak root"])
        self.t = self.q.sum(0)
        self.by = {}
        for i, s in enumerate(self.f):
            self.by.setdefault(tuple(s["w"]), []).append(i)
        self.one = self.singlets()
        self.H, self.L = self.by[0, 0, -1, 3], self.by[0, 0, 1, -3]
        mu = [s["multiplet"] for s in self.f]
        self.mult = mu
        self.clash = [(i, j) for i in self.one for j in self.one if j < i and mu[i] == mu[j] and tuple((self.q[i] - self.q[j]).tolist()) in self.hid]

    def singlets(self):
        """Charged Standard Model singlets; the weight-0 states of larger multiplets are removed by counting."""
        sm = [np.array(r) for a in self.d["algebra"] if not a["hidden"] for r in a["roots"]]
        cnt, by = {}, {}
        for i, q in enumerate(map(tuple, self.q.tolist())):
            cnt[q] = cnt.get(q, 0) + 1
            if not any(self.f[i]["w"]):
                by.setdefault(q, []).append(i)
        out = []
        for q, v in by.items():
            lost = max(cnt.get(tuple((np.array(q) + r).tolist()), 0) for r in sm)
            if any(q):
                out += v[: len(v) - lost]
        return sorted(out)

    def pairs(self, t):
        return self.by.get(W[t][0], []), self.by.get(W[t][1], [])

    def unbroken(self, vevs):
        """Dimension of the hidden algebra (10 Cartan directions and the hidden roots) that kills single-weight vevs: exact counting. A real
        generator E_a - E_-a or i(E_a + E_-a) acts on the weight q by moving it to q + a and q - a; the images of different roots on one vev are
        orthogonal, so the stabiliser is spanned by Cartan directions and by roots that act trivially, unless two vevs share a multiplet."""
        c = 14 - 4 - (np.linalg.matrix_rank(self.q[vevs] / 36., tol=1e-7) if len(vevs) else 0)
        left = 0
        for a in self.hid:
            v = np.array(a)
            n = v @ self.g @ v
            if all(abs(self.q[i] @ self.g @ v) < n * 1e-6 for i in vevs):
                left += 1
        return int(c), left

    def su4(self, images=False):
        """[(vevs on, SU(4) components off)] for the four patterns of SU4, or for all their Weyl images."""
        a = next(a for a in self.d["algebra"] if a["hidden"] and a["rank"] == 3)
        r = np.array(a["roots"])
        lam = np.random.default_rng(1).random(14)
        pos = [x for x in r if x @ lam > 0]
        ps = {tuple(x) for x in pos}
        s = np.array([x for x in pos if not any(tuple(x - y) in ps for y in pos)])
        c = (s @ self.g @ s.T).round(9)
        mid = next(i for i in range(3) if (np.abs(c[i]) > 1e-6).sum() == 3)
        s = s[[i for i in range(3) if i != mid][:1] + [mid] + [i for i in range(3) if i != mid][1:]]
        six = {tuple(np.add(E4[i], E4[j]).tolist()): (i, j) for j in range(4) for i in range(j)}
        n = np.einsum("ij,jk,ik->i", s, self.g, s)
        m = {}
        for i in self.one:
            w = tuple((2 * (s @ self.g @ self.q[i]) / n).round().astype(int).tolist())
            if any(w):
                k = ("6", six[w]) if w in six else ("4", E4.index(w)) if w in E4 else ("4b", E4.index(tuple(-x for x in w)))
                m.setdefault((k[0], self.mult[i]), {})[k[1]] = i
        f4, b4, s6 = ([v for k, v in sorted(m.items()) if k[0] == t] for t in ("4", "4b", "6"))
        assert [len(v) for v in f4 + b4 + s6] == [4, 4, 4, 4, 6]
        every = {i for v in m.values() for i in v.values()}
        out = []
        for w, z in SU4:
            for p in itertools.permutations(range(4)) if images else [range(4)]:
                on = [f4[0][p[w[0]]], f4[1][p[w[1]]], b4[0][p[w[2]]], b4[1][p[w[3]]]] + [s6[0][tuple(sorted((p[i], p[j])))] for i, j in z]
                if not any(set(on) == set(o[0]) for o in out):
                    out.append((on, sorted(every - set(on))))
        return out


class Programme:
    def __init__(self):
        self.r, self.c, self.v, self.lo, self.hi, self.n = [], [], [], [], [], 0
        self.low, self.up, self.int = [], [], []

    def var(self, k, low, up, integer):
        i = np.arange(self.n, self.n + k)
        self.n += k
        self.low += [low] * k
        self.up += [up] * k
        self.int += [int(integer)] * k
        return i

    def add(self, cols, vals, lo=-np.inf, hi=np.inf):
        self.r += [len(self.lo)] * len(cols)
        self.c += list(cols)
        self.v += list(vals)
        self.lo.append(lo)
        self.hi.append(hi)

    def solve(self, cost, seconds, gap=1.):
        a = coo_array((np.array(self.v, float), (self.r, self.c)), shape=(len(self.lo), self.n)).tocsc()
        return milp(cost, constraints=LinearConstraint(a, self.lo, self.hi), integrality=self.int, bounds=Bounds(self.low, self.up),
                    options={"time_limit": seconds, "mip_rel_gap": gap})


def search(f, h, need=TYPES, seed=0, delta=.02, big=60., low=.05, seconds=60, exact=True, must=(), never=(), few=False, protect=True, drop=None, allow=None,
           push=None):
    """h: field index of the H_u of the top. exact: A = {h}. few: small sets. drop = {type: copies allowed to stay massless}.
    push: also y.T <= -push. If y.T = 0 every vev has y.v = 0 and the U(1) of y stays unbroken, so "only the Standard Model left" needs y.T < 0.
    allow: function (type, i, j) -> bool that also restricts the entries. Returns {status, vevs, y, A, B} (field indices)."""
    p, one, drop = Programme(), list(f.one), drop or {}
    n = len(one)
    y, s, x, z = p.var(14, -1, 1, 0), p.var(n, 0, 1, 1), p.var(n, 0, big, 0), p.var(1, 1e-2, big, 0)[0]
    at = {v: k for k, v in enumerate(one)}
    qs = f.q / 36.
    for k, v in enumerate(one):
        m = np.abs(qs[v]).sum()
        p.add([*y, s[k]], [*qs[v], -m], lo=-m)
        p.add([x[k], s[k]], [1, -big], hi=0)
        p.add([x[k], s[k]], [1, -low], lo=0)
    for i, j in f.clash:
        p.add([s[at[i]], s[at[j]]], [1, 1], hi=1)
    for v in must:
        p.low[s[at[v]]] = 1
    for v in never:
        p.up[s[at[v]]] = 0
    for c in range(14):
        p.add([*x, z], [*qs[one, c], f.t[c] / 36.], 0, 0)
    a, b = p.var(len(f.H), 0, 1, 1), p.var(len(f.L), 0, 1, 1)
    if protect:
        p.low[a[f.H.index(h)]] = 1
        if exact:
            for i in [*a, *b]:
                if i != a[f.H.index(h)]:
                    p.up[i] = 0
        p.add([*a, *b], [1] * len(a) + [-1] * len(b), lo=1)
        for i, u in enumerate(f.H):
            for j, w in enumerate(f.L):
                if not exact or u == h:
                    q = qs[u] + qs[w]
                    m = np.abs(q).sum() + delta
                    p.add([*y, a[i], b[j]], [*q, -m, m], lo=delta - m)
    if push is not None:
        p.add(y, f.t / 36., hi=-push)
    for t in need:
        ra, rb = f.pairs(t)
        want = {"L": len(f.H) - 1}.get(t, min(len(ra), len(rb))) - drop.get(t, 0)
        k = p.var(len(ra) * len(rb), 0, 1, 1).reshape(len(ra), len(rb))
        for i, u in enumerate(ra):
            for j, w in enumerate(rb):
                if allow and not allow(t, u, w):
                    p.up[k[i, j]] = 0
                q = qs[u] + qs[w]
                m = np.abs(q).sum()
                p.add([*y, k[i, j]], [*q, m], hi=m)
        for r in [*k, *k.T]:
            p.add(r, [1] * len(r), hi=1)
        p.add(k.ravel(), [1] * k.size, lo=want)
    cost = np.zeros(p.n)
    cost[s] = (np.random.default_rng(seed).random(n) + .1) * (1 if few else -1)
    r = p.solve(cost, seconds)
    if r.x is None:
        return {"status": r.status}
    return {"status": r.status, "vevs": [v for k, v in enumerate(one) if r.x[s[k]] > .5], "y": r.x[y], "A": [v for k, v in enumerate(f.H) if r.x[a[k]] > .5],
            "B": [v for k, v in enumerate(f.L) if r.x[b[k]] > .5]}


def theorem(f):
    """For each H_u of the cubic top: which u^c have, for every u^c-bar, q(u) + q(ubar) = q(H) + q(L) for some L. If only 3 of the 7 u^c escape,
    a covector that protects H leaves one of the four u pairs without mass at every order. Integer arithmetic."""
    ua, ub = f.pairs("u")
    ev = np.array(f.d["V"])
    out = {}
    for h in sorted({c[2] for c in f.d["cubic up (Q, u, H)"]}):
        tied = {}
        for u in ua:
            hit = []
            for b in ub:
                hit.append([w for w in f.L if (f.q[u] + f.q[b] == f.q[h] + f.q[w]).all() and (f.f[u]["a"] + f.f[b]["a"] + f.f[h]["a"] + f.f[w]["a"]) % 2 == 0])
            if all(hit):
                tied[u] = [v[0] for v in hit]
        coupled = sorted({c[1] for c in f.d["cubic up (Q, u, H)"] if c[2] == h})
        out[h] = {"u tied to an H_u L term": tied, "u free": [u for u in ua if u not in tied], "u coupled to this H_u": coupled}
    assert len(ev) == 6
    return out


if __name__ == "__main__":
    F = Fields(sys.argv[1])
    print({t: tuple(map(len, F.pairs(t))) for t in TYPES}, "singlets", len(F.one), "clashes", len(F.clash))
    for key, val in theorem(F).items():
        print("H_u", key, val)
