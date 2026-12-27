# ruff: noqa: E501
r"""Which heavy d pairs carry proton decay, and whether a zero of the inverse mass matrix can stop it (task m16).  Whole numbers, no coefficient.

Classes in units of theta (relations-3).  A pair (D, Db) from W has classes (c, 2 - c).  c = 0: D couples to QL and to ud.  c = 2: Db couples to QQ and to ue.  c = 1: to neither.
Exchange of the pairs of class 0:   A(QL, ud) = v^+ w,   v = M^-1 a,  w = M^-1 b,   a_i = (D_i Q L), b_i = (D_i u d) on light states, M_ij = (D_i Db_j).
A = 0 for every value of the entries  if and only if  no Db_j is reached by both.  Db_j is reached by D_i if M without row i and column j still has a full matching.
For each entry: least number of vevs of the set that feeds it, any degree, or none.
Run: python FILE DEFS.json CACHE.jsonl HIDDEN.jsonl PAIR.json OUT.json SCRATCH KEY,KEY [CAP]
"""

import json
import sys
import time

import numpy as np
from generic_count_lib import inside
from m16_count import Terms, kept
from relations3_hidden import load
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def classes(m, on, ty):
    """Fields of a type by class: 0, 1, 2 in units of theta, matter 1, for the characters where t generates everything left."""
    b = m.lattice(on)
    ref = {k: next(j for j, t in enumerate(m.type) if t == k) for k in set(m.type)}
    return b, ref, [j for j, t in enumerate(m.type) if t == ty]


class Low:
    """Least degree of a product of the vevs ON that fills W with some fields."""

    def __init__(self, t, on, cap):
        self.t, self.on, self.cap, self.memo = t, list(on), cap, {}

    def __call__(self, *f):
        t = self.t
        key = tuple(sorted((*t.co[j].tolist(), *t.right[j].tolist()) for j in f))
        if key not in self.memo:
            self.memo[key] = self.least(f)
        return self.memo[key]

    def least(self, f):
        t, n = self.t, len(self.on)
        ids = [t.zero[i] for i in self.on]
        tgt, tor = t.w - t.co[list(f)].sum(0), np.flatnonzero(t.d != 0)
        z = np.zeros((len(t.d), len(tor)))
        z[tor, range(len(tor))] = -t.d[tor]
        c = np.r_[np.ones(n), np.zeros(len(tor))]
        s = milp(c, constraints=[LinearConstraint(np.c_[t.co[ids].T, z], tgt, tgt), LinearConstraint(c[None], 0, self.cap), LinearConstraint(np.c_[t.right[ids].T, np.zeros((3, len(tor)))], -np.inf, -6 - t.right[list(f)].sum(0))],
                 integrality=np.ones(len(c)), bounds=Bounds(-99 * (1 - c), 99 - (99 - self.cap) * c), options={"time_limit": 20})
        return None if s.x is None else int(round(s.x[:n].sum()))


def full(m):
    return int((maximum_bipartite_matching(csr_matrix(m.astype(int))) >= 0).sum()) if m.size else 0


def reached(m):
    """reach[i, j]: the inverse (or the light projection) joins D_i to Db_j for generic entries."""
    r = full(m)
    out = np.zeros(m.shape, bool)
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            k = np.delete(np.delete(m, i, 0), j, 1)
            out[i, j] = full(k) >= r - 1
    return out


def one(ct, r, x, cap):
    m, zero = ct.m, x["zero"]
    t = Terms(r, zero, m.c.r)
    low, b = Low(t, range(len(zero)), cap), m.lattice(zero)
    st = {}
    for j, k in enumerate(m.type):
        st.setdefault(k, []).append(j)
    w = lambda *f: inside(b, m.t - sum(m.x[j] for j in f))  # noqa: E731
    groups = lambda k: list({tuple(j for j in st[k] if inside(b, m.x[j] - m.x[i])) for i in st[k]})  # noqa: E731
    # light matter: the class with most fields; checked with the Yukawas and the Majorana operator
    best = [(q, u, d, ll, e, hu, hd) for q in groups("Q") for u in groups("u") for hu in groups("H") if w(q[0], u[0], hu[0]) for hd in groups("L") if inside(b, m.x[hu[0]] + m.x[hd[0]]) for d in groups("d") if w(q[0], d[0], hd[0]) for ll in groups("L") if inside(b, m.t - 2 * m.x[ll[0]] - 2 * m.x[hu[0]])
            for e in groups("e") if w(ll[0], e[0], hd[0]) if min(len(q), len(u), len(d), len(ll), len(e)) >= 3]
    assert len({tuple(map(min, z)) for z in best}) == 1, [list(map(len, z)) for z in best]
    q, u, d, ll, e, hu, hd = best[0]
    out = {"fields of the light classes Q u d L e Hu Hd": list(map(len, best[0]))}
    for name, a, abar, p1, p2 in (("c = 0", "d", "db", (q, ll), (u, d)), ("c = 2", "db", "d", (q, q), (u, e))):
        g = [z for z in groups(a) if w(z[0], p1[0][0], p1[1][0])]
        h = [z for z in groups(a) if w(z[0], p2[0][0], p2[1][0])]
        assert g == h, "a pair couples to one side only"                      # the rule: same class on both sides
        if not g:
            out[name] = "no pair"
            continue
        g = g[0]
        bar = [j for j in st[abar] if w(g[0], j)]
        M = [[low(i, j) for j in bar] for i in g]
        A, B = ([min((v for y in p[0] for z in p[1] if (v := low(i, y, z)) is not None), default=None) for i in g] for p in (p1, p2))
        z = reached(np.array([[v is not None for v in k] for k in M]))
        ra, rb = (np.array([v is not None for v in k]) @ z.astype(int) > 0 for k in (A, B))
        out[name] = {"D": len(g), "partners": len(bar), "mass, vevs": M, "first coupling, vevs": A, "second coupling, vevs": B, "partners reached by both": int((ra & rb).sum()), "names": [m.c.name[j] for j in g], "partner names": [m.c.name[j] for j in bar]}
    # pairs that do not mediate
    other = [j for j in st["d"] if j not in d and not w(j, q[0], ll[0]) and not any(w(j, k) for k in st["db"] if w(k, q[0], q[0]))]
    out["d fields outside the three classes"] = len(other)
    S = [j for j in st["db"] if w(d[0], j)]
    out["c = 1"] = {"D with the light ones": len(d), "partners": len(S), "mass, vevs": [[low(i, j) for j in S] for i in d]}
    return out


def main(defs, cache, hidden, pair, out, tmp, keys, cap="60"):
    cs, ok, res = {r["key"]: r for r in map(json.loads, open(cache))}, kept(pair), []
    for h in map(json.loads, open(hidden)):
        if h["key"] not in ok or h["key"] not in keys.split(",") and keys != "all":
            continue
        ct, seen = load(defs, h["key"], tmp), {}
        neu = [int(j) for j in ct.neu]
        for x in h["kept"]:
            if x["from K"] == ok[h["key"]] and x["D"] == "every charge broken" and x["mu from K"]:
                seen.setdefault(ct.canon([neu.index(j) for j in x["zero"]]), []).append(x)
        for i, xs in enumerate(sorted(seen.values(), key=lambda v: len(v[0]["class t"]) - v[0]["free"])):
            t0 = time.time()
            o = {"key": h["key"], "orbit": i} | one(ct, cs[h["key"]], xs[0], int(cap))
            print(json.dumps(o), f"{time.time() - t0:.0f} s", flush=True)
            res.append(o)
            json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
