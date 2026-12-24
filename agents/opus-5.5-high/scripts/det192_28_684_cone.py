"""One integer program over all vev sets of 28:684: D = 0, a top H_u without mu term, pairs heavy.

Unknowns: on_s and x_s = sum |v|^2 for each neutral charge class. Conditions, all necessary:
  D      sum x_s s = -T on the 16 commuting charges, XMIN on_s <= x_s <= XMAX on_s;
  tie    a field that ties the two colour halves and one that ties the two weak halves are on;
  mass   a matching of the needed size for each type, after the eaten fields; an entry (a, b) that
         is used needs -(a + b) in the cone of the vevs that are on (at most vmax vevs if given);
  top    the matchings of Q and u leave out one Q and one u of the cubic coupling of h;
  mu     by default one covector y with y.s >= 0 on the vevs and y.(h + l) >= 1 for all l in L;
         pairy: one covector for each class of L; orderN: y.s >= -1/N, only N vevs or more;
         block, mixed: the light H_u is a mixture with h, from a zero block (rows A with h, columns
         B) of the 13 x 16 matrix; det192_28_684_mu.py passes exact cuts instead of covectors.
`types`: the mass conditions asked for; a short list that is impossible is a stronger negative.
Run: ... python FILE {su5|sm} H TYPES(comma) [SECONDS] [notop] [pairy] [block] [orderN]
"""

import json
import sys
import time

import det192_28_684_cov as cov
import det192_28_684_lib as lib
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def build(p, h, su5, types, top=True, pairy=False, tie=True, mu=True, seconds=300, seed=None,
          block=False, order=None, cuts=(), mixed=False, vmax=None):
    ch, s = p.iq / p.den, cov.vevs(p, "su5" if su5 else "sm")
    ns, d, T = len(s), p.rank, p.it / p.den
    S = np.array([x for x, _ in s])
    # vevs in one unit of a class: 1, or the number of fields of a hidden SU(5) invariant
    weight = [len(m) if min(m) < 0 else 1 for _, m in s]
    low, up, integ, rows, lo, hi = [], [], [], [], [], []

    def new(k, a, b, z=0):
        i = len(low)
        low.extend([a] * k)
        up.extend([b] * k)
        integ.extend([z] * k)
        return i

    def add(c, a, b):
        rows.append(c)
        lo.append(a)
        hi.append(b)
    on, x = new(ns, 0, 1, 1), new(ns, 0, cov.XMAX)
    for j in range(d):
        add({x + i: S[i, j] for i in range(ns) if S[i, j]}, -T[j], -T[j])
    for i in range(ns):
        add({x + i: 1, on + i: -cov.XMAX}, -np.inf, 0)
        add({x + i: 1, on + i: -cov.XMIN}, 0, np.inf)
    if tie:
        for g in ((95, 96), cov.TIE):
            add({on + i: 1 for i in range(ns) if set(s[i][1]) & set(g)}, 1, np.inf)
    soft = -1 / order if order else 0.
    ell = cov.classes(p, p.of("L"))
    at_block = len(low)
    if mixed:
        hs, ls = p.of("Lc").tolist(), p.of("L").tolist()
        cr, cc = new(13, 0, 1, 1), new(16, 0, 1, 1)
        # rank 12 of the matrix leaves only the eaten doublet when it lies in the rows A: ask for
        # rank 11, or for a vev whose share of the eaten doublet is outside A
        eat, extra = p.eaten_rows(), {}
        for i, (_, m) in enumerate(s):
            out = sorted({a for k in m if k in eat for a in eat[k]})
            if out:
                z = new(1, 0, 1)
                add({z: 1, on + i: -1}, -np.inf, 0)
                add({z: 1, **{cr + hs.index(a): -1 for a in out}}, -np.inf, 0)
                extra[z] = -1
        add(dict.fromkeys(extra, 1), 0, 1)
        add({**{cr + i: 1 for i in range(29)}, **extra}, -np.inf, 11)
        up[cr + hs.index(h)] = 0
        for i, a in enumerate(hs):
            for j, b in enumerate(ls):
                t = tuple([*(-p.iq[a] - p.iq[b]), -(p.k[a] + p.k[b])])
                for c in cuts.get(t, ()):
                    add({**{on + u: 1 for u in c}, cr + i: -1, cc + j: -1}, -np.inf, len(c) - 1)
        cuts = ()
    for c in cuts:                                    # a neutral H_u L term made of these classes
        add({on + i: 1 for i in c}, -np.inf, len(c) - 1)
    if block:
        cr, cc = new(13, 0, 1, 1), new(16, 0, 1, 1)
        hs, ls = p.of("Lc").tolist(), p.of("L").tolist()
        add({**{cr + i: 1 for i in range(13)}, **{cc + j: 1 for j in range(16)}}, -np.inf, 12)
        up[cr + hs.index(h)] = 0
        mu = False
        y = new(d, -cov.BOX, cov.BOX)
        for i in range(ns):
            b = cov.BOX * np.abs(S[i]).sum()
            add({**{y + j: S[i, j] for j in range(d) if S[i, j]}, on + i: -b}, soft - b, np.inf)
        for r in p.simple:
            add({y + j: r[j] for j in range(d) if abs(r[j]) > 1e-9}, 0, np.inf)
        for i, a in enumerate(hs):
            for j, c in enumerate(ls):
                z = ch[a] + ch[c]
                b = cov.BOX * np.abs(z).sum() + 1
                add({**{y + q: z[q] for q in range(d) if z[q]}, cr + i: b, cc + j: b}, 1, np.inf)
    for group in ([[w] for w, _ in ell] if pairy else [[w for w, _ in ell]]) if mu else []:
        y = new(d, -cov.BOX, cov.BOX)
        for i in range(ns):
            b = cov.BOX * np.abs(S[i]).sum()
            add({**{y + j: S[i, j] for j in range(d) if S[i, j]}, on + i: -b}, soft - b, np.inf)
        for r in [] if pairy else p.simple:             # Weyl chamber of SU(5) x SU(2): no loss
            add({y + j: r[j] for j in range(d) if abs(r[j]) > 1e-9}, 0, np.inf)
        for w in group:
            z = ch[h] + w
            add({y + j: z[j] for j in range(d) if z[j]}, 1, np.inf)
    memo = {}
    for t in types:
        a, b, need = cov.NEED[t]
        ra, rb, at = cov.classes(p, p.of(a)), cov.classes(p, p.of(b)), {}
        for i, (wa, ma) in enumerate(ra):
            for j, (wb, mb) in enumerate(rb):
                if a == b and j < i:
                    continue
                m = min(len(ma), len(mb))
                key = tuple(np.round((wa + wb) * p.den).astype(int))
                if key not in memo:
                    o = new(1, 0, 1, 1)
                    k = new(ns, 0, cov.LMAX)
                    for q in range(d):
                        add({**{k + u: S[u, q] for u in range(ns) if S[u, q]},
                             **({o: (wa + wb)[q]} if (wa + wb)[q] else {})}, 0, 0)
                    for u in range(ns):
                        add({k + u: 1, on + u: -min(cov.LMAX, vmax or 99)}, -np.inf, 0)
                    if vmax:
                        add({**{k + u: weight[u] for u in range(ns)}, o: -vmax}, -np.inf, 0)
                    memo[key] = o
                z = new(1, 0, m)
                add({z: 1, memo[key]: -m}, -np.inf, 0)
                at[i, j] = z
        for i, (_, ma) in enumerate(ra):
            cut = top and t in "Qu" and bool(set(ma) & set(cov.TOP[h][t == "u"]))
            add({z: 1 for k, z in at.items() if i in (k if a == b else k[:1])}, 0, len(ma) - cut)
        if a != b:
            for j, (_, mb) in enumerate(rb):
                add({z: 1 for k, z in at.items() if k[1] == j}, 0,
                    len(mb) - (t == "L" and h in mb))
        add({z: 1 + (a == b) for z in at.values()}, need, np.inf)
    r = [(i, j, z) for i, c in enumerate(rows) for j, z in c.items()]
    i, j, z = zip(*r, strict=True)
    m = coo_matrix((z, (i, j)), shape=(len(rows), len(low))).tocsr()
    cost = np.zeros(len(low))
    if seed is not None:
        cost[on:on + ns] = np.random.default_rng(seed).normal(size=ns) - .3
    g = milp(cost, integrality=integ, bounds=Bounds(low, up), constraints=[LinearConstraint(
        m, lo, hi)], options={"time_limit": seconds})
    g.at = at_block
    live = None if g.x is None else [i for i in range(ns) if g.x[on + i] > .5]
    return g, live, s


if __name__ == "__main__":
    f, _, _ = lib.load()
    p = lib.Pieces(f)
    a, t0 = sys.argv, time.time()
    types = a[3].split(",") if a[3] != "-" else []
    sec = float(a[4]) if len(a) > 4 else 300
    for h in map(int, a[2].split(",")):
        r, on, s = build(p, h, a[1] == "su5", types, "notop" not in a, "pairy" in a, seconds=sec,
                         block="block" in a, order=next(
                             (int(t[5:]) for t in a if t.startswith("order")), None))
        print(a[1], h, types, a[5:], "status", r.status, r.message.split(".")[0],
              f"{time.time() - t0:.0f} s", flush=True)
        if on is not None:
            print("   on", json.dumps([s[i][1] for i in on]), flush=True)
