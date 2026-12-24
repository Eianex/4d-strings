# ruff: noqa: E501
"""Best protected set of content 5 inside a discrete symmetry: one mixed integer program (a2cubed-5).

On top of a2cubed_5_cov.py (D = 0, one component per multiplet, covector y that forbids mu at every order):
  masses  every matched entry needs a real term with at most KMAX vevs that are on; the sum of the orders is minimised;
          late=COST also accepts entries that only the covector allows (order 99; with rounds=N real terms are
          then asked for, up to 14 vevs, by adding cuts);
  F       strong: W = dW = 0 up to degree DEG (each term of W has at least two factors off, counted with powers).
The matched entries are the largest term of the determinant when all vevs have one size. "No" depends on KMAX, DELTA, BIG.
Run: python FILE FIELDS H=id.comp out=OUT even=FILE:c1.c2... [K=4] [F=6] [keep=Q36.0,..] [force=Q92.0] [early=Q92.0] [seconds=] [delta=]
     [seed=] [noise=] [only=N:seed] [rounds=]
"""

import json
import sys
import time

import a2cubed_5_lib as lib
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

BAR = {"d": "db", "e": "eb", "Q": "Qb", "L": "H"}


class Prog:
    def __init__(self):
        self.r, self.c, self.v, self.lo, self.hi = [], [], [], [], []
        self.l, self.u, self.int, self.cost = [], [], [], []

    def var(self, n, low, up, integer=False, cost=0.0):
        k = len(self.l)
        self.l += [low] * n
        self.u += [up] * n
        self.int += [int(integer)] * n
        self.cost += [cost] * n
        return list(range(k, k + n))

    def add(self, cols, vals, low, high):
        self.r += [len(self.lo)] * len(cols)
        self.c += list(cols)
        self.v += [float(v) for v in vals]
        self.lo.append(low)
        self.hi.append(high)

    def solve(self, seconds, gap):
        a = coo_matrix((self.v, (self.r, self.c)), shape=(len(self.lo), len(self.l))).tocsr()
        return milp(
            np.array(self.cost),
            constraints=LinearConstraint(a, self.lo, self.hi),
            integrality=np.array(self.int),
            bounds=Bounds(self.l, self.u),
            options={"time_limit": seconds, "mip_rel_gap": gap},
        )


def even(d, spec):
    f, c = spec.split(":")
    with open(f, encoding="utf8") as fo:
        r = next(r for r in json.load(fo) if ".".join(map(str, r["c"][: d.nc])) == c)
    return [d.at[tuple(v)] for v in r["vevs"]]


def build(d, h, kmax, deg, keep, delta, big, most, avoid=(), late=0, force=(), early=()):
    p, nv = Prog(), len(d.vev)
    y = p.var(d.nc, -1, 1)
    s = dict(zip(d.vev, p.var(nv, 0, 1, True, 1e-3), strict=True))
    x = p.var(nv, 0, big)
    z = p.var(1, 1e-3, np.inf)
    q = d.q / d.sc
    for v, xv in zip(d.vev, x, strict=True):
        m = np.abs(q[v]).sum()
        p.add([*y, s[v]], [*q[v], -m], -m, np.inf)
        p.add([xv, s[v]], [1, -1], 0, np.inf)
        p.add([xv, s[v]], [1, -big], -np.inf, 0)
    for j in d.of["L"]:
        p.add(y, q[h] + q[j], delta, np.inf)
    for c in range(d.nc):
        p.add([*x, *z], [*q[d.vev, c], d.t[c] / d.sc], 0, 0)
    by = {}
    for v in d.vev:
        by.setdefault(d.id[v][0], []).append(s[v])
    for k in by.values():
        if len(k) > 1:
            p.add(k, [1] * len(k), 0, 1)
    pool = lib.Pool(d, 3 if max(deg, kmax) <= 6 else 4)
    if deg:
        for t in pool.terms((), deg)[1:]:
            for m in t.tolist():
                w = {v: m.count(v) for v in m}
                p.add([s[v] for v in w], w.values(), 0, len(m) - 2)
    ent = {}
    for name, bar in BAR.items():
        a = [i for i in d.of[bar] if not (name == "L" and i == h)]
        for i in a:
            for j in d.of[name]:
                if j in keep:
                    continue
                if late and j not in early:  # allowed by the covector only: order unknown, more than kmax vevs
                    e = p.var(1, 0, 1, True, float(late))[0]
                    ent[name, i, j, 99] = e
                    w = q[i] + q[j]
                    m = np.abs(w).sum()
                    p.add([*y, e], [*w, m], -np.inf, m)
                for k, t in enumerate(pool.terms((j, i), kmax)):
                    if k > most.get(name, kmax):
                        break
                    t = sorted({tuple(sorted(set(m))) for m in t.tolist() if d.real((j, i), m)}, key=len)
                    t = [m for n, m in enumerate(t) if not any(set(o) <= set(m) for o in t[:n])]
                    if not t:
                        continue
                    e = p.var(1, 0, 1, True, float(k))[0]
                    ent[name, i, j, k] = e
                    w = p.var(len(t), 0, 1)
                    p.add([e, *w], [1, *[-1] * len(t)], -np.inf, 0)
                    for n, m in zip(w, t, strict=True):
                        for v in m:
                            p.add([n, s[v]], [1, -1], -np.inf, 0)
        for i in a:
            p.add([e for (n, r, _, _), e in ent.items() if (n, r) == (name, i)] or [y[0]], *one(ent, name, 1, i))
        for j in d.of[name]:
            c = [e for (n, _, r, _), e in ent.items() if (n, r) == (name, j)]
            if c:
                p.add(c, [1] * len(c), int(j in force), 1)
        want = min(len(a), len(d.of[name])) - (name == "e") * sum(d.eaten.values())
        c = [e for (n, *_), e in ent.items() if n == name]
        p.add(c or [y[0]], [1] * len(c) or [0], want, np.inf)
    for on in avoid:  # not this set, nor a subset of it
        p.add([s[v] for v in d.vev if v not in on], [1] * (nv - len(on)), 1, np.inf)
    return p, s, y, ent


def real(d, base, on):
    """Is there a real term with any number of vevs from `on`?"""
    if not d.lp(base, on)[0]:
        return False
    m = d.term(base, on, 14, seconds=10)
    return m not in (None, "time")


def more(d, base, on):
    """Vevs of which one is needed for a term: complement of a largest set without any (linear relaxation)."""
    on, out = list(on), []
    if d.lp(base, on)[0]:  # only the integers fail: weaker cut
        return [v for v in d.vev if v not in on]
    for v in np.random.default_rng(len(on)).permutation([v for v in d.vev if v not in on]):
        if d.lp(base, [*on, int(v)])[0]:
            out.append(int(v))
        else:
            on.append(int(v))
    return out


def one(ent, name, at, i):
    n = sum(1 for (a, *r) in ent if (a, r[at - 1]) == (name, i))
    return ([1] * n or [0]), 0, 1


def main(fields, *args):
    o = dict(a.split("=", 1) for a in args)
    d = lib.Data(fields)
    h = d.at[tuple(map(int, o["H"].split(".")))]
    if "even" in o:
        d.vev = even(d, o["even"])
    if "only" in o:  # random part of the vevs (N:seed), to save memory
        n, seed = map(int, o["only"].split(":"))
        d.vev = sorted(int(v) for v in np.random.default_rng(seed).permutation(d.vev)[:n])
    nm = {d.nm(i): i for i in range(len(d.id))}
    keep = {nm[k] for k in o.get("keep", "").split(",") if k}
    most = {k.split(":")[0]: int(k.split(":")[1]) for k in o.get("most", "").split(",") if k}
    t0 = time.time()
    p, s, y, ent = build(d, h, int(o.get("K", 4)), int(o.get("F", 0)), keep, float(o.get("delta", 0.01)),
                         float(o.get("big", 300)), most, (), float(o.get("late", 0)),
                         {nm[k] for k in o.get("force", "").split(",") if k},
                         {nm[k] for k in o.get("early", "").split(",") if k})
    if "seed" in o:  # another optimum: random small costs
        w = np.random.default_rng(int(o["seed"])).random(len(d.vev)) * float(o.get("noise", 1))
        for v, c in zip(d.vev, w, strict=True):
            p.cost[s[v]] = c
    for n in range(int(o.get("rounds", 1))):
        r = p.solve(float(o.get("seconds", 100)), float(o.get("gap", 0.05)))
        print(o if not n else n, "\nstatus", r.status, "size", len(p.lo), len(p.l), "seconds",
              round(time.time() - t0, 1), flush=True)
        if r.x is None:
            return
        on = [v for v in d.vev if r.x[s[v]] > 0.5]
        bad = [(e, k) for e, k in ent.items() if e[3] == 99 and r.x[k] > 0.5 and not real(d, (e[2], e[1]), on)]
        if not bad:
            break
        for e, k in bad:  # late entries without a real term: at least one vev more is needed
            out = more(d, (e[2], e[1]), on)
            p.add([k, *(s[v] for v in out)], [1, *[-1] * len(out)], -np.inf, 0)
        if d.rank(on) < 8:
            print("rank", d.rank(on))
    else:
        print("late entries without a real term:", [(d.nm(e[2]), d.nm(e[1])) for e, _ in bad])
    if d.rank(on) < 8:
        print("RANK", d.rank(on))
    on = [v for v in d.vev if r.x[s[v]] > 0.5]
    k = {n: sorted(e[3] for e, c in ent.items() if e[0] == n and r.x[c] > 0.5) for n in BAR}
    print(len(on), "vevs, usable", len(d.usable(on) or []), "rank", d.rank(on), "orders", k, "bound", r.mip_dual_bound)
    print([d.nm(v) for v in on])
    with open(o["out"], "w", encoding="utf8", newline="\n") as fo:
        json.dump({"H_u": d.id[h], "vevs": [d.id[v] for v in on], "y": [float(r.x[c]) for c in y], "orders": k}, fo)


if __name__ == "__main__":
    main(*sys.argv[1:])
