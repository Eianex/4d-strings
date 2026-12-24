# ruff: noqa: E501
"""Does any set of vevs of content 5 have a protected top H_u and given fermion masses? Exact cuts (a2cubed-5).

Variables: covectors y (one, or one for each L with multi=1), a 0-1 variable s_v for each neutral component (s_v = 1
needs y.q_v >= 0 for all y) and the matchings of a2cubed_5_cone.py. D = 0 enters by cuts that hold for all sets:
  "one of T": if S is not flat, T is the complement of a largest non-flat set that contains S;
  the same T for "the vevs that can be on at the flat points of S have rank 8".
Same for a determinant that vanishes at every order: T = complement of a largest set where its block of zeros stays.
real=K: real terms with at most K vevs for each determinant (then "no" is not exact: single sets are discarded).
Status 2 = no set at all, up to DELTA (covector margin, |y_i| <= 1) and rounding. Otherwise a set for all of it.
Run: python FILE FIELDS H=id.comp need=.. [multi=1] [delta=] [seconds=] [rounds=] [seed=] [push=1] [real=K]
[milp=..: only these determinants inside the integer program, the others through cuts] [single=1] [out=FILE]
"""

import json
import sys
import time

import a2cubed_5_cone as cone
import a2cubed_5_hit as hit
import a2cubed_5_lib as lib
import numpy as np
from scipy.optimize import linear_sum_assignment


def tables(d, h, need):
    """Determinants asked for: name -> (rows, columns, (i, j) -> products of fields, rank)."""
    o = d.of
    out = {
        "L": ([i for i in o["H"] if i != h], o["L"], lambda i, j: [(i, j)], 5),
        "e": (o["eb"], o["e"], lambda i, j: [(i, j)], 1),
        "d": (o["db"], o["d"], lambda i, j: [(i, j)], 9),
        "Q": (o["Qb"], o["Q"], lambda i, j: [(i, j)], 3),
        "U": (o["Q"], o["Qb"] + o["u"], lambda i, j: [(i, j) if j in o["Qb"] else (i, j, h)], 6),
        "T": (o["Qb"], c := sorted({b for a, b, _ in d.up if a == h}), lambda i, j: [(i, j)], len(c) - 1),
    }

    def down(i, j):
        if i in o["Q"]:
            return [(i, j)] if j in o["Qb"] else [(i, j, x) for x in o["L"]]
        return [(i, j)] if j in o["d"] else []

    out["D"] = (o["Q"] + o["db"], o["Qb"] + o["d"], down, 15)
    return {k: out[k] for k in need}


class Det:
    """Which determinants vanish for a set of vevs: all orders (real relaxation, with memo) and real terms."""

    def __init__(self, d, h, need):
        self.d, self.tab, self.memo = d, tables(d, h, need), {}

    def can(self, base, on):
        yes, no = self.memo.setdefault(base, ([], []))
        s = frozenset(on)
        if any(y <= s for y in yes):
            return True
        if any(s <= n for n in no):
            return False
        ok, x = self.d.lp(base, on)
        if ok:
            yes.append(frozenset(v for v, k in zip(on, x, strict=False) if k > 1e-9))
        else:
            no.append(s)
        return ok

    def block(self, name, on):
        """None if a complete matching of allowed entries exists, else the products whose absence forbids it."""
        a, b, f, want = self.tab[name]
        m = np.array([[any(self.can(x, on) for x in f(i, j)) for j in b] for i in a])
        r, c = linear_sum_assignment(~m)
        if m[r, c].sum() >= want:
            return None
        match = {int(j): int(i) for i, j in zip(r, c, strict=True) if m[i, j]}
        rows, cols = set(range(len(a))) - set(match.values()), set()
        todo = list(rows)
        while todo:
            for j in np.flatnonzero(m[todo.pop()]).tolist():
                if j not in cols:
                    cols.add(j)
                    if match[j] not in rows:
                        rows.add(match[j])
                        todo.append(match[j])
        return [x for i in rows for j in range(len(b)) if j not in cols for x in f(a[i], b[j])]

    def order(self, name, on, top):
        """Least total number of vevs of a complete matching of real terms, None if there is none up to `top` each."""
        a, b, f, want = self.tab[name]
        w = np.full((len(a), len(b)), 1000)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                for base in f(x, y):
                    if self.can(base, on):
                        m = self.d.term(base, on, top, seconds=5)
                        if m not in (None, "time") and (len(base) > 2 or self.d.real(base, m)):
                            w[i, j] = min(w[i, j], len(m))
        r, c = linear_sum_assignment(w)
        v = sorted(w[r, c].tolist())[:want]
        return sum(v) if v[-1] < 1000 else None


def main(fields, *args):
    o = dict(a.split("=", 1) for a in args)
    d = lib.Data(fields)
    h = d.at[tuple(map(int, o["H"].split(".")))]
    rng = np.random.default_rng(int(o.get("seed", 0)))
    p, ys = cone.build(d, h, o.get("milp", o["need"]).split(","), float(o.get("delta", 0.01)), rng, "multi" in o)
    for c in ys[0]:
        p.cost[c] = 0
    s = dict(zip(d.vev, p.var(len(d.vev), 0, 1, True), strict=True))
    for v in d.vev:
        p.cost[s[v]] = -float(rng.random()) * float(o.get("push", 0))
        q = d.q[v] / d.sc
        for y in ys:
            p.add([*y, s[v]], [*q, -np.abs(q).sum()], -np.abs(q).sum(), np.inf)
    if "single" in o:  # one component of each multiplet
        by = {}
        for v in d.vev:
            by.setdefault(d.id[v][0], []).append(s[v])
        for k in by.values():
            p.add(k, [1] * len(k), 0, 1)
    g = hit.Hit(d, h, [], int(o.get("seed", 0)))
    det = Det(d, h, [k for k in o["need"].split(",") if k in "LedQUTD"])
    t0 = time.time()
    for n in range(int(o.get("rounds", 100))):
        r = p.solve(float(o.get("seconds", 100)), 1.0)
        if r.x is None:
            print(o, "round", n, "status", r.status, round(time.time() - t0), "s", flush=True)
            return
        y = r.x[: d.nc * len(ys)].reshape(-1, d.nc)
        on = [v for v in d.vev if (y @ d.q[v] / d.sc).min() >= -1e-7]  # everything the covectors allow
        good = d.usable(on) if on else None
        rank = d.rank(good) if good else 0
        if n % 5 == 0:
            print(n, round(time.time() - t0), "s; on", len(on), "usable", len(good or []), "rank", rank, flush=True)
        if good is None:
            for _ in range(3):
                t = g.grow(on, lambda x: d.wall(x) is not None)
                p.add([s[v] for v in t], [1] * len(t), 1, np.inf)
        elif rank < 8:
            for _ in range(2):  # the rank of the usable part grows with the set
                t = g.grow(on, lambda x: (lambda u: u is None or d.rank(u) < 8)(d.usable(x)))
                p.add([s[v] for v in t], [1] * len(t), 1, np.inf)
        elif bad := {k: x for k in det.tab if (x := det.block(k, good))}:
            for z in bad.values():
                t = g.grow(good, lambda x, z=z: not any(det.can(i, x) for i in z))
                p.add([s[v] for v in t], [1] * len(t), 1, np.inf)
            print("  round", n, round(time.time() - t0), "s, vanish at every order:", list(bad), flush=True)
        elif "real" in o and None in (k := {x: det.order(x, good, int(o["real"])) for x in det.tab}).values():
            print("  round", n, round(time.time() - t0), "s, total orders", k, flush=True)
            p.add([s[v] for v in d.vev if v not in on], [1] * (len(d.vev) - len(on)), 1, np.inf)
        else:
            pos = on
            if "real" in o:
                print("total orders", k)
            print(o, "round", n, "FOUND", len(good), "allowed", len(pos), round(time.time() - t0), "s")
            if "out" in o:
                with open(o["out"], "w", encoding="utf8") as fo:
                    json.dump({"H_u": d.id[h], "y": y.tolist(), "vevs": [d.id[v] for v in d.usable(pos)]}, fo)
            return
    print(o, "rounds used up")


if __name__ == "__main__":
    main(*sys.argv[1:])
