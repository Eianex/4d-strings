# ruff: noqa: E501
"""All sets of vevs of content 5 with the top's H_u protected: implicit hitting set with exact cuts (a2cubed-5).

A set S of neutral components is wanted with
  P (falls with S): no product h L v_1 ... v_k from S obeys the rules, for every L and every k;
  F: -Tr q = sum |v|^2 q with every |v|^2 > 0 on S;  R, M (grow with S): the charges of S have rank 8; mass
     matrices of enough rank.
Master: 0-1 program with one variable for each component. Every candidate that fails gives a cut that holds for ALL
sets: "not all of this support", "at least one of these" or "v needs one of these". The list of cuts is stored; if they have no 0-1
solution, no set exists. Run: python FILE FIELDS OUT H=id.comp [need=d,e,L,Q] [seconds=..] [cuts=OUT_OLD]
"""

import json
import sys
import time

import a2cubed_5_lib as lib
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp

BAR = {"d": "db", "e": "eb", "Q": "Qb", "L": "H"}


class Hit:
    def __init__(self, d, h, need, seed=0, single=False):
        self.d, self.h, self.need = d, h, need
        self.rng = np.random.default_rng(seed)
        self.pos = {v: n for n, v in enumerate(d.vev)}
        self.no, self.some = [], []  # cuts: frozensets of components
        self.imp = []  # (v, set): v on needs one of the set on
        self.memo, self.by = {}, {}
        if single:  # one component of each multiplet
            by = {}
            for v in d.vev:
                by.setdefault(d.id[v][0], []).append(v)
            self.no += [frozenset(x) for x in by.values() if len(x) == 2]

    # ------------------------------------------------ properties
    def entry(self, i, j, on):
        """Real relaxation of 'the entry (i, j) is allowed with vevs from on' (monotone; memo of both answers)."""
        yes, no = self.memo.setdefault((i, j), ([], []))
        s = frozenset(on)
        if any(y <= s for y in yes):
            return True
        if any(s <= n for n in no):
            return False
        ok, x = self.d.lp((i, j), on)
        if ok:
            yes.append(frozenset(v for v, k in zip(on, x, strict=False) if k > 1e-9))
        else:
            no.append(s)
        return ok

    def matrix(self, name, on):
        a, b = self.d.of[BAR[name]], self.d.of[name]
        if name == "L":
            a = [i for i in a if i != self.h]
        return a, b, np.array([[self.entry(i, j, on) for j in b] for i in a])

    def short(self, name, on):
        """None if the matching is complete, else a block of rows x columns whose zeros forbid it."""
        a, b, m = self.matrix(name, on)
        r, c = linear_sum_assignment(~m)
        want = min(m.shape) - self.d.eaten.get("(0, 0, 0, 6)", 0) * (name == "e")
        got = int(m[r, c].sum())
        if got >= want:
            return None
        # Koenig: rows reachable from unmatched rows by alternating paths
        match = {int(j): int(i) for i, j in zip(r, c, strict=True) if m[i, j]}
        rows = set(range(len(a))) - set(match.values())
        cols = set()
        todo = list(rows)
        while todo:
            i = todo.pop()
            for j in np.flatnonzero(m[i]):
                if int(j) not in cols:
                    cols.add(int(j))
                    k = match[int(j)]
                    if k not in rows:
                        rows.add(k)
                        todo.append(k)
        assert len(a) - len(rows) + len(cols) == got
        return [(a[i], b[j]) for i in rows for j in range(len(b)) if j not in cols]

    def grow(self, s, fails):
        """Largest superset (greedy) for which `fails` still holds; returns the components left out."""
        s = list(s)
        out = [v for v in self.d.vev if v not in s]
        rest = []
        for v in self.rng.permutation(out):
            v = int(v)
            if fails([*s, v]):
                s.append(v)
            else:
                rest.append(v)
        return frozenset(rest)

    # ------------------------------------------------ master
    def master(self, objective):
        n = len(self.d.vev)
        some = [(None, c) for c in self.some] + self.imp
        rows, lo, hi = np.zeros((len(self.no) + len(some), n)), [], []
        for k, c in enumerate(self.no):
            rows[k, [self.pos[v] for v in c]] = 1
            lo.append(0)
            hi.append(len(c) - 1)
        for k, (u, c) in enumerate(some):
            rows[len(self.no) + k, [self.pos[v] for v in c]] = 1
            if u is not None:
                rows[len(self.no) + k, self.pos[u]] = -1
            lo.append(int(u is None))
            hi.append(n)
        cons = LinearConstraint(rows, lo, hi) if len(rows) else ()
        r = milp(
            objective,
            constraints=cons,
            integrality=np.ones(n),
            bounds=Bounds(0, 1),
            options={"time_limit": 300, "mip_rel_gap": 1.0},
        )
        if r.x is None:
            return "none" if r.status == 2 else "time"
        return [v for v, x in zip(self.d.vev, r.x, strict=True) if x > 0.5]

    def cut(self, s):
        """Add the cuts violated by s; False if s is good, None if undecided."""
        d, new = self.d, 0
        late = []
        for j in d.of["L"]:
            ok, _ = d.lp((self.h, j), s)
            if ok:
                m = d.term((self.h, j), s, 14, self.rng.random(len(s)) + 0.3, 20)
                late += [j] * (m in (None, "time"))
                new += self.forbid(m)
        for j in late if not new else ():
            m = d.term((self.h, j), s, seconds=60)
            if m == "time":
                return None
            new += self.forbid(m)
        if new:
            return True
        good = d.usable(s)
        if good is None:
            self.some.append(self.grow(s, lambda t: d.wall(t) is not None))
            return True
        bad = [v for v in s if v not in good]
        for v in self.rng.permutation(bad)[:4]:
            v = int(v)
            self.imp.append((v, self.grow(s, lambda t, v=v: d.wall(t, v) is not None)))
        if bad:
            return True
        k = d.rank(s)
        if k < 8:
            self.some.append(self.grow(s, lambda t: d.rank(t) < 8))
            return True
        for name in self.need:
            z = self.short(name, s)
            if z:
                self.some.append(
                    self.grow(s, lambda t, z=z: not any(self.entry(i, j, t) for i, j in z))
                )
                new += 1
        return bool(new)

    def forbid(self, m):
        if m in (None, "time"):
            return 0
        c = frozenset(m)
        self.no = [x for x in self.no if not c <= x]
        self.no.append(c)
        return 1

    def seed_cuts(self, kmax=5):
        """Supports of all terms of h L with at most kmax vevs."""
        d, pool, seen = self.d, lib.Pool(self.d, 3), set()
        for j in d.of["L"]:
            for x in pool.terms((self.h, j), kmax):
                seen |= {frozenset(y) for y in x.tolist()}
        for c in sorted(seen | set(self.no), key=len):
            if not any(x <= c for x in self.keep(c)):
                self.no.append(c)
                for v in c:
                    self.by.setdefault(v, []).append(c)

    def keep(self, c):
        return {x for v in c for x in self.by.get(v, ())}

    def run(self, seconds):
        t0, n, last = time.time(), 0, time.time()
        while time.time() < t0 + seconds:
            n += 1
            s = self.master(-self.rng.random(len(self.d.vev)) - 0.2)
            if isinstance(s, str):
                return s, n
            z = self.cut(s)
            if z is None:
                return ["undecided", s], n
            if not z:
                return s, n
            if time.time() > last + 20:
                last = time.time()
                print(n, round(last - t0), "s; cuts", len(self.no), len(self.some), len(self.imp), "size", len(s), flush=True)
        return "stopped", n


def main(fields, out, *args):
    o = dict(a.split("=") for a in args)
    d = lib.Data(fields)
    h = d.at[tuple(map(int, o["H"].split(".")))]
    x = Hit(d, h, [v for v in o.get("need", "").split(",") if v], int(o.get("seed", 0)), "single" in o)
    x.seed_cuts()
    print('seeded', len(x.no), flush=True)
    if "cuts" in o:
        with open(o["cuts"], encoding="utf8") as fo:
            c = json.load(fo)
        x.no += [frozenset(d.at[tuple(v)] for v in z) for z in c["not all of"]]
        x.some += [frozenset(d.at[tuple(v)] for v in z) for z in c["at least one of"]]
        x.imp += [(d.at[tuple(u)], frozenset(d.at[tuple(v)] for v in z)) for u, z in c["needs one of"]]
    t0 = time.time()
    s, n = x.run(float(o.get("seconds", 300)))
    print(o, "->", s if isinstance(s, str) else [d.nm(v) for v in s], n, "rounds", len(x.no), len(x.some), len(x.imp),
          round(time.time() - t0), "s", flush=True)
    res = {
        "H_u": d.id[h],
        "needs": ["flat", "rank 8", *x.need],
        "answer": s if isinstance(s, str) else [d.id[v] if not isinstance(v, (str, list)) else str(v) for v in s],
        "not all of": [sorted(d.id[v] for v in c) for c in x.no],
        "at least one of": [sorted(d.id[v] for v in c) for c in x.some],
        "needs one of": [[d.id[u], sorted(d.id[v] for v in c)] for u, c in x.imp],
    }
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
