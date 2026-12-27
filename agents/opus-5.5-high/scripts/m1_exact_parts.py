# ruff: noqa: E501
r"""Sets of vevs of 551D40AD725A (M1) and all their parts, filtered by symmetry before any coefficient is used (task m1-exact).

A set stays only if, to every degree, by classes: no extra pair is massless, exactly one Higgs pair is massless, its mu term has class 0 (a mass from K), and that H_u couples to light Q and u.
All of these can only be lost when a vev is switched off, so the tree of parts of m4_exact_subsets.py (every equation F = X0 (1 + J) loses one field of X0) is cut at the first failure and is complete.
What survives is asked for zeros with small vevs (m4_exact_scale.tropical, with the Fayet-Iliopoulos term) and for F = 0 with general coefficients.
Run: python FILE LABELS.pkl LIST.pkl OUT.json FIELDS.pkl CACHE.json TOP SECONDS      needs the scripts m4_exact_scale.py and m4_exact_subsets.py of opus-5.5-high/m4-exact on the path
"""

import json
import pickle
import sys
import time
from collections import Counter

import generic_count_rank as gr
import m4_exact_scale as sl
import m4_exact_subsets as su
import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count
from scipy.optimize import linear_sum_assignment


def matched(ok):
    ok = np.array(ok, int)
    if not ok.size:
        return 0
    r, c = linear_sum_assignment(-ok)
    return int(ok[r, c].sum())


def classes(ct, on, full=False):
    """None if the set fails a filter; else ranks of the Yukawas allowed by classes with mu of class 0, and whether uude, QQQL, QdL, LLe, udd are allowed. ON: positions in ct.neu."""
    m = ct.m
    b = m.lattice(ct.neu[list(on)])
    lost, light = ct.massless(b)
    if lost["L"] != 1 or sum(v for k, v in lost.items() if k != "L"):
        return None
    red = lambda *v: reduce(b, sum(np.array(z) for z in v))  # noqa: E731
    w, zero = red(m.t), red(0 * np.array(m.t))
    flat = lambda k: [np.array(c) for c, n in light[k].items() for _ in range(n)]  # noqa: E731
    if not any(red(hu, hd) == zero for hu in light["H"] for hd in light["L"]) or not ct.top(b, light) or ct.leftover(on)[0]:
        return None
    last = positive(ct, on, red, w) if full else {}
    if last is None:
        return None
    memo = {}

    def least(f):
        q = tuple(sum(m.gauge[j] for j in f).tolist())
        if q not in memo:
            memo[q] = ct.vevs(on, q)
        return memo[q]

    out = None
    for hu in light["H"]:
        for hd in light["L"]:
            if red(hu, hd) != zero:
                continue
            le = [z for z in flat("L")]
            le.pop(next(i for i, z in enumerate(le) if tuple(z) == tuple(hd)))
            rk = lambda x, y, h: matched([[red(p, q, h) == w for q in y] for p in x])  # noqa: E731, B023
            r = rk(flat("Q"), flat("u"), hu), rk(flat("Q"), flat("d"), hd), rk(le, flat("e"), hd)
            if not r[0]:
                continue
            li = {"Q": list(light["Q"]), "u": list(light["u"]), "d": list(light["d"]), "e": list(light["e"]), "L": [tuple(z) for z in {tuple(z) for z in le}]}
            bad = {}
            for tag in ("QdL", "LLe", "udd", "QQQL", "uude"):
                s = {red(*[0 * np.array(m.t)])}
                for k in tag:
                    s = {red(x, y) for x in s for y in li[k]}
                bad[tag] = w in s
            bad["LHu"] = any(red(z, hu) == w for z in li["L"])
            st = lambda k, c: [j for j, z in enumerate(m.type) if z == k and red(m.x[j]) in c]  # noqa: E731, B023
            low = {}
            for tag, (p, q, h) in {} if not full else {"up": (st("Q", light["Q"]), st("u", light["u"]), st("H", [hu])), "down": (st("Q", light["Q"]), st("d", light["d"]), st("L", [hd])), "lepton": (st("L", {tuple(z) for z in le}), st("e", light["e"]), st("L", [hd]))}.items():
                z = [least((i, j, k)) for i in p for j in q for k in h if red(m.x[i], m.x[j], m.x[k]) == w]
                low[tag] = min((v for v in z if v is not None), default=None)
            if full and low["up"] is None:
                continue
            x = {"ranks by classes": r, "allowed by classes": [k for k, v in bad.items() if v], "least vevs of the first Yukawa": low, "least vevs of the last mass": last}
            if out is None or sum(r) > sum(out["ranks by classes"]):
                out = x
    return out


def positive(ct, on, red, w):
    """{kind: least number of vevs at which every pair has a mass} with positive powers of the vevs only (a linear programme: a lower bound), or None if some pair never gets one."""
    m, out, memo = ct.m, {}, {}
    for k, (a, c) in ct.blocks.items():
        want = len(a) - (len(ct.gold.get(m.type[a[0]], [])) if k not in ("8", "W") else 0) - (k == "L")
        n = np.full((len(a), len(c)), np.inf)
        for i, x in enumerate(a):
            for j, y in enumerate(c):
                if red(m.x[x], m.x[y]) == w:
                    q = tuple((m.gauge[x] + m.gauge[y]).tolist())
                    if q not in memo:
                        memo[q] = ct.vevs(on, q)
                    if memo[q] is not None:
                        n[i, j] = memo[q]
        for z in np.unique(n[np.isfinite(n)]):
            if matched(n <= z) >= want:
                out[k] = float(z)
                break
        else:
            if want:
                return None
    return out


class Tree(su.Tree):
    SEEN = {}

    def walk(self, keep):
        keep = self.close(keep)
        if keep is None:
            return
        key = tuple(sorted(self.at[self.t.on[i]] for i in keep))
        if key in self.SEEN:
            return
        self.SEEN[key] = 1
        self.seen.add(key)
        if time.time() > self.end:
            self.stat["stopped by the clock"] += 1
            return
        c = classes(self.ct, key)
        if c is None:
            self.stat["fails the filter by classes"] += 1
            return
        cut = np.setdiff1d(np.arange(self.t.n), keep)
        live = (self.e[:, cut] == 0).all(1)
        worst = None
        for x in self.fs:
            i = np.flatnonzero(live & (self.f == x))
            if len(i):
                x0 = self.e[i[np.argmin(self.d[i])]]
                if (self.e[i] >= x0).all() and (worst is None or (x0 > 0).sum() < (worst > 0).sum()):
                    worst = x0
        if worst is not None:
            self.stat["an equation in the way"] += 1
            for q in np.flatnonzero(worst):
                self.walk(tuple(i for i in keep if i != q))
            return
        self.stat["passes"] += 1
        self.good.append((keep, c, live))

    def report(self):
        out = []
        for keep, _, live in self.good:
            cut = np.setdiff1d(np.arange(self.t.n), keep)
            eq = {x: [(int(self.d[i]), np.delete(self.e[i], cut)) for i in np.flatnonzero(live & (self.f == x))] for x in self.fs}
            eq = {x: v for x, v in eq.items() if v}
            ix = [self.at[self.t.on[i]] for i in keep]
            z = self.ct.count(ix, self.ct.m.lattice(self.ct.neu[ix]), positive=True)
            ex = z["D-flat"] - z["F"] + z["relations"]                 # equations that appear at any degree
            if ex < 0:
                self.stat["more equations than unknowns at some degree"] += 1
                continue
            q = self.ct.dq[ix].T, self.ct.dt / (48 * np.pi**2)
            a, st = sl.tropical(eq, len(keep), seconds=30) if eq else (np.ones(len(keep)), 0)
            nm = [self.names[i] for i in keep]
            r = {"names": nm, "removed": len(cut), "excess to every degree": ex, "equations to every degree": z["F"] - z["relations"], "hidden generators left": z["unbroken"], "equations": len(eq), "small vevs": a is not None, "status": st}
            if a is not None:
                f, s2 = sl.tropical(eq, len(keep), seconds=30, flat=q) if eq else (a, 0)
                r |= {"largest weight": round(float(a.max()), 2), "with the Fayet-Iliopoulos term": None if f is None else round(float(f.max()), 2), "its status": s2}
                if f is None:
                    continue
            else:
                continue
            p = gr.Terms(self.labels, 0, nm)
            m2 = [(m[0], m[1], np.delete(m[2], cut), m[3], m[4]) for m, z in zip(self.mons, live, strict=True) if z]
            r["too many conditions by degree"] = {n: (lambda z: z[2] - z[1])(gr.test(p, m2, self.sizes, n, np.random.default_rng(1))) for n in range(4, self.top + 1)} if m2 else {}
            if m2 and r["too many conditions by degree"][self.top]:
                continue
            c = classes(self.ct, ix, True)                           # with positive powers of the vevs
            if c is None:
                self.stat["masses need negative powers"] += 1
                continue
            r |= c
            r["flat"] = len(keep) - gr.gauge(p, np.random.default_rng(5))[1] - (gr.test(p, m2, self.sizes, self.top, np.random.default_rng(1))[1] if m2 else 0)
            out.append(r)
        return out


def main(labels, sets, out, fields, cache, top=8, seconds=60):
    from generic_count_zeros import Rule

    t0, ct = time.time(), Count(Model(labels))
    with open(sets, "rb") as h:
        rows = pickle.load(h)[0]
    rows = [r for r in rows if r["massless"]["L"] == 1 and sum(r["massless"].values()) == 1]
    n0, todo = len(rows), []
    for r in rows:
        c = classes(ct, r["on"])
        if c:
            todo.append((r, c))
    print(n0, "sets with one Higgs pair and no extra pair massless;", len(todo), "with mu in K and a top", Counter(c["ranks by classes"] for _, c in todo).most_common(12), f"{time.time() - t0:.0f} s", flush=True)
    todo.sort(key=lambda z: (-z[1]["ranks by classes"][0], -sum(z[1]["ranks by classes"]), -z[0]["excess"]))
    rule = Rule(fields, cache)
    rule.symmetric = lambda ids, limit=1.0, f=rule.symmetric: f(ids, limit)
    res, tot = [], Counter()
    for i, (r, _) in enumerate(todo):
        names = [ct.m.c.name[ct.neu[j]] for j in r["on"]]
        key = tuple(sorted(r["on"]))
        if key in Tree.SEEN:
            continue
        t = Tree(labels, ct, names, int(top), 0, (rule, 6), float(seconds))
        t.walk(tuple(range(len(names))))
        g = t.report()
        tot += t.stat
        for x in g:
            res.append(x | {"from": i, "excess of the whole": int(r["excess"])})
        for x in sorted(g, key=lambda x: max(x["least vevs of the last mass"].values()))[:4]:
            print(i, "of", len(todo), "|", len(g), "|", len(x["names"]), "vevs, removed", x["removed"], "| ranks", x["ranks by classes"], x["allowed by classes"], x["least vevs of the first Yukawa"], "last mass", x["least vevs of the last mass"], "| excess", x["excess to every degree"], "eq", x["equations"], "of", x["equations to every degree"], "weight", x["with the Fayet-Iliopoulos term"], "too many", list(x["too many conditions by degree"].values()), "flat", x["flat"], f"{time.time() - t0:.0f} s", flush=True)
        if i % 25 == 0:
            print("   ", i, "of", len(todo), dict(tot), f"{time.time() - t0:.0f} s", flush=True)
            with open(out, "w") as h:
                json.dump({"counts": tot, "parts": res}, h)
    with open(out, "w") as h:
        json.dump({"sets": n0, "with mu in K and a top": len(todo), "counts": tot, "parts": res}, h)
    print(dict(tot), len(res))


if __name__ == "__main__":
    main(*sys.argv[1:])
