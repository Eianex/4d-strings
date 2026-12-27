# ruff: noqa: E501
r"""Every part of an R-symmetric set where F = 0 does not forbid small vevs at once (task m4-exact).  W = 0 stays true on every part of the set and no equation is new: the terms of a part are
those of the whole set without the fields taken out; the proton keeps its symmetry.

An equation with a single term, or of the form X0 (1 + J) (X0 divides every other term to degree TOP), has no zero with small vevs and every field on: one of the fields of that term must go.
The tree of these choices is complete.  After each choice the fields that D = 0 then switches off go too.  Fields taken out only add massless pairs, so a branch ends at more than LOST of them.
The parts that pass are tested with m4_exact_scale.tropical and for F = 0 with general coefficients.
Run: python FILE LABELS.pkl SETS.json TOP LOST OUT.json FIELDS.pkl,CACHE.json,MOST or - [SECONDS PER SET]      SETS: {key: [names]}
"""

import json
import sys
import time
from collections import Counter

import generic_count_rank as gr
import m1_m4_score as sc
import m4_exact_scale as sl
import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count


class Tree:
    def __init__(self, labels, ct, names, top, most, rule, seconds):
        self.ct, self.names, self.top, self.most, self.labels = ct, names, top, most, labels
        t = self.t = gr.Terms(labels, 0, names)
        self.at = {int(j): i for i, j in enumerate(ct.neu)}
        off = sc.feed(ct, ct.m, [self.at[j] for j in t.on], ct.m.lattice(t.on))
        self.mons, self.sizes = sc.system(t, top, off)
        if rule:
            import generic_count_zeros as gz

            self.mons, self.sizes, *_ = gz.restrict(t, self.mons, self.sizes, rule[0], rule[1])
        self.e = np.array([m[2] for m in self.mons]).reshape(len(self.mons), t.n)
        self.f, self.d = np.array([m[1] for m in self.mons]), np.array([m[0] for m in self.mons])
        self.fs = sorted(set(self.f.tolist()))
        self.end, self.seen, self.stat, self.good = time.time() + seconds, set(), Counter(), []

    def close(self, keep):
        s = self.ct.cone([self.at[self.t.on[i]] for i in keep])
        return None if s is None else tuple(sorted(self.t.on.index(int(self.ct.neu[z])) for z in s))

    def walk(self, keep):
        keep = self.close(keep)
        if keep is None or keep in self.seen:
            return
        self.seen.add(keep)
        if time.time() > self.end:
            self.stat["stopped by the clock"] += 1
            return
        on = [self.t.on[i] for i in keep]
        lost = self.ct.massless(self.ct.m.lattice(on))[0]
        if sum(v for k, v in lost.items() if k != "L") + max(lost["L"] - 1, 0) > self.most or not lost["L"]:
            self.stat["pairs without mass"] += 1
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
                self.walk([i for i in keep if i != q])
            return
        self.stat["passes"] += 1
        self.good.append((keep, lost, live))

    def report(self):
        out = []
        for keep, lost, live in self.good:
            cut = np.setdiff1d(np.arange(self.t.n), keep)
            eq = {x: [(int(self.d[i]), np.delete(self.e[i], cut)) for i in np.flatnonzero(live & (self.f == x))] for x in self.fs}
            eq = {x: v for x, v in eq.items() if v}
            a, st = sl.tropical(eq, len(keep), seconds=20) if eq else (np.ones(len(keep)), 0)
            nm = [self.names[i] for i in keep]
            r = {"names": nm, "removed": [self.names[i] for i in cut], "massless": lost, "equations": len(eq), "small vevs": a is not None, "status": st}
            if a is not None:
                b, light = self.ct.massless(self.ct.m.lattice([self.t.on[i] for i in keep]))
                r["top by classes"] = self.ct.top(self.ct.m.lattice([self.t.on[i] for i in keep]), light)
                r["largest weight"] = float(a.max())
                p = gr.Terms(self.labels, 0, nm)
                m2 = [(m[0], m[1], np.delete(m[2], cut), m[3], m[4]) for m, q in zip(self.mons, live, strict=True) if q]
                r["too many conditions by degree"] = {n: (lambda z: z[2] - z[1])(gr.test(p, m2, self.sizes, n, np.random.default_rng(1))) for n in range(5, self.top + 1)} if m2 else {}
                del b
            out.append(r)
        return out


def main(labels, sets, top, most, out, zeros="-", seconds=60):
    t0, ct, rule = time.time(), Count(Model(labels)), None
    if zeros != "-":
        from generic_count_zeros import Rule

        f, cache, deg = zeros.split(",")
        rule = Rule(f, cache), int(deg)
    res, tot = {}, Counter()
    for key, names in json.load(open(sets)).items():
        t = Tree(labels, ct, names, int(top), int(most), rule, float(seconds))
        t.walk(tuple(range(len(names))))
        g = t.report()
        tot += t.stat
        res[key] = {"names": names, "parts seen": len(t.seen), "counts": t.stat, "parts": g}
        print(len(res), len(names), "parts", len(t.seen), dict(t.stat), "| small vevs possible", [(len(r["names"]), r["massless"], "top", len(r["top by classes"]), list(r["too many conditions by degree"].values())) for r in g if r["small vevs"]][:6], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))
    print(dict(tot))


if __name__ == "__main__":
    main(*sys.argv[1:])
