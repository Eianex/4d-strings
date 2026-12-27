# ruff: noqa: E501
r"""The rest of the list of m1_exact_parts.py (from set FROM on, all with one massive up quark), only where the top is a cubic term and the last mass comes at LAST vevs or before (task m1-exact).

Both numbers can only grow when a vev is switched off, so asking them of the whole set loses no part.  Then the tree of parts as in m1_exact_parts.py; a part needs EXCESS more unknowns than equations of every degree.
Run: python FILE LABELS.pkl LIST.pkl OUT.json FIELDS.pkl CACHE.json FROM LAST EXCESS SECONDS
"""

import json
import pickle
import sys
import time
from collections import Counter

import m1_exact_parts as pa
from generic_count_lib import Model
from generic_count_sets import Count


def main(labels, sets, out, fields, cache, start, last, excess, seconds):
    from generic_count_zeros import Rule

    t0, ct = time.time(), Count(Model(labels))
    with open(sets, "rb") as h:
        rows = [r for r in pickle.load(h)[0] if r["massless"]["L"] == 1 and sum(r["massless"].values()) == 1]
    todo = [(r, c) for r in rows if (c := pa.classes(ct, r["on"]))]
    todo.sort(key=lambda z: (-z[1]["ranks by classes"][0], -sum(z[1]["ranks by classes"]), -z[0]["excess"]))
    todo = todo[int(start) :]
    good = []
    for r, _ in todo:
        c = pa.classes(ct, r["on"], True)
        if c and c["least vevs of the first Yukawa"]["up"] == 0 and max(c["least vevs of the last mass"].values()) <= float(last):
            good.append((r, c))
    print(len(todo), "sets from", start, "|", len(good), "with a cubic top and the last mass at", last, "vevs or before", Counter(c["ranks by classes"] for _, c in good), f"{time.time() - t0:.0f} s", flush=True)
    rule = Rule(fields, cache)
    rule.symmetric = lambda ids, limit=1.0, f=rule.symmetric: f(ids, limit)
    res, tot, old = [], Counter(), pa.Tree.report

    def report(self):
        n = len(self.good)
        self.good = [(k, c, v) for k, c, v in self.good if (lambda z: z["D-flat"] - z["F"] + z["relations"])((lambda ix: self.ct.count(ix, self.ct.m.lattice(self.ct.neu[ix]), positive=True))([self.at[self.t.on[i]] for i in k])) >= int(excess)]
        self.stat[f"excess under {excess}"] += n - len(self.good)
        return old(self)

    pa.Tree.report = report
    for i, (r, _) in enumerate(good):
        names = [ct.m.c.name[ct.neu[j]] for j in r["on"]]
        if tuple(sorted(r["on"])) in pa.Tree.SEEN:
            continue
        t = pa.Tree(labels, ct, names, 8, 0, (rule, 6), float(seconds))
        t.walk(tuple(range(len(names))))
        g = t.report()
        tot += t.stat
        res += [x | {"from": i, "excess of the whole": int(r["excess"])} for x in g]
        for x in sorted(g, key=lambda x: max(x["least vevs of the last mass"].values()))[:3]:
            print(i, "of", len(good), "|", len(g), "|", len(x["names"]), "vevs", x["ranks by classes"], x["allowed by classes"], x["least vevs of the first Yukawa"], x["least vevs of the last mass"], "excess", x["excess to every degree"], "eq", x["equations"], "of", x["equations to every degree"], f"{time.time() - t0:.0f} s", flush=True)
        if i % 10 == 0 or i == len(good) - 1:
            print("   ", i, "of", len(good), dict(tot), f"{time.time() - t0:.0f} s", flush=True)
            with open(out, "w") as h:
                json.dump({"sets": len(todo), "asked": len(good), "done": i + 1, "counts": tot, "parts": res}, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
