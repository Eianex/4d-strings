# ruff: noqa: E501
"""How late can mu come if every pair weighs and the three Yukawa matrices have rank 3? Search, not proof (mu-nogo).

Starts from a protected set (mu_nogo_sizes.py or mu_nogo_cuts.py), adds vevs with X < 0 one by one and keeps the best sets.
Score: fewest zero eigenvalues first, then the largest effective order of mu = (cost of the best complete matching of the H_u L matrix)
- (cost of the best one with a light Higgs pair). Orders are least numbers of vevs by charges, torsion and m_i >= 0.
Run: python FILE DEFINITIONS CHECK|KEYS CONTENT SETS.jsonl OUT.jsonl WIDTH STEPS SECONDS
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import mu_nogo_cuts as mc
import mu_nogo_program as mp
import numpy as np
from mu_nogo_sizes import Products
from scipy.optimize import linear_sum_assignment


def doublets(p, hus, ls):
    """Effective order of the lightest pair of doublets, None if massless at every order."""
    big = 1e4
    a = np.array([[(lambda k: big if k is None or k < 0 else k)(p.least((x, y))) for y in ls] for x in hus], float)
    full = a[linear_sum_assignment(a)].sum()
    if full >= big:
        return None
    b = np.r_[np.c_[a, np.full((len(hus), 1), 0.0)]]  # one row may stay alone: a free column
    return int(full - b[linear_sum_assignment(b)].sum())


def main(defs, check, name, sets, out, width, steps, seconds):
    m, _, g = mp.model(defs, check, name)
    at, t0 = {m.name(i): i for i in range(len(g.comp))}, time.time()
    ls, hus = co.sets(m, co.L), co.sets(m, co.HU)
    todo = []
    for line in open(sets, encoding="utf8"):
        r = json.loads(line)
        if r["content"] == name and r["H_d"] and r["rank"][0] == r["rank"][1]:
            todo.append((at[r["H_u"]], at[r["H_d"]], [at[x] for x in r["names"]]))
    best = None

    def value(h, hd, v):
        nonlocal best
        d, _ = mc.deficits(m, g, v, h, hd)
        k = mc.missing(d)
        k += sum(n - r for t, (r, n, _) in d.items() if t not in ("up", "down", "lepton", "(0, 0, 2, 0)", "(1, 1, 0, 0)", "(2, 0, 0, -2)", "(2, 0, 0, 4)"))
        mu = doublets(Products(m, g, v), hus, ls)
        s = (k, -(99 if mu is None else mu))
        if best is None or s < best:
            best = s
            r = {"content": name, "H_u": m.name(h), "H_d": m.name(hd), "missing": k, "effective order of mu": mu, "ranks": d, "vevs": len(v), "names": [m.name(i) for i in v]}
            with open(out, "a", encoding="utf8") as fo:
                fo.write(json.dumps(r) + "\n")
            print(json.dumps({a: b for a, b in r.items() if a != "names"}), round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)
        return s

    rng = np.random.default_rng(1)
    for h, hd, v in todo:
        beam = [(value(h, hd, v), v)]
        for _ in range(int(steps)):
            new = []
            for _, w in beam:
                used = {g.comp[i][0] for i in w}
                more = [i for i in m.vev if g.comp[i][0] not in used]
                for i in rng.permutation(more):
                    if time.time() - t0 > float(seconds) or cm.memory() > 195:
                        print("stopped by time or memory", flush=True)
                        return
                    new.append((value(h, hd, [*w, int(i)]), [*w, int(i)]))
            beam = sorted(new, key=lambda z: z[0])[: int(width)]
            print(m.name(h), m.name(hd), "step", [b[0] for b in beam], round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
