# ruff: noqa: E501
"""Everything about each set of m1_m4_score.py at a general point, coefficients of degree 3 and 4 exact (task m1-m4-lists): masses, light Higgs (by itself or with one condition),
Yukawa ranks for every light H_d, proton.  Then one line per set, best first.
Run: python FILE LABELS.pkl SCORE.json OUT.json LARGEST_DEGREE VEVS_MASS VEVS_YUKAWA
"""

import json
import os
import sys
import time
from collections import Counter

import m1_m4_physics as ph
import m1_m4_score as sc
import m1_m4_vacuum as mv
import numpy as np
from generic_count_lib import reduce


def best(o):
    """(H_u, H_d) with the most: top first, then the sum of the ranks."""
    top = None
    for y in o["yukawas"]:
        u = max(y["up by vevs"].values(), default=0)
        for h in y["H_d"]:
            d, e = (max(h[k].values(), default=0) for k in ("down by vevs", "leptons by vevs"))
            v = (u > 0, u + d + e, u)
            if top is None or v > top[0]:
                top = v, {"H_u": y["H_u"], "up": y["up by vevs"], "H_d": h["L"], "partner": h["partner class of H_u"], "down": h["down by vevs"], "leptons": h["leptons by vevs"]}
    return top[1] if top else None


def detail(labels, r, nm, ny, seed=1):
    z = mv.Zero(labels, r["vevs"], 3)
    p = ph.Physics(labels, None, 0, 100, True, z)
    rng = np.random.default_rng(seed)
    p.x = np.exp(rng.normal(0, 0.3, z.t.n) + 1j * rng.uniform(-np.pi, np.pi, z.t.n))
    m, c, out = z.ct.m, z.t.c, []
    b = m.lattice(z.t.on)
    lost, light = z.ct.massless(b)
    o = ph.look(p, nm, ny)
    extra = {k: v["massless"] for k, v in o["masses"].items() if k != "L" and v["massless"] > 0}
    pairs = o["masses"]["L"]["massless"]
    rec = {"extra without mass": extra, "doublet pairs without mass": pairs, "masses": {k: v["rank by vevs"] for k, v in o["masses"].items()}, "protected": lost["L"]}
    if pairs:
        out.append(rec | {"higgs": "light by itself", **(best(o) or {})})
        hu = [red_class(m, b, c, y["H_u"]) for y in o["yukawas"]]
    if pairs == 0:
        cl = {}
        for j, t in enumerate(c.type):
            if t == "H":
                cl.setdefault(reduce(b, m.x[j]), []).append(c.name[j])
        for names in cl.values():
            q = ph.look(p, nm, ny, tune=names)
            if q["masses"]["L"]["massless"] == 1 and (w := best(q)):
                out.append(rec | {"higgs": "one condition", **w})
        hu = [red_class(m, b, c, x["H_u"]) for x in out]
    for x, h in zip(out, hu, strict=False):
        l2 = {k: Counter(v) for k, v in light.items()}
        if x["higgs"] == "one condition" and h not in l2["H"]:
            l2["H"][h] += 1
            l2["L"][reduce(b, m.t - np.array(h))] += 1
        on = [list(z.ct.neu).index(j) for j in z.t.on]
        x["proton"] = {k: v for k, v in sc.proton(z.ct, m, on, b, l2, h).items() if k in ("QdL", "LLe", "udd", "L H_u", "QQQL", "uude", "L H_u L H_u")}
    return out


def red_class(m, b, c, names):
    return reduce(b, m.x[c.name.index(names[0])])


def value(x):
    s = lambda k: max(x.get(k, {}).values(), default=0) if x.get("H_u") else 0  # noqa: E731
    return sum(x["extra without mass"].values()) + max(x["doublet pairs without mass"] - 1, 0), s("up") == 0, x["higgs"] != "light by itself", -(s("up") + s("down") + s("leptons"))


def main(labels, score, out, most, nm, ny):
    t0 = time.time()
    rows = [r for r in json.load(open(score)) if (r["solvable from"] or 99) <= int(most)]
    res = json.load(open(out)) if os.path.exists(out) else {}
    for r in rows:
        k = " ".join(r["vevs"])
        if k not in res:
            res[k] = {q: r[q] for q in ("solvable from", "flat", "excess", "Z2", "unbroken hidden generators", "too many by degree")} | {"options": detail(labels, r, int(nm), int(ny))}
    json.dump(res, open(out, "w"))
    show(res)
    print(len(rows), "sets", f"{time.time() - t0:.0f} s")


def show(res, n=25):
    lst = sorted(((value(x), r["solvable from"], k, r, x) for k, r in res.items() for x in r["options"]), key=lambda z: z[:2])
    for _, d, k, r, x in lst[:n]:
        print(len(k.split()), "vevs, F from", d, "| flat", r["flat"], "| hidden left", r["unbroken hidden generators"], "| Z2", r["Z2"], "| no mass", x["extra without mass"], "doublet pairs", x["doublet pairs without mass"], "(classes", x["protected"], ")", x["higgs"],
              "| H_u", x.get("H_u"), "up", x.get("up"), "H_d", x.get("H_d"), "down", x.get("down"), "leptons", x.get("leptons"), "|", x.get("proton"), "| masses", x["masses"], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
