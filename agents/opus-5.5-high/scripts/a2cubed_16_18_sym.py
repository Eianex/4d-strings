# ruff: noqa: E501
"""Discrete symmetries of contents 16 and 18 of a2cubed (task a2cubed-16-18): orders 2, 3, 4, 6 and 9.

Order 6 is complete for characters whose square and cube both allow masses and Yukawas of rank 3 (necessary for grades A, B):
every pair (order 2, order 3) is tried and D-flatness is tested jointly. Orders 4 and 9 lift every order 2 or 3 parent with
masses, rank 3 and a flat set: complete for grades A and B.
For each class kept: the operators it forbids on the light families, dimension 6 and Majorana ones included, and an exact D-flat point.
Run: python FILE DEFINITIONS.json CHECK.jsonl OUT.json ROW ORDERS(e.g. 2,3,6,4,9)
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np


def more(o, mod):
    """Operators beyond ps.Group.test, on the light phases: dimension 6 and Majorana masses."""
    p = o["phases"]
    add = lambda *v: tuple(sum(c) % n for c, n in zip(zip(*v, strict=True), mod, strict=True))  # noqa: E731
    neg = lambda a: tuple(-x % n for x, n in zip(a, mod, strict=True))  # noqa: E731
    w, z = p["W"], tuple(0 for _ in mod)
    qq = {add(a, b) for a, b in itertools.product(p["Q"], repeat=2)}
    out = {"QQu*e*": any(add(x, neg(u), neg(e)) == z for x in qq for u in p["u"] for e in p["e"]),
           "QLu*d*": any(add(a, b, neg(c), neg(d)) == z for a in p["Q"] for b in p["L"] for c in p["u"] for d in p["d"])}
    m = [[add(a, b, p["Hu"], p["Hu"]) == w for b in p["L"]] for a in p["L"]]
    out["LLHuHu rank"] = ps.rank(range(3), range(3), lambda i, j: m[i][j])
    out["LLHuHu entries"] = int(sum(map(sum, m)))
    return out


def flat_all(g, blocks, n):
    """Characters (canonical) of order n with masses, rank (3, 3, 3) for some Higgs phase and a D-flat even set."""
    out, c = [], Counter()
    for blk in blocks:
        for chi in blk:
            if not ps.canonical(chi, n):
                continue
            c["masses"] += 1
            t = g.test([(chi, n)])
            if not t or max(min(o["ranks"]) for o in t) < 3:
                continue
            c["rank 3"] += 1
            if g.flat(g.even([(chi, n)])):
                c["flat"] += 1
                out.append(chi)
    return out, dict(c)


def describe(g, gens, point=True):
    t = g.test(gens)
    if not t:
        return None
    mod = [n for _, n in gens]
    opts = [{**{k: o[k] for k in ("grade", "ranks", "mu", *ps.OPS)}, **more(o, mod), "phases": {k: str(v) for k, v in o["phases"].items()}}
            for o in t if o["grade"] == ps.best(t)]
    r = {"gens": [[int(n), [int(x) for x in chi]] for chi, n in gens], "even": len(g.even(gens)), "options": opts}
    if point:
        s = pv.point(g, g.even(gens))
        y = s and pv.exact(g, s)
        r["exact D-flat point"] = y is not None and s is not None
        if y:
            kept = pv.kept(g, s)
            r |= {"vevs": len(s), "group kept": [int(n) for _, n in kept], "set": [[int(v) for v in g.comp[g.s[p]]] for p in s],
                  "|v|^2": [str(v) for v in y]}
            r["anomalies"] = pv.anomalies(g, kept)
    return r


def main(defs, check, out, row, orders):
    row, orders = int(row), [int(x) for x in orders.split(",")]
    o, t, _ = ps.rows(check)[row]
    f = rf.load(defs, row, o, t)
    g = ps.Group(f)
    t0, res = time.time(), {"row": row, "divisors": g.div, "W": [int(x) for x in g.w]}
    print(row, g.div, [int(x) for x in g.w], "neutral", len(g.s), flush=True)
    have = {}
    for n in orders:
        tab = Counter()
        if n in (2, 3):
            have[n], stat = flat_all(g, g.scan(n), n)
            gens = [[(c, n)] for c in have[n]]
        elif n == 6:
            gens, stat = [], Counter()
            for a, b in itertools.product(have[2], have[3]):
                x = [(a, 2), (b, 3)]
                z = g.test(x)
                if not z:
                    stat["a pair without mass"] += 1
                    continue
                stat[f"masses, grade {ps.best(z)}, rank {max(min(o['ranks']) for o in z)}"] += 1
                if g.flat(g.even(x)):
                    stat[f"D-flat, grade {ps.best(z)}"] += 1
                    gens.append(x)
        else:
            p = 2 if n == 4 else 3
            par = have.get(n // p) or flat_all(g, g.scan(n // p), n // p)[0]  # chi^p needs masses, rank 3 and D-flatness too
            print("  order", n, "parents", len(par), f"{time.time() - t0:.0f} s", flush=True)
            gens, stat = [], Counter()
            for blk in g.scan(n, par, five=True):
                for chi in blk:
                    if not ps.canonical(chi, n):
                        continue
                    z = g.test([(chi, n)])
                    b = ps.best(z) if z else "-"
                    fl = bool(z) and g.flat(g.even([(chi, n)]))
                    stat[f"grade {b}, {'D-flat' if fl else 'not D-flat'}"] += 1
                    if fl:
                        gens.append([(chi, n)])
        for x in gens:
            tab[ps.best(g.test(x))] += 1
        keep = sorted(gens, key=lambda x: ps.ORDER.index(ps.best(g.test(x))))
        good = [x for x in keep if ps.best(g.test(x)) in ("A", "B")] or keep[:2]
        res[str(n)] = {"counts": dict(stat), "D-flat by grade": dict(tab), "kept": [describe(g, x) for x in good[:8]]}
        print("  order", n, dict(stat), dict(tab), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        for k in res[str(n)]["kept"]:
            print("     ", {a: b for a, b in k.items() if a not in ("set", "|v|^2")}, flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(res, default=int, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    np.set_printoptions(linewidth=200)
    main(*sys.argv[1:])
