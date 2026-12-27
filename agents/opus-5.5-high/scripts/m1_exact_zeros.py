# ruff: noqa: E501
r"""Zeros of F and D on the parts of m1_exact_parts.py and the matter there (task m1-exact).

For every part (least vevs of the last mass <= MOST, first up Yukawa <= UP): several draws of what is not calculated; the zeros of W to degree 8 moved to the smallest largest vev; then masses to MASS vevs and
Yukawas to YUK vevs at the best one (least weight of the terms of degree 5 and more), with the exact cubic and quartic coefficients (also of the charged fields) and one number per hidden invariant above.
Run: python FILE LABELS.pkl PARTS.json OUT.json FIELDS.pkl CACHE.json MOST UP MASS YUK SECONDS      needs the m4_exact_*.py scripts and data on the path
"""

import json
import os
import sys
import time

import m1_m4_physics as ph
import m1_m4_vacuum as mv
import m4_exact_controlled as co
import numpy as np
from generic_count_lib import reduce

RULE = {}


def problem(labels, fields, cache, names, seed, top=8, limit=1.0):
    from generic_count_zeros import Rule

    if not RULE:
        r = Rule(fields, cache)
        r.symmetric = lambda ids, _=0, f=r.symmetric: f(ids, limit)
        RULE["r"] = r, mv.Model(labels).c.q
    rule, q = RULE["r"]
    return mv.Zero(labels, names, top, seed, zero=lambda fl: 4 < len(fl) <= 6 and rule([tuple(q[j].tolist()) for j in fl]) == "zero")


def matter(labels, p, y, nm, ny, seed=100):
    n = p.t.n
    x = ph.Physics(labels, None, 0, seed, True, p)
    x.x = np.exp(y[:n] + 1j * y[n : 2 * n])
    o = ph.look(x, nm, ny)
    best, m, b = None, p.ct.m, p.ct.m.lattice(p.t.on)
    zero = reduce(b, [0] * len(m.t))
    at = p.t.c.name.index
    for h in o["yukawas"]:
        for d in h["H_d"]:
            if any(reduce(b, m.x[at(i)] + m.x[at(j)]) != zero for i in h["H_u"][:1] for j in d["L"][:1]):  # mu of class 0: a mass from K
                continue
            v = max(h["up"], default=0), max(d["down"], default=0) + max(d["leptons"], default=0)
            if best is None or v > best[0]:
                best = v, {"H_u": h["H_u"], "H_d": d["L"], "up": h["up"], "up by vevs": h["up by vevs"], "down": d["down"], "down by vevs": d["down by vevs"], "leptons": d["leptons"], "leptons by vevs": d["leptons by vevs"]}
    return {"without mass": {k: v["massless"] for k, v in o["masses"].items() if v["massless"]}, "masses": {k: v["values"][: v["pairs"]] for k, v in o["masses"].items()}, "Yukawas": best and best[1], "misfit": o["misfit of exact terms"]}, o


def one(labels, fields, cache, names, nm, ny, draws=2, starts=6):
    best, found = None, []
    for s in range(1, draws + 1):
        p = problem(labels, fields, cache, names, s)
        z = p.solve(starts, 7, log=False, up=1.0)
        found.append(len(z))
        for _, y in z[:3]:
            y = p.small(y, steps=250)
            r = co.facts(p, 0, y)
            if best is None or r["degree 5 and more over degree 3 and 4"] < best[0]["degree 5 and more over degree 3 and 4"]:
                best = r, p, y
    if best is None:
        return {"zeros": found, "equations": p.ne}
    r, p, y = best
    r |= {"zeros": found, "of": starts, "vevs": [[float(y[i]), float(y[p.t.n + i])] for i in range(p.t.n)], "D-term group": p.flat(y)[3]}
    return r | matter(labels, p, y, nm, ny)[0]


def show(k, r, t):
    f = lambda v: [float(f"{x:.1e}") for x in v]  # noqa: E731
    y = r.get("Yukawas") or {}
    print(k, "vevs", r["part"]["ranks by classes"], "zeros", r["zeros"], "| ratio", r.get("degree 5 and more over degree 3 and 4"), "largest", round(r.get("largest vev", 0), 3), "| without mass", r.get("without mass"), "| up", f(y.get("up", [])), y.get("up by vevs"), "down", f(y.get("down", [])), "lep", f(y.get("leptons", [])), "| least mass", {a: float(f"{min(v):.1e}") for a, v in r.get("masses", {}).items() if v}, f"{t:.0f} s", flush=True)


def main(labels, parts, out, fields, cache, most, up, nm, ny, seconds=1e9):
    t0, res = time.time(), json.load(open(out)) if os.path.exists(out) else {}
    last = lambda p: max(p["least vevs of the last mass"].values())  # noqa: E731
    todo = [p for p in json.load(open(parts))["parts"] if last(p) <= float(most) and p["least vevs of the first Yukawa"]["up"] <= float(up)]
    todo.sort(key=lambda p: (last(p), p["least vevs of the first Yukawa"]["up"]))
    print(len(todo), "parts", flush=True)
    for p in todo:
        k = " ".join(p["names"])
        if k in res:
            continue
        if time.time() - t0 > float(seconds):
            print("stopped by the clock", len(res))
            break
        try:
            res[k] = one(labels, fields, cache, p["names"], int(nm), int(ny)) | {"part": p}
        except (ValueError, IndexError, OverflowError, np.linalg.LinAlgError) as e:
            res[k] = {"error": repr(e), "zeros": 0, "part": p}
            print("error", e)
        show(len(p["names"]), res[k], time.time() - t0)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
