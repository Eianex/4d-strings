# ruff: noqa: E501
r"""Controlled zeros (m4_exact_controlled.py) and matter there, for a list of sets of vevs of M4 or M1 (task m4-exact).
For every set, two draws: the zero of W to degree TOP with the least high terms, and there masses to MASS vevs and Yukawas to YUK vevs.  M1 uses the exact cubic and quartic terms only.
Run: python FILE SETS.json OUT.json MASS YUK SECONDS TOP LABELS4 FIELDS4 CACHE4 LABELS1 FIELDS1 CACHE1       SETS.json: [{"model": "M4", "vevs": [...]}]
"""

import json
import os
import sys
import time

import m1_m4_detail as md
import m1_m4_physics as ph
import m1_m4_vacuum as mv
import m4_exact_controlled as co
import m4_exact_zero as ez
import numpy as np

RULES = {}


def problem(model, files, names, seed, top=8):
    """Zeros of degree 5 and 6 only (search stopped after one second each): enough to compare sizes."""
    from generic_count_zeros import Rule

    if model not in RULES:
        r = Rule(files[1], files[2])
        r.symmetric = lambda ids, limit=1.0, f=r.symmetric: f(ids, limit)
        RULES[model] = r, mv.Model(files[0]).c.q
    rule, q = RULES[model]
    old = mv.Exact
    if model == "M4" or ez.coefficients("551D").exists():
        mv.Exact = ez.Exact
    try:
        return mv.Zero(files[0], names, top, seed, zero=lambda fl: 4 < len(fl) <= 6 and rule([tuple(q[j].tolist()) for j in fl]) == "zero")
    finally:
        mv.Exact = old


def one(model, files, names, nm, ny, top):
    best = None
    for s in (1, 2):
        p = problem(model, files, names, s, top)
        if not p.ne:
            return {"equations": 0}
        z = p.solve(6, 7, log=False, up=1.0)
        for _, y in z[:3]:
            y = p.small(y, steps=250)
            r = co.facts(p, 0, y)
            if best is None or r["degree 5 and more over degree 3 and 4"] < best[0]["degree 5 and more over degree 3 and 4"]:
                best = r, p, y
    if best is None:
        return {"equations": p.ne, "zeros": 0, "fields that can ever have an equation": len(p.off)}
    r, p, y = best
    n = p.t.n
    r["fields that can ever have an equation"] = len(p.off)
    r["vevs"] = [[float(y[i]), float(y[n + i])] for i in range(n)]
    x = ph.Physics(files[0], None, 0, 100, True, p)
    x.x = np.exp(y[:n] + 1j * y[n : 2 * n])
    o = ph.look(x, nm, ny)
    b = md.best(o)
    r |= {"pairs without mass": {k: v["massless"] for k, v in o["masses"].items() if v["massless"]}, "masses": {k: [float(f"{m:.2g}") for m in v["values"][: v["pairs"]]] for k, v in o["masses"].items()}, "Yukawas by vevs": b,
          "proton": [{k: v for k, v in q.items() if k in ("QdL", "LLe", "udd", "L H_u", "QQQL", "uude") and v is not None} for q in o["couplings by classes, least number of vevs"]]}
    return r


def main(sets, out, nm, ny, seconds, top, *files):
    t0, res = time.time(), json.load(open(out)) if os.path.exists(out) else {}
    for q in json.load(open(sets)):
        k = q["model"] + " " + " ".join(q["vevs"])
        if k in res:
            continue
        if time.time() - t0 > float(seconds):
            print("stopped by the clock", len(res))
            break
        try:
            res[k] = one(q["model"], files[:3] if q["model"] == "M4" else files[3:], q["vevs"], int(nm), int(ny), int(top))
        except (ValueError, IndexError, AssertionError, OverflowError, np.linalg.LinAlgError) as e:
            res[k] = {"error": repr(e)}
        r = res[k]
        b = r.get("Yukawas by vevs") or {}
        print(len(res), q["model"], len(q["vevs"]), "vevs eq", r.get("equations"), "of", r.get("fields that can ever have an equation"), "flat", r.get("real flat"), "ratio", r.get("degree 5 and more over degree 3 and 4"), "largest", round(r.get("largest vev", 0), 3), r.get("pairs without mass"), b.get("up"), b.get("down"), b.get("leptons"), r.get("proton"), r.get("error", ""), f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
