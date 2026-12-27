# ruff: noqa: E501
r"""The parts of m1_exact_parts.py looked at to every degree (task m1-exact).

For each part: which neutral fields can ever get a term of F, with positive powers of the vevs, gauge charges, twist sectors and right-moving numbers all exact (integer programme; its
least number of vevs is a proved bound); D = 0 with every hidden generator; hidden group left; the number of vevs of the last mass.
No field reached means W = 0 and F = 0 for every value of the vevs and every coefficient, to every degree: D = 0 alone fixes the vacuum.
Run: python FILE LABELS.pkl PARTS.json OUT.json MOST [SECONDS]       MOST: largest number of vevs of the last mass looked at
"""

import json
import os
import sys
import time

import m1_m4_score as sc
import m4_exact_scale as sl
import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count


def reached(ct, m, on, b, least=None):
    """{field: least number of vevs of a term of its F, at any degree}"""
    out, ls = {}, sl.Least(m, ct.neu[on])
    for j in sc.feed(ct, m, on, b):
        v, _, st = ls(j, np.ones(len(on)), 20)
        if v is not None:
            out[m.c.name[j]] = v if st == 0 else "not decided"
    return out


def worst(p):
    return max(p["least vevs of the last mass"].values())


def main(labels, parts, out, most, seconds=1e9):
    ct, t0 = Count(Model(labels)), time.time()
    m, name = ct.m, {n: i for i, n in enumerate(ct.m.c.name[j] for j in ct.neu)}
    ct.gen = ct.generators()
    res = json.load(open(out)) if os.path.exists(out) else {}
    todo = [p for p in json.load(open(parts))["parts"] if worst(p) <= float(most)]
    todo.sort(key=lambda p: (p["equations"] > 0, worst(p)))
    print(len(todo), "parts", flush=True)
    for p in todo:
        k = " ".join(p["names"])
        if k in res:
            continue
        if time.time() - t0 > float(seconds):
            print("stopped by the clock", len(res))
            break
        on = [name[n] for n in p["names"]]
        b = m.lattice(ct.neu[on])
        r = res[k] = p | {"fields that ever get a term of F": reached(ct, m, on, b) if not p["equations"] else None, "every D = 0": bool(sc.flat(ct, on)), "U(1) left": ct.leftover(on)[1], "hidden generators left": ct.count(on, b)["unbroken"]}
        if r["every D = 0"] and not r["fields that ever get a term of F"]:
            print(len(on), "vevs | ranks", p["ranks by classes"], p["allowed by classes"], p["least vevs of the first Yukawa"], "| last", p["least vevs of the last mass"], "| eq", p["equations"], list(p["too many conditions by degree"].values()), "| flat", p["flat"], "| left", r["U(1) left"], r["hidden generators left"], flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
