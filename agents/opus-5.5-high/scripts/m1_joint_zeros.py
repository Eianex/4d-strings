# ruff: noqa: E501
r"""Short searches for zeros of F and D used in reports/m1-joint.md: sets of m1_exact_high.py without and with their late equations, and sets given by name at several degrees of W (task m1-joint).
Run: python FILE late LABELS.pkl FIELDS.pkl CACHE.json HIGH.json KEY [KEY ...]        python FILE names LABELS.pkl FIELDS.pkl CACHE.json SETS.json KEY [KEY ...]     (SETS: {key: {"names": [...]}})
"""

import json
import sys

import m1_exact_full as fu
import m1_exact_zeros as ez
import numpy as np


def show(p, starts, *tag):
    one = [p.t.c.name[p.rows[i]] for i in np.flatnonzero(np.bincount(p.r, minlength=p.ne) == 1)]
    z = [] if one else p.solve(starts, 7, log=False, up=1.0)
    print(*tag, "| equations", p.ne, "terms", len(p.k), "with one term", one, "| zeros", len(z), "of", starts, [round(q[0], 2) for q in z[:4]], flush=True)


def late(labels, fields, cache, high, *keys):
    h = json.load(open(high))
    for k in keys:
        for s in (1, 2):
            p = ez.problem(labels, fields, cache, h[k]["names"], s, 8)
            show(p, 16, k, "draw", s, "to degree 8")
            fu.full(p, {a: b for a, b in h[k]["late equations"].items() if b.get("words")}, s)
            show(p, 16, k, "draw", s, "with the late equations")


def names(labels, fields, cache, sets, *keys):
    for k in keys:
        for top in (8, 10, 12):
            show(ez.problem(labels, fields, cache, json.load(open(sets))[k]["names"], 1, top), 12, k, "degree", top)


if __name__ == "__main__":
    {"late": late, "names": names}[sys.argv[1]](*sys.argv[2:])
