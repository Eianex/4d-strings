# ruff: noqa: E501
r"""Couplings of dimension 4 that break baryon or lepton number (u d d, Q d L, L L e), counted again with the corrected second code (two charged legs in one multiplet tested with colour and
weak isospin too: old-checks, R8186), for C4FEBEC13A70, EE9FA312E5A0, 36ABA3070535 and 0D0A9B9832EE (task m2-exact).  Selection rules only: "allowed" is not "different from zero".

all   every neutral component on; set: only the stored vevs of data/old_checks_sets.jsonl, found by their labels (charge and right momentum).
For each operator and number of vevs: products allowed by the old test, products allowed now, and entries (triples of multiplet components) whose first product comes at that number of vevs, before and now.
Run: python FILE OUT.json KALL KSET
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_51_check_rules as ru
import hidden_exact as he
import numpy as np

OPS = {"u d d": (("u", (1, 0, 0)), ("d", (-1, 1, 0)), ("d", (0, -1, 0))), "Q d L": ru.OPS["Q d L"], "L L e": ru.OPS["L L e"]}


def stored(c, key):
    """Raw numbers of the stored vevs, from charge and H-momentum in the label."""
    for line in open(ru.DATA / "old_checks_sets.jsonl", encoding="utf8"):
        r = json.loads(line)
        if r.get("key") == key and "labels" in r:
            break
    else:
        return None
    out = []
    for lab in r["labels"]["vevs"]:
        sec, right, _, q, _ = lab.split("|")
        q, h, n = tuple(map(int, q.split())), tuple(map(int, right.split())), tuple(map(int, sec.split(".")))
        fit = [i for i in c.neutral.values() if tuple(c.q[i]) == q and tuple(-c.r[i]) == h and tuple(c.n[i]) == n]
        assert fit, lab
        out.append(fit)
    ids = sorted({f[0] if len(f) == 1 else f[int(lab.rsplit("#", 1)[1]) - 1] for f, lab in zip(out, r["labels"]["vevs"], strict=True)})
    return ids


def count(c, whole, ids, kmax):
    f, res = ru.Finder(c, ids, (kmax + 1) // 2), {}
    for op, ends in OPS.items():
        legs = [[(k, i) for k in c.by[t] for i in c.mult[k] if tuple(c.sm[i, :3]) == w] for t, w in ends]
        old, new, first = Counter(), Counter(), ({}, {})
        for z in itertools.product(*legs):
            key = tuple(sorted(k for k, _ in z))
            for k in range(kmax + 1):
                t = f.terms([i for _, i in z], k)
                same = len({c.id[i][0] for _, i in z}) < 3
                good = [q for q in t if not same or whole.inside([*(i for _, i in z), *q]) is not False]
                old[k] += len(t)
                new[k] += len(good)
                for d, y in zip(first, (t, good), strict=True):
                    if y and k < d.get(key, 99):
                        d[key] = k
        res[op] = {"products by vevs, old test": dict(old), "now": dict(new), "entries by first order, old test": dict(sorted(Counter(first[0].values()).items())), "entries now": dict(sorted(Counter(first[1].values()).items()))}
    return res


def main(out, kall=2, kset=4):
    import os

    os.environ["SM_EXCHANGE"] = "old"                                       # the list is made with the old test and cut here with the new one
    res = {}
    for key in ("0D0A9B9832EE", "C4FEBEC13A70", "EE9FA312E5A0", "36ABA3070535"):
        t0, c = time.time(), ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
        whole = he.Group(c, "all")
        res[key] = {"all": count(c, whole, list(c.neutral.values()), int(kall))}
        ids = stored(c, key)
        if ids:
            res[key]["set"] = count(c, whole, ids, int(kset)) | {"vevs": len(ids)}
        for w, z in res[key].items():
            print(key, w, {k: v for k, v in z.items()}, f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    np.seterr(over="ignore")
    main(*sys.argv[1:])
