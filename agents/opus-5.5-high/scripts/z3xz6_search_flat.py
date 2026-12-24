"""Filters 3 (whole group) and 7 of task z3xz6-search for models in the format of z3xz6_rank.py.

`flat`    D = 0 of the whole gauge group with the Fayet-Iliopoulos term: the largest set of neutral
          components, no two of which differ by a root, with an exact rational solution; what it
          leaves
          unbroken. Once with all the neutral fields and once inside every matter parity that
          forbids
          u d d, Q L d and L L e.
`forces`  one-loop couplings by the rules of z3xz6_sib_forces.py: number of tuned masses. `light` =
          pairs that need more than 4 vevs (z3xz6-siblings), here with the exact orders in the
          parity.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODELS.jsonl RANK.jsonl OUT.jsonl
"""

import json
import sys
import time

import numpy as np
import z3xz6_check_content as ct
import z3xz6_rank as rk
import z3xz6_sib_deep as sd
import z3xz6_sib_forces as fo
import z3xz6_vacua as vc


def largest(x, ids):
    """(fields on, exact |v|^2 min/max, (U(1)s, hidden roots, SM roots) left) or None."""
    keep, x.s = x.s, sorted(ids)
    clash, x.clash = x.clash, [c for c in x.clash if c[0] in ids and c[1] in ids]
    try:
        on, _ = x.largest()
        if on is None:
            return None
        on, y = sd.exact(x, on)
        return {
            "fields": len(on),
            "ids": [int(i) for i in on],
            "|v|^2 min/max": float(min(y) / max(y)),
            "left: U(1)s, hidden roots, SM roots": sd.left_over(x, on),
        }
    finally:
        x.s, x.clash = keep, clash


LABEL = {"D d": "(1, 0, 0, 2)", "Hu L": "(0, 0, 1, 3)", "E e": "(0, 0, 0, 6)"}
LABEL |= {"D0": "(0, 0, 1, 0)", "W3": "(0, 0, 2, 0)"}


def forces(pairs, frac, order):
    """order: {type: number of vevs that gives full rank, None if more than 7}."""
    r = {"charge unit": 6, "model": ["-", 0, 0], "levels": [2, 2], "kY": 10 / 3}
    name = {t: LABEL.get(t, t) for t in pairs}
    r["pairs"] = {name[t]: n for t, n in pairs.items() if n}
    r["fractional"] = [name[t] for t in frac]
    late = {t: order[t] or 8 for t in r["pairs"] and pairs if pairs[t] and (order[t] or 8) > 4}
    r["ranks"] = {name[t]: {"needed": 1, "by k": {} if t in late else {1: 1}} for t in pairs}
    free = sum(1 for t in late if pairs[t])
    free = sum(1 for n in pairs.values() if n) - free
    return fo.forces(r, {name[t]: k for t, k in late.items()}, min(3, free))


def main(models, rank, out):
    ranks = {}
    for line in open(rank, encoding="utf8"):
        r = json.loads(line)
        ranks[r["name"]] = r
    for line in open(models, encoding="utf8"):
        r = json.loads(line)
        k, t0 = ranks.get(r["name"]), time.time()
        if k is None or "fails" in k:
            continue
        m = rk.load(r)
        x = m.x
        res = {"name": r["name"], "all neutral": largest(x, x.s)}
        chars = rk.characters(m, vc.Monomials(m, 1))
        good = [c for c in chars if not (c["udd"] or c["QLd"] or c["LLe"])]
        assert len(good) == len(k["parities"])
        res["parities"] = []
        for c, p in zip(good, k["parities"], strict=True):
            ids = [int(m.s[i]) for i in c["even"]]
            a = {"even": len(ids), "n": c["n"], "D-flat": largest(x, ids)}
            a["forces"] = forces(k["pairs"], k["fractional"], p["masses"])
            res["parities"].append(a)
            print(r["name"], json.dumps(a), round(time.time() - t0), "s", flush=True)
        print(r["name"], json.dumps(res["all neutral"]), flush=True)
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(res, default=lambda v: np.asarray(v).tolist()) + "\n")


if __name__ == "__main__":
    ct.G24.setflags(write=False)
    main(*sys.argv[1:])
