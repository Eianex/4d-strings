# ruff: noqa: E501
r"""Whole-number count for ONE hidden group of level 1 with the smallest C_eff that the axion allows (2, light Q pair), in every content that can meet the forces on its curve (task hidden-index, question 3).

As hidden_su3_count.py, for any factor SU(2), SU(3), SU(4) of level 1 orthogonal to hypercharge: vevs are singlets of the factor of class 0; D = 0 by linear programme with the anomalous charge;
unknowns against equations at any degree; pairs left without mass from W at any degree, in units of one fundamental pair: C_eff = C - (units, a pair of sum -t twice) and C_eff = 2 (mod 3) is expected.
Run: python FILE LABELDIR CACHE.jsonl FOUND.jsonl OUT.json KEY,KEY
"""

import json
import sys
from collections import Counter
from pathlib import Path

import hidden_su3_count as h
import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count
from relations3_hidden import dterms


def factors(c):
    """[(position, N, labels of every component)] of the hidden SU(N) of level 1."""
    g, y, at, out = np.array(c.d["gram"]), np.array(c.d["y"], float), 0, []
    for i, f in enumerate(c.d["factors"]):
        s = np.array(f["simple"], float)
        n, m = len(s), s @ g @ s.T
        if np.ptp(m.diagonal()) < 1e-6 and round(2 * c.d["U"] ** 2 / m.diagonal().max()) == 1 and np.abs(s @ g @ y).max() < 1e-6:
            out.append((i, n + 1, c.hidden[:, at : at + n]))
        at += n
    return out


def effective(ct, x, lab, n):
    """C_eff of the factor for one character, by classes only (the most that W can give mass to); None if something stays that is not a pair of sum 0 or -t (families in doublets of the factor)."""
    from e62f_set_rules import bar

    r, m = h.CO[ct.m.d["key"]], ct.m
    co, div = np.array(r["co"]), r["div"]
    fr, to = [i for i, d in enumerate(div) if not d], next(i for i, d in enumerate(div) if d)
    v = (co[:, fr] @ np.array(x["x"]) + 3 * pow(r["w"][to], -1, 3) * co[:, to]) % 9
    left = Counter((t, int(v[j]), tuple(lab[j].tolist())) for j, t in enumerate(m.type) if lab[j].any())   # opposite weights only: right also if the roots of the factor have a class
    units = 0
    for s, price in ((3, 0), (0, 1), (6, 2)):
        for t, k, w in sorted(left):
            o = ("1" if t == "1" else bar(t), (s - k) % 9, tuple(-z for z in w))
            a = min(left[t, k, w], left[o])
            left[t, k, w] -= a
            left[o] -= a
            units += price * 2 * a * h.sm_dim(t) / 2 / n
    return None if sum(left.values()) else n - units


def main(labels, cache, found, out, keys):
    (h.CO["cache"], res, stat) = cache, [], Counter()
    for r in map(json.loads, open(found)):
        if r["key"] not in keys.split(",") or not Path(f"{labels}/L_{r['key']}.pkl").exists():
            continue
        ct = Count(Model(f"{labels}/L_{r['key']}.pkl"))
        m, neu = ct.m, [int(j) for j in ct.neu]
        chars = [x for x in r["found"] if x["from K"] == {"Q": 1} and x["mu from K"]]
        if chars:
            h.classes(ct, chars[0], r["key"])
        for i, n, lab in factors(m.c):
            sing = {a for a, j in enumerate(neu) if not lab[j].any()}
            seen = {}
            for x in chars:
                e = effective(ct, x, lab, n)
                stat[r["key"], f"{i} SU({n})", e] += 1
                if e != 2:
                    continue
                s = [a for a in h.classes(ct, x, r["key"])[0] if a in sing]
                seen.setdefault(tuple(s), []).append(x)
            for s, xs in sorted(seen.items(), key=lambda v: -len(v[0])):
                row = {"key": r["key"], "factor": f"{i} SU({n})_1", "characters": len(xs), "class 0 singlets": len(s), "x": xs[0]["x"]}
                p = ct.cone(list(s)) if s else None
                row["D = 0"] = p is not None
                if p is not None:
                    on = [neu[a] for a in p]
                    _, clt = h.classes(ct, xs[0], r["key"])
                    deg, late = h.every(ct, on, [neu[a] for a in clt if a in sing])
                    _, cl = h.light(ct, on, lab)
                    b, left = m.lattice(on), Counter()
                    at = {}
                    for j, t in enumerate(m.type):
                        if lab[j].any():
                            at.setdefault((tuple(h.reduce(b, m.x[j])), t), []).append(j)
                    vis = Counter()
                    for (k, t), v in cl.items():
                        (left if (tuple(k), t) in at else vis)[t] += v
                    row |= {"vevs": len(on), "D with hidden roots": float(f"{dterms(ct, list(p))[0]:.1g}"), **h.ident(ct, on, list(deg)), "undecided": late,
                            "charged components without mass from W": dict(left), "units": sum(v * h.sm_dim(t) for t, v in left.items()) / 2 / n, "visible light": dict(vis)}
                    if row["margin"] >= 0:
                        row["families"] = h.families(ct, on, xs[0])
                        row["on"] = [m.c.name[j] for j in on]
                res.append(row)
                print({k: v for k, v in row.items() if k not in ("x", "on")}, flush=True)
        print(r["key"], {k[1:]: v for k, v in stat.items() if k[0] == r["key"]}, flush=True)
    json.dump({"C_eff of every character (None: families are charged)": [[*k, v] for k, v in stat.items()], "sets with C_eff = 2": res}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
