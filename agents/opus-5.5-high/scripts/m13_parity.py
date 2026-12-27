# ruff: noqa: E501
r"""The sets of M13 that keep only a matter parity (Z3 broken) and pass the class test, D = 0 and the cubic F: the part that can be on with D = 0, its own classes, and all equations F (task m13).

Input: files of m13_minimal.py.  For each set: largest part with D = 0 (cone); pairs, mu and term ranks by the classes of that part; U(1) left on the matter; unknowns and equations at a generic point;
least number of vevs in F of every field that can have an equation (integer programme over all degrees).
Run: python FILE LABELS.pkl OUT.jsonl TABLE.json ...
"""

import json
import pickle
import sys

import controlled_sets_point as cp
import m13_classes as mc
from generic_count_lib import Model, inside
from generic_count_sets import Count


def first_char(labels, which, out):
    """Label file with the first character of the class WHICH in front (the programs of controlled_sets_* read character 0)."""
    with open(labels, "rb") as h:
        d = pickle.load(h)
    i = d["classes"][which]["first"]
    d["chars"] = [d["chars"][i], *d["chars"][:i], *d["chars"][i + 1 :]]
    with open(out, "wb") as h:
        pickle.dump(d, h)


def main(labels, out, *tables):
    for p in tables:
        z = json.load(open(p))
        cls = z["class"]
        lab = f"{out}.{cls}.pkl"
        first_char(labels, cls, lab)
        ct = Count(Model(lab, 0))
        c, seen = ct.m.c, set()
        at = {c.name[j]: i for i, j in enumerate(ct.neu)}
        for s in z["sets with D = 0 and cubic F = 0"]:
            f = ct.cone([at[k] for k in s["on"]])
            key = ct.canon(f)
            if key in seen:
                continue
            seen.add(key)
            b = ct.m.lattice(ct.neu[f])
            lost = {k: v for k, v in ct.massless(b)[0].items() if v}
            ch = [[r["mu"], r["rank"], r["K pairs"], {k: v for k, v in r["operators"].items() if v}] for r in mc.families(ct, f)[0] if r["mu"] == "K"]
            q = ct.count(f, b, positive=True)
            fed = {}
            for j in ct.neu:
                if inside(b, ct.m.t - ct.m.x[j]):
                    k = cp.first(ct.m, ct.neu[f], [int(j)], seconds=10)
                    if k != "never":
                        fed[c.name[j]] = k
            row = {"key": "C20-D627C772", "class": cls, "asked": [s["term ranks u d e"], s["pairs with mass from K"]], "on": [c.name[ct.neu[i]] for i in f], "of": len(s["on"]), "pairs out of W": lost, "U(1) left": ct.leftover(f), "choices": sorted({json.dumps(x) for x in ch}), **q,
                   "least vevs in F": fed}
            print({k: v for k, v in row.items() if k not in ("key", "choices")}, flush=True)
            for x in row["choices"][:4]:
                print("     ", x)
            with open(out, "a") as h:
                h.write(json.dumps(row, default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
