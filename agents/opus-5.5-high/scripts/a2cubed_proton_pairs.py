# ruff: noqa: E501
"""Products of two characters kept by a2cubed_proton_sym.py: matter parity (order 2) with the order-3 ones of grade A or B.
A product with grade B is proton hexality or a relative of it. Prints whether L L H_u H_u (neutrino masses) is allowed.
Run: python FILE DEFINITIONS.json CHECK.jsonl SCAN.jsonl OUT.jsonl ROW ..."""

import json
import sys

import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf


def weinberg(o, mod):
    """Is L L H_u H_u allowed for some pair of light L?"""
    p = o["phases"]
    return any(all((a[k] + b[k] + 2 * p["Hu"][k] - p["W"][k]) % n == 0 for k, n in enumerate(mod)) for a in p["L"] for b in p["L"])


def main(defs, check, scan, out, *which):
    known = ps.rows(check)
    for row in map(int, which):
        kept = next(json.loads(x)["kept"] for x in open(scan, encoding="utf8") if json.loads(x)["row"] == row)
        two = [c for n, c, gr in kept if n == 2 and gr == "parity3"]
        three = [(c, gr) for n, c, gr in kept if n == 3 and gr in "AB"]
        f = rf.load(defs, row, *known[row][:2])
        g = ps.Group(f)
        res = {"row": row, "parities": len(two), "order 3": len(three), "products": len(two) * len(three), "masses and Yukawas": 0,
               "Cartan D-flat": 0, "found": []}
        for c2 in two:
            for c3, gr in three:
                gens = [(c2, 2), (c3, 3)]
                opts = g.test(gens)
                if not opts or ps.ORDER.index(ps.best(opts)) > 1:
                    continue
                res["masses and Yukawas"] += 1
                on = g.even(gens)
                if not g.flat(on):
                    continue
                res["Cartan D-flat"] += 1
                s = pv.point(g, on)
                o = min(opts, key=lambda q: ps.ORDER.index(q["grade"]))
                res["found"].append({"c2": c2, "c3": c3, "factor": gr, "grade": o["grade"], "even": len(on), "vevs": s and len(s),
                                     "L L Hu Hu": weinberg(o, [2, 3]), "phases": {k: str(v) for k, v in o["phases"].items()}})
        print({k: v for k, v in res.items() if k != "found"}, *(json.dumps({k: v for k, v in x.items() if k[0] != "c"}) for x in res["found"][:3]), sep="\n   ", flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(res, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
