# ruff: noqa: E501
r"""Sets of m1_exact_high.py without a zero in m1_exact_full.py: is a relation between the equations to blame? (task m1-exact)

A broken hidden generator gives sum_f F_f (T v)_f = 0.  The late equations are listed with their first terms only, so the relation is lost and one equation too many is asked.
Here every late equation of a hidden multiplet with a vev is left out in turn and the zeros are looked for again; the best zero (least ratio of high terms) gets its masses and Yukawas.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json HIGH.json OUT.json STARTS KEY [KEY ...]
"""

import json
import sys
import time

import m1_exact_full as fu
import m1_exact_zeros as ez


def main(labels, fields, cache, high, out, starts, *keys):
    hi, res, t0 = json.load(open(high)), {}, time.time()
    for k in keys:
        names = hi[k]["names"]
        mult = {z.split(".")[0] for z in names}
        late = [f for f, z in hi[k]["late equations"].items() if z.get("words")]
        res[k] = {"names": names, "late": late, "left out": {}}
        for f in [x for x in late if x.split(".")[0] in mult]:
            p = ez.problem(labels, fields, cache, names, 1)
            fu.full(p, hi[k]["late equations"], 1)
            fu.drop(p, f)
            z = p.solve(int(starts), 7, log=False, up=1.0)
            r = {"zeros": len(z), "of": int(starts), "equations": p.ne}
            if z:
                y = min((fu.calm(p, p.small(y, steps=150)) for _, y in z[:5]), key=lambda y: fu.ratio(p, y)[0])
                m, _ = ez.matter(labels, p, y, 7, 4)
                r |= {"ratio": round(float(fu.ratio(p, y)[0]), 3), "without mass": m["without mass"], "Yukawas": m["Yukawas"]}
            res[k]["left out"][f] = r
            print(k, "without", f, r, f"{time.time() - t0:.0f} s", flush=True)
            json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
