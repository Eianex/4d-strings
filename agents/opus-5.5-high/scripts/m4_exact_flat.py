# ruff: noqa: E501
r"""Parts of the R-symmetric sets where F = 0 holds to every degree with no equation at all (task m4-exact).

From the parts of m4_exact_subsets.py whose terms are few: does any neutral field get a term of F at any degree (classes and gauge charges with positive powers)?  If none does, W = 0 and
F = 0 hold for every value of the vevs and every coefficient, and D = 0 alone fixes the vacuum.  Then the matter: masses with positive powers by number of vevs (ranks), light Higgs, Yukawas,
proton couplings, hidden group left.
Run: python FILE LABELS.pkl SUBSETS.json OUT.json [MASS_VEVS YUKAWA_VEVS]
"""

import json
import sys
import time

import m1_m4_score as sc
import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count


def reach(ct, on):
    """Neutral fields that get a term of F at some degree."""
    b = ct.m.lattice([int(ct.neu[i]) for i in on])
    return [ct.m.c.name[j] for j in sc.feed(ct, ct.m, on, b)]


def main(labels, subs, out):
    ct, t0, seen, res = Count(Model(labels)), time.time(), {}, []
    c = ct.m.c
    for r in json.load(open(subs)).values():
        for p in r["parts"]:
            k = tuple(sorted(p["names"]))
            if k in seen or p["equations"]:
                continue
            seen[k] = 1
            on = [list(ct.neu).index(c.name.index(z)) for z in k]
            f = reach(ct, on)
            b = ct.m.lattice([int(ct.neu[i]) for i in on])
            lost, light = ct.massless(b)
            res.append({"names": k, "F of these fields at some degree": f, "massless by classes": lost, "top": ct.top(b, light), "U(1) left on matter, all": ct.leftover(on)})
            print(len(k), "F at some degree", f, lost, "top", res[-1]["top"], "U(1) left", res[-1]["U(1) left on matter, all"], " ".join(k), f"{time.time() - t0:.0f} s", flush=True)
    json.dump(res, open(out, "w"))
    print(len(res), "parts without equations;", sum(not r["F of these fields at some degree"] for r in res), "to every degree", np.unique([len(r["names"]) for r in res]))


if __name__ == "__main__":
    main(*sys.argv[1:])
