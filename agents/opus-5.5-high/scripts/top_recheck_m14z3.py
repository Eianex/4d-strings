# ruff: noqa: E501
"""M14 with an exact Z3 that protects the proton: how many vevs each mass needs when EVERY neutral field allowed by the Z3 is on (task top-recheck).

A ceiling, not a vacuum: F = 0 is not looked at and the coefficients are random numbers. For each order-3 character of top_recheck_z3.py with no net
odd neutral singlet (baryon triality) or with three (B + L - 2Y) and a solution of the Cartan part of D = 0.
Complete selection rules through top_recheck_vacua.Set.
Run: python FILE OUT.json [vevs in a mass] [KEY]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_filters_all as al
import a2cubed_filters_second as fs
import a2cubed_rank_tests as rt
import numpy as np
import top_recheck_vacua as tv
import top_recheck_z3 as tz
from scipy.optimize import linprog


def main(out, most="5", key="40658D881442"):
    c = tz.case(key)
    y = __import__("a2cubed_filters").yukawas(rt.Study(c.m.f))
    y["down"] = []
    tv.KEY["ALL"] = key
    keep, res, seen = tv.support, [], Counter()
    for chi, h, el in al.characters(c, 3):
        kind = al.TYPE.get((3, h, el))
        v, ev = al.even(c, chi, 3)
        z = Counter(int(v[i]) for _, i in c.neutral)
        net = z[el] - z[-el % 3]
        if (kind, net) not in (("baryon triality", 0), ("B+L-2Y", 3)):
            continue
        a = c.a[[i for _, i in ev]].T
        if linprog(np.zeros(len(ev)), A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs").status:
            continue
        seen[kind, len(ev)] += 1
        if seen[kind, len(ev)] > 1:                                   # same numbers in the run to four vevs: images under hidden Weyl reflections
            continue
        names = [f"{k[0]}.{k[1]}" for k, _ in ev]
        tv.support = lambda name, x=names: x
        t = time.time()
        s = tv.Set("ALL")
        s.memo, s.rng = {}, np.random.default_rng(2)
        p = s.physics(int(most), 2)
        tv.support = keep
        top = al.tops(c, y, v, 3, h, el)[0]
        r = {"kind": kind, "net odd N": net, "chi": [int(x) for x in chi], "fields on": len(names), "names": names, "cubic tops with the light phases, y / g": [float(x) for x in top], **p, "seconds": round(time.time() - t)}
        res.append(r)
        print(json.dumps({k: x for k, x in r.items() if k not in ("chi", "names")}), flush=True)
        with open(out, "w") as f:
            f.write(json.dumps(res, default=lambda x: x.item()) + "\n")


if __name__ == "__main__":
    assert fs
    main(*sys.argv[1:])
