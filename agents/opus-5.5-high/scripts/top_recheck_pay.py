# ruff: noqa: E501
"""What an exact Z3 that protects the proton costs in the A2^3 strings: charged pairs that W never makes massive, at any order (task top-recheck).

For each order-3 character with a protecting Z3 (baryon triality or B + L - 2Y), net odd N 0 or 3 and a solution of the Cartan part of D = 0, with EVERY neutral
field it allows and D = 0 does not switch off: linear programme per entry of each mass matrix. If no non-negative numbers of vevs cancel the charges and leave the H-momentum rule,
the entry is zero at every order. The other entries get random sizes, so 'missing' is a lower bound of the massless pairs. One of L is the Higgs.
Forces: one loop, k = (2, 2, 10/3), no thresholds, missing pairs at 1e3 to 1e5 GeV, the rest between 0.001 and 1 string scale, best common superpartner scale.
Characters with the same type, net number and number of fields on are taken once per missing list; at most CAP characters per type and net number.
Run: python FILE OUT.json KEY,KEY,... [CAP]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_filters as af
import a2cubed_filters_all as al
import a2cubed_rank_tests as rt
import controlled_sets_forces as cf
import numpy as np
import top_recheck_m14_forces as mf
import top_recheck_m14_late as late
import top_recheck_vacua as tv
import top_recheck_z3 as tz
from scipy.optimize import linprog


def cost(pairs, miss):
    rows = []
    for t, k in pairs.items():
        m = min(miss.get(rt.name(t), 0), k)
        rows += [(rt.name(t), 999.0, 1e5)] * m + [(rt.name(t), 1e-3, 1.0)] * (k - m)
    return min((mf.best(rows, ms) for ms in (1e3, 1e4, 1e5, 1e6, 1e8, 1e10)), key=lambda v: v[0])[:2]


def study(key, cap):
    c = tz.case(key)
    y = af.yukawas(rt.Study(c.m.f))
    y["down"] = []
    pairs = cf.contents()[0].get(key)
    for t in pairs or {}:
        mf.T.setdefault(rt.name(t), t)
    tv.KEY["ALL"], n, out, s = key, Counter(), [], None
    rng = np.random.default_rng(1)
    for chi, h, el in al.characters(c, 3):
        kind = al.TYPE.get((3, h, el))
        v, ev = al.even(c, chi, 3)
        z = Counter(int(v[i]) for _, i in c.neutral)
        net = z[el] - z[-el % 3]
        if (kind, net) not in (("baryon triality", 0), ("B+L-2Y", 3)) or n[kind] >= cap:
            continue
        a = c.a[[i for _, i in ev]].T
        if linprog(np.zeros(len(ev)), A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs").status:
            continue
        # only the fields that some solution of the Cartan part of D = 0 has on
        can = [linprog(-np.eye(len(ev))[j], A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs") for j in range(len(ev))]
        ev = [x for x, w in zip(ev, can, strict=True) if w.status == 3 or (w.status == 0 and -w.fun > 1e-7)]
        left = c.rk - 4 - int(np.linalg.matrix_rank(c.a[[i for _, i in ev]], 1e-8))
        n[kind] += 1
        names = [f"{k[0]}.{k[1]}" for k, _ in ev]
        tv.support = lambda name, x=names: x
        if s is None:
            s = tv.Set("ALL")
            back = {b: a for a, b in s.name.items()}
        s.on = [back[x] for x in names]
        lab, g, miss = s.c.c.lab.tolist(), s.c.c.sign, {}
        for t, (p, q) in tv.PAIRS.items():
            A, B = ([i for i, x in enumerate(lab) if x == [g * z for z in w]] for w in (p, q))
            if not A or not B:
                continue
            m = np.array([[0 if late.never(s, i, j) else rng.uniform(0.5, 1.5) for j in B] for i in A])
            k = min(len(A), len(B)) - int(np.linalg.matrix_rank(m))
            if t == "L":
                miss["mu absent at every order"] = k > 0
                k = max(k - 1, 0)
            if k:
                miss[t] = k
        r = {"kind": kind, "net odd N": net, "fields on": len(names), "extra U(1) left": left, "missing": miss, "cubic top with the light phases": bool(al.tops(c, y, v, 3, h, el)[0]), "characters": 1}
        old = next((x for x in out if {**x, "characters": 1, "forces": 0} == {**r, "forces": 0}), None)
        if old:
            old["characters"] += 1
            continue
        r["forces"] = cost(pairs, miss) if pairs else None
        out.append(r)
    return out


def main(out, keys, cap="24"):
    res = {}
    for k in keys.split(","):
        t = time.time()
        try:
            res[k] = study(k, int(cap))
        except Exception as e:                                        # reported, never silent
            print(k, "FAILED", repr(e), flush=True)
            continue
        print(k, f"{time.time() - t:.0f} s", flush=True)
        for r in res[k]:
            print("   ", json.dumps(r), flush=True)
        with open(out, "w") as f:
            f.write(json.dumps(res, default=lambda x: x.item()) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
