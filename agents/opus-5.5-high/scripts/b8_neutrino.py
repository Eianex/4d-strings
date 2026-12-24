# ruff: noqa: E501
"""Lowest orders of the couplings L H_u N of B8CDD4279DA2 with a given protecting Z3 (task b8-hidden, point 6).

All invariant neutral components on (as in b8_orders.py), all rules, H_u = each doublet with a top coupling without vevs. An entry's order is the least any vacuum with
that symmetry can have. N = neutral singlets whose charge makes the coupling invariant. `matching`: greatest number of independent (L, N) entries of order <= k.
Run: python FILE DEFS.json points.json OUT.json K POINT ...
"""

import json
import sys
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import protected_two_all_on as po
import wide_proton_set as st
from b8_thresholds import guard

KEY = "B8CDD4279DA2"


def main(defs, points, out, kmax, *which):
    guard(195)
    kmax = int(kmax)
    with open(defs, encoding="utf8") as fo:
        o, tor = json.load(fo)["models"][0]["engine (order of planes, torsion)"]
    with open(points, encoding="utf8") as fo:
        pts = json.load(fo)[KEY]["points"]
    f = st.rf.load(defs, 0, o, tor)
    g = ps.Group(f)
    m = st.model(f, g, KEY)
    at = {tuple(c): j for j, c in enumerate(g.comp)}
    top = sorted({c[2] for c in m.cubic_up()})
    res = {}
    for p in map(int, which):
        m.symmetry(pv.kept(g, [g.s.index(at[tuple(v["field"])]) for v in pts[p]["vevs"]]))
        st.rf.FULL, st.rf.EVEN, st.rf.ODD = st.rf.sums()
        t = po.First(m, min(kmax, 4))
        po.deeper(t.v.st, kmax)
        ls, r = co.sets(m, ps.L), {}
        for h in top:
            e = {}
            for a in ls:
                for n in g.s:
                    if n not in m.vev and m.ok(a, h, n):
                        z = t((a, h, n), kmax)
                        if z:
                            e[a, n] = z[0][0]
            ns = sorted({n for _, n in e})
            r[m.name(h)] = {"entries by order": dict(sorted(Counter(e.values()).items())), "L": len({a for a, _ in e}), "N": len(ns),
                            "matching with <= k vevs": [ps.rank(ls, ns, lambda a, b, k=k, e=e: e.get((a, b), 99) <= k) for k in range(kmax + 1)]}  # fmt: skip
        # Majorana: N N with the same charge
        odd = [n for n in g.s if n not in m.vev]
        r["neutral components with charge"] = len(odd)
        r["mass terms N N' within the same charge allowed by the symmetry"] = sum(m.ph[a] == m.ph[b] and m.ok(a, b) for i, a in enumerate(odd) for b in odd[i:])
        res[str(p)] = r
        print(p, json.dumps(r), round(cm.memory()), "MB", flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
