# ruff: noqa: E501
r"""Which entries of the light neutrino matrix L H_u L H_u the classes of a set of vevs allow, at any order and with any power of the vevs, also negative ones (task m1-joint).

Heavy neutral fields integrated out leave inverse powers of the vevs, so the count of m1_m4_score.proton (positive powers only) is not a bound for neutrino masses; the class of the operator is.
Entry (i, j): class(L_i) + class(L_j) + 2 class(H_u) = t.  Rank: the largest one of a symmetric matrix with this pattern (random numbers).  A massless neutrino in this count stays massless in W to every degree.
A second count: the neutral N that couple to L_i (class t - h - l_i) against their partners (class l_i + h), directions eaten by broken hidden roots taken out.  N left over are massless in W, so L_i H_u N is
then a Dirac mass of the size of an ordinary fermion mass and the entry above is not a seesaw.  "seesaw rank": rank of the pattern with the rows of those leptons struck out.
Light Q in three different classes: M M^+ is diagonal for up and down quarks, so the quark mixing matrix has only zeros and ones to every degree.
The same for the three Yukawas (any power), to see all four matrices of one set together.
Run: python FILE LABELS.pkl PARTS.json OUT.json
"""

import json
import sys
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count


def spread(cl):
    return [v for v, n in sorted(cl.items()) for _ in range(n)]


def patterns(ct, on):
    m = ct.m
    b = m.lattice(ct.neu[on])
    red = lambda v: reduce(b, v)  # noqa: E731
    t = np.array(red(m.t))
    _, light = ct.massless(b)
    num = Counter(red(m.x[j]) for j in ct.neu)
    eaten = Counter(red(q) for z in m.roots if z["sm"] == (0, 0, 0) and z["y"] == 0 for q in (z["row"], -z["row"]))
    whole = ct.count(on, b)["unbroken"] == 0                            # every hidden root broken
    out = []
    ups = {}
    for j, z in enumerate(m.type):
        if z == "u":
            ups[red(m.x[j])] = ups.get(red(m.x[j]), 0) + 1
    li = {k: spread(light[k]) for k in ("Q", "d", "e", "L")} | {"u": spread(light.get("u") or ups)}
    rng = np.random.default_rng(1)
    rk = lambda p: int(np.linalg.matrix_rank(p * rng.normal(size=p.shape))) if p.size else 0  # noqa: E731
    for h in light["H"]:
        h = np.array(h)
        dc = red(t - h)                                                 # H_d in the class with mu in W, or -h: mu in K
        for tag, hd in (("mu in K", red(-h)), ("mu in W", dc)):
            if hd not in light["L"]:
                continue
            lep = list(li["L"])
            lep.remove(hd)
            ok = lambda *v: red(sum(np.array(x) for x in v)) == tuple(t)  # noqa: E731
            nu = np.array([[ok(a, c, h, h) for c in lep] for a in lep], float)
            s = nu * rng.normal(size=nu.shape)
            r = {"mu": tag, "light": {k: len(v) for k, v in li.items()}, "neutrino pattern": nu.astype(int).tolist(), "neutrino rank": int(np.linalg.matrix_rank(s + s.T)), "L H_u in W": [ok(a, h) for a in lep], "L H_u in K": [red(np.array(a) + h) == red(0 * t) for a in lep]}
            free = []
            for a in lep:
                n, q = red(t - h - np.array(a)), red(np.array(a) + h)
                free.append(0 if n == q else max(0, num[n] - eaten[n] * whole - num[q] + eaten[q] * whole))
            keep = np.array([not z for z in free])
            r |= {"N without partner": free, "seesaw rank": int(np.linalg.matrix_rank((s + s.T) * np.outer(keep, keep))), "classes of the three light Q": len(set(li["Q"])), "classes of neutral fields": len(num), "hidden group broken": whole}
            hd = np.array(hd)
            r["ranks (u, d, e)"] = [rk(np.array([[ok(q, u, h) for u in li["u"]] for q in li["Q"]], float)), rk(np.array([[ok(q, d, hd) for d in li["d"]] for q in li["Q"]], float)), rk(np.array([[ok(a, e, hd) for e in li["e"]] for a in lep], float))]
            out.append(r)
    return out


def main(labels, parts, out):
    ct = Count(Model(labels))
    name = {n: i for i, n in enumerate(ct.m.c.name[j] for j in ct.neu)}
    d = json.load(open(parts))
    todo = d["parts"] if "parts" in d else [{"names": v["names"], "key": k} for k, v in d.items()]
    res = []
    for p in todo:
        r = patterns(ct, [name[n] for n in p["names"]])
        res.append({"names": p["names"], "vevs": len(p["names"]), "ranks by classes": p.get("ranks by classes"), "allowed": p.get("allowed by classes"), "last mass": p.get("least vevs of the last mass"), "flat": p.get("flat"), "higgs": r} | ({"key": p["key"]} if "key" in p else {}))
        print(p.get("key", len(p["names"])), p.get("ranks by classes"), p.get("allowed by classes"), [(x["mu"], x["ranks (u, d, e)"], "nu", x["neutrino rank"], "seesaw", x["seesaw rank"], "N left", x["N without partner"], "Q classes", x["classes of the three light Q"]) for x in r], flush=True)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
