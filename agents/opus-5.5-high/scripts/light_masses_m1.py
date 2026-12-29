# ruff: noqa: E501
"""M1 (551D40AD725A) with supersymmetry broken: powers of m_S / M of every light entry in the complete sets of m1-joint (task light-masses).

k as in light_masses_classes.py; 9 = forbidden also with supersymmetry broken (an ordinary symmetry that only new vevs would break).  Light Q in W-massive classes, H_u and its partner with mu in K (k = 1) or at second order (k = 2).
Run: python FILE LABELS.pkl PARTS.json OUT.json      PARTS = sets of m1-joint (list 'parts' with 'names')
"""

import json
import sys
from collections import Counter

from generic_count_lib import Model, reduce
from generic_count_sets import Count
from light_masses_classes import powers, spread


def main(labels, parts, out):
    ct = Count(Model(labels))
    m, res = ct.m, []
    pos = {n: i for i, n in enumerate(ct.m.c.name[j] for j in ct.neu)}
    for p in json.load(open(parts))["parts"]:
        b = m.lattice(ct.neu[[pos[n] for n in p["names"]]])
        red = lambda v, b=b: reduce(b, v)  # noqa: E731
        of = {red((1 - k) * m.t): k for k in range(3)}
        k = lambda *v, of=of, red=red: of.get(red(sum(v)), 9)  # noqa: E731
        _, light = ct.massless(b)
        f = {t: spread(light[t]) for t in ("Q", "u", "d", "e", "L", "H")}
        if any(len(f[t]) != 3 for t in "Qude") or len(f["L"]) != 4 or len(f["H"]) != 1 or len(of) != 3:
            continue
        hu = f["H"][0]
        mu, i = min((k(hu, z), i) for i, z in enumerate(f["L"]))
        hd = f["L"].pop(i)
        t = {"up": [[k(a, c, hu) for c in f["u"]] for a in f["Q"]], "down": [[k(a, c, hd) for c in f["d"]] for a in f["Q"]], "leptons": [[k(a, c, hd) for c in f["e"]] for a in f["L"]], "neutrinos (L L H H)": [[k(a, c, hu, hu) for c in f["L"]] for a in f["L"]]}
        rk = {n: powers(x) for n, x in t.items()}
        udd = min(k(u, f["d"][a], f["d"][c]) for u in f["u"] for a, c in ((0, 1), (0, 2), (1, 2)))
        qdl = min(k(q, d, a) for q in f["Q"] for d in f["d"] for a in f["L"])
        res.append({"vevs": len(p["names"]), "k of mu": mu, "k": t, "powers of the masses": rk, "least k of udd": udd, "least k of QdL": qdl, "k of L H_u": [k(a, hu) for a in f["L"]], "light Q classes": len({tuple(red(q)) for q in f["Q"]})})
    c = Counter((r["k of mu"], *(tuple(r["powers of the masses"][z]) for z in r["powers of the masses"]), r["least k of udd"], r["least k of QdL"], r["light Q classes"]) for r in res)
    good = [q for q in c if max(max(z) for z in q[1:4]) <= 1]
    print("sets", len(res), "every quark and lepton mass with at most one power", sum(c[q] for q in good))
    for q in good:
        print("  mu", q[0], "up, down, leptons, neutrinos", q[1:5], "udd, QdL", q[5:7], "Q classes", q[7], ":", c[q], "vevs", sorted(r["vevs"] for r in res if (r["k of mu"], *(tuple(z) for z in r["powers of the masses"].values()), r["least k of udd"], r["least k of QdL"], r["light Q classes"]) == q))
    with open(out, "w") as h:
        json.dump(res, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
