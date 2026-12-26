# ruff: noqa: E501
"""The best R-symmetric sets of generic_count_sets.py: what the classes of the light fields allow, and the degree from which F = 0 is solvable (task generic-count).

W = 0 at every degree on these sets.  For each: Yukawa ranks by classes (every entry whose charge fits is a free number), couplings of dimension 4 and 5 that break baryon or lepton number, and
the rank test of generic_count_rank.py degree by degree.
Run: python FILE LABELS.pkl SETS.pkl OUT.json [WORST EXTRA PAIRS] [TOP DEGREE] [MOST SETS]
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_rank import Terms, gauge, system, test
from generic_count_sets import Count


def pattern(m, b, x, y, h, rng):
    """Generic rank of the matrix of couplings x y h (lists of classes), with every allowed entry a free number."""
    a = np.array([[sum(rng.normal() for k in h if reduce(b, m.t - np.array(i) - np.array(j) - np.array(k)) == ZERO(m, b)) for j in y] for i in x])
    return int(np.linalg.matrix_rank(a, tol=1e-9)) if a.size else 0


def ZERO(m, b):
    return reduce(b, [0] * len(m.t))


def operators(m, b, light):
    """{operator: allowed combinations of light classes}."""
    fl = {k: [v for v, n in light[k].items() for _ in range(n)] for k in light}
    ok = lambda *v: reduce(b, m.t - sum(np.array(z) for z in v)) == ZERO(m, b)  # noqa: E731
    rng = np.random.default_rng(0)
    out = {"up rank": pattern(m, b, fl["Q"], fl["u"], fl["H"], rng), "down rank": pattern(m, b, fl["Q"], fl["d"], fl["L"], rng), "lepton rank": pattern(m, b, fl["L"], fl["e"], fl["L"], rng)}
    # L contains the down Higgs: matter parity is not assumed; the numbers count the allowed combinations of classes
    cmb = {"QdL": ("Q", "d", "L"), "LLe": ("L", "L", "e"), "udd": ("u", "d", "d"), "QQQL": ("Q", "Q", "Q", "L"), "uude": ("u", "u", "d", "e"), "LHLH": ("L", "H", "L", "H"), "LH": ("L", "H")}
    for k, ty in cmb.items():
        out[k] = sum(ok(*v) for v in itertools.product(*[list(light[t]) for t in ty]))
    out["classes of L"] = sorted(light["L"].values())
    # which L class can be the down Higgs: it alone gives the down and lepton masses, the others none (then lepton number is exact)
    good = []
    for v in light["L"]:
        rest = [w for w in light["L"] if w != v]
        d = pattern(m, b, fl["Q"], fl["d"], [v], rng)
        e = pattern(m, b, [w for w in fl["L"] if w != v], fl["e"], [v], rng)
        bad = sum(ok(q, x, w) for q in light["Q"] for x in light["d"] for w in rest) + sum(ok(p, w, e_) for p in rest for w in rest for e_ in light["e"])
        q3 = sum(ok(*p, w) for p in itertools.product(list(light["Q"]), repeat=3) for w in rest)
        good.append({"copies": light["L"][v], "down rank": d, "lepton rank": e, "lepton number broken by": bad, "QQQL": q3, "neutrino LHLH": sum(ok(w, h, z, k) for w in rest for z in rest for h in light["H"] for k in light["H"])})
    out["down Higgs"] = sorted(good, key=lambda z: (z["lepton number broken by"] > 0, -z["down rank"] - z["lepton rank"]))
    return out


def degrees(path, names, top, zero=()):
    t = Terms(path, 0, names)
    mons, sizes = system(t, top, zero)
    ins = gauge(t, np.random.default_rng(5))[1]
    out = []
    for k in range(3, top + 1):
        need, have, both, eq, _ = test(t, mons, sizes, k, np.random.default_rng(1))
        out.append({"degree": k, "equations": eq, "independent": need, "too many": both - have, "flat": t.n - have - ins})
    return out


def main(labels, sets, out, worst=0, top=9, most=400):
    t0, worst, top, most = time.time(), int(worst), int(top), int(most)
    m = Model(labels)
    ct = Count(m)
    res = pickle.load(open(sets, "rb"))
    extra = lambda r: sum(v for k, v in r["massless"].items() if k != "L")  # noqa: E731
    good = [r for r in res if r["excess"] >= 0 and extra(r) <= worst and r["massless"]["L"] == 1 and r["top"] and r["U1"] == (0, 0)]
    good.sort(key=lambda r: (extra(r), -r["excess"], len(r["on"])))
    print(len(good), "sets with excess >= 0, one Higgs pair with a top, extra pairs without mass <=", worst, flush=True)
    rows, seen = [], Counter()
    for r in good[:most]:
        nm = [m.c.name[ct.neu[i]] for i in r["on"]]
        b = m.lattice(ct.neu[r["on"]])
        _, light = ct.massless(b)
        o = operators(m, b, light)
        d = degrees(labels, nm, top)
        ok = [x["degree"] for x in d if x["too many"] == 0]
        first = next((x["degree"] for i, x in enumerate(d) if all(y["too many"] == 0 for y in d[i:])), None)
        rows.append({"vevs": nm, "massless": r["massless"], "excess": r["excess"], "unbroken": r["unbroken"], "top": r["top"], "solvable at": ok, "solvable from": first, "flat at the top degree": d[-1]["flat"], "degrees": d, "operators": o})
        seen[extra(r), first] += 1
        if len(rows) % 20 == 0:
            print(len(rows), dict(seen), f"{time.time() - t0:.0f} s", flush=True)
            json.dump(rows, open(out, "w"))
    json.dump(rows, open(out, "w"))
    print("(extra pairs without mass, solvable from degree): sets", dict(sorted(seen.items(), key=str)))
    for x in sorted(rows, key=lambda x: (x["solvable from"] or 99, -x["flat at the top degree"]))[:25]:
        o = x["operators"]
        print(len(x["vevs"]), "vevs | massless", {k: v for k, v in x["massless"].items() if v}, "| excess", x["excess"], "| from", x["solvable from"], "| flat", x["flat at the top degree"], "| ranks", o["up rank"], o["down rank"], o["lepton rank"],
              {k: o[k] for k in ("QdL", "LLe", "udd", "QQQL", "uude", "LHLH", "LH")}, "| best down Higgs", o["down Higgs"][0], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
