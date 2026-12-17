"""core-59 (R940-R946): the slow parts of the P47 recheck under the literature selection rules.

    python scripts/core59_recheck.py catalogue local/core59/catalogue_d9.json   # R943, ~1 min
    python scripts/core59_recheck.py milp local/core59/milp_6_6.json            # R942, ~15 min
    python scripts/core59_recheck.py v16 local/core59/v16.json                  # R942, ~1 min

catalogue: P47 singlet catalogue to degree 9 (p = 0) under 'lit' and 'H', terms by degree,
corrected plane-2 sums and the residual of N r = 1, plus the integer-program first R-breaking
degree. milp: core_fiftyfive.mass_milp on the degree-6 catalogue with mass sets to order 6 (D and
Q components), 3 seeds x 150 s, for 'lit' and 'H'. v16: check_vacuum of V16 with up to 10
singlet vevs and the 10 + 10b sector.
"""

import json
import sys
import time
from collections import Counter

from strings4d import core_fiftyeight as c58
from strings4d import core_fiftyfive as c55
from strings4d import core_fiftynine as m


def catalogue(out):
    res = {}
    for rules in ("lit", "H"):
        t0 = time.time()
        cat = c58.catalogue("P47", 9, 0, rules)
        res[rules] = {"by_degree": dict(sorted(Counter(len(t) for t, _ in cat["terms"]).items())),
                      "r2": {f"{d}:{s}": n for (d, s), n in c58.r2_census(cat).items()},
                      "residual": c58.r_symmetry(cat), "seconds": round(time.time() - t0, 1)}
        print(rules, res[rules]["by_degree"], flush=True)
    res["first_breaking"] = {"singlets": m.first_r_breaking(pmax=20),
                             "hidden": m.first_r_breaking(hidden=True)}
    json.dump(res, open(out, "w"), indent=1, default=str)


def milp(out, fo=6, mo=6, seeds=3, time_limit=150):
    cx = c55.ctx("P47")
    res = {}
    for rules in ("lit", "H"):
        with m.rules_ctx(rules):
            cat = c58.catalogue("P47", fo, 3, rules)
            ms = {}
            for comp in ("D", "Q"):
                ms.update(c55.mass_sets(cx, comp, dmax=mo - 2, omax=mo))
        runs = []
        for seed in range(seeds):
            r = c55.mass_milp(cat, ms, seed=seed, time_limit=time_limit)
            runs.append({"seed": seed, "n_matched": len(r.get("matched", [])),
                         "fields": r.get("fields"), "status": r.get("status")})
            print(rules, runs[-1], flush=True)
        res[rules] = runs
    json.dump(res, open(out, "w"), indent=1)


def v16(out):
    old = {name: m.vacuum(vs, "lit", 4) for name, vs in (("V9", m.V9), ("V12", m.V12))}
    print({k: (x["min_F_order"], x["invariant_orders"]) for k, x in old.items()})
    v = m.vacuum(m.V16, "lit", 10)
    v["F_terms"] = {str(k): x for k, x in v["F_terms"].items()}
    ts = m.ten_sector()
    ts["orders"] = {str(k): x for k, x in ts["orders"].items()}
    ts["up"] = {str(k): x for k, x in ts["up"].items()}
    for x in old.values():
        x["F_terms"] = {str(k): y for k, y in x["F_terms"].items()}
    json.dump({"old": old, "vacuum": v, "ten_sector": ts}, open(out, "w"), indent=1, default=str)
    print(v["min_F_order"], v["rank_by_order"], ts)


if __name__ == "__main__":
    {"catalogue": catalogue, "milp": milp, "v16": v16}[sys.argv[1]](sys.argv[2])
