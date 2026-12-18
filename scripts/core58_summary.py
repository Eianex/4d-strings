"""core-58: collect the census (scripts/core58_census.py), the searches
(scripts/core58_search.py) and the re-screen of the core-55 vacua into tests/data/core58.json.

    python scripts/core58_summary.py local/core58 tests/data/core58.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from strings4d import core_fiftyeight as c58
from strings4d import core_fiftyfive as c55
from strings4d import core_fiftyone as c51

ROOT = Path(__file__).resolve().parents[1]


def screen(sup, cat, dm) -> str:
    """core55_search screens on a fixed support: P pass, c coloop, s single linear F_X,
    n counting, r R-symmetry on the support."""
    var = cat["var"]
    g = c51.gale_screen(sup, cat, dm)
    if g["coloops"]:
        return "c"
    if g["single_linear"]:
        return "s"
    wt = np.array([[float(x) for x in var[v][1]] for v in sup])
    if g["rank"] + len(g["lin_counts"]) > len(sup) - int(np.linalg.matrix_rank(wt)):
        return "n"
    return "r" if c51.r_symmetry(sup, cat, dm)["exists"] else "P"


def main(src, out):
    src = Path(src)
    cen = json.load(open(src / "census_d7.json"))
    d55 = json.load(open(ROOT / "tests" / "data" / "core55.json"))
    res = {"census": {}, "old_supports": {}, "searches": {}}
    for name in c58.MODELS:
        res["census"][name] = {r: {"by_degree": v["by_degree"],
                                   "r_exact": {d: x < 1e-9 for d, x in v["r_residual"].items()}}
                               for r, v in cen[name].items()}
        cat45 = c58.catalogue(name, 7, 3, "lit45")
        res["census"][name]["lit45"] = {
            "by_degree": dict(Counter(len(t) for t, _ in cat45["terms"])),
            "r_exact": {d: x < 1e-9 for d, x in c58.r_symmetry(cat45).items()}}
    for name in ("P50a", "P50b"):
        cx = c55.ctx(name)
        idx = {f: i for i, (f, _) in enumerate(cx.var)}
        for rules in ("H", "lit"):
            for dm in (6, 7):
                cat = {"var": cx.var, "ctx": cx,
                       "terms": [(tuple(t), ps) for t, ps in cen[name][rules]["terms"]
                                 if len(t) <= dm]}
                res["old_supports"][f"{name}_{rules}_d{dm}"] = "".join(
                    screen(tuple(sorted(idx[f] for f in fl)), cat, dm)
                    for fl in d55[f"search_{name}"]["converged_supports"])
    cx = c55.ctx("P50a")
    cat = {"var": cx.var, "ctx": cx,
           "terms": [(tuple(t), ps) for t, ps in cen["P50a"]["lit"]["terms"]]}
    r = c55.term_by_term_flat(cat, d55["Va"]["support"])
    res["Va_lit_d7"] = {"flat": r["flat"], "pure": len(r["pure"]),
                        "linear_by_degree": dict(Counter(len(t) for t in r["linear"])),
                        "lowest_linear": sorted(r["linear"], key=len)[0]}
    for f in sorted(src.glob("search_*.json")):
        d = json.load(open(f))
        conv = [x for x in d["res"] if x["converged"]]
        res["searches"][f.stem] = {
            "stats": d["stats"], "seconds": d.get("seconds"),
            "converged": [{"support": x["support"], "fields": x["fields"], "resid": x["resid"],
                           "max_s": x["max_s"], "min_s": x["min_s"], "max_term": x["max_term"]}
                          for x in conv]}
    res["minimal_vacuum_lit"] = {
        n: {k: [list(v["shape"]), {str(a): b for a, b in v["ranks"].items()}]
            for k, v in c58.minimal_vacuum_orders(n, "lit").items()}
        for n in ("P50a", "P50b")}
    json.dump(res, open(out, "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in res.items() if k != "census"}, indent=1, default=str))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
