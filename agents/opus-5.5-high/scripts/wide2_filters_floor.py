# ruff: noqa: E501
"""Why wide-tests and a2cubed-filters-91 disagree on the forces of four contents (task wide2-filters, extra check).

Both programs unchanged, on the same pairs (extra vectors already fed): fit() of a2cubed_filters.py and miss() of wide_tests_bound.py with every copy free, one loop, no thresholds.
wide-tests: extra d and u >= 1e16 GeV, other colour >= 2.5 TeV, the rest >= 1 TeV; superpartners anywhere in 1 to 10 TeV. filters-91: for an exact Z3 every colour >= 2.5 TeV; m_S on a grid from 1 TeV.
Each program is run with each floor (its own floor function is replaced by the other's) and each range of m_S. PYTHONPATH: scripts of both branches.
Run: python FILE a2cubed_filters_all.json wide_tests.json OUT.json
"""

import json
import sys

import a2cubed_filters as fl
import a2cubed_rank_tests as rt
import numpy as np
import wide_tests_bound as wb

KEYS = ("7F5B675CA9CA", "1D979620E344", "EE9FA312E5A0", "FC476E787E1E")
TYPE = {v: k for k, v in rt.NAME.items()}


def main(table, tests, out):
    t = json.load(open(table, encoding="utf8"))
    d = json.load(open(tests, encoding="utf8"))
    row = {r["key"]: str(r["row"]) for r in d["test 0"]}
    bound = {k.split(":")[0]: v for k, v in d["bounds (1.4e18 GeV)"].items()}
    own, res = rt.floor, {}
    for k in KEYS:
        f = t[k]["forces"]
        pairs = {TYPE[n]: c for n, c in f["pairs"].items()}
        theirs = bound[row[k]]
        r = res[k] = {"pairs": f["pairs"], "same pairs in wide-tests": theirs["pairs"] == f["pairs"], "published wide-tests": theirs["k <= 4"], "published filters-91": {a: f[a]["miss at 1 TeV"] for a in ("protected", "parity", "strict")}}
        for name, floor in fl.FLOORS.items():
            rt.floor = lambda ty, strict, floor=floor: floor(ty)
            free = tuple(pairs.values())
            x = {"wide-tests, 1 to 10 TeV": wb.miss(pairs, free, 4)[0] if isinstance(wb.miss(pairs, free, 4), tuple) else wb.miss(pairs, free, 4)}
            items = [(ty, n, 1) for ty, n in pairs.items()]
            x["filters-91, 1 to 10 TeV"] = min(fl.fit(items, m, floor)[1] for m in np.geomspace(1e3, 1e4, 5))
            for m in (1e3, 1e4, 1e6, 1e8, 1e12):
                x[f"m_S = {m:.0e}"] = [round(float(wb.miss(pairs, free, 4, heavy=m)), 3), fl.fit(items, m, floor)[1]]
            r[name] = {a: (round(float(b), 3) if not isinstance(b, list) else b) for a, b in x.items()}
        rt.floor = own
        print(k, json.dumps(r, indent=1), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as h:
        json.dump(res, h, indent=1)
        h.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
