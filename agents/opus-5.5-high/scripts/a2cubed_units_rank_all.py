# ruff: noqa: E501
"""a2cubed_units_rank.py over EVERY set of vevs the search finds, not only the 12 or 24 of the published table (units-rerun).

Floors d, u >= 1e16 GeV; old and new unit; also the new unit with goal 0.3 and 0.4 instead of 0.5, to see how sharp the count is.
Run: as a2cubed_units_rank.py, without PUBLISHED.json.
"""

import json
import sys

import a2cubed_rank_tests as rt
import a2cubed_units as un
from a2cubed_units_rank import forces, sets


def main(defs, out, *models):
    res = {}
    for m in models:
        total, ods = sets(defs, m, 10**6)
        assert total == len(ods)
        rec = res[m] = {"sets": total, "sets with every extra pair massive": sum(all(k is not None for ks in o.values() for k in ks) for o in ods.values())}
        for tag, shift, goal in (("old", 0.0, 0.5), ("new", un.SHIFT, 0.5), ("new, miss <= 0.4", un.SHIFT, 0.4), ("new, miss <= 0.3", un.SHIFT, 0.3)):
            count, best = {}, None
            for key, od in ods.items():
                light = sum(k is None for ks in od.values() for k in ks)
                n, fit = forces(od, False, shift, goal)
                w = "no fit" if n is None else f"{n} + {light}"
                count[w] = count.get(w, 0) + 1
                score = (99 if n is None else n + light, n or 0)
                if best is None or score < best[0]:
                    best = score, key, fit
            rec[tag] = {"chosen + light: number of sets": dict(sorted(count.items())), "best": best}
        print(m, json.dumps(rec), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")
    assert rt.K[0] == 2


if __name__ == "__main__":
    main(*sys.argv[1:])
