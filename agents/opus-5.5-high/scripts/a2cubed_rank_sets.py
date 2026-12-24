"""Does the least number of chosen masses depend on the set of vevs? Many flat sets for each model
(a2cubed-rank).

Counts, over up to N random sets that pass test 4 with different mass orders: chosen copies, and
copies left light by the
selection rules, for both floors of the coloured masses. Run: python FILE DEFINITIONS.json
OUT.json N ROW:TORSION[:ORDER] ...
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np

CAP = 118  # MB


def main(defs, out, number, *models):
    res = []
    for m in models:
        row, tor, *o = map(int, m.split(":"))
        st = rt.Study(rf.load(defs, row, o[0] if o else 0, tor))
        st.up()
        seen = {}
        for seed in range(3):
            st.pick(np.random.default_rng(seed))
            st.mass_terms()
            assert cm.memory() < CAP, "memory cap"
            st.light_higgs(150, seed)
            for _, _, _, _, rk in st.found:
                od = st.orders(rk)
                seen.setdefault(str(sorted((rt.name(t), k) for t, k in od.items())), od)
        rng = np.random.default_rng(0)
        keys = sorted(seen)
        pick = [keys[i] for i in rng.permutation(len(keys))[: int(number)]]
        rec = {"model": m, "different mass orders": len(keys), "tried": len(pick)}
        for strict in (False, True) if pick else ():
            got = []
            for k in pick:
                od = seen[k]
                light = sum(v is None for ks in od.values() for v in ks)
                n = rt.forces(od, 99, strict, caps=())[0]
                got.append((99 if n is None else n, light, k))
            tag = "all colour >= 1e16" if strict else "d, u >= 1e16"
            rec[tag] = {
                "chosen + light: number of sets": {},
                "best": min(got, key=lambda g: (g[0] + g[1], g[0])),
            }
            for a, b, _ in sorted(got):
                key = "no fit" if a == 99 else f"{a} + {b}"
                d = rec[tag]["chosen + light: number of sets"]
                d[key] = d.get(key, 0) + 1
        res.append(rec)
        print(json.dumps(rec), round(cm.memory()), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
