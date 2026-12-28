# ruff: noqa: E501
r"""Characters of order 3 with nu = 0 (relations7_index.py) and no unbroken hidden generator: do they keep the light spectrum, and is every F an equation? (task relations-7)

Then the vacuum is isolated for generic coefficients, so J, a function of the vevs without charge, is a number of the model.
judge: relations4_light.py (what is light when W pairs fields class by class);  count: relations4_count.py (F equations of any degree, hidden generators).
Run: python FILE DEFS CACHE SCRATCH OUT.json KEY,.. FOUND.jsonl ...
"""

import json
import sys
from collections import Counter

import numpy as np
from relations3_hidden import load
from relations3_order9 import Content
from relations4_count import count
from relations4_light import judge, left
from relations7_index import DIM, index, prepare


def dump(out, tab, res):
    json.dump({"note": __doc__, "nu of the sets that keep the light spectrum and may have nu = 0": [[*k, v] for k, v in sorted(tab.items())], "rows": res}, open(out, "w"), indent=0)


def main(defs, cache, tmp, out, keys, *found):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    res, ready, seen, tab = [], {}, {}, Counter()
    for f in found:
        for h in map(json.loads, open(f)):
            key = h["key"]
            if keys != "all" and key not in keys.split(","):
                continue
            c = Content(cs[key])
            for z in h.get("found", h.get("kept", [])):
                x = np.array(z["x"])
                if not z["mu from K"] or z.get("allowed") or z["D"] != "every charge broken" or (x % 3).any():
                    continue
                cl = (c.co[c.neu][:, c.free] @ x + 3 * c.s * c.co[c.neu][:, c.tors[0]]) % 9
                zero, tee = ([i for i, u in zip(c.neu, cl, strict=True) if u == w] for w in (0, 3))
                if (key, *zero) in seen:
                    continue
                v, p = judge(left(c, x), z.get("classes", z.get("classes Q u d L e Hu Hd")))
                p |= {k: n for k, n in z["from K"].items() if k[0] == "("}
                if v != "kept" or set(p) - set(DIM) or round(-14 - 2 * sum(DIM[a] * n for a, n in p.items())) % 3:
                    continue
                seen[key, *zero] = 1
                if key not in ready:
                    ready[key] = prepare(load(defs, key, tmp))
                ct = ready[key]
                o = index(ct, zero, tee)
                tab[key, json.dumps(p, sort_keys=True), "no D = 0" if o is None else str(o["nu"]) + (" H left" if o["dim H"] else "")] += 1
                if o is None or o["dim H"] or o["nu"]:
                    continue
                row = {"key": key, "light pairs": p, "x": x.tolist()} | o | count(ct, zero, tee)
                res.append(row)
                print({k: w for k, w in row.items() if k not in ("x", "first degree of each F")}, flush=True)
                dump(out, tab, res)
    dump(out, tab, res)
    for k, v in sorted(tab.items()):
        print(*k, v)


if __name__ == "__main__":
    main(*sys.argv[1:])
