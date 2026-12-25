# ruff: noqa: E501
"""Contents of a2cubed_wide.json again with a2cubed_engine.py (skeptic-3).

The list was filtered with a2cubed_check_engine.py, so that engine is not a separate check; a2cubed_engine.py shares with it
only the definition of the model. Prints the published and the rebuilt pairs, and the charges of the extra roots.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE a2cubed_wide.json KEY ...
"""

import json
import sys
from ast import literal_eval
from collections import Counter

import a2cubed_engine as en
import a2cubed_hit as hit
import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np


def main(path, *keys):
    d = json.load(open(path, encoding="utf8"))
    lats = list(al.cases().values())
    for key in keys:
        x = next(m for m in d["models"] if m["key"] == key)
        row = {"case": int(x["case"]), "delta": None, "h": np.array(x["432 h"]) / 432, "s": np.array(x["432 s"]) / 432,
               "frame": np.array(x["432 frame a, b, w, F"]) / 432}
        lat, h, s, fr = hit.rebuild(row, lats)
        kappa = x["kappa"]
        m = en.Model(lat, h, s)
        for ch in en.torsion(m, lat, h, s, kappa):
            res, spec, weyl, m = en.compare(lat, h, s, ch, closure=False, m=m)[0]
            if res["engine minus index, kappa = 0, 1, 2"][kappa] == 0:
                break
        else:
            print(key, "NO TORSION AGREES with its index")
            continue
        vec = Counter()
        for g, st in spec.items():
            for (c, r, _), k in st.items():
                if r[0] == 1 and not any(r[1:]):
                    vec[c] += k * (1 if en.PAIRED[g] == g else 2)
        left = Counter(weyl)
        left.subtract(vec)
        assert min(left.values()) >= 0
        comps = sum(left.values())
        left = {c: k for c, k in left.items() if k and any(c)}
        q, n = en.charges(m, list(left)), np.array(list(left.values()), float)
        tab = hit.pairs(hit.orient(hit.multiplets(lat, q, n, fr)))
        mine = {t: min(v) if hit.bar(t) != t else v[0] for t, v in tab.items()}
        mine = {t if str(t) in x["extra pairs (l1, l2, 2T, 6Y)"] else hit.bar(t): k for t, k in mine.items() if k and t != (0, 0, 0, 0)}
        higgs = next(t for t in mine if t[:3] == (0, 0, 1) and abs(t[3]) == 3)
        mine[higgs] -= 1
        pub = {literal_eval(t): k for t, k in x["extra pairs (l1, l2, 2T, 6Y)"].items()}
        same = {t: k for t, k in mine.items() if k} == pub
        root = ai.Index(lat, h, s).roots()
        a, b, w, f = fr
        y = f - (4 * a + 2 * b) / 3 - w
        lab = np.round(np.stack([2 * lat.ip(root, z) for z in (a, b, w)] + [6 * lat.ip(root, y)], 1)).astype(int)
        extra = Counter(tuple(t) for t in lab.tolist() if t[3])
        print(key, "case", x["case"], "N", res["N"], "| net", sorted(u - v for u, v in tab.values() if u != v), "| fractional", sum(map(hit.fractional, tab)),
              "| components", comps, "singlet part included | Green-Schwarz defect", f"{float(ai.gs(lat, q, n)):.0e}", "| pairs equal to the list:", same)
        print("   published", pub, "\n   mine     ", mine, "\n   roots", len(root), "with hypercharge", dict(extra), "MB", round(al.memory()), flush=True)
        if not same:
            print("   full table", tab)


if __name__ == "__main__":
    main(*sys.argv[1:])
