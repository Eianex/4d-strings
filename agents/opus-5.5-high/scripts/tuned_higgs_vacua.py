# ruff: noqa: E501
r"""Task tuned-higgs: solved vacua of a2cubed-b8-walk (@ a21b0c50) as sets that tuned_higgs_terms.py reads (numbers of my field file). Only V < 1e-30 is kept.
Vevs below 1e-6 are dropped: they are zero within the precision or useless. Run: python FILE MY_FIELDS THEIR_FIELDS VACUA CHARACTERS THEIR_SETS OUT.json"""

import json
import sys

import a2cubed_51_check_rules as ru
import numpy as np
from a2cubed_37_model import D, Model


def main(mine, theirs, vacua, chars, filters, out):
    m, c = Model(mine), ru.Content(theirs)
    d = json.load(open(vacua, encoding="utf8"))
    chars = json.load(open(chars, encoding="utf8"))
    filters = json.load(open(filters, encoding="utf8"))["sets"]
    r6 = np.array([[int(z) * 6 // D for z in m.r[k, 1:]] for k in range(len(m.q))])
    tr = np.array(m.d["Tr q"], float) / D
    res = []
    for g, group in d.items():
        if not g.startswith("solved"):
            continue
        for name, s in group.items():
            ph = chars[s["index"]]["phases"] if s["source"] == "chars" else filters[s["index"]]["phases"]
            keys = [k for k in c.by["1"] if not ph[str(k)]]
            ids = sorted(c.neutral[k] for k in keys)
            v = np.array(s["v"])
            v2 = (v**2).sum(1)
            assert len(ids) == len(v2)
            comp, amb = [], 0
            for i in ids:
                hit = [k for k in m.by["1"] if (m.q[k] == 2 * c.q[i]).all() and (r6[k] == -c.r[i][-3:] + 3).all() and k not in comp]
                amb += len(hit) > 1
                comp.append(hit[0] if hit else -1)
            miss = comp.count(-1)
            err = float(np.abs(48 * np.pi**2 * v2 @ (m.q[comp] / D) + tr).max()) if not miss else None
            on = v2 > 1e-12
            print(name[:60], "V", s["V"], "fields", len(ids), "not matched", miss, "more than one match", amb, "D residual", err, "on", int(on.sum()))
            if s["V"] < 1e-30 and not miss and err < 1e-3:
                res.append({"class": "B8 " + name, "seed": s["seed"], "V": s["V"], "components": [int(k) for k, a in zip(comp, on, strict=True) if a], "48 pi^2 |v|^2": (48 * np.pi**2 * v2[on]).tolist()})
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"))
    print(len(res), "vacua kept")


if __name__ == "__main__":
    main(*sys.argv[1:])
