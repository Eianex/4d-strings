# ruff: noqa: E501
"""Charge-by-charge difference between the independent spectra and the author's index, all 78 models.

The author's code is used here only to print what is being compared. An index counts q minus -q, so the
independent spectrum is reduced to that before the comparison.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE DEFINITIONS.json a2cubed_check.jsonl
(a2cubed_index.py and a2cubed_lattices.py of branch local-a2cubed must be importable)
"""

import json
import sys
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np


def signed(charges):
    out = Counter()
    for q, n in charges:
        out[q] += n
        out[tuple(-x for x in q)] -= n
    return {q: round(n) for q, n in out.items() if abs(n) > 0.5}


def main(path, table):
    d = json.load(open(path, encoding="utf8"))
    rows = next(v for v in d.values() if isinstance(v, list) and len(v) > 20)
    for item, r in zip(map(json.loads, open(table, encoding="utf8")), rows, strict=True):
        c = d["cases"][str(r["case"])]
        lat = al.Lat(c["blocks"], c["code"], c["perm"], c["sign"])
        h, s = (np.array(r[k]) / 432 for k in ("432 h", "432 s"))
        q, n = ai.Index(lat, h, s, r["kappa"]).net()
        his = signed(zip(map(tuple, np.round(432 * q).astype(int).tolist()), n, strict=True))
        res = []
        for m in item["models"]:
            for *_, mod, _fr in cm.models(path, item["row"], (m["order"],), (m["torsion"],), (0,)):
                mine = signed(cm.Spectrum(mod).chiral.items())
                diff = [
                    sum(abs(mine.get(k, 0) - x * his.get(k, 0)) for k in {*mine, *his})
                    for x in (1, -1)
                ]
                res.append((m["order"], m["torsion"], min(diff)))
        print(item["row"], "(order, torsion, difference)", res, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
