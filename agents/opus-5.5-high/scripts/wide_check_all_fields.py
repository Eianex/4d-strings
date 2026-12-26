# ruff: noqa: E501
r"""wide-check-all, step 1: the field list of a published content by the AUTHOR'S engine (a2cubed_check_engine.py), as data for the comparison.

Most contents of a2cubed_wide.json and wide2.json have no published field list. This file only runs the author's program at the published order and torsion
and writes one line per massless left-handed state, in the format of a2cubed_*_fields.json, and the published exact point as charges.
Run: python FILE WIDE.json|WIDE2.json KEY OUT.json      (a2cubed_check_* on PYTHONPATH)
"""

import json
import sys
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import numpy as np
from a2cubed_check_engine import Model, a2cubed_right
from a2cubed_check_left import Left, memory


def entry(path, key):
    d = json.loads(Path(path).read_text(encoding="utf8"))
    m = next(x for x in d["models"] if x["key"] == key)
    if "cases" in d:
        return d["cases"][str(m["case"])], m, m["engine (order of planes, torsion)"], m["D-flat (F3)"].get("exact point")
    cases = json.loads(Path(sys.argv[4]).read_text(encoding="utf8"))["cases"] if len(sys.argv) > 4 else None
    return cases[str(m["case"])], m, [m["order"], m["torsion"]], m["exact flat set"]


def main(path, key, out, *_):
    c, m, (order, torsion), point = entry(path, key)
    lat = Left(c["blocks"], c["code"], c["perm"], c["sign"])
    R = cm.glue_vectors(lat)
    h, s = (np.array(m[k], float) / 432 for k in ("432 h", "432 s"))
    sp = cm.Spectrum(Model(lat, a2cubed_right(), R if order == 0 else R[[1, 0, 2]], h, s, torsion))
    assert sp.susy == 1
    gau, fields = Counter({q: n for q, n in sp.gauge.items()}), []
    for g, qs in sp.sector_of.items():
        for q, n in qs.items():
            if g == (0, 0):  # gauginos
                k = min(n, gau[q])
                gau[q] -= k
                n -= k
            fields += [{"n": list(g), "charge": list(q)}] * n
    assert not any(gau.values()) and len(fields) == sum(sp.chiral.values())
    keys = list(sp.chiral)
    vevs = [{"charge": list(keys[int(i)]), "|v|^2": v} for i, v in (point or {}).items()]
    Path(out).write_text(json.dumps({"key": key, "engine (order of planes, torsion)": [order, torsion], "fields": fields, "point": {"source": "published exact point (F3)", "vevs": vevs}}) + "\n", encoding="utf8", newline="\n")
    print(key, len(fields), "states", len(vevs), "vevs", f"{memory():.0f} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
