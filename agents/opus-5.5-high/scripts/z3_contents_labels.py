# ruff: noqa: E501
"""Label files (selection rules) of the contents of the list of 78, which only have a number: other_torsions.py writes the definitions, allorders_labels.py the labels (task z3-contents).
Run: python FILE OUTDIR NUMBER ..."""

import json
import sys
import tempfile
from pathlib import Path

import allorders_labels as al
import other_torsions as ot


def labels(keys, out):
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / "all.json"
        ot.defs(str(al.DATA / "wide2.json"), str(p))
        x = json.loads(p.read_text(encoding="utf8"))

    def defs(m, d):
        q = Path(d) / "defs.json"
        q.write_text(json.dumps({"cases": x["cases"], "models": [m] * 21}), encoding="utf8")
        return str(q)

    old, al.defs = (al.model, al.defs), defs
    al.model = lambda k: next(m for m in x["models"] if m["key"] == k)
    try:
        for k in keys:
            al.main(k, f"{out}/{k}.pkl")
    finally:
        al.model, al.defs = old


if __name__ == "__main__":
    labels(sys.argv[2:], sys.argv[1])
