# ruff: noqa: E501
"""Label file (selection rules) of a content given by a definitions file {cases, models} of other_torsions.py: allorders_labels.py with its own cases (task relations-3).
`define` writes the definition of one content alone, to keep it in data/.
Run: python FILE define DEFS.json KEY OUT.json
     python FILE labels ONE.json OUT.pkl"""

import json
import sys
from pathlib import Path

import allorders_labels as a


def define(defs, key, out):
    d = json.load(open(defs))
    m = next(x for x in d["models"] if x["key"] == key)
    c = str(m["case"])
    Path(out).write_text(json.dumps({"cases": {c: d["cases"][c]}, "models": [m]}), encoding="utf8")


def labels(one, out):
    x = json.load(open(one))

    def defs(m, d):
        p = Path(d) / "defs.json"
        p.write_text(json.dumps({"cases": x["cases"], "models": [m] * 21}), encoding="utf8")
        return str(p)

    a.model, a.defs = lambda _: x["models"][0], defs
    a.main(x["models"][0]["key"], out)


if __name__ == "__main__":
    {"define": define, "labels": labels}[sys.argv[1]](*sys.argv[2:])
