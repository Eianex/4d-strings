# ruff: noqa: E501
"""Label file (selection rules) of a model of wide20.json, of another list in the same format or of a given torsion: a thin wrapper of allorders_labels.py (task m13).
Run: python FILE KEY[:ORDER:TORSION] OUT.pkl [LIST.json]"""

import json
import sys

import allorders_labels as a

base, MORE = a.model, []


def model(key):
    if key.count(":") == 2:
        n, o, t = key.split(":")
        return base(n) | {"order": int(o), "torsion": int(t)}
    for p in [a.DATA / "wide20.json", *MORE]:
        for x in json.loads(open(p, encoding="utf8").read())["models"]:
            if x["key"] == key:
                return x | {"case": str(x["case"])}
    return base(key)


if __name__ == "__main__":
    a.model = model
    MORE += sys.argv[3:4]
    a.main(sys.argv[1], sys.argv[2])
