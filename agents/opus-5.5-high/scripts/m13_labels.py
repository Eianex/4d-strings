# ruff: noqa: E501
"""Label file (selection rules) of a model of wide20.json, a thin wrapper of allorders_labels.py (task m13).  Run: python FILE KEY OUT.pkl"""

import json
import sys

import allorders_labels as a

base = a.model


def model(key):
    for x in json.loads((a.DATA / "wide20.json").read_text(encoding="utf8"))["models"]:
        if x["key"] == key:
            return x | {"case": str(x["case"])}
    return base(key)


if __name__ == "__main__":
    a.model = model
    a.main(sys.argv[1], sys.argv[2])
