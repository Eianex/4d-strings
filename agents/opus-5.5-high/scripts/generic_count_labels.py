# ruff: noqa: E501
"""Label files (selection rules) for a given torsion: python FILE KEY:ORDER:TORSION OUT.pkl, a thin wrapper of allorders_labels.py (task generic-count)."""

import sys

import allorders_labels as a

base = a.model


def model(key):
    n, o, t = key.split(":")
    return base(n) | {"order": int(o), "torsion": int(t)}


if __name__ == "__main__":
    a.model = model
    a.main(sys.argv[1], sys.argv[2])
