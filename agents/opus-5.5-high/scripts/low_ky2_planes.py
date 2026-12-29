# ruff: noqa: E501
r"""Twisted sector (right charges h) of every quark and lepton of M41 and M42, and of the two terms that make two families heavy  (integration 56, R10549)

Reads the stored terms of low_ky2_masses.json; nothing is searched.  Seconds.
Run: python low_ky2_planes.py OUT.json
"""
import json
import sys
from pathlib import Path

import numpy as np
from sixth_lattices_tests import model

DATA = Path(__file__).resolve().parents[1] / "data"


def sector(M, i):
    return np.round(M.h[i], 3).tolist()


if __name__ == "__main__":
    hits, rows, out = json.loads((DATA / "low_ky2_hits.json").read_text()), json.loads((DATA / "low_ky2_masses.json").read_text()), []
    for d, name in zip(hits, ("M41", "M42"), strict=True):
        M = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])})
        heavy = next(r for r in rows if r["V"] == d["V"] and "neutrino masses (eV)" in r["numbers"])["two heaviest families"]
        out.append({"name": name, "V": d["V"], "H_u": len(M.at["Hu-"]),
                    "sectors": {n: {int(i): sector(M, i) for i in M.at[n]} for n in ("Q+", "u", "Q-", "d", "L-", "e", "Hu-", "L+")},
                    "terms": {n: [{"fields": t[0], "values": t[1], "sectors": [sector(M, i) for i in t[0]]} for t in v["terms"]] for n, v in heavy.items()}})
        print(name, out[-1]["terms"])
    Path(sys.argv[1]).write_text(json.dumps(out, separators=(",", ":")) + "\n")
