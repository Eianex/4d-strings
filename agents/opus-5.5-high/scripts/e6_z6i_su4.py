"""The tachyon-free Z6-I models without supersymmetry of data/e6_z6i_class.json, one by one (task
z6i-su4): spectrum in the exact engine, stored for the later steps.

`build ROW`   states of the 12 sectors theta^a h^al (engine e6_no_susy.Split), massless and below:
              /tmp/z6i-su4/spec{ROW}.pkl. Row 3 is the type SU(4)_2 x SU(2)_2 x SU(3)_1.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE build ROW
"""

import json
import pickle
import sys
from pathlib import Path

import e6_no_susy as en
import e6_z6i_models as mo
import e6_z6i_scan as sc
import numpy as np

DATA = Path(__file__).parents[1] / "data"
TMP = Path("/tmp/z6i-su4")
KEY = "(-1)^F e(p.delta), three families without tachyon"


def row_of(i):
    return json.loads((DATA / "e6_z6i_class.json").read_text())[KEY][i]


def split_of(row):
    """(Split, inverse Gram of I, ambient basis of I, d)."""
    orb = mo.orbifold({**row, "p": 1, "216 delta": [0] * 24})
    base = np.array(orb.base.tolist(), float)[:, :24]
    gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
    d = 2 * (np.array(row["216 delta"]) / 216) @ sc.G24 @ base.T @ gi
    assert np.abs(d - np.round(d)).max() < 1e-6
    d = np.round(d).astype(int)
    return en.Split(orb, d, 1 - 2 * row["eps"]), gi, base, d


def build(i):
    row = row_of(i)
    split, gi, base, d = split_of(row)
    out = {"row": row, "gi": gi, "base": base, "d": d, "orb": split.orb, "states": {}, "below": {}}
    for a in range(6):
        for k in (0, 1):
            out["states"][a, k] = en.sector(split, a, k)
            out["below"][a, k] = en.sector(split, a, k, below=True)
            split.vecs.clear()
            s = out["states"][a, k]
            f = sum(n for (_, _, r), n in s.items() if r[0].denominator == 2)
            v = sum(n for (_, _, r), n in s.items() if abs(r[0]) == 1)
            print(a, k, "fermions", f, "vectors", v, "scalars", sum(s.values()) - f - v,
                  "below", sum(out["below"][a, k].values()), flush=True)
    split.orb._z.clear()
    with open(TMP / f"spec{i}.pkl", "wb") as fo:
        pickle.dump(out, fo)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(int(sys.argv[2]))
