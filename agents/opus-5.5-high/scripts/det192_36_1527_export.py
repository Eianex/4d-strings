"""Definition of one model of index_audit.json in the format of det192_check_models.json (exact).

Only the lattice L', h, V, the roots of colour and weak and F are taken from local-index-audit;
the coordinates (14 | 8) are turned into the 24 of E6^4 and rationalised, then checked.
Also writes DIR/h<type>.npy (only that class) and DIR/row<type>_<class>.json for det192_tests_*.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;X python FILE X/index_audit.json DIR TYPE:CLASS ...
(X: files of local-index-audit d3d6a99b)
"""

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import index_audit_rank22 as r22
import numpy as np

FLIP = True
OUT = Path(__file__).resolve().parents[1] / "data/det192_36_1527_model.json"


def exact(x, den=432):
    z = np.round(np.asarray(x) * den).astype(int)
    assert np.abs(z / den - x).max() < 1e-5
    return [str(Fr(int(t), den)) for t in z]


def export(rec, d):
    t, c = rec["lattice"], rec["class"]
    h = np.array(rec["216 h"]) / 216
    x = r22.Lift(t)
    s, roots = x.spectrum(h)
    v = np.array(rec["216 V"]) / 216
    assert np.abs(v - h - x.al.sum(0) / 4).max() < 1e-9 and rec["case"] == x.case

    def back(z):
        return z @ x.basis
    f = np.array(rec["F (14 | 8)"]) * np.array([1.] * 14 + [2**.5] * 8)
    assert np.abs(back(x.big @ x.proj22) - x.big).max() < 1e-6
    out = {"model": f"{t}:{c}", "case": x.case, "h": exact(h), "exchanged roots": [
        exact(a) for a in x.al], "lattice": [exact(a) for a in x.big], "V": exact(v),
        "colour": [exact(back(roots[i])) for i in rec["colour"]],
        "weak": [exact(back(roots[i])) for i in rec["weak"]], "F": exact(back(f))}
    if FLIP:                       # the families come out conjugate: rename 3 <-> 3bar, Y -> -Y
        col, w = [[[Fr(z) for z in y] for y in out[k]] for k in ("colour", "weak")]
        f = [-Fr(a) + sum(z) for a, z in zip(out["F"], zip(*col, *w, strict=True), strict=True)]
        out["F"], out["colour"] = [str(z) for z in f], [out["colour"][i] for i in (1, 0, 3, 2)]
    a = np.zeros((c + 1, 24), np.int32)
    a[c] = rec["216 h"]
    np.save(Path(d) / f"h{t}.npy", a)
    row = {"type": t, "class": c, "levels": [2, 2], "ties": [1, 1], "group": rec["group"],
           "kY": 10 / 3, "colour": rec["colour"], "weak": rec["weak"], "F": (
               np.array(rec["F (14 | 8)"])).tolist()}
    (Path(d) / f"row{t}_{c}.json").write_text(json.dumps(row) + "\n")
    print(out["model"], "roots", len(roots), "fields", sum(n.sum() for _, n in s.values()))
    return out


if __name__ == "__main__":
    recs = json.loads(Path(sys.argv[1]).read_text())["three families at (2, 2, 10/3)"]
    got = []
    for name in sys.argv[3:]:
        t, c = map(int, name.split(":"))
        r = [z for z in recs if (z["lattice"], z["class"]) == (t, c)]
        print(name, "readings in the list", len(r))
        got += [export(z, sys.argv[2]) for z in r[:1]]
    OUT.write_text(json.dumps({"note": "definitions from local-index-audit d3d6a99b",
                               "models": got}, indent=0))
