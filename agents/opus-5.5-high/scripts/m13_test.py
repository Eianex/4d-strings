# ruff: noqa: E501
"""Targeted test of task m13, 15 seconds, only with files of the repository: the spectrum rules of C20-D627C772 are made again, the anomalies of the proton Z3 vanish mod 3, W has the five stored cubics on the
invariant fields, and the twelve stored certificates y (whole numbers) hold: y.q >= 0 on the support, y.trace > 0, so D = 0 is impossible there.  Run: python FILE"""

import json
import tempfile
from pathlib import Path

import allorders_labels as al
import m13_classes as mc
import m13_labels as ml
import m13_nogo as ng
import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count

DATA = Path(__file__).resolve().parents[1] / "data"


def main():
    al.model = ml.model
    with tempfile.TemporaryDirectory() as d:
        al.main("C20-D627C772", d + "/m.pkl")
        ct = Count(Model(d + "/m.pkl", 0))
    c = ct.m.c
    assert c.char["symmetry"] == "B+L-2Y" and c.char["net N"] == 3
    assert all(v[1] == 0 for v in mc.anomalies(ct.m).values())
    pos = [i for i, j in enumerate(ct.neu) if c.phase[j] == 0]
    nm = [c.name[j] for j in ct.neu]
    w = ng.cubics(ct, pos)
    z = json.loads((DATA / "m13_nogo.json").read_text())["classes"][0]
    assert sorted(sorted(nm[i] for i in t) for t in w) == sorted(map(sorted, z["cubics"])) and len(w) == 5
    sup = {tuple(sorted(nm[i] for i in s)) for s in ng.supports(pos, w)}
    assert sup == {tuple(sorted(x["on"])) for x in z["certificates"]} and len(sup) == 12
    t = np.rint(np.array(c.d["trace"], float)).astype(int).astype(object)
    for x in z["certificates"]:
        y = np.array(x["y"], dtype=object)
        assert all(int(c.q[ct.neu[nm.index(k)]].astype(object) @ y) >= 0 for k in x["on"]) and int(t @ y) > 0
    print("m13: Z3 without anomaly, 5 cubics, 12 supports, 12 whole-number certificates: all hold")


if __name__ == "__main__":
    main()
