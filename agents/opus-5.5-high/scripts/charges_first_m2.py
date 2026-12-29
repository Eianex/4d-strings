# ruff: noqa: E501
"""Class tests of m1_joint_classes.patterns for sets of vevs whose Higgs pair is light by a tuned mass and not by its class (task charges-first).

The light pair H_u, H_d is named by hand: both are taken out of the pairing before the light classes are counted.  Same output: rank of L H_u L H_u by classes with
the leptons that have an unpaired N struck out, classes of the three light Q, ranks of the three Yukawa matrices.
Run: python FILE LABELS.pkl PARTS.json OUT.json H_u=5.0,H_d=63.0    (m1_joint_classes.py of the branch m1-joint must be importable)
"""

import json
import sys

import m1_joint_classes as mj
from generic_count_lib import Model, reduce
from generic_count_sets import Count


def main(labels, parts, out, pair):
    ct = Count(Model(labels))
    pair = dict(x.split("=") for x in pair.split(","))
    where = {k: next(j for j, n in enumerate(ct.m.c.name) if n == v and ct.m.type[j] == ("H" if k == "H_u" else "L")) for k, v in pair.items()}
    name = {n: i for i, n in enumerate(ct.m.c.name[j] for j in ct.neu)}
    old, res = ct.massless, []
    for p in json.load(open(parts))["parts"]:
        def massless(b):
            lost, light = old(b)
            if not light["H"]:
                h, d = (tuple(reduce(b, ct.m.x[where[k]])) for k in ("H_u", "H_d"))
                light = dict(light)
                light["H"], light["L"] = {h: 1}, dict(light["L"])
                light["L"][d] = light["L"].get(d, 0) + 1
            return lost, light
        ct.massless = massless
        r = mj.patterns(ct, [name[n] for n in p["names"]])
        res.append({**p, "higgs": r})
        for x in r:
            print(p["key"], len(p["names"]), x["mu"], x["ranks (u, d, e)"], "neutrinos", x["neutrino rank"], "seesaw", x["seesaw rank"], "N left", x["N without partner"], "classes of Q", x["classes of the three light Q"], flush=True)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
