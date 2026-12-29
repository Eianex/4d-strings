# ruff: noqa: E501
"""Neutrino masses and quark mixing by classes in M14 (task m14-vacuum).

1. The assignments of R8261 (classes 61 and 69, which pairs weigh through K given by hand): entries of L L H_u H_u that the classes allow for the light leptons of each assignment, any power of the vevs.
2. Every R character of the list (CLASSES.pkl) with W giving mass to every pair it can: ranks of the up, down, lepton and neutrino matrices, light Q in one class, N left over (patterns() of the task
   m1-joint, scripts/m1_joint_classes.py of the branch m1-joint, given as a path).
Run: python FILE LABELS.pkl CLASSES.pkl JOINT.json M1_JOINT_CLASSES.py OUT.json
"""

import importlib.util
import json
import pickle
import sys
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count


def main(labels, classes, joint, other, out):
    ct = Count(Model(labels))
    m = ct.m
    with open(classes, "rb") as h:
        recs = pickle.load(h)
    res, rng = {"assignments": [], "characters": []}, np.random.default_rng(1)
    for g in json.load(open(joint)).get(m.d["key"], {"good": []})["good"]:
        b = m.lattice(ct.neu[recs[g["class"]]["on"]])
        red = lambda v, b=b: reduce(b, v)  # noqa: E731
        lep = [np.array(x) for x, n in g["light"]["L"] for _ in range(n)]
        p = np.array([[red(a + c + 2 * np.array(g["H_u"])) == red(m.t) for c in lep] for a in lep], int)
        s = p * rng.normal(size=p.shape)
        res["assignments"].append({"class": g["class"], "pairs from K": g["pairs from K"], "neutrino pattern": p.tolist(), "neutrino rank": int(np.linalg.matrix_rank(s + s.T)), "classes of light Q": len(g["light"]["Q"]), **{k: g[k] for k in ("QQQL", "uude", "udd", "QdL")}})
        print(res["assignments"][-1], flush=True)
    spec = importlib.util.spec_from_file_location("m1_joint_classes", other)
    mj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mj)
    for i, r in enumerate(recs):
        for x in mj.patterns(ct, r["on"]):
            res["characters"].append({"class": i, "fields": len(r["on"]), **{k: x[k] for k in ("mu", "ranks (u, d, e)", "neutrino rank", "seesaw rank", "N without partner", "classes of the three light Q")}})
    c = Counter((x["mu"], *x["ranks (u, d, e)"], x["seesaw rank"], x["classes of the three light Q"]) for x in res["characters"])
    res["table (mu, ranks u d e, seesaw rank, classes of light Q): characters"] = [[*k, n] for k, n in sorted(c.items(), key=lambda z: -sum(z[0][1:5]))]
    for z in res["table (mu, ranks u d e, seesaw rank, classes of light Q): characters"][:25]:
        print(z)
    with open(out, "w") as f:
        json.dump(res, f)


if __name__ == "__main__":
    main(*sys.argv[1:])
