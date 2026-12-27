# ruff: noqa: E501
"""Targeted test of task t3-proton (kept here, not in tests/, by the rules of the delegated work).  Run: python FILE   (about one minute)."""

import json
from collections import Counter

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_proton_rules import families, pairs, rules, study
from t3_proton_s1 import Low, bound
from t3_small_forces import forces
from t3_vacuum_physics import Physics

M = Model(km.DATA / "t3_vacuum_table.json.gz")
S1 = sorted(map(int, json.loads((km.DATA / "t3_small_vacua.json").read_text())["S1"]["point"]))


def test_s1():
    """udd in the class of W at S1 (two routines agree), and one extra d pair carries Q d L and u d d without any vev, each by two routines (asserted in Low.vevs)."""
    study(M, S1, Physics(M))
    v = km.table_model(M, S1)
    f, p = families(v), pairs(v)
    assert [sum(f[k].values()) for k in "QudeL"] == [3] * 5
    assert any(r["ops"]["udd"]["W"] == 2 and r["ops"]["QdL"]["W"] == 10 for r in rules(v, True)) and p["6: QLd, udd"] == 1
    lo = Low(M, S1)
    e = {k: Counter({v.cl([-a for a in c]): 1 for c in v.light["db"]}) for k in ("d",)}
    ql = lo.table("QdL", "QdL", {"Q": f["Q"], "d": e["d"], "L": f["L"]})
    ud = lo.table("udd", "udd", {"u": f["u"], "d": e["d"]})
    assert min(ql.values()) == 0 and min(ud.values()) == 0


def test_bound():
    """One scalar exchange, 3 TeV: lambda' lambda'' < 2.4e-24; the extra d with product 0.2 must weigh more than 8e14 GeV; the forces allow it with two scales."""
    assert abs(bound(3e3) / 2.42e-24 - 1) < 0.01 and 8e14 < (0.2 / bound(1.0)) ** 0.5 < 9e14
    assert forces([(10**13.2, {"f": 4, "n": 4, "t": 4}), (1e15, {"d": 2})])[0] < 0.15


def test_index():
    """Matter parity by a gauge symmetry of order 2 (families all odd): none of the 112 characters leaves D = 0; six orbits forbid u d d alone with D = 0."""
    g = json.loads((km.DATA / "t3_proton_gauge.json").read_text())["2"]
    par = [c for c in g["classes"] if c["forbidden for the families"] == ["udd", "QdL", "LLe"]]
    one = [c for c in g["classes"] if c["forbidden for the families"] == ["udd"] and c["largest with D = 0"]]
    assert par and all(c["largest with D = 0"] is None for c in par) and one


def test_sets():
    """A sample of the 224 sets: W = 0, all pairs in K, no u d d of the families in W, no path through an extra d."""
    d = json.loads((km.DATA / "t3_proton_sets.json").read_text())["sets"]
    assert len(d) == 224 and sum(not r["blocked"] for r in d) == 125
    for i in np.random.default_rng(1).choice(224, 12, replace=False):
        r = d[i]
        v = km.table_model(M, r["S"])
        assert not M.generates_w(r["S"])[0] and families(v) and not sum(pairs(v).values())
        assert any(x["ops"]["udd"]["W"] == 0 and x["up"][0] for x in rules(v, True))


if __name__ == "__main__":
    for t in (test_bound, test_index, test_s1, test_sets):
        t()
        print(t.__name__, "ok", flush=True)
