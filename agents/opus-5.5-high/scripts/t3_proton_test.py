# ruff: noqa: E501
"""Targeted test of task t3-proton (kept here, not in tests/, by the rules of the delegated work).  Run: python FILE   (about one minute)."""

import json
from collections import Counter

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_proton_cubic import Cubic
from t3_proton_light import D2, D3, DB, LD, U1, U3, E, Q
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


def H3(c):
    return [c.head[i] for i in c.states(D3)]


def test_cubic():
    """992 cubic terms, all of modulus one; signs agree with the hidden gauge invariance and with colour; the three couplings of the extra d of S1 are not zero."""
    c = Cubic(M)
    co, n = c.coefficients()
    s = c.signs()
    assert len(c.terms) == len(co) == len(s) == 992 and n == 207 and all(abs(abs(x) - 1) < 1e-9 for x, _ in co.values()) and c.control >= 35
    h = {k: {tuple(c.head[x[i]] for x, i in zip(map(c.states, w), t, strict=True)) for t in np.argwhere(c.tensor(s, *w))} for k, w in {"QdL": (Q, D3, LD), "udd": (U1, D2, D3), "ueD": (U3, E, DB)}.items()}
    assert {d for _, d, _ in h["QdL"]} == {226, 267, 379} and (55, 226, 393) in h["udd"] and (55, 263, 408) in h["ueD"]
    # F conditions of 107 and 129 at S1, and masses of the d 220, 226 with the D 11, 33: same 2 x 2 matrix up to signs of the fields, so equal sign of the two determinants (products of four)
    x = lambda *y: s[tuple(sorted(y))]  # noqa: E731
    f = x(107, 250, 455) * x(107, 255, 463) * x(129, 250, 333) * x(129, 255, 396)
    top = dict(zip(c.states(D3), H3(c), strict=True))
    w = {(top[d], c.head[b], n): s[tuple(sorted((d, b, n)))] for d in top for b in c.states(DB) for n in (455, 463, 333, 396) if tuple(sorted((d, b, n))) in s}
    assert f == w[220, 11, 455] * w[220, 33, 463] * w[226, 11, 333] * w[226, 33, 396]


def test_family():
    """S1 to S4 with the exact cubic signs: full rank, all pairs in K, and no Q d L nor bottom Yukawa of the families with one vev (K first)."""
    d = json.loads((km.DATA / "t3_proton_light.json").read_text())
    for n in ("S1", "S2", "S3", "S4"):
        r = d[n]["points"][0]
        assert r["rank"] == r["need"] and r["in K"] and r["residual"] < 1e-11 and r["K first"]["couplings of the families"]["QdL"] < 1e-12 and r["K first"]["bottom: Q d with any massless L or Hd"] < 1e-12
    assert d["S1b"]["points"][0]["rank"] < d["S1b"]["points"][0]["need"]


if __name__ == "__main__":
    for t in (test_bound, test_index, test_s1, test_sets, test_cubic, test_family):
        t()
        print(t.__name__, "ok", flush=True)
