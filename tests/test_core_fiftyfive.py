"""core-55 (R900-R907): vacua of P50a and P50b. Fast (< 20 s): low-degree catalogues live, one
cancellation vacuum solved live (fixed seed), the stored vacuum V_a re-checked to degree 6, the
stored search summaries (scripts/core55_search.py, scripts/core55_vacua.py) for the rest."""

import json
import math
from functools import cache
from pathlib import Path

import numpy as np

from strings4d import core_fiftyfive as m
from strings4d import core_fiftyone as c51

DATA = json.loads((Path(__file__).parent / "data" / "core55.json").read_text())


@cache
def _cat(name, dmax, rules="H"):
    return m.catalogue(m.ctx(name), dmax, rules=rules, use_cache=False)


def test_r900_fields_and_r_census():
    a = m.field_summary(m.ctx("P50a"))
    assert a["su5"] == {"5": 13, "5b": 10, "24": 2, "1": 63, "10b": 4, "10": 1}
    assert a["n_singlets"] == 53 and a["S0"] == [4] and a["hidden"] == [("1x1x2", 4)]
    # singlets in theta, theta^2, theta^3, theta^4 (no untwisted singlet, unlike P47)
    assert {s for (s, _), _ in a["singlets_by_sector_R2"]} == {"T1", "T2", "T3", "T4"}
    cat6 = _cat("P50a", 6)
    cat = {**cat6, "terms": [x for x in cat6["terms"] if len(x[0]) <= 5]}
    s = m.catalogue_summary(cat)
    assert s["by_degree"] == {3: 10, 4: 18, 5: 170} and s["min_degree"] == 3
    assert (4, 18, 83) in s["lowest"]                   # S0 theta theta^4: a cubic with S0
    c = m.r2_census(cat)
    assert c["r2"] == {(3, "1"): 10, (4, "1"): 18, (5, "0"): 44, (5, "1"): 116, (5, "2"): 10}
    assert c["theta"][(3, 2)] == 10                     # two theta singlets, not three
    rs = m.r_symmetry_by_degree(cat6)
    assert rs[5] < 1e-9 and rs[6] > 0.4     # an R-charge exists through degree 5, not 6
    # strict discrete R rule: plane-2 sum is 1 on every term (as P47)
    cr = m.r2_census(_cat("P50a", 5, "R"))
    assert set(k[1] for k in cr["r2"]) == {"1"}
    b = m.r2_census(_cat("P50b", 5))
    assert b["r2"] == {(3, "1"): 4, (5, "1"): 32, (5, "2"): 2}


def test_r901_minimal_vacuum():
    for name, shape, rank in (("P50a", (13, 10), 7), ("P50b", (20, 17), 13)):
        cx = m.ctx(name)
        po = m.pair_orders(cx, [f.idx for f in cx.vf["S0"]], dmax=4, pmax=2)
        assert po["D"]["shape"] == shape and po["D"]["ranks"] == {3: rank}
        assert po["Q"]["ranks"] == {}                     # 10 + 10b massless
        assert m.d_flat(cx, (next(i for i, (f, _) in enumerate(cx.var) if f == 4),))[
            "n"] == [12.0]


def test_r902_vacuum_Va_all_pairs_massive():
    cx = m.ctx("P50a")
    va = DATA["Va"]
    assert len(va["fields"]) == 23 and len(va["matched"]) == 11
    assert m.term_by_term_flat(_cat("P50a", 6), va["support"])["flat"]
    assert m.d_flat(cx, tuple(va["support"]))["feasible"]
    po = m.pair_orders(cx, va["fields"], dmax=4, pmax=1)
    assert po["D"]["ranks"][6] == 10 and po["L"]["ranks"][6] == 10
    assert po["Q"]["ranks"] == {8: 1}
    # selection rules do not tell D from L nor Q from U, E (R905)
    assert m.blind(po, ("D", "L")) and m.blind(po, ("Q", "U", "E"))
    assert c51.hall_surplus(po["L"]["order"] >= 0) == (10, 0)


def test_r903_r904_cancellation_vacuum_and_phi_sector():
    cat = _cat("P50a", 6)
    sup = tuple(DATA["test_vacuum"]["support"])
    assert not c51.r_symmetry(sup, cat, 6)["exists"]
    W = m.superpotential(sup, cat, seed=0, pmax=0)
    runs = m.solve(W, eps_fi=0.2, seed=0, tries=2)
    v = next(r for r in runs if r["converged"])
    assert v["resid"] < 1e-12 and v["max_abs_s"] < 0.8
    assert m.term_values(v, W).max() > 1e-2               # terms cancel, not term by term
    W3 = m.superpotential(sup, cat, seed=0, pmax=3)
    ps = m.phi_sector(m.f_structures(v["s"], W3), nstart=60)
    assert len(ps["symmetric"]) == 2 and ps["split"]
    full = [m.solve_from(W3, v["s"], p["A"], p["B"]) for p in ps["symmetric"]]
    assert all(f["converged"] for f in full)
    assert all(f["m8"] > 1e-3 for f in full)               # the adjoint is massive
    split = [m.solve_from(W3, v["s"], p["A"], p["B"]) for p in ps["split"]]
    ok = [f for f in split if f["converged"]]
    assert ok and min(max(abs(f["A"]), abs(f["B"])) for f in ok) > 0.2


def test_r903_stored_searches():
    a, b = DATA["search_P50a"], DATA["search_P50b"]
    assert a["stats"]["converged"] == 11 and b["stats"]["converged"] == 5
    va, vb = DATA["vacua_P50a"], DATA["vacua_P50b"]
    assert va["symmetric"]["n"] == 21 and va["split"]["n"] == 17
    assert va["split"]["MX_GeV"][0] > 3e17 and va["split"]["max_phi"][0] > 0.6
    assert va["symmetric"]["m8_GeV"][0] > 1e15
    assert va["split"]["light_5pairs"] == [[3, 17]] and va["split"]["light_10pairs"] == [[1, 17]]
    assert vb["split"]["m8_GeV"][0] > 1e14 and vb["split"]["max_phi"][0] > 0.6


def test_r906_unification():
    r = m.adjoint_for_mx(2.3e17)
    assert 2e13 < r["m8"] < 5e13 and 2e13 < r["m3"] < 5e13
    r = m.adjoint_for_mx(5e17)
    assert r["m8"] < 1e13
    assert m.unify_susy(1e3)["M_X"] is None                # massless adjoint: no unification
    assert abs(m.unify_susy(3.5e13)["alpha_s"] - 0.118) < 1e-3
    assert abs(m.unify_susy(1e17)["alpha_s"] - 0.1102) < 1e-3
    f = m.nonsusy_fit([("G", 1, 1e3), ("T", 1, 1e3)])
    assert 0.07 < f["dev"] < 0.09
    assert math.isfinite(m.nonsusy_fit([])["dev"]) and m.nonsusy_fit([])["dev"] > 0.5
    assert np.isfinite(r["alpha_X_inv"])
