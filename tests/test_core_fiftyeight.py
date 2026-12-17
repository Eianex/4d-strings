"""core-58 (R930-R936): literature selection rules for Z6-II and the R-symmetry census.

Fast (< 20 s): recomputes the P50b catalogues to degree 6, the NRRV sign identity on P50b and
P50a to degree 3, and checks the stored degree-7 census and searches (tests/data/core58.json,
built by scripts/core58_census.py, core58_search.py and core58_summary.py).
"""

import json
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

from strings4d import core_fiftyeight as m
from strings4d import core_fiftyfive as c55
from strings4d import core_fortyeight as c48

DATA = json.loads((Path(__file__).parent / "data" / "core58.json").read_text())


@cache
def cat(name, dmax, rules):
    return m.catalogue(name, dmax, 3, rules)


def test_r930_old_h_rule_too_weak_r_rule_too_strict():
    cx = c55.ctx("P50b")
    rc = m.charges("P50b")
    sets = {r: {t for t, _ in cat("P50b", 6, r)["terms"]} for r in ("H", "R", "lit")}
    # every old-H term the literature rules drop violates a corrected R law (twist invariance)
    dropped = sets["H"] - sets["lit"]
    assert len(dropped) == 21
    for t in dropped:
        fs = [cx.byf[cx.var[i][0]] for i in t]
        assert not m.r_laws_ok(fs, rc)
        assert c48.h_ok(fs)                      # the old H rule let it through
    # the old strict rule R is contained in the literature set (it is too strict)
    assert sets["R"] <= sets["lit"]
    assert len(sets["lit"] - sets["R"]) > 250
    assert dict(Counter(len(t) for t in sets["lit"])) == {3: 4, 4: 28, 5: 68, 6: 232}


def test_r931_gamma_corrections_and_signs():
    # P47 has no plane-2 Wilson line: no plane-2 correction; P50a/b have one
    assert all(m.corrections(c55.ctx("P47").model, f)[1] % 3 == 0 for f in c55.ctx("P47").fs)
    cx = c55.ctx("P50a")
    assert any(m.corrections(cx.model, f)[1] % 3 for f in cx.fs)
    # NRRV identity: sum (Rc1 + 2 Rc2 - 3 Rc3) = 0 mod 6 on all gauge + space-group terms
    for name in ("P50a", "P50b"):
        good = m.identity_census(name, 4, (1, 1))
        assert set(good) == {True}
        for wrong in ((1, -1), (-1, 1), (0, 1)):
            assert m.identity_census(name, 4, wrong)[False] > 0
    rc = m.charges("P50a")
    f = cx.byf[82]                               # theta^4 singlet at plane-2 point j = 2
    assert f.R[1] == Fraction(1, 3) and rc[82][1] == Fraction(13, 3)


def test_r932_census():
    # recomputed: P50b exact R through degree 6 with the literature rules, broken with old H
    assert all(v < 1e-9 for v in m.r_symmetry(cat("P50b", 6, "lit")).values())
    assert m.r_symmetry(cat("P50b", 6, "H"))[6] > 0.1
    # stored degree-7 census
    c = DATA["census"]
    for r in ("lit", "lit5", "lit45"):
        assert all(c["P47"][r]["r_exact"].values())
        assert c["P50a"][r]["r_exact"] == {"3": True, "4": True, "5": False, "6": False,
                                           "7": False}
        assert c["P50b"][r]["r_exact"] == {"3": True, "4": True, "5": True, "6": True,
                                           "7": False}
    assert c["P47"]["lit"]["by_degree"] == {"4": 54, "5": 54, "6": 1530, "7": 702}
    assert c["P50a"]["H"]["r_exact"]["6"] is False and all(c["P50a"]["R"]["r_exact"].values())


def test_r933_core55_vacua_do_not_survive():
    o = DATA["old_supports"]
    for k in ("P50a_H_d6", "P50a_H_d7", "P50b_H_d6", "P50b_H_d7"):
        assert set(o[k]) == {"P"}
    assert o["P50a_lit_d6"] == "rrccrrcrcrr" and o["P50b_lit_d6"] == "rrrrr"
    assert "P" not in o["P50a_lit_d7"] + o["P50b_lit_d7"]


def test_r934_searches_with_literature_rules():
    s = DATA["searches"]
    for k in ("search_P50a_d5", "search_P50a_d6", "search_P50a_d7"):
        assert s[k]["stats"].get("pass", 0) == 0 and not s[k]["converged"]
    (v,) = s["search_P50b_d7"]["converged"]
    assert v["resid"] < 1e-12 and v["max_s"] > 1.3


def test_r935_va_and_minimal_vacuum():
    va = DATA["Va_lit_d7"]
    assert not va["flat"] and min(int(d) for d in va["linear_by_degree"]) == 3
    mv = DATA["minimal_vacuum_lit"]
    assert mv["P50a"]["D"] == [[13, 10], {"3": 7}] and mv["P50a"]["Q"][1] == {}
    assert mv["P50b"]["D"] == [[20, 17], {"3": 13}] and mv["P50b"]["Q"][1] == {}
    cx = c55.ctx("P50a")
    s0 = [i for i, (f, _) in enumerate(cx.var) if f == 4]
    assert c55.term_by_term_flat(cat("P50a", 5, "lit"), s0)["flat"]
