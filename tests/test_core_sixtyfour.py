"""core-64 (R990-R997): filter audit, honest k_Y, re-runs. Fast: reads tests/data/core64.json,
small linear programmes, one Spin(32)/Z2 spectrum (about 2 s)."""

import json
import re
from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_sixtyfour as m

D = m.load()


def test_catalogue_classes_and_ids():
    allowed = {m.EXPERIMENT, m.CONSISTENCY, m.ASSUMPTION, m.FRAMEWORK, "mixed"}
    assert {f["cls"] for f in m.FILTERS} <= allowed
    for f in m.FILTERS:
        assert f["ids"] and all(re.match(r"^R\d{3}(-R\d{3})?$", i) for i in f["ids"])
        assert f["honest"] and f["why"]
    c = m.filter_classes()
    assert c[m.ASSUMPTION] == 7 and c[m.EXPERIMENT] == 6 and c[m.FRAMEWORK] == 2
    names = {f["name"]: f["cls"] for f in m.FILTERS}
    assert names["k_Y window 1.26-1.7"] == m.ASSUMPTION
    assert names["6A frame at every fixed point"] == m.FRAMEWORK


def test_ky_sm_only_reproduces_r371_and_extras_open_the_window():
    sm = m.ky_interval({}, 0, grid=60)
    assert 1.2 < sm[0] < 1.26 < sm[1] < 1.3          # R371: about 1.26 with only the SM
    assert not (sm[0] <= 5 / 3 <= sm[1])
    adj = m.ky_interval(m.MENU_ADJ, 3, grid=60)
    assert adj[1] > 2.2                              # TeV-scale adjoint fermions reach k_Y > 2
    assert m.ky_fits(10 / 3, m.MENU_ADJ, {"octet": 3, "triplet": 5}, grid=60)
    assert not m.ky_fits(10 / 3, m.MENU_ADJ, {"octet": 1, "triplet": 1}, grid=60)


def test_ky_table_stored():
    t = D["ky_table"]
    assert t["SM only"][0] < 1.26 < t["SM only"][1]
    assert t["SM + octet and triplet Weyl (<= 3 each, >= 2 TeV)"][1] > 2.2
    assert t["SM + vector-like Q,U,D,L,E (<= 3 each, >= 2 TeV)"][1] > 3
    assert D["ky_minimal_adjoints"]["10/3"][0] == [3, 5]


def test_fractional_rule():
    assert not m._fractional("3,2,1/6") and not m._fractional("3b,1,1/3")
    assert not m._fractional("1,1,1") and m._fractional("1,1,1/2")
    assert m._fractional("3,1,1/6") and not m._fractional("3,1,-1/3")
    a = m.audit_net({"Q": 3, "u": 3, "d": 4, "L": 4, "e": 3, "(0,0),0,1/4": 2})
    assert a["excess"] == {"d": 1, "L": 1} and a["chiral_fractional"] == {"(0,0),0,1/4": 2}
    assert not a["clean"]


def test_census_verdicts():
    c = D["census"]
    v = Counter(r["verdict"] for r in c.values())
    assert v["assumption only: k_Y outside the old window"] == 0
    no3 = "experiment: no hypercharge gives three families (any k_Y)"
    assert v[no3] > 0.8 * len(c)
    finite = {k: r["floor"] for k, r in c.items() if r["floor"] not in (None, "cap")}
    assert all(F(x) >= F(5, 3) for x in finite.values())      # R720 floor still holds


def test_pfamily_counts():
    p = D["pfamily"]["abs_fam"]
    assert p["3"] == 53 and p["4"] == 939 and p["6"] == 84 and p["8"] == 258


@pytest.mark.parametrize("which", [0])
def test_near_miss_q_bound_three(which):
    from strings4d import core_fiftyseven as c57
    rec = json.load(open(m.ROOT / "tests/data/core57_energy.json"))["fam3"][which]
    assert m.q_bound(c57.model_of(rec)) == 3


def test_near_miss_flipped_stored():
    near = D["c57"]["near"]
    assert len(near) == 16
    for r in near.values():
        assert r["local_6a"] == 6
        for h in ("True", "False"):
            f = r[f"flipped_keep_hidden_{h}"]
            assert f["n"] >= 17
            for x in f["first"]:
                assert min(x["index"].values()) >= 3
                assert 25 <= x["n_chiral_fractional"] <= 39


def test_su5_breaking_flats():
    su5 = D["su5"]
    assert set(su5) == {"D4+E7+E8", "D4+E8^2", "A2+D4+E6+E8", "A2^2+D4+E6+E8", "A1+D4+E6+E8"}
    ks = {f["k_y"] for r in su5.values() for f in r["flats"].values() if f}
    assert ks == {"2197/987", "2911/1329", "8/3", "217/36"}
    for r in su5.values():
        for f in r["flats"].values():
            assert f["fractional"]["chiral_unpaired"] >= 40
            if f["k_y"] in ("2197/987", "2911/1329"):
                assert f["index"] == {"Q": 3, "u": 3, "d": 3, "L": 3, "e": 3}


def test_c57_sixa_any_hypercharge():
    sixa = D["c57"]["sixa"]
    assert len(sixa) == 30 and sum(r["class_size"] for r in sixa.values()) == 138
    c = Counter()
    for r in sixa.values():
        c[(r["floor"], r.get("attained"), r["capped"] > 0)] += r["class_size"]
    assert c[(None, None, False)] == 124
    assert c[("5/3", False, False)] == 6          # SU(5) infimum, two families
    assert c[(None, None, True)] == 8             # open (capped)
    for r in sixa.values():
        if r["floor"]:
            assert r["audit"]["index"] == {"Q": 2, "u": 2, "d": 2, "L": 2, "e": 2}
