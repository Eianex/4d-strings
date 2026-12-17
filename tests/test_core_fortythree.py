"""core-43 (R780-R784): spectra, anomalies, the R730 filter and the confined three-family search
on the sampled spectator Wilson-line models of core-41. Fast: everything from
tests/data/core43.json and tests/data/core41.json (regenerate with scripts/core43_spectra.py)."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F

import pytest
import sympy as sp

from strings4d import core_fortyone as c41
from strings4d import core_fortythree as c43

DATA = c43.load()
MODELS = {k: v for k, v in DATA["models"].items() if not k.startswith("control")}
NA = 13            # type-A spectra built (of 13)


def _raw(typ: str) -> dict:
    return next(m["raw"] for m in MODELS.values() if m["type"] == typ and "raw" in m)


def test_r780_all_52_models_built():
    """Every R764 sample model has a spectrum: 52 models, types as in R764."""
    types = Counter(m["type"] for m in MODELS.values())
    assert types == {"A": NA, "B": 24, "B'": 2, "C": 12, "C'": 1}


def test_r780_unique_anomaly_free_class_choice():
    """R780: on every model exactly one theta^2 / theta^3 chirality class choice cancels the
    anomalies (cubic non-abelian = 0, universal Green-Schwarz form, c = 1/12 so the gravitational
    anomaly matches the mixed ones); the theta-module relations hold to 1e-6."""
    for m in MODELS.values():
        assert len(m["anomaly_free_classes"]) == 1
        an = m["anomaly"]
        assert an["cubic_zero"] and an["gs_ok"]
        assert abs(an["gs_c"] - 1 / 12) < 1e-9 and an["gs_residual"] < 1e-9
        assert m["theta_relations"]["sigma_err"] < 1e-6
        assert m["theta_relations"]["cocycle_err"] < 1e-6


def test_r780_class_shift():
    """R780: the chirality classes are not those of the Gepner point (2, 5, 3) on the
    Wilson-line models: theta^2 moves by a common shift (L and R classes three apart)."""
    seen = Counter()
    for m in MODELS.values():
        l2, r2, l3 = m["anomaly_free_classes"][0]
        assert (r2 - l2) % 6 == 3
        seen[(m["type"], l2)] += 1
    assert any(l2 != 2 for (_, l2) in seen)


def test_snf_small_transforms():
    """The Smith decomposition used for the twisted modules: D = S A T, diagonal with the
    invariant factors of sympy, small transforms."""
    from sympy import ZZ
    from sympy.matrices.normalforms import smith_normal_form

    a = sp.Matrix([[2, 4, 4, 0], [-6, 6, 12, 3], [10, -4, -16, 5], [1, 0, 1, 6], [0, 3, 0, 3]])
    d, s, t = c43.snf(a)
    assert s * a * t == d
    assert abs(s.det()) == 1 and abs(t.det()) == 1
    ref = smith_normal_form(a, domain=ZZ)
    assert [abs(d[i, i]) for i in range(4)] == [abs(ref[i, i]) for i in range(4)]


def test_r781_r730_filter_on_the_52_algebras():
    """R781: R730 needs a hidden centre class with h_c = 1/12 or 1/24 (mod 1). Types B and B'
    (the only ones with su(3)_1 and su(2)_1 in different factors) have none; type A has them
    (it is the D4 + E8^2 algebra, R735); types C, C' have no level-1 colour."""
    out = Counter()
    for rec in c41.load()["g0_samples"].values():
        for row in rec["rows"]:
            f = c43.r730_filter(c43.g0_names(row["g0"]))
            out[(row["roots"], len(f["embeddings"]), f["pass"])] += 1
    assert out == {("D4 + E8^2", 2, True): 13, ("A2^3 + E6^2", 1, False): 26,
                   ("A2 + D4 + E6", 0, False): 13}
    b = c43.r730_filter([("sp(4)", F(1)), ("su(2)", F(2)), ("su(3)", F(1)), ("su(3)", F(2))])
    assert b["embeddings"][0]["h_mod1"] == ["0", "1/6", "1/4", "5/12", "1/2", "2/3", "3/4",
                                             "11/12"]


def test_r782_no_three_quark_doublets():
    """R782: under every level-1 su(3)_c x su(2)_L the type-B models have no (3, 2) at all and
    the type-B' models exactly one: no three families, whatever k_Y. Types C, C' have no
    level-1 colour (no embedding)."""
    for m in MODELS.values():
        if m["type"] in ("B", "B'"):
            assert len(m["sm"]) == 1
            s = m["sm"][0]
            want = (0, 0) if m["type"] == "B" else (1, 0)
            assert sorted((s["n_3_2"], s["n_3bar_2"]), reverse=True) == list(want)
        elif m["type"] in ("C", "C'"):
            assert m["sm"] == []


def test_r783_type_a():
    """R783: the type-A models share one spectrum (Tr Q_A = 1440 in the B-normalisation, 259
    untwisted states, the same irreps of the whole g0); colour in the separate su(3)_1 with
    su(2)_L one of the two su(2)_1 factors gives 8 and 1 net (3, 2); the confined search in the
    R730 window classes (k_min 4/3 or 3/2: 24 per embedding, x 2 readings) finds nothing below
    1.7."""
    a = [m for m in MODELS.values() if m["type"] == "A"]
    assert len(a) >= 5
    assert {round(m["anomaly"]["tr_qa"]) for m in a} == {1440}
    assert {m["sectors"]["untwisted"] for m in a} == {259}
    assert len({str(m["irreps_sorted_dims"]) for m in a}) == 1
    for m in a:
        assert sorted(abs(s["net_3_2"]) for s in m["sm"]) == [1, 8]
        assert all(c["window_only"] and c["glue_classes"] == 48 and c["floors"] == []
                   for c in m["confined"])


def test_r782_content_recomputed_from_stored_spectra():
    """R782 from the stored full spectra of one B and one B' model (peeled again here)."""
    sb = c43.sm_content(_raw("B"))
    assert len(sb) == 1 and sb[0]["n_3_2"] == sb[0]["n_3bar_2"] == 0
    assert sb[0]["colour_triplets"] > 0
    sbp = c43.sm_content(_raw("B'"))
    assert len(sbp) == 1 and abs(sbp[0]["net_3_2"]) == 1
    an = c43.anomaly_checks(_raw("B"))
    assert an["cubic_zero"] and an["gs_ok"]


@pytest.mark.parametrize("typ", ["B", "B'"])
def test_r782_confined_search_empty(typ):
    """R782: the exact confined three-family search (charges quantised modulo every hidden
    centre class, both readings) finds nothing up to k_Y = 6 on every model with a level-1
    colour and su(2)_L; checked again here on the stored spectra for the trivial glue class."""
    for m in MODELS.values():
        for c in m.get("confined", []):
            assert c["floors"] == []
            if m["type"] in ("B", "B'"):
                assert c["glue_classes"] == {"B": 24, "B'": 36}[m["type"]]
    raw = _raw(typ)
    s = c43.sm_content(raw)[0]
    weak = tuple(s["weak"])
    iw = c43.sp4_roles(raw, weak[0])["long"] if weak[1] == "sp4-long" else 0
    sets = c43.glue_sets(raw, s["colour"], weak)
    assert len(sets) == {"B": 12, "B'": 18}[typ]
    for sel, _ in sets[:1]:
        pt, chi = c43.confined_point_x(raw, (s["colour"], 0), (weak[0], iw), sel, True)
        assert c43.c38.confined_floor(pt, chi, 3, 1.7)["exact"] is None
