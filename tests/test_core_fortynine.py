"""core-49 (R840-R846): ranking of the 160 three-family level-2 SU(5) variants and gauge
unification with and without spacetime SUSY. Fast (< 20 s): live checks on P47 and one
other variant, the stored reports for the rest (scripts/core49_rank.py regenerates them)."""

import collections
import hashlib
import itertools
import json
from fractions import Fraction as Fr
from pathlib import Path

from strings4d import core_fortynine as c
from strings4d import core_fortyseven as c47

DATA = Path(__file__).parent / "data"
VS = c.load_variants()
REP = json.loads((DATA / "core49_reports.json").read_text())
UNI = json.loads((DATA / "core49_unification.json").read_text())


def _p47_index():
    for i, v in enumerate(VS):
        if (tuple(Fr(x) for x in v["V"]) == c47.V47 and tuple(Fr(x) for x in v["W5"]) == c47.W5_47
                and tuple(Fr(x) for x in v["W6"]) == c47.W6_47):
            return i
    raise AssertionError("P47 not in the variant list")


def _column_class(v):
    """Coarse equivalence invariant mod 1: coordinate permutations, sign flips per coordinate,
    spinor-lattice shifts of V, W5, W6, origin change V -> V + n5 W5 + n6 W6 and the GL(2, Z2)
    basis change of (W5, W6). Integer arithmetic in units of 1/12."""
    V, A, B = ([int(Fr(x) * 12) for x in v[k]] for k in ("V", "W5", "W6"))
    best = None
    for sv, sa, sb in itertools.product((0, 6), repeat=3):
        for na, nb in itertools.product((0, 1), repeat=2):
            V2 = [x + sv + na * a + nb * b for x, a, b in zip(V, A, B, strict=True)]
            A2 = [x + sa for x in A]
            B2 = [x + sb for x in B]
            AB = [a + b for a, b in zip(A2, B2, strict=True)]
            for X, Y in ((A2, B2), (B2, A2), (A2, AB), (AB, A2), (B2, AB), (AB, B2)):
                key = tuple(sorted(min((p % 12, x % 12, y % 12), (-p % 12, -x % 12, -y % 12))
                                   for p, x, y in zip(V2, X, Y, strict=True)))
                if best is None or key < best:
                    best = key
    return best


def test_r840_the_160_variants_are_one_model():
    assert len(VS) == 160
    assert collections.Counter(v["fam"] for v in VS) == {3: 152, -3: 8}
    assert len({_column_class(v) for v in VS}) == 1
    # stored full reports: one spectrum fingerprint, one score
    assert REP["n"] == 160 and REP["distinct_fingerprints"] == 1
    assert len({r["fingerprint_sha256"] for r in REP["reports"]}) == 1
    assert len({json.dumps(r["score"]) for r in REP["reports"]}) == 1
    # live: P47 and a variant with a different shift and the opposite family sign
    i47 = _p47_index()
    other = next(i for i, v in enumerate(VS) if v["fam"] == -3 and v["V"] != VS[i47]["V"])
    m, d = c.model_of(VS[i47])
    f1 = c.fingerprint(m, d)
    c47.clear_caches()
    m2, d2 = c.model_of(VS[other])
    f2 = c.fingerprint(m2, d2)
    c47.clear_caches()
    assert f1 == f2
    assert hashlib.sha256(f1.encode()).hexdigest() == REP["reports"][0]["fingerprint_sha256"]


def test_r841_criteria_on_p47():
    m, d = c.model_of(VS[_p47_index()])
    vl = c.vector_like_content(m, d)
    assert vl["counts"] == {"24": 2, "10": 3, "10b": 6, "5": 23, "5b": 20, "1": 63}
    assert vl["pairs"] == {"5+5b": 20, "10+10b": 3, "15+15b": 0, "24": 2}
    assert vl["hidden_charged"] == {"1x(0, 1)": 3, "1x(1, 0)": 3}     # SU(5)_2 singlets
    y = c.yukawa_oriented(m, d, 3)
    assert y["top"] == {"T1 T1 T4": 405, "T3 T3 U2": 15} and y["down"] == {"T1 T2 T3": 360}
    pm = c.pair_masses(m, d)
    assert pm["5+5b"]["rank_bif"] == 11 and pm["5+5b"]["rank_any"] == 11
    assert pm["10+10b"]["rank_any"] == 0                 # no cubic mass for the 10 pairs
    assert pm["(5,5b)+(5b,5)"]["rank_any"] == 0          # the physical 24 is a cubic modulus
    c47.clear_caches()
    r = REP["reports"][0]
    assert r["exactly_3_sm_families"] and r["chiral_exotics"] == {} and r["net_sextets"] == 0
    assert r["audit"]["free"] == 0 and r["audit"]["fractional"] == 234
    assert r["k_Y"] == "10/3" and r["adjoint"]["physical_24"] == 1 and r["adjoint"]["fi_sm"]


def test_r843_reference_runs():
    sm = c.predict([])
    assert abs(sm["alpha_s"] - 0.0711) < 1e-3                 # R824
    susy = c.predict([], susy_scale=1e3)
    assert abs(susy["alpha_s"] - 0.1102) < 1e-3 and susy["joint"]["dev"] < 0.01
    assert sm["joint"]["dev"] > 0.08


def test_r844_free_fragments_unify_with_a_light_vector_like_quark_doublet():
    caps = {"D": 20, "L": 20, "Q": 3, "U": 3, "E": 3, "G": 1, "T": 1, "X": 1}
    one = c.nonsusy_scan(caps, max_types=1, tol=0.05)
    assert [x["thresholds"][0][0] for x in one] == ["Q"] * 4
    assert abs(one[0]["dev"] - 0.0336) < 2e-3 and one[0]["thresholds"] == [("Q", 1, 3.0)]
    assert UNI["fragments"]["n_5pc"] == 917 and UNI["fragments"]["with_Q"] == 900


def test_r844_multiplet_splitting_needed():
    caps = {"5": 20, "10": 3, "24f": 1, "24s": 1}
    assert c.unit_scan(caps, 1.0, tol=0.05) == []             # <= 1 decade: no 5 % fit
    best = c.unit_scan(caps, 1.5, tol=0.05)[0]
    assert 0.03 < best["dev"] < 0.05
    q = best["units"][0][2]
    assert q["Q"] < q["U"] and q["Q"] < q["E"]                # Q lighter than U and E
    assert UNI["units"]["2.0"]["n_3pc"] > 0 and UNI["units"]["1.5"]["n_3pc"] == 0


def test_r845_vacuum_tied_masses():
    # product-group thresholds (heavy vectors at v3, v2) with leading mass operators
    f = c.tied_fit(15.1, -0.75, 11, 6, 0, 0)
    assert f["proton_ok"] and abs(f["dev"] - 0.171) < 2e-3
    assert UNI["tied_nonsusy"][0]["dev"] > 0.17               # best non-SUSY: 17 % off
    s = c.tied_fit(16.6, 0.25, 11, 0, 3, 0, susy=True)
    assert s["proton_ok"] and s["dev"] < 0.002
    assert UNI["product_group_nonsusy"]["dev"] > 0.17
    assert UNI["product_group_nonsusy_no_proton"]["M_XY"] < 1e14   # only with fast proton decay
    assert UNI["product_group_susy"]["dev"] < 0.01
