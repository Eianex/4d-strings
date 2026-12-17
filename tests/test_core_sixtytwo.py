"""core-62 (R970-R976): P47 R-symmetry breaking by the hidden SU(3) triplets. Fast checks."""

from fractions import Fraction

from strings4d import core_sixtytwo as m


def test_r970_su3_invariant_counting():
    # 3 x 3b, eps(3, 3', 3''), Sym^3(3) (no invariant), Sym^2(3) x 3' (no invariant)
    assert m.invariant_dimension({3: 1, 73: 1}) == 1
    assert m.invariant_dimension({3: 1, 70: 1, 93: 1}) == 1
    assert m.invariant_dimension({3: 3}) == 0
    assert m.invariant_dimension({3: 2, 70: 1}) == 0
    assert m.invariant_dimension({3: 4, 73: 1}) == 0          # the degree-10 core-59 bound


def test_r970_first_genuine_breaking_is_degree_13():
    comp = m.first_r_breaking_su3(mode="component", time_limit=120)
    assert comp["degree"] == 10 and comp["optimal"] and not comp["su3_invariant"]
    fft = m.first_r_breaking_su3(mode="fft", time_limit=120)
    assert fft["degree"] == 13 and fft["optimal"] and fft["dual_bound"] > 12.5
    assert fft["rules_ok"] and fft["weight_zero"] and fft["su3_invariant"]
    assert fft["r2_sum"] == "4"
    sym = m.first_r_breaking_su3(mode="fft", r2_target=Fraction(1), time_limit=60)
    assert sym["degree"] == 3                                   # 3 (U2) 3b singlet cubics


def test_r971_d_flat_direction_with_fi():
    r = m.first_r_breaking_su3(mode="single", dflat=True, time_limit=120)
    assert r["degree"] == 13 and r["optimal"] and r["rules_ok"] and r["su3_invariant"]
    assert all(len({c for i2, c, _ in r["components"] if i2 == i}) == 1
               for i, _, _ in r["components"])                  # one component per triplet
    assert max(r["norms"].values()) <= 12.0 + 1e-6             # FI scale (n(S0) = 12)


def test_r972_breaking_term_contains_symmetric_cubic():
    r = m.first_r_breaking_su3(mode="fft", time_limit=120)
    c = dict(r["fields"])
    low = m.lowest_term_on_fields(c.keys())
    assert low["1"][0] == 3 and low["4"][0] == 13
    sub = dict(low["1"][1])
    assert all(c.get(i, 0) >= k for i, k in sub.items())     # a sub-multiset of the term
    assert m.factorisations(c) == []


def test_r975_matching_helper():
    assert m._max_matching({1: ["a", "b"], 2: ["a"], 3: ["b"]}) == 2
