# ruff: noqa: E501
"""Targeted test of the task origin. Run: python -m pytest FILE"""

import origin_anomaly as oa
import origin_map as om
import origin_spinor as os_
import origin_strings as st


def test_one_observed_family_fixes_the_dimension():
    assert {D for D in (2, 4, 6, 8, 10) if oa.factorise(D)} == {4, 6}
    assert oa.polynomial(4) == 0
    s = oa.factorise(6)[0]
    assert (s["k3"], s["k2"], s["kY"]) == (3, 1, 3)
    assert oa.quarks8() == oa.R(1, 12)


def test_spinor_of_five_planes():
    t = os_.table()
    assert t[5, 4] == t[7, 4] == t[7, 8] == "free" and t[5, 8] == t[3, 4] == "anomalous" and t[3, 8][0] == "one B"


def test_strings_in_8_6_and_4_dimensions():
    clean = []
    for D in (8, 6, 4):
        for s in st.classes(D):
            r = st.model(s, D)
            assert st.anomaly(r["net"], D) < 1e-11
            assert r["hand - is the conjugate of hand +"] or D == 6
            assert D != 6 or r["charges of hand + equal their conjugates"]
            if D == 8 and not r["charges of hand + equal their conjugates"]:
                assert r["gravitini"] == 0
                if not r["tachyons"]:
                    clean.append((s, r["gauge roots"], r["fermions, hand +"]))
    assert clean == [(((8, 8), (1,)), 144, 414)]


def test_one_turn_on_space_and_charge():
    assert [om.shifts(n) for n in range(5)] == [[n + 4, n + 12] for n in range(5)]
    s = om.states(4)
    assert s[1, 1] - s[1, -1] == 9 and s[-1, -1] - s[-1, 1] == 9
