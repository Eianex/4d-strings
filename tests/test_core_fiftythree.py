"""core-53 (R880-R885): mixing and (no) protection of a light vector-like Q in P47 (< 20 s)."""

import math

from strings4d import core_fiftythree as m


def test_r881_selection_rules_are_component_blind():
    # exact weight arithmetic: Phi-remainder and Phi counts identical for every component
    b10 = m.blind_check("10")
    assert len(b10) == 18 and all(b10.values())
    b5 = m.blind_check("5")
    assert len(b5) == 460 and all(b5.values())
    # and the lowest mass terms of Q, U, E agree entry by entry in the three vacua
    for name, dmax in (("min", 4), ("V12", 4), ("V9", 6)):
        o = m.component_mass_orders(m.VACUA[name], dmax=dmax)
        assert m.component_blind(o), name
    # minimal vacuum: the three 10 + 10b are massless (plane-2 R rule, R831), all components
    o = m.component_mass_orders(m.VMIN, dmax=4)
    assert not any(v for row in o.values() for v in row.values())


def test_r882_no_v2_over_v3_tuning_makes_q_light():
    o12 = m.component_mass_orders(m.V12, dmax=4)
    q12 = {k: r["Q"][0] for k, r in o12.items() if r["Q"]}
    assert q12[(54, 47)] == q12[(54, 48)] == 6 and q12[(54, 61)] == 8
    assert all(q12[(a, b)] == 6 for a in (55, 56) for b in (14, 24, 34, 61))
    ph12 = m.phi_dependence(o12, "Q")
    assert ph12[(54, 61)] == 2 and sum(ph12.values()) == 2     # only one Phi-carrying entry
    assert not m.q_null_vector_possible(o12, 6)
    o9 = m.component_mass_orders(m.V9, dmax=6)
    q9 = {k: r["Q"][0] for k, r in o9.items() if r["Q"]}
    assert set(q9.values()) == {8} and len(q9) == 10
    ph9 = m.phi_dependence(o9, "Q")
    assert {k for k, v in ph9.items() if v} == {(54, 14), (54, 34)}
    assert not m.q_null_vector_possible(o9, 8)
    # natural scale and the cancellation a 1.5 TeV Q needs
    assert math.isclose(m.natural_mass(6, 0.1), 5e13) and math.isclose(m.natural_mass(8, 0.3),
                                                                           0.3 ** 6 * 5e17)
    assert 1e-13 < m.tuning(1.5e3, 6, 0.3) < m.tuning(3e5, 8, 0.1) < 1e-6


def test_r880_light_q_cannot_be_odd_and_mixes_with_the_top():
    for name, dmax in (("V12", 4), ("V9", 6)):
        comps = m.connectivity(m.component_mass_orders(m.VACUA[name], dmax=dmax))
        assert len(comps) == 1 and len(comps[0]) == 9, name   # 3 x 10 and 6 x 10b in one class
    up = {k: v for k, v in m.up_yukawa_orders(m.V12, dmax=4).items() if v}
    assert up[(47, 47)] == up[(48, 48)] == 3                    # renormalisable top coupling
    assert up[(14, 47)] == 9 and (14, 14) not in up
    # prompt decays: even an eps^6 ~ 1e-6 effective Yukawa gives c tau ~ 7 micrometres
    lt = m.lifetime(1.5e3, 1e-6)
    assert lt["ctau_m"] < 1e-5
    assert 7e-8 < m.y_eff_for_ctau(1.5e3, 1e-3) < 9e-8


def test_r883_partner_fragments():
    # the R-protected 24 fermions come as octet + triplet: equal masses do not unify
    eq = m.adjoint_partner_fit(1.5e3, 1e14, 1e14)
    assert eq["dev"] > 0.05
    # a fit needs m_T / m_G ~ 1e5-1e6 and pushes M_X to or above M_string (~5e17 GeV)
    split = m.adjoint_partner_fit(1.5e3, 1e6, 1e12)
    assert split["dev"] < 0.002 and split["M_X"] > 2e18
    split5 = m.adjoint_partner_fit(1e5, 10 ** 7.5, 10 ** 11.5)
    assert split5["dev"] < 0.002 and 3e17 < split5["M_X"] < 5e17
    # the multiplet the R symmetry does protect, a full 10 + 10b, does not help
    full = m.c52.fit([("Q", 1, 1.5e3), ("U", 1, 1.5e3), ("E", 1, 1.5e3)], True, iterate=0)
    assert full["dev"] > 0.5
