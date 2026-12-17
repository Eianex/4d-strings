"""core-59 (R940-R946): P47 results rechecked under the literature selection rules (< 20 s)."""

from collections import Counter
from fractions import Fraction as Fr

from strings4d import core_fiftyeight as c58
from strings4d import core_fiftyfive as c55
from strings4d import core_fiftynine as m
from strings4d import core_fiftythree as c53

V16 = list(m.V16)


def test_r940_yukawa_cubics_unchanged():
    h, lit = m.cubic_sets("H"), m.cubic_sets("lit")
    assert h == lit
    assert len(lit["up"]) == 14 and len(lit["down"]) == 24
    assert (47, 47, 4) in lit["up"] and (48, 48, 4) in lit["up"] and (47, 48, 4) not in lit["up"]


def test_r941_minimal_vacuum_unchanged():
    h, lit = m.minimal_vacuum("H", dmax=2), m.minimal_vacuum("lit", dmax=2)
    assert h == lit
    assert (lit["rank"], lit["light_pairs"], lit["F_terms"]) == (11, 12, [])
    # all orders: every vev has Rc2 = 0 and every 5-5b / 10-10b pair has Rc2(A) + Rc2(B) in
    # [0, 2], so "= 1 mod 3" (literature) and "= 1" (old) select the same pairs
    cx, rc = c55.ctx("P47"), c58.charges("P47")
    vf = cx.vf
    assert {rc[f.idx][1] for f in [vf["Phi"], vf["Phibar"], *vf["S0"]]} == {Fr(0)}
    conj = {"5": "5b", "10": "10b"}
    sums = {rc[a.idx][1] + rc[b.idx][1] for a in cx.fs for b in cx.fs
            if len(a.su5) == 1 and len(b.su5) == 1 and conj.get(next(iter(a.su5))) ==
            next(iter(b.su5))}
    assert min(sums) >= 0 and max(sums) <= 2


def test_r942_v9_v12_not_flat_v16_flat():
    v9 = m.vacuum(m.V9, "lit", 4)
    assert v9["invariant_orders"] == [4] and v9["min_F_order"] == 4
    # (V12: F_X terms at order 4 too; scripts/core59_recheck.py)
    # V16 with up to 5 singlet vevs (scripts/core59_recheck.py v16: up to 10, first F at 11)
    v16 = m.vacuum(V16, "lit", 5)
    assert v16["d_flat"] and v16["min_F_order"] == 11 and v16["n_invariants"] == 0
    assert (v16["rank_by_order"][6], v16["rank_by_order"][9]) == (18, 20)


def test_r943_first_r_breaking_degree():
    assert m.r_symmetric_minimum()["degree"] == 4
    r = m.first_r_breaking()
    assert r["degree"] == 16 and r["optimal"] and r["rules_ok"] and r["weight_zero"]
    assert r["r2_sum"] == "4" and r["sectors"] == {"T1": 12, "T3": 4}
    # only the 21 theta singlets carry plane-2 charge (1/3): breaking needs 12 of them
    cx, rc = c55.ctx("P47"), c58.charges("P47")
    assert Counter(str(rc[i][1]) for i, _ in cx.var) == Counter({"1/3": 21, "0": 22})
    h = m.first_r_breaking(hidden=True)
    assert h["degree"] == 10 and h["optimal"]


def test_r944_component_blindness_in_v16():
    # minimal vacuum: the 17 massive 5 - 5b pairs have the same structure in every component
    with m.rules_ctx("lit"):
        o = c53.component_mass_orders((82,), dmax=2, kind="5")
    assert sum(1 for r in o.values() if any(r.values())) == 17 and c53.component_blind(o)
    ts = m.ten_sector(dmax=5, dmax_up=3, dmax5=2)
    assert ts["blind10"] and ts["blind5"]
    # with up to 5 singlet vevs only one 10 + 10b entry (54-14, order 9); the coupling g 1_2 of the
    # theta^3 10b #47, #48 is the only up-type entry: the top-charm degeneracy is not lifted
    assert ts["orders"] == {(54, 14): 9}
    assert ts["up"] == {(47, 47): 3, (48, 48): 3}
