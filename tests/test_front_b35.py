"""Tests for notes/front-b-35.md (R1760-R1764): the general argument that Z6-I with D_1 = 3 nets
3 - 9 = -6 per family charge for every lattice, i.e. the three net families are never the three
fixed points. Fast: about 1 min. The models are stored as Weyl-element blocks in
tests/data/front_b35_models.json (indices of the front-b-29 census)."""
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import pytest
import sympy as sp

from strings4d import front_b22 as f22
from strings4d import front_b35 as f
from strings4d import z6ii_chirality as zc
from strings4d.front_b19 import nsv

DATA = Path(__file__).parent / "data"
MODELS = {e["index"]: e for e in json.loads((DATA / "front_b35_models.json").read_text())}
D1_THREE = [0, 18, 211, 221]        # (D_L, i) = (3, 3), (1, 1) in E6^4 and in D10E7^2
HALF = Fraction(1, 2)
A2 = sp.Matrix([[2, -1], [-1, 2]])


def _model(idx):
    e = MODELS[idx]
    return e, f22.z6i_model_from_blocks(e["lattice"], e["blocks"], e["host"])


def _order(m, a) -> int:
    _, g1 = zc.invariant_basis(m, 1)
    h = sp.Matrix([a]) * g1 / 6                           # h in dual coordinates of I
    return next(n for n in (1, 2, 3, 6) if all((n * x).is_integer for x in h))


# ---------------------------------------------------------------- R1760: the lattice J

def test_r1760_even_rank_four_three_elementary_is_a2_squared():
    # c = 0 (unimodular) and c = 1 (det 3) have no even rank-4 lattice; det 9: only A2 + A2
    assert f.even_quaternary_forms(1) == []
    assert f.even_quaternary_forms(3) == []
    forms = f.even_quaternary_forms(9)
    assert forms and {f.count_norm(g, 2) for g in forms} == {12}

    import numpy as np

    from strings4d.leech import _int_row_reduce, short_vectors
    for g in forms:
        gm = sp.Matrix(g.tolist())
        gq = [[Fraction(int(x)) for x in r] for r in g.tolist()]
        roots = [v for v in short_vectors(gq, 2.01)
                 if any(v) and (sp.Matrix([v]) * gm * sp.Matrix(v))[0] == 2]
        h, _, r = _int_row_reduce(np.array(roots, dtype=object))
        b = sp.Matrix(h[:r])
        assert r == 4 and (b * gm * b.T).det() == 9        # the roots span: J' = A2 + A2


def test_r1760_a2_2_squared_classes_of_value_half_carry_one_pair():
    j = sp.diag(2 * A2, 2 * A2)
    tab = f.norm_third_by_two_class(j)
    assert len(tab) == 16
    assert Counter(tab.values()) == Counter({(HALF, 2): 6, (0, 0): 10})
    # the 3-adic signs used in the oddity bookkeeping
    assert f.epsilon(A2) == (1, -1) and f.epsilon(2 * A2) == (1, 1)
    assert f.three_excess(2, 1, -1) == 6 and f.three_excess(2, 1, 1) == 2


# ---------------------------------------------------------------- R1761: the lemmas on the census

@pytest.mark.parametrize("idx", D1_THREE)
def test_r1761_lemmas_hold_on_every_d1_three_type(idx):
    e, m = _model(idx)
    assert e["d1"] == 3 and e["d_l"] == e["i"]
    lat = {k: f.eigen_lattice(e["lattice"], m.element, k) for k in "STJU"}
    det_s = 1296 // e["d_l"] ** 2
    assert {k: f.det(v) for k, v in lat.items()} == {
        "S": det_s, "T": 81 * 9 // e["d_l"] ** 2, "J": 144, "U": 16}
    gj = lat["J"]
    assert all(x % 2 == 0 for x in gj.flatten()) and all(gj[i][i] % 4 == 0 for i in range(4))
    assert f.count_norm(gj, 4) == 12                        # J = A2(2) + A2(2)
    assert f.two_torsion_integral(lat["S"])                 # H1: disc_2(S) of even type
    tab = f.norm_third_by_two_class(gj)
    assert Counter(tab.values()) == Counter({(HALF, 2): 6, (0, 0): 10})
    # 3-adic signs: eps(T) = eps(S) eps(J), eps(J) = +1, and eps(I) = -1 in both cases
    eps = {k: f.epsilon(lat[k]) for k in "TSJ"}
    assert eps["J"] == (2, 1) and eps["T"][1] == eps["S"][1]
    assert eps["T"] == ((6, 1) if e["d_l"] == 1 else (4, -1))
    _, g1 = zc.invariant_basis(m, 1)
    assert f.det(g1) == 432 and f.epsilon(g1) == (3, -1)
    assert (6 + f.three_excess(6, 3, -1)) % 8 == 0           # 2-oddity 0: anisotropic 2-part
    assert f.two_shift_obstructed(g1)                         # no level-matched 2-shift
    assert nsv(m, 2) == 9


@pytest.mark.parametrize("idx", [1, 4])
def test_r1761_the_lemmas_fail_where_the_census_nets_d1(idx):
    # D_1 = 6 models of N(E6^4) with an order-2 part in some shifts: I is 2-adically isotropic
    e, m = _model(idx)
    _, g1 = zc.invariant_basis(m, 1)
    assert e["d1"] == 6 and f.epsilon(g1) == (3, 1) and not f.two_shift_obstructed(g1)
    gj = f.eigen_lattice(e["lattice"], m.element, "J")
    tab = f.norm_third_by_two_class(gj)
    if idx == 4:                                              # J of det 4: no y of norm 1/3
        assert f.det(gj) == 4 and all(v[1] == 0 for v in tab.values())


# ---------------------------------------------------------------- R1762: the theta^2 count

def test_r1762_d1_three_theta2_carries_minus_q_exactly_once():
    e, m = _model(18)
    cos = zc.shift_cosets(m)
    orders = Counter(_order(m, a) for a in cos.values())
    assert set(orders) <= {1, 3}                              # no shift with a 2-part
    a = next(a for a in cos.values() if _order(m, a) == 3)
    ch = zc.g_sector_charges(m, a)
    assert len(ch) == 9 and all(tuple(-t for t in c) not in set(ch) for c in ch)
    mom = Counter(c for c, _ in f22.sector_momenta(m, a, 2))
    for q in ch:
        assert mom.get(q, 0) == 0 and mom.get(tuple(-t for t in q), 0) == 2
    assert set(f22.net_chirality_theta2(m, a).values()) == {-6}


@pytest.mark.parametrize("idx, order, net", [(1, 3, -3), (4, 6, 6)])
def test_r1762_order_three_subtracts_order_six_does_not(idx, order, net):
    e, m = _model(idx)
    a = next(a for a in zc.shift_cosets(m).values() if _order(m, a) == order)
    assert set(f22.net_chirality_theta2(m, a).values()) == {net}


# ---------------------------------------------------------------- R1763: against the census

def test_r1763_general_formula_matches_the_front_b29_census():
    data = json.loads((DATA / "front_b29_z6i.json").read_text())
    d1_three = [r for r in data["models"] if r["d1"] == 3]
    assert len(d1_three) == 28
    for r in d1_three:
        assert r["coset_nets"] == [[-6, 8]]
        assert [p[0] for p in r["engine_profile"]] == [[0, 3, -9, 0, -6]]
    for d1, net, _n in data["tally_cosets"]:                  # net = D_1 - 9 k, k >= 0
        assert net <= d1 and (d1 - net) % 9 == 0
    assert not any(net == 3 for _d1, net, _n in data["tally_cosets"])
