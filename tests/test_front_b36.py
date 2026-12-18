"""Tests for notes/front-b-36.md (R1800-R1804): Z6-II nets exactly D_1 for every lattice (fixed
planes + the norm ladder), the equivalence with Z6-II at D_1 = 3, and the gauge bound.
The lemma tests take seconds; the three engine tests take about 20-45 s each (about 2 min)."""
import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import pytest
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import front_b29 as f29
from strings4d import front_b36 as f
from strings4d import z6ii_chirality as zc

DATA = Path(__file__).parent / "data"
Z6II, Z6I = f.TWISTS["Z6-II"], f.TWISTS["Z6-I"]
LADDER = {(0,): Fr(2), (1, 5): Fr(1, 3), (2, 4): Fr(2, 3), (3,): Fr(1)}


# ---------------------------------------------------------------- R1800: fixed planes

def test_r1800_z6ii_chirality_only_from_fixed_momenta():
    assert f.chirality_only_from_fixed_momenta(Z6II)
    assert f.chiral_stabilisers(Z6II) == []
    # the 1/6 sector has a single fermion helicity (N = 1 like); theta^2, theta^3 have both
    assert Counter(r[0] for r in f.right_states(Z6II, 1) if abs(r[0]) == Fr(1, 2)) == {Fr(1, 2): 1}
    for k in (2, 3):
        hel = Counter(r[0] for r in f.right_states(Z6II, k) if abs(r[0]) == Fr(1, 2))
        assert hel[Fr(1, 2)] == hel[Fr(-1, 2)] == 1


def test_r1800_z6i_g_squared_fixes_no_plane():
    # Z6-I: g^2 = (1/3, 1/3, 2/3) fixes nothing, so length-2 orbits can be chiral in 0, 2, 4
    assert f.chiral_stabilisers(Z6I) == [(0, 2), (2, 2), (4, 2)]
    assert not f.chirality_only_from_fixed_momenta(Z6I)


# ---------------------------------------------------------------- R1801: the norm ladder

def test_r1801_norm_ladder_of_the_6a_shape():
    assert [sorted(f.ladder(k)) for k in range(4)] == [
        [0, 2], [0, Fr(1, 3)], [0, Fr(2, 3)], [0, 1]]
    assert f.family_sectors() == [1, 5]
    assert {k: f.orbit_stabilisers(k) for k in range(4)} == {0: (2, 3, 6), 1: (), 2: (2,), 3: (3,)}


# ---------------------------------------------------------------- R1802: engine cross-check

def _engine(m, kind):
    a = next(iter(f25.chiral_shifts(m).values()))
    orb = f25.orbifold(m, a, kind)
    return orb, fa.spectrum(orb)


@pytest.fixture(scope="module")
def d4_6():
    m = f25.d4_6_model()
    orb, spec = _engine(m, "Z6-II")
    return m, orb, spec


def test_r1802_d4_6_engine_obeys_the_ladder(d4_6):
    _, orb, spec = d4_6
    norms = f.chiral_norms(orb, spec)
    for pair, c in norms.items():
        assert set(c) <= {LADDER[pair]}
    assert norms[(1, 5)] == Counter({Fr(1, 3): 54})            # 27 family charges and their -q
    assert norms[(2, 4)] == Counter() and norms[(3,)] == Counter({Fr(1): 18})


def test_r1802_rooted_plane_z6ii_obeys_the_ladder_and_z6i_breaks_it():
    blocks = f25.e6_4_blocks()["VI"]
    m2 = f25.z6_model_on_a2("E6^4", blocks, 0, "Z6-II")
    n2 = f.chiral_norms(*_engine(m2, "Z6-II"))
    assert all(set(c) <= {LADDER[p]} for p, c in n2.items())
    assert n2[(2, 4)] == Counter({Fr(2, 3): 18})                 # chiral theta^2, never a family
    m1 = f25.z6_model_on_a2("E6^4", blocks, 0, "Z6-I")
    n1 = f.chiral_norms(*_engine(m1, "Z6-I"))
    assert n1[(2, 4)][Fr(1, 3)] == 18                            # the -q + y of R1762
    assert n1[(0,)][Fr(1)] == 6                                  # g^2-stabilised untwisted orbits


@pytest.mark.parametrize("which", ["d4_6", "e6_vi", "d16e8"])
def test_r1802_chiral_cosets_are_the_order_three_and_six_shifts(which):
    if which == "d4_6":
        m, d1, n = f25.d4_6_model(), 3, 8
    elif which == "e6_vi":
        m, d1, n = f25.z6_model_on_a2("E6^4", f25.e6_4_blocks()["VI"], 0, "Z6-II"), 6, None
    else:
        d = json.loads((DATA / "front_b29_d16e8_model.json").read_text())
        w = sp.diag(*[sp.Matrix(b) for b in d["blocks"]])
        r = sp.Matrix([[sp.Rational(x) for x in d["r"]]])
        s = sp.Matrix([[sp.Rational(x) for x in d["s"]]])
        m, d1, n = f29.z6ii_on_a1_six(d["lattice"], w, r, s), 6, 24
    chiral = f25.chiral_shifts(m)
    if n is not None:
        assert len(chiral) == n
    for key, a in zc.shift_cosets(m).items():
        order = f.shift_order(m, a)
        has_charges = bool(zc.g_sector_charges(m, a))
        assert (key in chiral) == (order in (3, 6) and has_charges)
        if key in chiral:
            assert f.z6ii_net(order, d1) == d1


# ---------------------------------------------------------------- R1803: the gauge bound

def test_r1803_d4_6_families_are_blind_to_su3_cubed(d4_6):
    _, orb, spec = d4_6
    g = f.gauge_action(orb, spec)
    # SU(3)^3 x U(1)^16 (rank 22): 18 roots of I-charge norm 4/3, 16 neutral extra Cartans + 6
    assert g["roots"] == 18 and g["neutral"] == 22 and g["families"] == 27
    assert g["root_norms"] == Counter({Fr(4, 3): 18})
    assert g["moves"] == 0                                        # families are singlets
    # bound: (q + c)^2 = q^2 needs q.c = -c^2/2, and |q.c| <= sqrt(c^2/3): c^2 <= 4/3, with
    # equality only for c = -2q (lands in I* - h, another coset)
    for c2 in (Fr(4, 3), Fr(2)):
        assert (c2 / 2) ** 2 >= c2 / 3


# ---------------------------------------------------------------- R1804: the equivalence at D_1 = 3

def test_r1804_equivalence_needs_d1_three():
    data = json.loads((DATA / "front_b29_z6i.json").read_text())
    # Z6-I with D_1 = 3: -6 in every chiral coset (R1763); with D_1 > 3 Z6-I can net D_1 too
    assert all(r["coset_nets"] == [[-6, 8]] for r in data["models"] if r["d1"] == 3)
    tally = {(d1, net): n for d1, net, n in data["tally_cosets"]}
    assert tally[(6, 6)] > 0 and tally[(12, 12)] > 0             # so 'net = D_1' alone is not Z6-II
    assert f.z6ii_net(3, 3) == f.z6ii_net(6, 3) == 3 and f.z6ii_net(2, 3) == 0
