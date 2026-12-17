"""core-40 (R750-R755): flavour textures and doublet-triplet at the k_Y = 5/3 point.

Fast (~10 s)."""

from __future__ import annotations

import json

import numpy as np
import pytest

from strings4d import core_forty as m

TAB = m.c35.ROOT / "tests" / "data" / "core40_tables.json"


@pytest.fixture(scope="module")
def point():
    raw, ff, st = m.load()
    return raw, ff, st, m.fields(raw, st)


@pytest.fixture(scope="module")
def tables():
    return json.loads(TAB.read_text())


def test_r750_su5_unbroken_by_every_singlet_vev(point):
    """All 238 SM-singlet Y = 0 weights have zero labels on the su(5) nodes of su(6)_1, and Y is
    exactly 2/3 a_0 + 1/3 a_1 + a_2 + 1/2 a_3 of those labels on all 403 states: Y lies in su(5)
    and no singlet vev can break SU(5). The multiplets form complete SU(5) x family-SU(3) sets."""
    raw, ff, st, fl = point
    f = m.su5_facts(raw, ff, st)
    assert f["candidates"] == 238 and f["su5_singlets"] and f["y_in_su5"]
    assert f["y_coefficients"] == ["2/3", "1/3", "1", "1/2"]
    assert m.su5_partners(fl)
    assert [(d["where"], d["fam"]) for d in fl["Q"]] == [((0, 1), "1")] + [((0, 2), "3")] * 3
    assert [d["fam"] for d in fl["Hu"]] == ["3"] * 3 + ["3b"] * 3 + ["1"] * 4
    assert [d["where"] for d in fl["L"]] == ([(0, 1)] * 3 + [(0, 3)] * 3 + [(1, 0)] * 2
                                             + [(4, 0)] * 5)


def test_r751_doublet_triplet_tables_identical(tables):
    """Generic vevs (238, <= 3 insertions), rules H and R: the 5 x 5bar mass tables of the
    doublets (H_u - L) and of the triplets (dbar - d^c) agree entry by entry, and so do the three
    10bar - 10 tables (Q, u^c, e^c). H rule: structural rank 10, no light Higgs pair."""
    for r in ("H", "R"):
        t = tables[r]
        assert t["mass_H"] == t["mass_D"]
        assert t["mass_T"] == t["mass_u"] == t["mass_e"]
    assert m.structural_rank(tables["H"]["mass_H"]) == 10
    assert tables["H"]["mass_T"] == [[5, 3, 3, 3]] and tables["R"]["mass_T"] == [[None, 3, 3, 3]]


def test_r752_r683_direction_alone_leaves_extras(point):
    """With only the 12 vevs of astra-line22 (R683): the 10bar never gets a mass at any order
    (gauge cone, exact), and two of the ten 5's never pair: the 5 x 5bar rank is at
    most 7 at all orders (3 extra light 5 + 5bar pairs) and 6 up to 6 insertions. Doublets and
    triplets again identical."""
    raw, ff, st, fl = point
    S = m.R683_SUPPORT
    assert all(m.never(st, [fl["Qb"][0]["idx"], q["idx"]], S) for q in fl["Q"])
    reach = [[None if m.never(st, [h["idx"], f["idx"]], S) else 1 for f in fl["L"]]
             for h in fl["Hu"]]
    assert [i for i, row in enumerate(reach) if all(v is None for v in row)] == [1, 9]
    assert m.structural_rank(reach) == 7
    v = m.VevSet(st, S, 6)
    dh = m.mass_degrees(st, fl["Hu"], fl["L"], v)
    assert dh == m.mass_degrees(st, fl["db"], fl["d"], v)
    assert m.structural_rank(dh) == 6


def test_r753_cubic_up_degenerate_pair_and_bound():
    """Cubic T T_a H^a (family delta, y = g) in an SU(5) vacuum: with the 10bar partner purely in
    the triplet (mu_0 = 0) the light singular values are exactly (s, s, 0) for any Higgs h; in
    general m_t - m_c <= 2 g |mu_0 / mu| |h| (20000 random cases); aligning h with the heavy
    direction gives rank 1 but y_t ~ 2 g |mu_0 / mu|."""
    rng = np.random.default_rng(5)
    s = m.cubic_up_light(np.array([0, 1, 0.3, 0.2]), m._rand(rng, 3))
    assert abs(s[0] - s[1]) < 1e-12 and s[2] < 1e-12
    worst = 0.0
    for _ in range(2000):
        mu = m._rand(rng, 4)
        mu[0] *= 10 ** rng.uniform(-4, 0)
        h = m._rand(rng, 3)
        if rng.random() < 0.3:
            h = mu[1:].conj() + 10 ** rng.uniform(-5, 0) * m._rand(rng, 3)
        sv = m.cubic_up_light(mu, h)
        worst = max(worst, (sv[0] - sv[1]) / (2 * abs(mu[0]) / np.linalg.norm(mu)
                                            * np.linalg.norm(h)))
    assert worst <= 1 + 1e-9
    al = m.cubic_up_light(np.array([0.01, 1, 0, 0]), np.array([1, 0, 0]))
    assert al[1] < 1e-12 and abs(al[0] - 0.02) < 1e-3


def test_r753_r754_textures_su5(point, tables):
    """Tropical model (selection rules H, random O(1) coefficients, 60 seeds): in SU(5) vacua
    m_c/m_t = 1 - O(eps^2), m_u/m_t ~ eps^3, m_s/m_b = O(1) (~0.35), m_d/m_b ~ eps, CKM angles
    O(1): incompatible with 1/136, 1.3e-5, ~0.02 and (0.22, 0.04, 0.004)."""
    raw, ff, st, fl = point
    cub = m.cubic_structure(fl, st, raw)
    assert len(cub["up"]) == 6 and len(cub["down"]) == 6
    out = {}
    for eps in (0.3, 0.1, 0.01):
        rs = [m.light_textures(tables["H"], cub, eps, seed=s) for s in range(60)]
        up = np.array([r["up"] for r in rs])
        dn = np.array([r["down"] for r in rs])
        ck = np.array([r["ckm"] for r in rs])
        out[eps] = (np.median(up[:, 1] / up[:, 0]), np.median(up[:, 2] / up[:, 0]),
                    np.median(dn[:, 1] / dn[:, 0]), np.median(dn[:, 2] / dn[:, 0]),
                    np.median(ck[:, 0, 1]), np.median(ck[:, 1, 2]))
    assert out[0.1][0] > 0.98 and out[0.01][0] > 0.9998
    assert 1 - out[0.3][0] > 0.03
    assert 0.3 < out[0.1][1] / 0.1 ** 3 < 3 and 0.3 < out[0.01][1] / 0.01 ** 3 < 3
    assert all(0.2 < out[e][2] < 0.6 for e in out)
    assert 0.2 < out[0.1][3] / 0.1 < 1.0
    assert all(out[e][4] > 0.3 and out[e][5] > 0.3 for e in out)


def test_r755_split_ten_gives_rank_one(point, tables):
    """If an SU(5)-breaking mechanism beyond vevs (e.g. a Wilson line, core-36) makes u^c_1 heavy
    and keeps Q_1 light, the cubic is rank 1 with y_t ~ g: m_c/m_t ~ eps^3 (1/136 at eps ~ 0.2),
    but m_u/m_c = O(1) and V_cb ~ eps (rule H)."""
    raw, ff, st, fl = point
    cub = m.cubic_structure(fl, st, raw)
    rs = [m.light_textures(tables["H"], cub, 0.1, seed=s, split=True) for s in range(60)]
    up = np.array([r["up"] for r in rs])
    ck = np.array([r["ckm"] for r in rs])
    ct = np.median(up[:, 1] / up[:, 0])
    assert 0.3 < ct / 0.1 ** 3 < 3 and np.median(up[:, 0]) > 0.3
    assert 0.1 < np.median(up[:, 2] / up[:, 1]) < 1
    assert 0.03 < np.median(ck[:, 1, 2]) < 0.3


def test_r753_cubic_structure_matches_core35(point):
    """The SU(5) x family cubic maps (T T_a H^a; T_a F_b F'_c with both plane orders) are exactly
    the multiplet triples of core-35's H-allowed untwisted cubics (6 up, 12 down)."""
    raw, ff, st, fl = point
    cub = m.cubic_structure(fl, st, raw)
    for w, kinds, key in (("top", ("Q", "u", "Hu"), "up"), ("down", ("Q", "d", "L"), "down")):
        pos = [{i: n for n, x in enumerate(fl[k]) for i in x["idx"]} for k in kinds]
        r = m.c35.yukawa_cubics(raw, st, w)
        trip = {tuple(p[i] for p, i in zip(pos, x["idx"], strict=True)) for x in r["rows"]
                if x["H"]}
        mine = set(cub[key])
        if key == "down":
            mine |= {(i, mm, ll) for (i, ll, mm) in cub[key]}
        assert trip == mine
