"""Tests for notes/front-b-44.md (R2120-R2127): the theta^2 scan at the colour antitriplet charges,
the triality lock for <theta> x <theta^3_L>, the norm bound on u^c and the empty theta^2 k sector.
Fast tests: lattice arithmetic plus the stored scan (seconds) and one engine run of <theta^2 k>
(about 40 s). Slow tests (STRINGS4D_SLOW=1): the engine scans behind the stored data (hours on
one CPU: scripts/front_b44_scan.py)."""
import json
import os
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import pytest

from strings4d import front_b25 as f25
from strings4d import front_b39 as f39
from strings4d import front_b44 as f

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
DATA = Path(__file__).parent / "data"


def scan():
    return json.loads((DATA / "front_b44_scan.json").read_text())


# ---------------------------------------------------------------- R2120: the theta^2 scan

def test_r2120_d1_three_planes_theta2_empty():
    data = scan()["theta2"]
    d4 = {k: v for k, v in data.items() if k.startswith("('D4'")}
    assert len(d4) == 12 and all(len(rows) == 8 for rows in d4.values())
    assert all(r["n2"] == r["n4"] == 0 and not r["net"] for rows in d4.values() for r in rows)


def test_r2120_d1_six_planes_no_antitriplets():
    data = scan()
    b3 = {k: v for k, v in data["theta2"].items() if k.startswith("('B3'")}
    assert len(b3) == 10 and sum(len(rows) for rows in b3.values()) == 9 * 24 + 80
    assert all(r["n2"] == r["n4"] > 0 for rows in b3.values() for r in rows)
    # every net theta^2 charge of the 1.2.3 element is a colour-sextet corner, never a 3 or 3bar
    col = data["b3_colour"]
    # classified: 216 cosets x 6 (D_1 = 6) + the 8 D_1 = 12 cosets with an SU(3) x 18
    assert sum(len(r["net"]) for rows in b3.values() for r in rows) == 216 * 6 + 80 * 18
    assert col["net_charges"] == 216 * 6 + 8 * 18
    corners = {"(2, 0)", "(-2, 2)", "(0, -2)", "(-2, 0)", "(2, -2)", "(0, 2)"}
    for tag, p in col["planes"].items():
        if "432" in tag:
            assert p["colour_c2"] == {"1/3": 24} and set(p["dynkin"]) == corners
    # det I = 108 (D_1 = 12): 72 cosets with no SU(3) at all; 8 with an index-3 SU(3) (c^2 = 2/3,
    # not a line), under which theta^2 has net 3 and 3bar weights (16 each per weight, 48 singlets)
    p = col["planes"]["('B3', (108, 0))"]
    assert p["colour_c2"] == {"2/3": 8, "None": 72}
    assert col["antitriplet_net"] == 96 and p["dynkin"]["(0, 0)"] == 48


# ---------------------------------------------------------------- R2121: the lock for G

def test_r2121_only_j2_sectors_hold_left_antitriplets():
    assert f.left_antitriplet_sectors(1) == [(2, 0), (2, 1)]
    assert f.left_antitriplet_sectors(2) == [(2, 0), (2, 1)]   # either sign of t_1
    assert [f.helicities(j) for j in range(6)] == ["both", "left", "both", "both", "both",
                                                   "right"]


# ---------------------------------------------------------------- R2122: the norm bound

def test_r2122_vacuum_energies():
    # w^j on the left: theta (families) 1/3, theta^2 2/3, theta^2 k = w^5 back to 1/3
    assert [f.max_norm(j) for j in range(6)] == [2, Fr(1, 3), Fr(2, 3), 1, Fr(2, 3), Fr(1, 3)]


def test_r2122_short_charges_of_the_antitriplet_class():
    fam = f.short_charges(1, Fr(1, 3))
    anti = f.short_charges(2, Fr(1, 3))
    assert len(fam) == len(anti) == 27
    assert {tuple(-x for x in q) for q in fam} == set(anti)           # -S27
    labels = Counter(f.sm_labels(q) for q in anti)
    # (3bar, 2)_{-1/6}: SU(2) label +-1, 6Y = -1;  (3bar, 1)_{+1/3}: label 0, 6Y = 2 (d^c type)
    assert labels == Counter({(2, 1, -1): 9, (2, -1, -1): 9, (2, 0, 2): 9})
    assert f.uc_minimal_norm() == Fr(2, 3)                           # u^c needs the theta^2 twist
    assert all(f.sm_labels(q)[2] != -4 for q in anti)


# ---------------------------------------------------------------- R2123: <theta^2 k> engine

@pytest.fixture(scope="module")
def d4():
    m = f.d4_model_on(0)
    a = next(iter(f25.chiral_shifts(m).values()))
    return m, a


def test_r2123_theta2k_sector_slice(d4):
    m, a = d4
    r = f.theta2k_readout(m, a)
    # 9 charges x 3 copies, both helicities, norm 1/3, one abelian slice; SU(3) x SU(3) kept
    assert r["t2k"] == {"(Fraction(-1, 2), 3)": 9, "(Fraction(1, 2), 3)": 9}
    assert r["charges"] == 9 and r["norms"] == ["1/3"] and r["one_slice"] and r["roots"] == 12
    assert r["t4k"] == 108                                          # theta^4 k: CPT image
    assert r["tk"] == 0                                             # theta k of <theta k>: empty


def test_r2123_scan_all_planes():
    data = scan()["theta2k"]
    assert len(data) == 12
    rows = [r for v in data.values() for r in v]
    assert len(rows) == 96 and all("error" not in r for r in rows)
    # theta^2 k: one abelian slice of 9 charges (48 cosets) or empty (48 cosets)
    assert Counter(r["charges"] for r in rows) == Counter({9: 48, 0: 48})
    assert all(r["one_slice"] and r["norms"] in (["1/3"], []) for r in rows)
    assert all(r["tk"] == 0 and r["roots"] == 12 for r in rows)


def test_r2125_theta3_left_is_the_only_involution():
    data = scan()["involutions"]
    assert data == {"count": 1, "is_w_cubed": True}


@pytest.mark.skipif(not SLOW, reason="engine scans (STRINGS4D_SLOW=1)")
def test_r2120_slow_rescan_one_plane():
    m = f.d4_model_on(5)
    for a in f25.chiral_shifts(m).values():
        assert not f.pair_net(f25.orbifold(m, a, "Z6-II"))


@pytest.mark.skipif(not SLOW, reason="engine scans (STRINGS4D_SLOW=1)")
def test_r2124_theta_k_model():
    m = f.d4_model_on(0)
    a = next(iter(f25.chiral_shifts(m).values()))
    from strings4d import front_a3 as fa
    orb = f.cyclic_orbifold(m, a, 1, 1)
    spec = fa.spectrum(orb)
    assert fa.supersymmetries(orb, spec) == 1 and fa.tachyons(orb) == 0
    assert f25.anomaly_free(spec)
    # theta k, theta^2 (= (theta k)^2), theta^4, theta^5 k: all empty; colour kept (24 roots)
    assert all(sum(spec[s].values()) == 0 for s in (1, 2, 4, 5))
    roots = [c for (c, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(c)]
    assert len(roots) == 24
    # without the shift 3h, k projects the colour roots out
    bad = f.cyclic_orbifold(m, a, 1, 1, shift=False)
    assert sum(fa.gauge_bosons({0: bad.sector(0)})[0].values()) == 18
    assert f39.D4_SIGMA == (0, 1, 3, 2, 5, 4)
