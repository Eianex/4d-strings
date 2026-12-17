"""core-46 (R810-R815): level-2 SU(5) in Z6-II via the Spin(32)/Z2 AFIU model; E8 x E8 no-go."""

from collections import Counter
from fractions import Fraction as Fr

from strings4d import core_fortysix as c

F = Fr
# AFIU hep-th/9508033, table of sec. 5.2 (theta^2 row = our T2 + T4); charges (Q1, Q2, Q3)
AFIU_TABLE = {
    "U1": {(("6", "1", "1"), (1, 0, 1)): 1, (("6", "1", "1"), (1, 0, -1)): 1,
           (("6b", "5b", "1"), (-1, -1, 0)): 1, (("1", "5", "8v"), (0, 1, 0)): 1},
    "U2": {(("1", "5b", "1"), (0, -1, 1)): 1, (("1", "5b", "1"), (0, -1, -1)): 1,
           (("6b", "1", "8v"), (-1, 0, 0)): 1, (("1", "10", "1"), (0, 2, 0)): 1,
           (("15", "1", "1"), (2, 0, 0)): 1},
    "U3": {(("1", "1", "8v"), (0, 0, 1)): 1, (("1", "1", "8v"), (0, 0, -1)): 1,
           (("6", "5b", "1"), (1, -1, 0)): 1, (("6b", "5", "1"), (-1, 1, 0)): 1},
    "T1": {(("6", "1", "1"), (-1, F(5, 6), F(-1, 2))): 12,
           (("1", "1", "1"), (-2, F(5, 6), F(1, 2))): 12},
    "T2": {(("1", "1", "8"), (-1, F(-5, 6), F(1, 2))): 3,
           (("1", "1", "8"), (-1, F(-5, 6), F(-1, 2))): 6,
           (("6b", "1", "1"), (1, F(5, 3), 0)): 6, (("1", "5b", "1"), (2, F(2, 3), 0)): 3},
    "T4": {(("1", "1", "8"), (1, F(5, 6), F(1, 2))): 3,
           (("1", "1", "8"), (1, F(5, 6), F(-1, 2))): 6,
           (("6", "1", "1"), (-1, F(-5, 3), 0)): 3, (("1", "5", "1"), (-2, F(-2, 3), 0)): 6},
    "T3": {(("1", "1", "1"), (0, F(5, 2), F(-1, 2))): 4,
           (("1", "10b", "1"), (0, F(1, 2), F(-1, 2))): 8,
           (("1", "5", "1"), (0, F(-3, 2), F(-1, 2))): 4,
           (("1", "1", "1"), (0, F(-5, 2), F(1, 2))): 8,
           (("1", "10", "1"), (0, F(-1, 2), F(1, 2))): 4,
           (("1", "5b", "1"), (0, F(3, 2), F(1, 2))): 4},
}


def _norm(spec):
    """Forget which 8 of SO(8) (triality frame) except in the untwisted 8v check below."""
    out = {}
    for sec, cnt in spec.items():
        d = Counter()
        for (names, ch), n in cnt.items():
            nn = tuple("8" if x.startswith("8(") else x for x in names)
            d[(nn, tuple(Fr(q) for q in ch))] += n
        out[sec] = d
    return out


def test_r811_afiu_table_reproduced():
    spec = _norm(c.afiu_spectrum())
    want = {sec: Counter({(tuple("8" if x == "8v" else x for x in nm), tuple(Fr(q) for q in ch)): n
                          for (nm, ch), n in d.items()}) for sec, d in AFIU_TABLE.items()}
    assert spec == want


def test_r811_anomalies_and_phase_convention():
    su6, su5, so8 = c.afiu_components()
    assert (len(su6), len(su5), len(so8)) == (5, 4, 4)
    assert len(c.gauge_roots("spin32", c.AFIU_SHIFT)) == 30 + 20 + 24
    assert c.anomaly_su("spin32", c.AFIU_SHIFT, su6) == 0
    assert c.anomaly_su("spin32", c.AFIU_SHIFT, su5) == 0
    assert c.anomaly_su("spin32", c.AFIU_SHIFT, su6, vac_sign=1) != 0   # wrong sign fails
    assert c.u1_traces("spin32", c.AFIU_SHIFT, c.AFIU_U1) == (-144, 120, -72)
    # level matching 6 (V^2 - v^2) even
    v2 = sum(x * x for x in c.TWIST)
    assert (6 * (c.dot(c.AFIU_SHIFT, c.AFIU_SHIFT) - v2)) % 2 == 0


def test_r811_control_e8_standard_embedding():
    comps = c.simple_components(c.gauge_roots("e8e8", c.STANDARD_E8))
    assert sorted(len(x) for x in comps) == [6, 8]                         # E6 x E8 (+ U(1)^2)
    for x in comps:
        assert c.anomaly_su("e8e8", c.STANDARD_E8, x) == 0


def test_r812_diagonal_su5_level_two():
    gram = [[c.dot(a, b) for b in c.DIAG_SIMPLE] for a in c.DIAG_SIMPLE]
    assert gram == [[2 * x for x in row] for row in c.cartan_a4()]         # level 2
    allc = c.diag_counts()
    assert allc["10b"] - allc["10"] == 3 and allc["15b"] - allc.get("15", 0) == 1
    assert allc["5"] - allc["5b"] == 12 and c.su5_anomaly(allc) == 0
    u3 = c.diag_counts(lambda k, q: k == 0 and c.untwisted_plane(q) == 3)
    assert u3["24"] == 2 and u3["5"] == 1 and u3["5b"] == 1                # one 24 eaten, one left
    assert allc["24"] == 2                                                 # all adjoints in U3
    chk = c.u3_vev_direction_ok()
    assert chk["vevs_in_U3"] and chk["diag_invariant"]


def test_r812_fi_term_cancelled_keeping_su5():
    r = c.fi_cancellation()
    assert r["feasible"]
    assert {s[0] for s in r["support"]} <= {"U1", "U3"}


def test_r813_e8e8_no_diagonal_breaking():
    d = c.diag_breaking_possible_e8e8()
    assert d["glue"] == [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    assert d["anti_classes_in_glue"] == []
    assert d["max_twisted_weight"] == Fr(7, 9) < d["needed_weight"] == Fr(4, 5)
    assert d["glue_swaps"] == [(1, -1), (-1, 1)]       # no pure swap, no conjugate-swap


def test_r815_point_groups_hosting_bifundamentals():
    t = c.bifundamental_table()
    ok = {k for k, (_, host, p23) in t.items() if host and p23}
    assert ok == {"Z8-II", "Z12-I", "Z12-II", "Z2xZ4", "Z2xZ6", "Z3xZ6", "Z4xZ4", "Z6xZ6"}
    assert t["Z6-II"][0] == Fr(7, 9) and not t["Z6-II"][1]
