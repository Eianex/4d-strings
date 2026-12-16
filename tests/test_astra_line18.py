"""R470-R473 (notes/astra-line18.md): the k_Y floor of the unprotected y > 0 pairs and the
plane-2 cut of #483. Fast subset (~1-2 min); the full runs are in tests/data/astra_line18.json.
Author: opus-5.5-high (2026-12-16)."""

import json
import random
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "src"), str(ROOT / "tests")]

DATA = json.loads((ROOT / "tests" / "data" / "astra_line18.json").read_text())

# R470: the pair where R405 hit its node limit, with k_Y = 7/3 and no hidden factor broken
PAIR = ([0, 0, 0, 1, 0, 3], [[1, 1, 1, 1], [1, 0, 1, 0, 0, 3], [3, 1, 0, 0, 0, 0]], 2, 1)


@pytest.fixture(autouse=True)
def _fine_scale():
    """astra_line17_scan._model() sets three_family_point.SCALE = 18 for good. Hold it at 18 during
    each test here and put back the module default (6) afterwards, so that other test modules
    sharing this pytest-xdist worker see the default."""
    import astra_line15_scan as S15

    import strings4d.three_family_point as tfp
    tfp.SCALE = S15.FINE_SCALE
    yield
    tfp.SCALE = 6


def test_int_affine_matches_affine():
    """IntAffine (integer rows) = three_family_point.Affine on random rational systems."""
    import astra_line18_floor as F

    from strings4d.three_family_point import Affine
    rng = random.Random(7)
    for _ in range(40):
        n = rng.randint(2, 7)
        fa, ia = Affine(n), F.IntAffine(n)
        for _ in range(rng.randint(1, n + 1)):
            a = [Fraction(rng.randint(-3, 3), rng.choice((1, 2, 3, 6))) for _ in range(n)]
            b = Fraction(rng.randint(-4, 4), rng.choice((1, 2, 3)))
            ai, d = F.int_form(a + [b])
            nf, ni = fa.add(a, b), ia.add(ai[:-1], ai[-1])
            assert (nf is None) == (ni is None)
            if nf is None:
                continue
            fa, ia = nf, ni
            assert len(fa.rows) == len(ia.rows)
            assert fa.point() == ia.point()
            probe = [Fraction(rng.randint(-2, 2)) for _ in range(n)]
            assert fa.value(probe) == ia.value(F.int_form(probe))


@pytest.fixture(scope="module")
def setup_pair():
    import astra_line18_floor as F
    return F.setup(PAIR[0], PAIR[1], PAIR[2], PAIR[3])


def test_int_search_matches_staged_search(setup_pair):
    """Same nodes and the same solutions as strings4d.hidden_neutral_scan.staged_search with
    the same k_Y cut (all hidden factors free to break, k_Y < 5/2)."""
    import astra_line18_floor as F

    from strings4d.hidden_neutral_scan import staged_search
    s = setup_pair
    cut = 2.5 - F.EPS

    def prune(a):
        return F.node_min(a, s["gram"]) > cut
    sols_f, st_f = staged_search(s["cls"], s["forms"], s["base"], order="QLDE", prune=prune)
    sols_i, st_i = F.int_search(s["cls"], s["forms"], F.to_int_affine(s["base"]), prune)
    assert sorted(tuple(map(tuple, (a.point(),))) for a in sols_f) == \
        sorted(tuple(map(tuple, (a.point(),))) for a in sols_i)
    assert [n for _, _, n in st_f] == [n for _, _, n in st_i]
    from strings4d.three_family_point import dot
    kys = sorted(2 * dot(F.min_y(a, s), F.min_y(a, s)) for a in sols_i)
    assert kys[0] == Fraction(7, 3)
    assert all(k < Fraction(5, 2) for k in kys)


def test_seven_thirds_is_an_sm_hypercharge(setup_pair):
    """The k_Y = 7/3 vector: orthogonal to colour, weak, every hidden factor and the anomalous
    U(1); exactly three SM families (Q, u, d, L, e) net, everything else vector-like/neutral."""
    import astra_line17_scan as A

    import strings4d.three_family_point as T
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    sol = DATA["r470"]["solution"]
    y = [Fraction(t) for t in sol["y"]]
    assert 2 * T.dot(y, y) == Fraction(7, 3)
    assert sol["copy_split"] == ["0", "1/3", "1", "1"]
    mo = A._model()
    _, b1, g1, _ = mo
    ts, facs = A.setup_point(tuple(PAIR[0]), tuple(tuple(x) for x in PAIR[1]))
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    assert T.dot(T.anomalous_vector(total, b1, g1), y) == 0
    assert all(T.charge(r, y) == 0 for f in facs for r in f.simple)     # nothing broken
    wts = chiral_weights_fast(total, weight_matrix(g1, b1))
    st = T.sm_states(wts, facs, PAIR[2], PAIR[3], [y])
    cls = T.classify(st, (1, 0))
    yv = [T.charge(x, y) for *_, x in cls]
    assert T.is_three_families(cls, yv)


def test_floor_run():
    """R472: the k_Y < 2 pass (every hidden factor free to break) finds nothing; R471: the
    k_Y < 3 pass on the first pair finds 7/3 (data)."""
    k2 = DATA["k2"]
    assert k2["pairs"] == DATA["pairs_y_positive"] == 1098
    assert k2["done"] >= 64
    assert set(k2["status"]) <= {"certified", "no-solution", "exotic-class"}
    k3 = DATA["k3"]
    assert Fraction(k3["min_ky"]) == Fraction(7, 3)
    assert k3["status"]["found"] >= 1


def test_cut_data():
    """R473: plane-3 b' follows the <g^2>-type rule on every computed class; the only plane-3
    patterns that beat the plane-2 deficit (b'_3 - b'_2 = +27) sit at points without any
    three-family pair (data)."""
    cut = DATA["cut"]
    assert cut["rule"]["classes"] == cut["rule"]["agree"] >= 1500
    for r in cut["patterns"]:
        if r["y_max"] is not None and r["y_max"] > 0:
            assert r["db3"] == 27
    assert cut["danger_points"] == 459
    nets = Counter()
    for key, v in cut["danger_nets"].items():
        nets[abs(int(key.split()[1]))] += v
    assert 3 not in nets and set(nets) <= {0, 6, 8, 12}


def test_k_y_two():
    """R474: k_Y = 2 (copy split 0 + 1/3 + 5/3 + 0, the copy-2 SU(6) broken) at two y = +0.38
    pairs; exact SM hypercharge; MSSM running gives sin^2 = 0.217, alpha_s = 0.223 (2L)."""
    import astra_line17_scan as A

    import strings4d.three_family_point as T
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    best = [r for r in DATA["k25"]["min_ky"] if r["best"]["ky"] == "2"]
    assert len(best) >= 2
    r = best[0]
    y = [Fraction(t) for t in r["best"]["y"]]
    assert 2 * T.dot(y, y) == 2 and r["best"]["copy_split"][1] == "1/3"
    mo = A._model()
    _, b1, g1, _ = mo
    ts, facs = A.setup_point(tuple(r["s1"]), tuple(tuple(x) for x in r["p"]))
    c, w = r["pair"]
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), UntwistedData(mo))
    assert T.dot(T.anomalous_vector(total, b1, g1), y) == 0
    assert all(T.charge(x, y) == 0 for f in (facs[c], facs[w]) for x in f.simple)
    st = T.sm_states(chiral_weights_fast(total, weight_matrix(g1, b1)), facs, c, w, [y])
    net = sum(m if lab == (1, 0) else -m for lab, wd, m, _ in st if wd == 2 and lab != (0, 0))
    cls = T.classify(st, (1, 0) if net > 0 else (0, 1))
    assert T.is_three_families(cls, [T.charge(x, y) for *_, x in cls])
    run = DATA["r474_full"][0]["result"]["running"]["mssm_2l"]
    assert abs(run["sin2"] - 0.2169) < 1e-3 and abs(run["alpha_s"] - 0.2231) < 1e-3
