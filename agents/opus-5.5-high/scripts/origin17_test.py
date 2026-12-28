"""Focused checks of origin17_winding.py. Run: pytest agents/opus-5.5-high/scripts/origin17_test.py -o addopts="""
import itertools

import origin17_winding as w
import pytest


def test_known_groups():
    # controls: torus windings; fundamental groups of the types listed in arXiv:1209.3906, sec. 5.1.3
    got = {k: w.classes(*v) for k, v in w.MODELS.items()}
    assert got["circle directions only (T2, no turn)"] == ((2, []), (2, []))
    assert got["T4/Z3 x T2"][1] == (2, [])
    for k in ("T2/Z3", "T4/Z2", "T6/Z3", "T6/Z6-II", "T6/Z3xZ3", "T6/Z2xZ2"):
        assert got[k][0][0] == 0 and got[k][1] == (0, [])
    assert got["T6/Z3xZ3, three free"][1] == (0, [3])
    assert got["T6/Z2xZ2, free half shift"][1] == (0, [2])
    free = got["T6/Z2xZ2, all elements free"]
    assert free[0] == free[1] and free[0][0] == 0


@pytest.mark.parametrize("name,m", [("T6/Z3xZ3, three free", 3), ("T6/Z2xZ2, free half shift", 2)])
def test_stable_strings_brake_only_all_planes_at_once(name, m):
    sizes = list(itertools.product((1, 50), repeat=3))
    _, got = w.lengths(*w.MODELS[name], m, sizes)
    base = got[0]
    for s, x in zip(sizes, got):
        assert abs(x - base * (50 if s == (50, 50, 50) else 1)) < 1e-9


def test_chains_and_crossings():
    n = {k: w.opening(v[0])[0] for k, v in w.MODELS.items() if k.startswith("T6")}
    assert n["T6/Z3"] == 1 and n["T6/Z6-II"] == 2 and n["T6/Z3xZ3"] == 2
    assert [w.images_cross(t) for t in (w.h, w.t3, w.F(1, 4), w.t6)] == [0, 1, 1, 1]


def test_supersymmetry_leaves_one_plane():
    # with one supercharge kept no element turns a single plane, so at most two of three open in a chain
    for v in w.MODELS.values():
        turns = [t for _, t, _ in w.group(v[0])]
        if len(turns[0]) == 3:
            assert all(sum(x != 0 for x in t) != 1 for t in turns)
            assert w.opening(v[0])[0] <= 2
