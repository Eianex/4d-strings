"""R296-R297: gauge groups, matter and anomaly factorization of the four R190 Gepner vacua."""

from fractions import Fraction as Fr

import pytest

from strings4d.r190_groups import MODELS, anomaly, gauge_algebra, matter, mixed_ok

EXPECTED = {
    ((4, 4, 4), "A"): ({"E7": 133, "E6": 78, "SU(4)": 15}, 2, 18,
                       {("E7", "56"): 4, ("E6", "27"): 6, ("SU(4)", "4"): 16,
                        ("SU(4)", "6"): 2, "singlets": 10}),
    ((4, 4, 4), "B"): ({"E7": 133, "SO(16)": 120}, 2, 17,
                       {("E7", "56"): 6, ("SO(16)", "16"): 8, "singlets": 35}),
    ((1, 10, 10), "A"): ({"E7": 133, "E6": 78, "SU(3)": 8}, 2, 17,
                         {("E7", "56"): 4, ("E6", "27"): 6, ("SU(3)", "3"): 18, "singlets": 25}),
    ((1, 10, 10), "B"): ({"E7": 133, "SO(16)": 120}, 2, 17,
                         {("E7", "56"): 6, ("SO(16)", "16"): 8, "singlets": 35}),
}
VH = {((4, 4, 4), "A"): (228, 472), ((4, 4, 4), "B"): (255, 499),
      ((1, 10, 10), "A"): (221, 465), ((1, 10, 10), "B"): (255, 499)}
DIM = {("E7", "56"): 56, ("E6", "27"): 27, ("SU(4)", "4"): 4, ("SU(4)", "6"): 6,
       ("SU(3)", "3"): 3, ("SO(16)", "16"): 16, "singlets": 1}


@pytest.mark.parametrize("model", MODELS)
def test_groups_and_matter(model):
    fac, u1, rank, mat = EXPECTED[model]
    g = gauge_algebra(*model)
    assert (g["factors"], g["u1"], g["rank"]) == (fac, u1, rank)
    V, H = VH[model]
    assert g["dim"] == V
    m = matter(*model)
    assert m == {k: Fr(v) for k, v in mat.items()}
    assert sum(DIM[k] * v for k, v in m.items()) == H


@pytest.mark.parametrize("model", MODELS)
def test_anomaly_factorizes(model):
    an = anomaly(*model)
    for d in an.values():
        assert d["B"] == 0 and d["b"]  # no irreducible tr F^4, integral b in U
    assert mixed_ok(*model)
    if model[1] == "A":
        assert all((d["a.b"], d["b.b"]) == (-2, 0) for d in an.values())  # (12, 12)-like
    else:
        assert (an["E7"]["a.b"], an["E7"]["b.b"]) == (-6, 4)  # (16, 8)-like
        assert (an["SO(16)"]["a.b"], an["SO(16)"]["b.b"]) == (2, -4)
