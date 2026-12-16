"""Tests for R288–R289 (notes/k3-fibration.md): K3 fibrations of the (7,31) and (7,79) CYs."""

import warnings

import sympy as sp

from strings4d.k3_fibration import (
    CICY_5100,
    cicy_fibre_lattice,
    dual_points_w1,
    k3_toric_gram,
    kernel_basis,
    lattice_invariants,
    newton_points,
    saturated_quotient_gram,
    target_lattice,
    toric_k3_fibrations,
    weighted_k3_fibres,
)

warnings.filterwarnings("ignore", category=RuntimeWarning)


def _slice(points4, form):
    k = kernel_basis([list(form)])
    kinv = (k.T * k).inv() * k.T
    return [
        tuple(int(x) for x in kinv * sp.Matrix(p))
        for p in points4
        if sum(a * b for a, b in zip(form, p, strict=False)) == 0
    ]


def test_target_lattice_u_plus_d4_minus3():
    inv = lattice_invariants(target_lattice())
    assert inv == {
        "rank": 6,
        "signature": (1, 5),
        "det": -324,
        "smith": [1, 1, 3, 3, 6, 6],
        "even": True,
    }


def test_weighted_criterion():
    # classic Kachru–Vafa checks
    assert weighted_k3_fibres((1, 1, 2, 2, 6))[0]["fibre"] == (1, 1, 1, 3)
    assert weighted_k3_fibres((1, 1, 2, 8, 12))[0]["fibre"] == (1, 1, 4, 6)
    # R289: P(1,2,3,6,6)[18] has exactly one pencil, fibre P(1,1,2,2)[6]
    assert weighted_k3_fibres((1, 2, 3, 6, 6)) == [
        {"pair": (1, 2), "k": 3, "fibre": (1, 1, 2, 2), "degree": 6}
    ]
    for w in [
        (1, 2, 4, 5, 8),
        (1, 2, 4, 6, 7),
        (2, 2, 3, 4, 9),
        (9, 12, 13, 14, 17),
        (10, 11, 13, 16, 25),
    ]:
        assert weighted_k3_fibres(w) == []


def test_toric_sanity_kachru_vafa():
    pts = dual_points_w1((1, 1, 2, 2, 6))
    fib = toric_k3_fibrations(pts)
    assert len(fib) == 1 and fib[0]["rho"] == 1 and fib[0]["off_values"] == [-1, 1]
    assert saturated_quotient_gram(k3_toric_gram(_slice(pts, (1, 0, 0, 0)))) == sp.Matrix([[2]])


def test_p12366_fibration_rank4_with_reducible_fibre():
    pts = dual_points_w1((1, 2, 3, 6, 6))
    assert len(pts) == 10
    fib = toric_k3_fibrations(pts)
    assert fib == [
        {"form": (1, 0, 0, 0), "slice_points": 6, "rho": 4, "off_values": [-2, -1, -1, 1]}
    ]


def test_mirror_9_12_13_14_17_rank6_fibration_is_not_u_d4_minus3():
    pts = newton_points((9, 12, 13, 14, 17))
    assert len(pts) == 12
    fib = {tuple(f["form"]): f for f in toric_k3_fibrations(pts)}
    a = fib[(1, -4, -17, -21)]
    assert a["rho"] == 8 and a["off_values"] == [-1, 1]  # no reducible fibre: rho_inv = 7 - 1 = 6
    inv = lattice_invariants(saturated_quotient_gram(k3_toric_gram(_slice(pts, (1, -4, -17, -21)))))
    assert inv["rank"] == 6 and inv["signature"] == (1, 5) and inv["det"] == -45
    assert inv["smith"] == [1, 1, 1, 1, 3, 15]


def test_cicy_5100_fibres():
    dets = [lattice_invariants(cicy_fibre_lattice(CICY_5100, b))["det"] for b in range(5)]
    ranks = [lattice_invariants(cicy_fibre_lattice(CICY_5100, b))["rank"] for b in range(5)]
    assert ranks == [5, 5, 5, 5, 6]
    assert dets[4] == -112
