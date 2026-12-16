"""R300-R301: special points of R220 and recheck of R219's D6^3 point (notes/r220-points.md)."""

from fractions import Fraction as F

from strings4d import r220_points as p


def test_construction_point_is_a_higgs_point():
    """R300 (hyper moduli): at the construction point (right 4-plane = A2(-1)^2 of P6) the roots
    of Gamma orthogonal to the right planes form D4^3, each D4 g-stable with g acting as its
    Coxeter element; 12 orbits of 6 roots give 12 vectors and 12 hypers: n_H - n_V unchanged."""
    c = p.construction_point()
    assert c["rank"] == 16 and c["roots"] == 72 and c["orbits"] == {6: 12}
    assert c["components"] == [(24, 4, True)] * 3
    assert c["dV"] == c["dH"] == 12
    assert p.d4_coxeter_check()


def test_vector_moduli_points():
    """R300 (vector moduli): extra vectors = roots of the folded algebra; extra theta^2 hypers =
    its short roots. So n_H - n_V drops by the number of long roots (Coulomb branch)."""
    so8 = p.vector_point(p.POINT_SO8_SU3)
    assert so8["components"] == [(0, 6, 2), (24, 0, 4)]  # SU(3) with norm-1 roots x SO(8)
    assert so8["b_norms"] == {F(1): 12} and so8["max_fold_multiplicity"] == 2
    assert so8["theta2_momenta"] == {F(4, 3): 12}
    assert so8["dV"] == 30 and so8["dH"] == 6
    assert so8["dH"] == so8["short_roots"] and so8["dV"] == so8["short_roots"] + so8["long_roots"]
    su3 = p.vector_point(p.POINT_SU3_LEVEL2)
    assert su3["components"] == [(0, 6, 2)] and su3["dV"] == 6 and su3["dH"] == 6


def test_r219_d6_cubed_point():
    """R301: the first g-stable A2(-1)^2 of the R219 search box in the 6D model is saturated,
    its complement has rank 20 and det 9, and 180 roots in three D6 (60 roots, rank 6)."""
    out = p.r219_points("6d", limit=1)
    assert out == {(9, 9, 20, 180, ((60, 6), (60, 6), (60, 6))): 1}
