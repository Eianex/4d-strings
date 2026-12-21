"""Coefficient-independent F9 spectator controls for the unequal-star F8 family."""

import sympy as sp
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative, variations
from opus_b46_su9_star_f9 import spectators
from opus_b46_su9_star_quadratic import certificate, dm
from opus_b46_su9_w5_matched_triangles import EXT


def exterior_frame(A):
    x = A[:3, 3].col_join(sp.zeros(1, 1))
    R = sp.Matrix.hstack(
        x, sp.eye(4)[:, 3], *(v.col_join(sp.zeros(1, 1)) for v in A[3, :3].nullspace())
    )
    L = sp.Matrix([[R.extract(i, j).det() for j in EXT] for i in EXT])
    return R, L


def shifts(A, Q, v):
    # The canonical F8 solution uses the F7 particular correction and
    # a null adjustment so its F8 source projects into Im H5.
    _, _, names, _, db, coords, _, _, _, nfix = v
    delta = (dm(db) * dm(coords) + dm(Q) * dm(nfix)).to_Matrix()
    assert len(names) == 104 and names[100:] == [("heavy", k) for k in range(4)]
    _, L = exterior_frame(A)
    # P5 A3^-1 yields a covector of det(Z)^-1 type, not an arbitrary
    # row. Coordinates 2,3 in this exterior frame both contain Λ²Z.
    selector = L.inv().T[:, 2:]
    dphys = (dm(delta[:, 100:]) * dm(selector)).to_Matrix()
    space = delta[:, :100].row_join(dphys)
    _, direct = dm(delta[:, :100]).rref()
    assert len(direct) == dm(space).rank() == 5 and dm(dphys).rank() == 1
    print("physical W7 shifts of d2: five direct basis directions, heavy adds none")
    return space[:, list(direct)]


def check(data, args, D2, D3, v):
    A, B, fs, *_ = data
    d, _, _, _, _, Q, _ = args
    basis = shifts(A, Q, v)
    for k in range(basis.cols):
        # The W6 third jet is affine in d2 and d3 at fixed d1.
        # Its d3 coefficient is the identically zero first derivative
        # of the symmetrized polynomial. The W8 first jet only uses d1.
        spectators(A, B, fs, d, D2 + basis[:, k], D3)
    print("all five neutral W7 F8 variations preserve the spectator F9 equations")


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    v = variations(*data, *args)
    check(data, args, D2, D3, v)
