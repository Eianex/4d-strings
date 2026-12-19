"""GL(2) support of a finite neutral trajectory jet."""

from itertools import product

import sympy as sp
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_quadratic import certificate, simp
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_w5_matched_triangles import EXT


def check(A, fs, jets, verbose=True):
    # U = span(x,K), Z = ker(y) inside P.
    x = A[:3, 3].col_join(sp.zeros(1, 1))
    R = sp.Matrix.hstack(
        x, sp.eye(4)[:, 3], *(z.col_join(sp.zeros(1, 1)) for z in A[3, :3].nullspace())
    )
    L = sp.Matrix([[R.extract(i, j).det() for j in EXT] for i in EXT])
    RI = R.inv()
    vf = [[RI * f for f in fs]]
    for d in jets:
        for k in (0, 1):
            N = sp.Matrix(4, 4, [d[40 + 2 * i + k] for i in range(16)])
            M = simp(RI * N * R)
            assert not any(M[:2, 2:]) and not any(M[2:, :2])
            assert M[2:, 2:] == M[2, 2] * sp.eye(2)
        assert not any(simp((d[36:40, :].T * L)[:, :2]))
        vf.append([simp(RI * d[4 * i : 4 * i + 4, :]) for i in range(9)])

    for m in range(len(vf)):
        T = {}
        for ix in product(range(4), repeat=3):
            T[ix] = sum(
                sp.prod(vf[r[j]][t[j]][ix[j]] for j in range(3))
                for t, r in product(orders(), product(range(m + 1), repeat=3))
                if sum(r) == m
            )
        # Every antisymmetrization on two Z slots vanishes, also with
        # all three slots in Z. Hence no det or det tensor Z projection.
        dif = []
        for k, u in product(range(3), range(4)):
            i, j = [a for a in range(3) if a != k]
            ix = [0, 0, 0]
            ix[k], ix[i], ix[j] = u, 2, 3
            jx = ix.copy()
            jx[i], jx[j] = 3, 2
            dif.append(T[tuple(ix)] - T[tuple(jx)])
        assert not any(simp(sp.Matrix(dif)))
        if verbose:
            print("GL(Z) mass type absent from flavor jet", m, flush=True)


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    check(data[0], data[2], [args[0], D2, D3])
