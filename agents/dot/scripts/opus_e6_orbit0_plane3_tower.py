"""Exact primitive graviton-momentum lattices for the orbit0 plane3 volume rays.

Run with High's source checkout on PYTHONPATH as in
opus_e6_orbit0_rank7_plane3.py. No threshold extrapolation.
"""
import json
from itertools import combinations
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from strings4d.leech import short_vectors_exact


def verify():
    from e6_orbit5_labels import es, et, fa, f25
    m = es.model(json.loads(es.DATA.read_text())[0])
    G = m.gram
    rest, shift, _ = et.toralise(m)
    old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
    h = sp.Matrix([old.h]) + shift
    _, pair = et.peel(m, 1, m.element[6:12, 6:12], 4)
    conv = m.form * m.coords.T * G.inv()
    one = []
    for x in pair:
        row = sp.zeros(1, 30)
        row[:, 6:12] = x
        one.append(row * conv)
    one = sp.Matrix.vstack(*one)
    A = one - one * rest
    right = sp.zeros(2, 30)
    right[:, 24:] = sp.Matrix.hstack(*((m.theta + sp.eye(6)).T.nullspace())).T
    Ra = right * conv
    Rr = sp.diag(1, -1) * Ra
    a2 = sp.Matrix([[4, -2], [-2, 4]])
    U = sp.Matrix.vstack(A, Rr)
    assert U * G * U.T == sp.diag(a2, -a2)
    assert U * rest == -U and not any(U * G * h.T)

    def integral_intersection(W):
        Z = sp.Matrix.hstack(*W.nullspace())
        den = sp.ilcm(*(x.q for x in Z))
        _, V, r = fa._int_row_reduce((den * Z).tolist())
        N = sp.Matrix(V[r:])
        assert N.rows == W.rows and not any(N * Z)
        return N

    def majorant(W):
        P = W * m.coords
        return P[:, :24] * m.form[:24, :24] * P[:, :24].T - P[:, 24:] * m.form[24:, 24:] * P[:, 24:].T

    def shell(B, bound):
        den = sp.ilcm(*(x.q for x in B))
        return [sp.Matrix([u]) for u in short_vectors_exact((den * B).applyfunc(int).tolist(),
                                                            int(den * bound)) if any(u)]

    L = integral_intersection(U)
    g, maj = L * G * L.T, majorant(L)
    assert g.det() == maj.det() == 144
    short = [v for v in shell(maj, 8) if not (v * g * v.T)[0]]
    assert len(short) == 36 and all((v * maj * v.T)[0] == 8 for v in short)
    planes = {}
    for v, w in combinations(short, 2):
        if (v * g * w.T)[0] or sp.Matrix.vstack(v, w).rank() != 2:
            continue
        N = integral_intersection(sp.Matrix.vstack(v, w) * L)
        planes[tuple(hermite_normal_form(N.T))] = N
    assert len(planes) == 12
    chosen = integral_intersection(A - Rr)
    assert tuple(hermite_normal_form(chosen.T)) in planes
    for N in planes.values():
        assert not any(N * G * N.T) and N * rest == -N and not any(N * G * h.T)
        gram = majorant(N) / 2
        # The primitive intersection with the full lattice, NOT half-lattice
        # vectors used in the threshold charge-coset sum.
        assert gram.det() == 12
        roots = shell(gram, 4)
        assert len(roots) == 6 and all((v * gram * v.T)[0] == 4 for v in roots)
        # Exact unimodular basis with Gram A2(2).
        assert any(abs(sp.Matrix.vstack(v,w).det()) == 1
                   and (v * gram * w.T)[0] == -2 for v,w in combinations(roots,2))
    print("full lattice: 36 shortest null vectors, 12 planes; each primitive momentum Gram A2(2)")
    print("under pR -> pR/sqrt(V): first pR^2 = 4/V, six momenta, three +/- graviton orbits")
    assert sp.Rational(4, 64) == sp.Rational(1, 16)


if __name__ == "__main__":
    verify()
