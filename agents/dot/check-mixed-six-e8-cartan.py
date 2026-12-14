"""Gauge Ward and shell test on the class-1728 Leech model in this branch."""

from collections import Counter

import numpy as np
from sympy import Matrix, Rational, diag, eye, ilcm, zeros
from sympy.matrices.normalforms import hermite_normal_form

from strings4d.leech import ELEMENT_6A
from strings4d.leech_plane import D4_BASIS
from strings4d.mixed_six_cusp import cusp_graph, quotient_rows, root_rows, saturate
from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_e8_cartan import (
    common_fixed_projector,
    conserving_triples,
    shifted_norm_shell,
    standard_shift,
)
from strings4d.mixed_six_gauge_lift import partition_roots
from strings4d.mixed_six_neutral import GRAM3, SHIFT3, shifted_shell
from strings4d.z6ii_chirality import (
    _int_row_reduce,
    _reduced,
    invariant_basis,
    model,
    shift_cosets,
)


def cycle(perm, size):
    for i in range(len(perm)):
        orbit, j = [i], perm[i]
        while j != i:
            orbit.append(j)
            j = perm[j]
        if len(orbit) == size:
            return tuple(orbit)
    raise ValueError(size)


def main():
    m = model(1728)
    G, g = m.gram, m.action_in_basis()
    graph = cusp_graph(cycle(ELEMENT_6A, 2), cycle(ELEMENT_6A, 6)) * diag(eye(26), D4_BASIS.inv())
    inverse = m.form * m.coords.T * G.inv()
    L = saturate(graph * inverse)
    Q = quotient_rows(G, L)
    t, J = _reduced(Q * G * Q.T)
    Q = t * Q
    A = Q * g * G * Q.T * J.inv()
    parts = partition_roots(J, root_rows(J))
    e8 = None
    for part in parts:
        rows = hermite_normal_form(Matrix(part).T).T
        a = restriction(rows, A)
        if a**3 != eye(8):
            e8 = (a, rows * Q, rows * J * rows.T)
    a, qe, gram = e8
    roots = root_rows(gram)
    project = common_fixed_projector(a)
    w = standard_shift(a, gram, roots)
    assert (w * gram * w.T)[0] == Rational(11, 18)
    assert not any(w * project)
    assert all(x.is_integer for x in 6 * w)

    # Reference trace of the isolated E8 adjoint, using sixth-root exponents.
    # This sanity check does not assume equality of two unflavored characters.
    basis_powers = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))

    def trace(phases, inc=0):
        s, t = inc, 0
        for phase in phases:
            x, y = basis_powers[int(6 * phase) % 6]
            s += x
            t += y
        return s, t

    def phase(q, V):
        return (q * gram * V.T)[0] % 1

    U, _ = invariant_basis(m, 1)
    K, KG = invariant_basis(m, 2)
    D = KG.inv() * K
    den = ilcm(*[x.q for x in D[:, 24:]])
    _, u, r = _int_row_reduce(np.array((den * D[:, 24:]).tolist(), dtype=object))
    p = Matrix(u[r:]) * D
    t, j = _reduced(p * m.form * p.T)
    p = t * p
    assert 3 * j == Matrix(GRAM3)

    def pr(row):
        return row * inverse * G * qe.T * gram.inv()

    pairs = Counter()
    for shift in shift_cosets(m).values():
        h = Matrix([shift]) * U / 6
        V = w + pr(h)
        assert all(x.is_integer for x in 6 * V)
        expected = ((0, 0), (-4 if any(shift) else 14, 0), (24, 0))
        for k, wanted in enumerate(expected, 1):
            assert trace((phase(Matrix([r]), k * V) for r in roots), 8) == wanted
        if not any(shift):
            continue
        center = 2 * h * m.form * p.T * j.inv()
        (signs,) = [
            s
            for s, z in SHIFT3.items()
            if tuple(Rational(x, 3) for x in z) == tuple(x % 1 for x in center)
        ]
        ss = [
            shifted_norm_shell(gram, k * V, n)
            for k, n in ((1, Rational(13, 18)), (2, Rational(8, 9)), (3, Rational(1, 2)))
        ]
        assert list(map(len, ss)) == [3, 9, 2]

        for r, _ in shifted_shell(signs):
            v = Matrix([r]) * p
            if v * m.form * graph.T != zeros(1, 6):
                continue
            p1 = pr(-(v + v * m.action()) / 2)
            p2 = pr(v)
            assert (p1 * gram * p1.T)[0] == Rational(1, 9)
            assert (p2 * gram * p2.T)[0] == Rational(4, 9) and p2 * project == -p1
            q1 = [q for q in ss[0] if q * project == p1]
            q2 = [q for q in ss[1] if q * project == -p1]
            q3 = [q for q in ss[2] if not any(q * project)]
            assert list(map(len, (q1, q2, q3))) == [1, 2, 2]
            assert ((phase(q2[0], V) - phase(q2[1], V)) % 1) == Rational(1, 2)
            (term,) = conserving_triples(q1, q2, q3)
            (other,) = [q for q in q3 if q != term[2]]
            assert (phase(other, V) - phase(term[2], V)) % 1 == Rational(1, 3)
            if shift == (0, 1, 0, 0, 0, 0):
                assert phase(term[2], V) == Rational(5, 6)
            pairs[shift] += 1
    assert sorted(pairs.values()) == [6] * 8
    print("All 48 transported g² momenta: one permitted E8 term after fixed charges.")
    print("The matched g³ ground differs from the other by -1/3 in phase exponent.")


if __name__ == "__main__":
    main()
