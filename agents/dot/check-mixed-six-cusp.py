"""Exact check at the pinned Leech candidate. Pass the peer src directory."""

from pathlib import Path
from sys import argv

import numpy as np
from sympy import Matrix, Rational, diag, eye, ilcm, zeros

import strings4d
from strings4d.mixed_six_cusp import (
    cusp_graph,
    quotient_rows,
    root_components,
    root_rows,
    saturate,
)
from strings4d.mixed_six_neutral import GRAM3, SHIFT3, shifted_shell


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
    if len(argv) != 2:
        raise SystemExit("Pass the peer src directory containing strings4d/")
    strings4d.__path__.append(str(Path(argv[1]).resolve() / "strings4d"))
    from strings4d.leech import ELEMENT_6A
    from strings4d.leech_plane import D4_BASIS
    from strings4d.z6ii_chirality import (
        _int_row_reduce,
        _reduced,
        invariant_basis,
        model,
        shift_cosets,
    )

    m = model(1728)
    g = m.action_in_basis()
    graph = cusp_graph(cycle(ELEMENT_6A,2),cycle(ELEMENT_6A,6))
    graph *= diag(eye(26),D4_BASIS.inv())
    assert graph * m.form * graph.T == zeros(6)
    coord = graph * m.form * m.coords.T * m.gram.inv()
    assert coord * m.coords == graph
    null = saturate(coord)
    assert null.rows == 6 and Matrix.vstack(null,null*g).rank() == 6
    q = quotient_rows(m.gram,null)
    gram = q * m.gram * q.T
    basis, gram = _reduced(gram)
    q = basis * q
    a = q * g * m.gram * q.T * gram.inv()
    assert gram.det() == 1 and a * gram * a.T == gram and a**6 == eye(16)
    assert a.trace() == 2  # g cannot exchange the two E8 factors
    roots = root_rows(gram)
    assert root_components(gram,roots) == ((240,8),(240,8))
    print("Cusp gauge: E8 + E8. Gauge polynomial:", a.charpoly().as_expr().factor())

    # Momentum coordinates of the shell already enumerated in mixed_six_neutral.
    fixed, _ = invariant_basis(m,1)
    g2, g2gram = invariant_basis(m,2)
    dual = g2gram.inv() * g2
    right = dual[:,24:]
    den = ilcm(*[v.q for v in right])
    _,u,r = _int_row_reduce(np.array((den*right).tolist(), dtype=object))
    p = Matrix(u[r:]) * dual
    basis, gram = _reduced(p * m.form * p.T)
    p = basis * p
    assert 3*gram == Matrix(GRAM3)

    for a0 in shift_cosets(m).values():
        if not any(a0):
            continue
        h = Matrix([a0])*fixed/6
        assert h*m.form*graph.T == zeros(1,6)
        shift = 2*h*m.form*p.T*gram.inv()
        residue = tuple(v % 1 for v in shift)
        signs, = [s for s,z in SHIFT3.items() if tuple(Rational(x,3) for x in z)==residue]
        shell = [Matrix([c])*p for c,n in shifted_shell(signs) if n==Rational(2,3)]
        assert len(shell) == 12
        kept = [v for v in shell if v*m.form*graph.T==zeros(1,6)]
        assert len(kept) == 6 and all(v*m.action() in kept for v in kept)
        charges = {tuple(-(v+v*m.action())/2) for v in kept}
        assert len(charges) == 3
        for c in charges:
            p1 = Matrix([c])
            assert p1*m.action() == p1 and p1[:,24:] == zeros(1,6)
            assert (p1*m.form*p1.T)[0] == Rational(1,3)
            assert all(x.is_integer for x in (p1-h)*m.form*fixed.T)
        print(a0, "Massless along the radius boost: 3 charges, 6 g^2 momenta.")


if __name__ == "__main__":
    main()
