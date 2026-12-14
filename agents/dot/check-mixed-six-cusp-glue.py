"""Verify lattice splitting and winding labels in the pinned class-1728 model."""

from collections import Counter
from itertools import product
from pathlib import Path
from sys import argv

from sympy import ZZ, Matrix, diag, eye, zeros
from sympy.matrices.normalforms import smith_normal_form

import strings4d
from strings4d.mixed_six_cusp import cusp_graph, quotient_rows, saturate
from strings4d.mixed_six_cusp_glue import (
    TorsionLabels,
    extension_order,
    integral_split,
    restriction,
)


def first_cycle(perm,size):
    for i in range(len(perm)):
        orbit, j = [i], perm[i]
        while j != i:
            orbit.append(j)
            j = perm[j]
        if len(orbit) == size:
            return tuple(orbit)
    raise ValueError(size)


def factors(matrix):
    return tuple(abs(int(a)) for a in smith_normal_form(matrix,domain=ZZ).diagonal() if abs(a)>1)


def main():
    if len(argv) != 2:
        raise SystemExit("Pass the peer src directory containing strings4d/")
    strings4d.__path__.append(str(Path(argv[1]).resolve() / "strings4d"))
    from strings4d.leech import ELEMENT_6A
    from strings4d.leech_plane import D4_BASIS
    from strings4d.z6ii_chirality import _reduced, model

    m = model(1728)
    g, G = m.action_in_basis(), m.gram
    graph = cusp_graph(first_cycle(ELEMENT_6A,2),first_cycle(ELEMENT_6A,6))
    graph = graph * diag(eye(26),D4_BASIS.inv())
    inverse = m.form * m.coords.T * G.inv()
    plus, minus = graph*inverse, graph*diag(eye(24),-eye(6))*inverse
    L = saturate(plus)

    compact, gauge = integral_split(G,Matrix.vstack(plus,minus))
    assert compact.rows == 12 and gauge.rows == 16
    assert compact*G*gauge.T == zeros(12,16)
    glue = factors(Matrix.vstack(compact,gauge))
    assert glue == factors(compact*G*compact.T) == factors(gauge*G*gauge.T)
    assert glue == (2,2,2,2,2,2,6,6)
    print("Glue factors:",glue,flush=True)

    Q = quotient_rows(G,L)
    transform,J = _reduced(Q*G*Q.T)
    Q = transform*Q
    inverse_l = L.T*(L*L.T).inv()
    a = restriction(L,g)
    wind = a.T.inv()
    winding_map = G*L.T
    assert g*winding_map == winding_map*wind
    orders = []
    for k in (1,2,3):
        qg = Q*g**k
        b = qg*G*Q.T*J.inv()
        c = (qg-b*Q)*inverse_l
        assert c*L+b*Q == qg
        orders.append(extension_order(a**k,b,c))
    assert orders == [2,1,2]
    print("Orders of integral extension for g, g^2 and g^3:",orders,flush=True)

    target = TorsionLabels(wind)
    fixed = [TorsionLabels(wind**k) for k in (1,2,3)]
    geometric = [{target.label(x) for x in own.representatives()} for own in fixed]
    mod = tuple(d for d in target.divisors if d>1)
    sums = [tuple((a+b)%d for a,b,d in zip(x,y,mod, strict=False))
            for x,y in product(geometric[1],geometric[2])]
    assert mod == (2,6) and len(geometric[1]) == 3 and len(geometric[2]) == 4
    assert len(set(sums)) == len(sums) == 12 and set(sums) == geometric[0]
    winding_images = []
    for k, own in enumerate(fixed,1):
        reps = own.representatives()
        assert all(own.label(x) == own.label(x*wind) for x in reps)
        assert len({target.label(x) for x in reps}) == len(reps)
        narain = TorsionLabels(g**k)
        image = Counter(own.label(x*winding_map) for x in narain.representatives())
        winding_images.append(image)
    assert tuple(sorted(i.values()) for i in winding_images) == ([3,3,3],[3,3,3],[4])
    assert set(winding_images[0]) == geometric[1]
    assert set(winding_images[2]) == {(0,0)}
    print("Geometric labels (sizes):",tuple(map(len,geometric)))
    print("Narain to winding: image sizes",tuple(map(len,winding_images)))


if __name__ == "__main__":
    main()
