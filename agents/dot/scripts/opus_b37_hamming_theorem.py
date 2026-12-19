"""Exact certificates for the H1/D1=3 Hamming theorem (Opus 8abc584).

The general proof uses the rank-six level-three theta series and is in
OPUS-B37-HAMMING-TEOREMA.md. Here check its lattice, shifts and implications
on representative Niemeier models without a modular-spectrum scan.
"""

from collections import Counter
from itertools import combinations, product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ

# isort: split
from strings4d import front_b25 as b25

# isort: split
from strings4d import front_b37 as b37

# isort: split
from strings4d import z6ii_chirality as zc

# isort: split
from strings4d.niemeier_completion import massless_untwisted_roots

A2 = sp.Matrix([[2, -1], [-1, 2]])
G = sp.diag(A2, A2, A2)


def root_basis(gram):
    roots = [r for r, n in zc.shifted_vectors(gram, sp.zeros(1, 6), 2) if n == 2]
    assert len(roots) == 18
    rest = list(roots)
    simple = []
    while rest:
        u = rest[0]
        v = next(r for r in rest if (u * gram * r.T)[0] == -1)
        component = [r for r in rest if (u * gram * r.T)[0] or (v * gram * r.T)[0]]
        assert len(component) == 6
        simple.extend((u, v))
        rest = [r for r in rest if r not in component]
    t = sp.Matrix.vstack(*simple)
    assert t * gram * t.T == G and abs(t.det()) == 1
    return t


def model(label, m, orbits=True):
    print("start", label, flush=True)
    b, i = zc.invariant_basis(m, 1)
    assert i.det() == 1728
    d = smith_normal_form(i, domain=ZZ)
    assert sorted(abs(d[j, j]) for j in range(6)) == [2, 2, 2, 6, 6, 6]
    gram = 6 * i.inv()
    assert all(x.is_Integer for x in gram) and all(gram[j, j] % 2 == 0 for j in range(6))
    assert all(x.is_Integer for x in 3 * gram.inv())
    if hasattr(m, "g_cubed_even"):
        assert m.g_cubed_even()
    t = root_basis(gram)
    print("I smith", list(d.diagonal()), "L=A2^3, det T", t.det(), flush=True)
    cosets = zc.shift_cosets(m)
    assert len(cosets) == 9
    for key, a in cosets.items():
        h = sp.Matrix([a]) * i / 6 * t.inv()
        nonzero = sum(any(x % 1 for x in h[2 * j : 2 * j + 2]) for j in range(3))
        assert nonzero == (3 if any(key) else 0)
        if nonzero:
            charges = zc.g_sector_charges(m, a)
            assert len(charges) == 27
            # The exact basis identifies the Cartesian product directly.
            q = [sp.Matrix([u]) * t.inv() for u in charges]
            lines = [{tuple(v[2 * j : 2 * j + 2]) for v in q} for j in range(3)]
            assert all(len(s) == 3 for s in lines)
            assert {tuple(v) for v in q} == {a + b + c for a, b, c in product(*lines)}
            for s in lines:
                rows = [sp.Matrix([u]) for u in s]
                assert all(
                    (u * A2 * v.T)[0] == (sp.Rational(2, 3) if u == v else -sp.Rational(1, 3))
                    for u in rows
                    for v in rows
                )
    print("nine shift cosets; eight exact Hamming shells", flush=True)
    if orbits:
        # Orthogonal orbit currents have coroot along c, including if
        # extra zero-charge Cartans are present. A projection of norm
        # 2/ell with ell<6 is therefore forbidden for each chiral coset.
        form, w = m.left_form, m.element
        ct = Counter()
        for a, k in massless_untwisted_roots(m):
            a = sp.Matrix([a])
            vals = [(a * w**j * form * a.T)[0] for j in range(k)]
            p2 = sum(vals) / k
            orth = all(v == 0 for v in vals[1:])
            ct[(k, p2, orth)] += 1
        print("root orbits (length,c2,orthogonal)", dict(ct), flush=True)


def grid():
    # Coordinates of the triangle in A2 root units scaled by 3. In
    # these units dot products on q use G/54 (sqrt6 and /3).
    w = ((2, 1), (-1, 1), (-1, -2))
    q = [sp.Matrix([a + b + c]) for a, b, c in product(w, repeat=3)]
    assert all((v * G * v.T)[0] == 18 for v in q)
    diff = {tuple(a - b) for a, b in combinations(q, 2)}
    diff |= {tuple(-v for v in c) for c in diff}
    hist = Counter()
    for c in diff:
        c = sp.Matrix([c])
        n = (c * G * c.T)[0]
        m = [2 * (v * G * c.T)[0] / n for v in q]
        k = n // 18
        assert k in (1, 2, 3)
        assert all(v.is_Integer for v in m) == (k == 1)
        if k > 1:
            assert sp.Rational(1, k) in m
        hist[k] += 1
    assert hist == {1: 18, 2: 108, 3: 216}
    print("only 18 single-line roots have integral coroot weights", hist, flush=True)


if __name__ == "__main__":
    grid()
    model("M24", b37.a1_model())
    model("M12 DL1", b37.a2_model(0))
    model("M12 DL3", b37.a2_dl3_model())
    model("D4^6", b25.d4_6_model())
    model("Leech", zc.model(1728), orbits=False)
