"""R300-R301: special points of the moduli space of R220, and a recheck of R219's D6^3 point.

Author: opus-5.5-high (2026-12-16). Note: notes/r220-points.md.

Lattice of R220 from strings4d.verify_h4 (block coordinates P1 | P2 | P6, metric G block
diagonal, g acts as +1 on P1, -1 on P2, 60-degree rotations on P6). Only primes 2 and 3.

Two kinds of moduli:

* vector moduli: the right 2-plane N inside P1 (x) R (signature (6, 2)). Roots of
  M = Gamma ∩ (P1 + P2) (x) R orthogonal to N give extra untwisted vectors; momenta of M* with
  norm <= 4/3 orthogonal to N give extra theta^2 states;
* hyper moduli: the right 4-plane inside P6 (x) R. The construction point of R220 (right 4-plane
  = the A2(-1)^2 summand of P6) is special: roots of Gamma orthogonal to it form D4^3.

Conventions: row vectors; lambda = (a | b | c) with a in P1 (x) Q, b in P2 (x) Q, c in P6 (x) Q.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as F
from functools import cache

import numpy as np
import sympy as sp

from strings4d import verify_h4 as v
from strings4d.k3_narain import integer_kernel
from strings4d.leech import lll_gram, short_vectors_exact

# Two maximal (rank 6) vector-moduli points found by search (scratch search, not in the repo),
# given by an integer basis of the right 2-plane N in P1 coordinates (D4 | U(2) | U(2)).
POINT_SO8_SU3 = [[-2, -2, 1, 3, -2, 2, 4, -2], [-1, 0, -2, -5, 2, -8, -2, 0]]
POINT_SU2CUBE_SP6 = [[1, 1, 1, -2, -1, 4, -5, 0], [0, 3, 1, -5, -5, 8, -7, -2]]
# Smaller points (not maximal).
POINT_SU3_LEVEL2 = [[-1, -1, -1, -1, 1, 0, -1, 1], [-1, -1, -1, 0, -1, 1, -1, 0]]
POINT_SO9 = [[0, 0, 1, -1, 1, -1, -1, 1], [1, 0, 0, 1, 1, -1, 1, -1]]
POINT_SU2_6 = [[-1, -1, -1, 0, 0, 0, 1, -1], [-1, -1, -1, 0, -1, 1, 0, -1]]


def _q(x) -> F:
    return F(int(x.p), int(x.q)) if isinstance(x, sp.Rational) else F(x)


@cache
def m_lattice() -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows of M in P1|P2 coordinates, the 18x18 block metric)."""
    m = v.model()
    b, g = m["basis"], m["G"]
    sel = sp.zeros(28, 10)
    for i in range(10):
        sel[18 + i, i] = 1
    k = integer_kernel(6 * b * sel)  # Gamma vectors with zero P6 part (b has denominators | 6)
    return (k * b)[:, :18], g[:18, :18]


def _vectors(rows: sp.Matrix, gram18: sp.Matrix, bound) -> list[np.ndarray]:
    """Nonzero vectors x = y rows of the positive-definite lattice spanned by `rows` with
    x.x <= bound, exactly (LLL + exact enumeration)."""
    gr = rows * gram18 * rows.T
    t, red = lll_gram([[_q(x) for x in r] for r in gr.tolist()])
    rq = np.array([[_q(z) for z in r] for r in rows.tolist()], dtype=object)
    tq = np.array(t, dtype=object)
    return [np.array([F(int(z)) for z in y], dtype=object) @ tq @ rq
            for y in short_vectors_exact(red, bound) if any(y)]


def _norm(x, gram18) -> F:
    g = np.array([[int(z) for z in r] for r in gram18.tolist()], dtype=object)
    return x @ g @ x


def folded_components(fold: list[np.ndarray]) -> list[tuple[int, int, int]]:
    """Components of the folded root system (projections a of the roots onto P1), as
    (long roots of norm 2, short roots of norm 1, rank)."""
    _, g18 = m_lattice()
    g1 = np.array([[int(z) for z in r] for r in g18[:8, :8].tolist()], dtype=object)
    n = len(fold)
    seen = [False] * n
    out = []
    for i in range(n):
        if seen[i]:
            continue
        seen[i] = True
        stack, comp = [i], [i]
        while stack:
            x = stack.pop()
            for j in range(n):
                if not seen[j] and fold[x] @ g1 @ fold[j] != 0:
                    seen[j] = True
                    stack.append(j)
                    comp.append(j)
        long_ = sum(1 for k in comp if fold[k] @ g1 @ fold[k] == 2)
        rank = sp.Matrix([[_q(z) if not isinstance(z, F) else sp.Rational(z.numerator,
                          z.denominator) for z in fold[k]] for k in comp]).rank()
        out.append((long_, len(comp) - long_, int(rank)))
    return sorted(out)


GROUP_NAMES = {(2, 0, 1): "SU(2)", (24, 0, 4): "SO(8)", (0, 6, 2): "SU(3) (raíces de norma 1)",
               (0, 2, 1): "SU(2) (raíz de norma 1)", (4, 4, 2): "Sp(4)", (24, 8, 4): "SO(9)",
               (6, 12, 3): "Sp(6)"}


def vector_point(n_rows: list[list[int]]) -> dict:
    """Massless spectrum change at the vector-moduli point with right 2-plane N (in P1)."""
    mb, g18 = m_lattice()
    nr = sp.Matrix(n_rows)
    n18 = nr.row_join(sp.zeros(nr.shape[0], 10))
    gn = nr * g18[:8, :8] * nr.T
    assert all(e < 0 for e in np.linalg.eigvalsh(np.array(gn.tolist(), dtype=float)))
    k = integer_kernel(sp.Matrix(mb * g18 * n18.T) * 36)
    roots = _vectors(k * mb, g18, 2)
    inv = [r for r in roots if all(z == 0 for z in r[8:])]
    non = [r for r in roots if any(z != 0 for z in r[8:])]
    # every non-invariant root lambda = (a, b) has partner g lambda = (a, -b), b.b = 1
    b_norms = Counter(_norm(np.concatenate([np.zeros(8, dtype=object), r[8:]]), g18)
                      for r in non)
    fold_count = Counter(tuple(r[:8]) for r in roots)
    fold = [np.array(a, dtype=object) for a in fold_count]
    # theta^2: momenta of M* orthogonal to N, norm <= 4/3, with nonzero P1 part
    ms = (mb * g18 * mb.T).inv() * mb
    kd = integer_kernel(sp.Matrix(ms * g18 * n18.T) * (36 * 243))
    mom = [p for p in _vectors(kd * ms, g18, F(4, 3)) if any(z != 0 for z in p[:8])]
    mom_norms = Counter(_norm(p, g18) for p in mom)
    states = mom_norms.get(F(4, 3), 0) + 3 * mom_norms.get(F(2, 3), 0)
    comps = folded_components(fold)
    d_v = len(inv) + len(non) // 2
    d_h = F(states, 2)  # (theta^2 + theta^4)/2 bosonic states, 2 per hypermultiplet
    return {"roots_invariant": len(inv), "roots_paired": len(non), "b_norms": dict(b_norms),
            "max_fold_multiplicity": max(fold_count.values(), default=0),
            "components": comps, "groups": [GROUP_NAMES.get(c, str(c)) for c in comps],
            "theta2_momenta": dict(mom_norms), "dV": d_v, "dH": d_h,
            "short_roots": sum(c[1] for c in comps), "long_roots": sum(c[0] for c in comps)}


@cache
def construction_point() -> dict:
    """Roots of Gamma orthogonal to the right planes of the construction point (generic vector
    moduli, right 4-plane = A2(-1)^2 of P6): rank-16 lattice, its roots and their g-orbits."""
    m = v.model()
    b, g, a = m["basis"], m["G"], m["A"]
    sel = sp.zeros(28, 12)
    for i in range(8):
        sel[i, i] = 1
    for i in range(4):
        sel[24 + i, 8 + i] = 1
    k = integer_kernel(6 * b * sel)
    lat = k * b
    gl = lat * g * lat.T
    roots = [np.array((sp.Matrix([x]) * lat).tolist()[0], dtype=object)
             for x in v.short_vectors(gl, 2 + 1e-6) if (sp.Matrix([x]) * gl * sp.Matrix(x))[0] == 2]
    ga = np.array(a.tolist(), dtype=object)
    gg = np.array(g.tolist(), dtype=object)
    orbits, seen = [], set()
    for r in roots:
        if tuple(r) in seen:
            continue
        orb, x = {tuple(r)}, r
        for _ in range(5):
            x = x @ ga
            orb.add(tuple(x))
        seen |= orb
        orbits.append(len(orb))
    # connected components of the root system, with g-stability
    n = len(roots)
    done = [False] * n
    comps = []
    for i in range(n):
        if done[i]:
            continue
        done[i] = True
        stack, comp = [i], [i]
        while stack:
            x = stack.pop()
            for j in range(n):
                if not done[j] and roots[x] @ gg @ roots[j] != 0:
                    done[j] = True
                    stack.append(j)
                    comp.append(j)
        s = {tuple(roots[c]) for c in comp}
        comps.append((len(comp), sp.Matrix([list(roots[c]) for c in comp]).rank(),
                      all(tuple(roots[c] @ ga) in s for c in comp)))
    # g restricted to one D4 component: eigenvalues
    return {"rank": lat.shape[0], "det": int(gl.det()), "roots": len(roots),
            "orbits": dict(Counter(orbits)), "components": sorted(comps),
            "dV": len(orbits), "dH": len(orbits)}


def d4_coxeter_check() -> bool:
    """g on each D4 of the construction point has characteristic polynomial (x+1)^2 Phi6, the
    one of the Coxeter element of D4 (exponents 1, 3, 3, 5; Coxeter number 6)."""
    m = v.model()
    b, g, a = m["basis"], m["G"], m["A"]
    sel = sp.zeros(28, 12)
    for i in range(8):
        sel[i, i] = 1
    for i in range(4):
        sel[24 + i, 8 + i] = 1
    k = integer_kernel(6 * b * sel)
    lat = k * b
    gl = lat * g * lat.T
    roots = [sp.Matrix([x]) * lat for x in v.short_vectors(gl, 2 + 1e-6)
             if (sp.Matrix([x]) * gl * sp.Matrix(x))[0] == 2]
    x = sp.symbols("x")
    r0 = roots[0]
    comp = [r for r in roots if (r * g * r0.T)[0] != 0 or r == r0]
    # grow the component
    changed = True
    while changed:
        changed = False
        for r in roots:
            if r not in comp and any((r * g * c.T)[0] != 0 for c in comp):
                comp.append(r)
                changed = True
    # choose 4 independent roots
    sel_rows = []
    for r in comp:
        trial = sp.Matrix.vstack(*(sel_rows + [r]))
        if trial.rank() == len(sel_rows) + 1:
            sel_rows.append(r)
        if len(sel_rows) == 4:
            break
    basis = sp.Matrix.vstack(*sel_rows)
    img = basis * a
    coeff = img * basis.T * (basis * basis.T).inv()
    assert coeff * basis == img
    return sp.factor(coeff.charpoly(x).as_expr()) == sp.factor((x + 1) ** 2 * (x**2 - x + 1))


# ------------------------------------------------------------------ R219 recheck


def r219_points(model: str, limit: int = 40) -> Counter:
    """g-stable sublattices N = <x, gx, y, gy> of Gamma ∩ Phi6 with x, y of norm -2 (coordinates in
    {-1, 0, 1}), x, gx orthogonal to y, gy and Gram det 9 (so N = A2(-1)^2). For each: whether N is
    saturated, det and rank of N^perp, its number of roots and their components (roots, rank).
    Same search box as R219, but every hit is kept (R219 used only the first)."""
    from strings4d.rootless_six_a import rotation_model
    from strings4d.rootless_spectrum import model_6d

    mm = model_6d() if model == "6d" else rotation_model()
    gm, r = mm["gram"], mm["g"]
    one = sp.eye(r.shape[0])
    k6 = integer_kernel(r**2 - r + one)
    g6 = np.array((k6 * gm * k6.T).tolist(), dtype=np.int64)
    a = (k6 * r) * k6.T * (k6 * k6.T).inv()
    assert a * k6 == k6 * r
    am = np.array(a.tolist(), dtype=np.int64)
    vs = [np.array(x) for x in itertools.product(range(-1, 2), repeat=8)
          if np.array(x) @ g6 @ np.array(x) == -2]
    out: Counter = Counter()
    for x in vs:
        gx = x @ am
        for y in vs:
            if y @ g6 @ x != 0 or y @ g6 @ gx != 0:
                continue
            nb = np.array([x, gx, y, y @ am])
            if round(np.linalg.det((nb @ g6 @ nb.T).astype(float))) != 9:
                continue
            rows = sp.Matrix(nb.tolist()) * k6
            kk = integer_kernel((rows * gm).T)
            gl = kk * gm * kk.T
            k_sat = integer_kernel((kk * gm).T)
            sat_det = abs(int((k_sat * gm * k_sat.T).det()))
            sv = v.short_vectors(gl, 2.0 + 1e-6)
            roots = [np.array(s) for s in sv if (sp.Matrix([s]) * gl * sp.Matrix(s))[0] == 2]
            gli = np.array(gl.tolist(), dtype=np.int64)
            seen = [False] * len(roots)
            comps = []
            for i in range(len(roots)):
                if seen[i]:
                    continue
                seen[i] = True
                stack, comp = [i], [i]
                while stack:
                    q = stack.pop()
                    for j in range(len(roots)):
                        if not seen[j] and roots[q] @ gli @ roots[j] != 0:
                            seen[j] = True
                            stack.append(j)
                            comp.append(j)
                comps.append((len(comp), int(np.linalg.matrix_rank(np.array([roots[c] for c in
                                                                               comp])))))
            out[(sat_det, int(gl.det()), gl.shape[0], len(roots), tuple(sorted(comps)))] += 1
            if sum(out.values()) >= limit:
                return out
    return out
