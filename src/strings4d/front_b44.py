"""Front B-44: where the antiquarks would have to come from, and why they do not come.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-44.md (R2120-R2127). Issue #606.
Continues front_b42 (R2040-R2045: the colour-triality lock) and front_b39 (R1980-R1987: the
D_1 = 3 colour model in N(D4^6)); uses the trick of front-b-33/34 (a second generator
k = theta^3 acting on the left movers only).

1. Scan (R2120). The net chirality of the theta^2 / theta^4 pair at every charge, for the 12
   D_1 = 3 planes of omega.(2 3)(4 5) (R1982) and the 10 planes of the 1.2.3 element (R2040), in
   every chiral coset (exact engine, sectors 2 and 4 only).
2. Lock for a bigger group (R2121). For G = <theta> x <k>, k any element of order prime to 3
   acting on the left movers and fixing I = U(1)^6, the colour triality of sector theta^j k^l is
   j t_1: triality is a homomorphism G -> Z/3 and k has order 2. k does not touch the right movers,
   so sector theta^j k^l has the helicities of theta^j. Left-handed antitriplets: only j = 2.
3. Norm bound (R2122). The left vacuum energy of a twist with complex eigen-angles phi is
   -1 + sum phi (1 - phi) / 2 over the moving complex directions (24 real left bosons). theta^2 k
   with k = theta^3_L twists the left movers by w^5, energy -1/6: massless charges have norm
   exactly 1/3. In the line coordinates of front_b39 (u = weights of norm 1/9, n = x1 + x2) the
   class I* + 2h is {n_i = 2 mod 3 on all three lines}, whose norm-1/3 vectors are exactly -S27.
   A u^c (colour 3bar, SU(2)_L singlet, Y = -2/3) needs the weak-line component 2 u^3 (norm 4/9),
   so norm >= 2/3: impossible there.
4. Engine (R2123). k = theta^3_L must carry the shift 3h (on untwisted states it is then theta^3
   and keeps colour; without it the colour roots are projected out). The cyclic orbifolds
   <theta^2 k> = (w^5, theta_R^2, 5h) and <theta k> = (w^4, theta_R, 4h) are consistent. Every
   sector of G = <theta> x <k> is a subspace of the same sector of a cyclic subgroup containing it:
   theta^2 of G is empty, theta k of G is empty, and theta^2 k of G lies in 9 charges x 3 copies,
   -(u_c + u_C + u_ab^b0) with one abelian value b0, whatever the Bakalov-Kac phases (front_b34)
   and the discrete torsion. So all SU(2)_L-singlet antitriplets share one hypercharge (R2124):
   u^c and d^c cannot both appear.
5. Involutions (R2125): theta^3_L is the only left involution of the code group (times signs)
   commuting with omega.(2 3)(4 5) and fixing its fixed space.

Coordinates as in front_b39 / front_b42.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr

import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b39 as f39

HALF = Fr(1, 2)


# ---------------------------------------------------------------- R2120: theta^2 / theta^4 scan

def pair_net(orb, sectors=(2, 4)) -> dict[tuple, int]:
    """{charge: #(h = -1/2) - #(h = +1/2)} summed over the given sectors (non-zero entries)."""
    net: Counter = Counter()
    for k in sectors:
        for (ch, r, _), n in orb.sector(k).items():
            if r[0] == -HALF:
                net[ch] += n
            elif r[0] == HALF:
                net[ch] -= n
    return {q: n for q, n in net.items() if n}


def d4_planes() -> list:
    """The 12 rootless D_1 = 3 planes of omega.(2 3)(4 5) with H1 (R1982)."""
    return f39.d1_three_h1_planes("D4^6", f39.d4_element())[2]


def d4_model_on(index: int):
    from strings4d.niemeier_completion import GluedModelNiemeier
    u, v = d4_planes()[index]
    return GluedModelNiemeier("D4^6", u, v, f39.d4_element())


# ---------------------------------------------------------------- R2121: the lock for <theta> x <k>

def sector_triality(j: int, e: int, t1: int = 1, tk: int = 0) -> int:
    """Colour triality of sector theta^j k^e: a homomorphism G -> Z/3 (tk = 0 since 2 tk = 0)."""
    return (j * t1 + e * tk) % 3


def helicities(j: int) -> str:
    """Helicities of the massless fermions of sector theta^j k^l (k acts on the left only, so they
    are those of theta^j): one for j = 1, 5 (fixed points), both otherwise."""
    return {1: "left", 5: "right"}.get(j % 6, "both")


def left_antitriplet_sectors(t1: int = 1) -> list[tuple[int, int]]:
    """(j, l) of the sectors with left-handed states of triality 2 t1 (a right-handed state of
    sector (j, l) is the CPT image of a left-handed one of sector (-j, -l): same list)."""
    return [(j, e) for j, e in itertools.product(range(6), range(2))
            if helicities(j) in ("left", "both") and sector_triality(j, e, t1) == (2 * t1) % 3]


# ---------------------------------------------------------------- R2122: vacuum energy and norms

def left_vacuum_energy(angles) -> Fr:
    """L_0 of the twisted left vacuum (massless at 0): -1 + sum phi (1 - phi) / 2 over the complex
    eigen-angles phi in [0, 1) of the 8 moving complex directions (the 8 fixed real directions
    contribute their share of the -1)."""
    return -1 + sum(Fr(p % 1) * (1 - Fr(p % 1)) / 2 for p in angles)


def max_norm(j_left: int) -> Fr:
    """Largest p^2 of a massless state twisted by w^j on the left (no oscillators)."""
    return -2 * left_vacuum_energy([Fr(j_left) * p for p in fa.LEECH_LEFT_ANGLES])


LINE = sp.Matrix([[2, -1], [-1, 2]]) / 18          # front_b39.LINE_GRAM


def line_norm(x) -> Fr:
    v = sp.Matrix([list(x)])
    return Fr(str((v * LINE * v.T)[0]))


def class_vectors(n_mod: int, bound: Fr, box: int = 4) -> list[tuple]:
    """Line vectors x in Z^2 (u coordinates) with x1 + x2 = n_mod (mod 3) and norm <= bound."""
    return [x for x in itertools.product(range(-box, box + 1), repeat=2)
            if (x[0] + x[1]) % 3 == n_mod % 3 and line_norm(x) <= bound]


def short_charges(j: int, bound: Fr) -> list[tuple]:
    """Charges of I* + j h (three lines with n_i = j mod 3) of norm <= bound."""
    per = class_vectors(j, bound)
    out = []
    for a, b, c in itertools.product(per, repeat=3):
        if line_norm(a) + line_norm(b) + line_norm(c) <= bound:
            out.append(a + b + c)
    return out


def sm_labels(q) -> tuple:
    """(colour triality, SU(2)_L label, 6Y) of a charge in line coordinates (colour line 0, weak
    line 1, abelian line 2; SU(2)_L root u^1 - u^2; Y = (x1 + x2)/6 on the weak line: R1985)."""
    c, w = q[0:2], q[2:4]
    return ((c[0] + c[1]) % 3, w[0] - w[1], w[0] + w[1])


def uc_minimal_norm() -> Fr:
    """Smallest norm of a charge of triality 2 with a 3bar colour weight, SU(2)_L label 0 and
    6Y = -4 (u^c), with the abelian line in the same class (n = 2 mod 3)."""
    best = None
    for q in short_charges(2, Fr(4, 3)):
        t, d, y6 = sm_labels(q)
        if t == 2 and d == 0 and y6 == -4 and line_norm(q[0:2]) == Fr(1, 9):
            nq = sum(line_norm(q[2 * i:2 * i + 2]) for i in range(3))
            best = nq if best is None else min(best, nq)
    return best


# ---------------------------------------------------------------- R2123: <theta^j k^l> engine

def cyclic_orbifold(m, a, j: int, e: int, shift: bool = True) -> fa.Orbifold:
    """The cyclic orbifold generated by theta^j k^l, k = theta^3 on the left movers only, shift
    included (k = (w^3, 3h) on the left, 1 on the right; on untwisted states k = theta^3, so the
    colour roots survive): left rotation w^(j + 3l), right rotation theta_R^j (fermion twist j v),
    shift (j + 3l) h (h from the coset a as in front_b25.orbifold). With shift = False the shift of
    k is dropped (k = w^3 alone; it projects the colour roots out). Sector 1 of it is the sector
    theta^j k^l of G."""
    from strings4d import z6ii_chirality as zc
    co, form = m.coords, m.form
    d = co.cols - m.gn.rows
    act = sp.diag(m.element ** (j + 3 * e), m.theta ** j)
    A = co * act * form * co.T * m.gram.inv()
    assert all(x.is_integer for x in A), "theta^j k^l does not preserve Gamma"
    fl = sp.diag(form[:d, :d], sp.zeros(m.gn.rows, m.gn.rows))
    fr = sp.diag(sp.zeros(d, d), -form[d:, d:])
    b1, _ = zc.invariant_basis(m, 1)
    h = sp.Matrix([list(a)]) * b1 / 6 * form * co.T * m.gram.inv()
    phil = [(Fr(j + 3 * e) * p) % 1 for p in fa.LEECH_LEFT_ANGLES]
    phir = [(j * p) % 1 for p in fa.Z6II_ANGLES]
    v = [j * x for x in fa.Z6II_V]
    hs = (j + 3 * e) * h if shift else j * h
    return fa.Orbifold(6, co * fl * co.T, co * fr * co.T, A, list(hs), phil, phir, v,
                       name=f"theta^{j} k^{e} shift {tuple(a)}")


def sector_summary(orb, k: int = 1) -> Counter:
    """Counter((helicity, multiplicity) -> number of charges), massless fermions of sector k."""
    return Counter((r[0], n) for (_, r, _), n in orb.sector(k).items() if r[0].denominator == 2)


def theta2k_readout(m, a) -> dict:
    """The theta^2 k sector of <theta^2 k> (sector 1) for one coset: fermion summary, norms, and
    whether all its charges lie in one abelian slice (pairwise differences in the span of the
    untwisted roots, i.e. the same abelian-line component); also the theta k sector of <theta k>."""
    orb = cyclic_orbifold(m, a, 2, 1)
    st = orb.sector(1)
    g = sp.Matrix(orb.I.G.tolist())
    gi = g.inv()
    roots = [c for (c, r, _), n in orb.sector(0).items()
             if r[0] == 1 and not any(r[1:]) and any(c)]
    chs = sorted({c for (c, r, _), n in st.items() if r[0].denominator == 2})
    span = sp.Matrix([list(x) for x in roots]).rank() if roots else 0
    one_slice = all(sp.Matrix([list(x) for x in roots]
                              + [[u - v for u, v in zip(c, chs[0], strict=True)]]).rank() == span
                    for c in chs)
    norms = sorted({str((sp.Matrix([list(c)]) * gi * sp.Matrix(list(c)))[0]) for c in chs})
    tk = cyclic_orbifold(m, a, 1, 1)
    return {"t2k": {str(k): v for k, v in sector_summary(orb, 1).items()},
            "t4k": sum(orb.sector(5).values()), "charges": len(chs), "norms": norms,
            "roots": len(roots), "one_slice": one_slice,
            "tk": sum(tk.sector(1).values())}


# ---------------------------------------------------------------- R2125: other involutions

def _code_matrix(sig, diagrams, signs) -> sp.Matrix:
    w = sp.zeros(24, 24)
    for i, j in enumerate(sig):
        w[4 * i:4 * i + 4, 4 * j:4 * j + 4] = signs[i] * sp.Matrix(
            f39.perm_matrix(diagrams[i]).tolist())
    return w


def left_involutions(w: sp.Matrix) -> list[sp.Matrix]:
    """Code automorphisms of N(D4^6) times a sign on each D4 (-1 is in W(D4)) that are involutions,
    commute with w, fix the w-fixed space pointwise (keep U(1)^6 and colour) and preserve N."""
    from strings4d.niemeier_glue import niemeier
    basis, form = niemeier("D4^6")
    fix = sp.Matrix.hstack(*(w - sp.eye(24)).T.nullspace()).T
    gb = (basis * form * basis.T).inv()
    out = []
    for sig, diagrams in f39.code_automorphisms("D4^6"):
        for signs in itertools.product((1, -1), repeat=6):
            k = _code_matrix(sig, diagrams, signs)
            if k == sp.eye(24) or k * k != sp.eye(24) or k * w != w * k:
                continue
            if not (fix * k - fix).is_zero_matrix:
                continue
            if all(x.is_integer for x in basis * k * form * basis.T * gb):
                out.append(k)
    return out


__all__ = ["class_vectors", "cyclic_orbifold", "d4_model_on", "d4_planes", "helicities",
           "left_antitriplet_sectors", "left_involutions", "left_vacuum_energy", "line_norm",
           "max_norm", "pair_net", "sector_summary", "sector_triality", "short_charges",
           "sm_labels", "theta2k_readout", "uc_minimal_norm"]
