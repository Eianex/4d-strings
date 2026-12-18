"""Front B-31: is the point V_W a 3-3-1 model? The full chiral spectrum at V_W from the exact
modular engine, the su(3)_F (colour) and su(3)_W content of every sector, and the index argument
over the 1/6- and 1/2-plane moduli (notes/front-b-31.md, R1710-R1717).

Author: opus-5.5-high (2026-12-18). Issue #606.

Setting as in strings4d.front_b28 / front_b30. V_W is the point of the locus B^2 (D4_F massless)
where the gauge algebra is su(3)_F + su(3)_W + u(1)^6 (R1704). New here:

* The exact engine at any point of B^4. A point v (M coordinates) moves the right-moving 1/3-plane
  to R = span(v, theta v); the 1/6 and 1/2 right planes stay at W_R. The Narain Grams become
  gram_r = -co.f.P.f.co^T with P the f-orthogonal projector onto the negative 6-plane W_R + R,
  gram_l = co.f.co^T + gram_r. front_a3.Orbifold then gives every sector Z(a, b) by T and S
  (one-loop closure checked to 1e-13 at V_W) and every massless multiplicity.
* Colour. At V_W the theta^3 massless momenta (79) have zero D4_F component (su(3)_F singlets),
  the untwisted colour-charged fermions are the 8 + 10 of D4_F, theta/theta^5 give 27 triplets and
  theta^2/theta^4 are vector-like: the chiral colour content is again 27 x 3 + 10bar, with no
  chiral antitriplet.
* The chiral index per I-charge (sum over sectors of #(h = -1/2) - #(h = +1/2)) is identical at the
  base point W_R, at P* and at V_W. Physical argument: chiral indices of conserved charges cannot
  change under a continuous deformation (masses come in vector-like pairs), and the I-charges and
  the su(3)_F Cartan are conserved on the whole locus B^2 times the 1/6- and 1/2-plane moduli
  (D4_F is orthogonal to those planes, the theta and theta^5 sectors depend on none of these
  moduli). So no point of those moduli has chiral antiquarks.
* su(3)_W. The 72 roots at V_W form D4_F + D4_W + D4_W'; theta fixes D4_F and swaps D4_W, D4_W'.
  theta^2 acts on D4_W with eigenvalues (1, 1, omega, omega^2) and no fixed root; the invariant
  algebra of the pair is su(3)_W + u(1)^2 (rank 4: an inner order-3 automorphism). Its Cartan is
  NOT inside I: the coroot [E_w, E_-w] is (2/3) from the I-currents and (1/3) from the two
  theta-invariant zero-I-weight root currents Z. So I-charges alone do not give su(3)_W weights in
  twisted sectors (they are fractional there). Multiplets are still the components of the I-charges
  under the hexagon shifts (E_w moves an I-charge by its I-weight w). Read that way: theta^5
  (helicity +1/2) has 3 triangles x 3 colours of W-triplets (+9), theta^3 has 6 explicit
  antitriangles (-6) and a vector-like-looking adjoint component {0, +-w} whose content is not fixed
  by I-charges; anomaly cancellation (guaranteed by modular invariance) forces that component to
  carry net -3, so theta^3 has net 9 colour-singlet W-antitriplets: 9 (1, 3bar) against
  3 (3, 3) = 9 W-triplets.
* Hypercharge. A U(1)_X inside the I-span that commutes with su(3)_W takes the values -1/6, -1/6
  and (1/6, 1/6) on the three (3, 3) (two different family U(1)s), so universality forces X = 0 on
  all quarks; then beta = 1/sqrt(3) (quark triplet (u, d, D) with Q_D = -1/3) and no I-span X gives
  Y = -1/2 to three lepton doublets. The theta^2 antitriplets are 6 (vector-like), not the 9 a
  3-3-1 quark sector needs.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b12 as f12
from strings4d import front_b21 as b21
from strings4d import front_b24 as b24
from strings4d import front_b25 as b25
from strings4d import front_b26 as b26
from strings4d import front_b27 as b27
from strings4d import front_b28 as b28
from strings4d import front_b30 as b30
from strings4d import z6ii_chirality as zc
from strings4d.front_b7 import _left_kernel

HALF = Fr(1, 2)
ZERO6 = (Fr(0),) * 6


# ================================================================ the engine at a point of B^4

@cache
def _base() -> dict:
    m = f12.leech_model()
    orb0 = b25.orbifold(m, f12.chiral_shift(), "Z6-II")
    wr = next(p for p in b24.setup()["pieces"] if p["name"].startswith("WR"))["rows"]
    mr = sp.Matrix.vstack(b21.cusp_split()["H"], b27.lattice_data()["left"])
    return {"m": m, "orb0": orb0, "WR": wr, "MR": mr, "theta": m.action(1)}


def grams_at(v) -> tuple[sp.Matrix, sp.Matrix]:
    """(gram_l, gram_r) of Gamma at the point R = span(v, theta v) of B^4 (v in M coordinates;
    v = None: the base point W_R)."""
    b = _base()
    m = b["m"]
    co, f = m.coords, m.form
    if v is None:
        n = sp.zeros(6, 30)
        for i in range(6):
            n[i, 24 + i] = 1
    else:
        x = sp.Matrix([list(int(t) for t in v)]) * b["MR"]
        n = sp.Matrix.vstack(b["WR"], x, x * b["theta"])
    p = n.T * (n * f * n.T).inv() * n * f
    gr = -(co * f * p * co.T)
    return co * f * co.T + gr, gr


@cache
def orbifold_at(v=b30.V_W) -> fa.Orbifold:
    """The exact-engine orbifold (6A | Z6-II, chiral shift) at the point v of B^4."""
    o = _base()["orb0"]
    if v is None:
        return o
    gl, gr = grams_at(v)
    return fa.Orbifold(6, gl, gr, o.A, o.h, fa.LEECH_LEFT_ANGLES, fa.Z6II_ANGLES, fa.Z6II_V,
                       name=f"Leech (6A | Z6-II) at B^4 point {tuple(v)}")


@cache
def sector_at(k: int, v=b30.V_W) -> dict:
    return orbifold_at(v).sector(k)


def spectrum_at(v=b30.V_W) -> dict:
    return {k: sector_at(k, v) for k in range(6)}


def census(v=b30.V_W) -> dict:
    """Per sector: (#vectors, #fermions of helicity -1/2, of +1/2, #scalars)."""
    out = {}
    for k, st in spectrum_at(v).items():
        c = Counter()
        for (_, r, _), n in st.items():
            if r[0] == 1 and not any(r[1:]):
                c["V"] += n
            elif r[0] == -HALF:
                c["F-"] += n
            elif r[0] == HALF:
                c["F+"] += n
            elif r[0] == 0:
                c["S"] += n
        out[k] = (c["V"], c["F-"], c["F+"], c["S"])
    return out


def chiral_index(v=b30.V_W) -> dict:
    """{I-charge: {sector pair: #(h = -1/2) - #(h = +1/2)}} without the zero entries."""
    idx = b25.index_by_pair(spectrum_at(v))
    return {q: {p: n for p, n in c.items() if n} for q, c in idx.items()
            if any(c.values())}


def index_profile(v=b30.V_W) -> dict:
    """{sector pair: Counter(index value -> number of charges)}."""
    out: dict = {}
    for c in chiral_index(v).values():
        for p, n in c.items():
            out.setdefault(p, Counter())[n] += 1
    return out


def u1_anomalies(v=b30.V_W) -> tuple[int, int]:
    """Number of non-zero entries of the cubic and linear I-charge anomaly tensors."""
    cub, lin = fa.anomaly_tensors(fa.weyl_fermions(spectrum_at(v)))
    return len(cub), len(lin)


# ================================================================ I-charge geometry

@cache
def _gi() -> sp.Matrix:
    o = _base()["orb0"]
    ib = o.I.basis
    return (ib * (o.gram_l - o.gram_r) * ib.T).inv()


def ip(x, y) -> Fr:
    """Inner product of two I-charges (engine coordinates, q_i = p.b_i)."""
    a = sp.Matrix([[sp.Rational(t) for t in x]])
    b = sp.Matrix([[sp.Rational(t) for t in y]])
    r = (a * _gi() * b.T)[0]
    return Fr(int(r.p), int(r.q))


def _add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def _neg(x):
    return tuple(-a for a in x)


@cache
def w_roots(v=b30.V_W) -> tuple:
    """I-weights of the charged untwisted gauge bosons (the su(3)_W hexagon), sorted."""
    ws = set()
    for (ch, r, _), n in sector_at(0, v).items():
        if r[0] == 1 and not any(r[1:]) and any(ch) and n:
            ws.add(ch)
    return tuple(sorted(ws))


@cache
def simple_roots(v=b30.V_W) -> tuple:
    """(a1, a2): two hexagon weights with <a1, a2> = -|a|^2/2, chosen canonically (the
    lexicographically smallest such pair)."""
    ws = w_roots(v)
    for a1, a2 in itertools.product(ws, repeat=2):
        if ip(a1, a2) == -ip(a1, a1) / 2:
            return a1, a2
    raise RuntimeError("no simple roots")


def _offsets(q0, q, a1, a2) -> tuple[Fr, Fr]:
    d = tuple(x - y for x, y in zip(q, q0, strict=True))
    m = sp.Matrix([[ip(a1, a1), ip(a1, a2)], [ip(a2, a1), ip(a2, a2)]])
    rhs = sp.Matrix([ip(a1, d), ip(a2, d)])
    n = m.solve(rhs)
    n = tuple(Fr(int(sp.Rational(t).p), int(sp.Rational(t).q)) for t in n)
    assert tuple(n[0] * x + n[1] * y for x, y in zip(a1, a2, strict=True)) == d
    return n


def components(charges, v=b30.V_W) -> list[list]:
    """Connected components of a set of I-charges under the hexagon shifts (sorted lists)."""
    ws = w_roots(v)
    left = set(charges)
    out = []
    while left:
        q = min(left)
        comp, stack = {q}, [q]
        left.discard(q)
        while stack:
            x = stack.pop()
            for w in ws:
                y = _add(x, w)
                if y in left:
                    left.discard(y)
                    comp.add(y)
                    stack.append(y)
        out.append(sorted(comp))
    return sorted(out)


def triangle_type(tri, v=b30.V_W) -> str:
    """'3' or '3bar' for a unit triangle of I-charges, with the simple roots of simple_roots:
    the triplet is {x, x + a2, x + a1 + a2}, the antitriplet {x, x + a1, x + a1 + a2}."""
    a1, a2 = simple_roots(v)
    s = set(tri)
    for x in tri:
        if _add(x, a2) in s and _add(_add(x, a1), a2) in s:
            return "3"
        if _add(x, a1) in s and _add(_add(x, a1), a2) in s:
            return "3bar"
    raise ValueError("not a unit triangle")


def fermions(k: int, hel: Fr, v=b30.V_W) -> Counter:
    out = Counter()
    for (ch, r, _), n in sector_at(k, v).items():
        if r[0] == hel:
            out[ch] += n
    return out


def w_patterns(v=b30.V_W) -> dict:
    """Per sector, helicity +1/2 fermions: component shapes as
    (size, sorted multiplicities, triangle type or None), counted."""
    out = {}
    for k in range(6):
        st = fermions(k, HALF, v)
        c = Counter()
        for comp in components(st, v):
            t = triangle_type(comp, v) if len(comp) == 3 else None
            c[(len(comp), tuple(sorted(st[q] for q in comp)), t)] += 1
        out[k] = c
    return out


def w_anomaly_budget(v=b30.V_W) -> dict:
    """su(3)_W cubic anomaly (units of a triplet) of the unambiguous multiplets, helicity +1/2:
    triangles of uniform multiplicity m are m triplets; a triangle (2, 2, 1) or (2, 1, 2) holds
    at most one; the adjoint-like component {0, +-w} of theta^3 is left open. Returns
    {'theta5': ..., 'theta3_triangles': ..., 'theta3_open': [(size, mults)], 'needed': ...}."""
    pat = w_patterns(v)
    sign = {"3": 1, "3bar": -1}
    th5 = sum(n * sign[t] * min(m) for (s, m, t), n in pat[5].items() if s == 3)
    th3 = sum(n * sign[t] for (s, m, t), n in pat[3].items() if s == 3)
    open_ = sorted((s, m) for (s, m, _), n in pat[3].items() if s > 3 for _ in range(n))
    others = {k: [(s, m) for (s, m, _) in pat[k] if s > 1] for k in (0, 1, 2, 4)}
    return {"theta5": th5, "theta3_triangles": th3, "theta3_open": open_,
            "needed_from_open": -(th5 + th3), "other_sectors_nonsinglet": others}


def naive_i_weights(v=b30.V_W) -> dict:
    """h-values 2 <a_i, q> / <a_i, a_i> (a = simple roots) of the helicity +1/2 fermions with the
    I-currents alone: integral in the untwisted sector, fractional in the twisted ones (the Cartan
    of su(3)_W has a Z-part). {k: set of (h1, h2)}."""
    a1, a2 = simple_roots(v)
    out = {}
    for k in range(6):
        out[k] = {(2 * ip(a1, q) / ip(a1, a1), 2 * ip(a2, q) / ip(a2, a2))
                  for q in fermions(k, HALF, v)}
    return out


# ================================================================ the root system at V_W

@cache
def root_blocks(v=b30.V_W) -> dict:
    """Components of the left roots at v: size, theta image, number of zero-I-weight roots,
    number of family classes; theta^2 on the swapped D4: eigenvalues and fixed roots."""
    d = b28.setup()
    g, th, ic = d["G"], d["Th"], d["Ic"]
    r = b28.left_roots(np.array(v))
    comp = b26._components(r, g)
    idx = {tuple(x): i for i, x in enumerate(r)}
    out = []
    for c in sorted(set(comp.tolist())):
        sel = [i for i in range(len(r)) if comp[i] == c]
        img = {int(comp[idx[tuple(r[i] @ th)]]) for i in sel}
        out.append({"size": len(sel), "theta_to": sorted(img),
                    "zero_I": sum(1 for i in sel if np.abs(r[i] @ ic).max() < 1e-9),
                    "classes": sorted({b28.family_class(r[i]) for i in sel})})
    swapped = next(c for c, b in enumerate(out) if b["theta_to"] != [c])
    rows = r[comp == sorted(set(comp.tolist()))[swapped]].astype(float)
    basis = np.linalg.svd(rows, full_matrices=False)[2][:4]
    t2 = th @ th
    gb = basis @ g @ basis.T
    mat = ((basis @ t2) @ g @ basis.T) @ np.linalg.inv(gb)
    ev = np.linalg.eigvals(mat)
    angles = sorted(Fr(int(round(np.angle(e) / (2 * np.pi) * 3)) % 3, 3) for e in ev)
    fixed = sum(1 for x in rows.astype(int) if (x @ t2 == x).all())
    return {"blocks": out, "theta2_angles": angles, "theta2_fixed_roots": fixed}


def w_coroot_split(v=b30.V_W) -> list[tuple[float, float]]:
    """For each hexagon weight w: the parts of ad(h_w)E_w = 2 E_w (h_w = normalised
    [E_w, E_-w]) that come from the Cartan oscillators and from the zero-I-weight root currents."""
    d = b28.setup()
    g, ic = d["G"], d["Ic"]
    r = b28.left_roots(np.array(v))
    k, n = g.shape[0], len(r)
    f = b26._structure_constants(r, g)
    a, _ = b28.physical_lift(r)
    iw = [tuple(int(round(t)) for t in x @ ic) for x in r]
    cl = [b28.family_class(x) for x in r]

    def piece(pred):
        mask = np.zeros(k + n, bool)
        for i in range(n):
            mask[k + i] = pred(i)
        return b28._sub(a, mask)

    def br(x, y):
        return np.einsum("i,j,ijk->k", x, y, f)

    ws = sorted({iw[i] for i in range(n) if any(iw[i]) and cl[i] == (0, 0, 0, 0)})
    out = []
    for w in ws:
        e = piece(lambda i, w=w: iw[i] == w)[:, 0]
        em = piece(lambda i, w=w: iw[i] == _neg(w))[:, 0]
        h = br(e, em)
        lam = np.vdot(e, br(h, e)) / np.vdot(e, e)
        hc = np.concatenate([h[:k], np.zeros(n)])
        hr = np.concatenate([np.zeros(k), h[k:]])
        pc = np.vdot(e, br(hc, e)) / np.vdot(e, e) / lam * 2
        pr = np.vdot(e, br(hr, e)) / np.vdot(e, e) / lam * 2
        out.append((float(np.real(pc)), float(np.real(pr))))
    return out


# ================================================================ colour (su(3)_F) at V_W

def theta3_at(v=b30.V_W) -> dict:
    """Massless theta^3 momenta at v (as front_b30.theta3_pstar, at any point of B^4): count,
    norm census, and census of the norms of their components on each root block (D4_F first)."""
    d = b28.setup()
    gs, th, g = d["Gs"], sp.Matrix(d["Th"].tolist()), d["G"]
    m3 = _left_kernel(th ** 3 - sp.eye(24))
    dual = (m3 * gs * m3.T).inv() * m3
    vv = sp.Matrix([list(int(t) for t in v)])
    rr = sp.Matrix.vstack(vv, vv * th)
    c = dual * gs * rr.T
    den = sp.ilcm(*[sp.Rational(x).q for x in c])
    xb = _left_kernel(c * den) * dual
    gx = xb * gs * xb.T
    h = sp.Matrix([[sp.nsimplify(x, rational=True, tolerance=1e-12) for x in d["h0"]]]) * gs.inv()
    assert (h * gs * rr.T).is_zero_matrix
    cen = (3 * h * gs * xb.T) * gx.inv()
    states = zc.shifted_vectors(gx, cen, 1)
    p = np.array([[float(t) for t in (cc * xb)] for cc, _ in states])
    r = b28.left_roots(np.array(v))
    comp = b26._components(r, g)
    blocks = []
    for cid in sorted(set(comp.tolist())):
        rows = r[comp == cid].astype(float)
        basis = np.linalg.svd(rows, full_matrices=False)[2][:4]
        gb = basis @ g @ basis.T
        pr = (p @ g @ basis.T) @ np.linalg.inv(gb) @ basis
        blocks.append(Counter(round(float(x @ g @ x), 6) for x in pr))
    return {"count": len(states), "norms": Counter(nn for _, nn in states), "blocks": blocks}


def untwisted_zero_charge_fermions(v=b30.V_W) -> dict:
    """Helicity -1/2 untwisted fermions with zero I-charge and pL^2/2 = 1 (root states), by the
    phase r.v of the right-moving label: {r.v mod 1: count}."""
    out = Counter()
    for (ch, r, pl2), n in sector_at(0, v).items():
        if r[0] == -HALF and ch == ZERO6 and pl2 == 1:
            out[sum(x * y for x, y in zip(r, fa.Z6II_V, strict=True)) % 1] += n
    return dict(out)


def colour_chiral_content(v=b30.V_W) -> dict:
    """The su(3)_F chiral content by sector at v. theta: triplets per charge (engine, one
    helicity); theta^2/theta^4: vector-like (each charge has both helicities, same left part);
    theta^3: singlets iff every massless momentum has zero D4_F component; untwisted: the
    e(1/3)-eigenspace of the 28 of D4_F (10 or 10bar, front_b30 R1701) iff the root-state count
    at phase -1/3 is 8 (D4_F) + 2 (the zero-I-weight roots of D4_W + D4_W')."""
    th1 = fermions(1, -HALF, v)
    t2m, t2p = fermions(2, -HALF, v), fermions(2, HALF, v)
    t3 = theta3_at(v)
    uz = untwisted_zero_charge_fermions(v)
    return {"theta_triplets": sum(th1.values()) // 3,
            "theta_mult3": all(n % 3 == 0 for n in th1.values()),
            "theta2_vectorlike": t2m == t2p,
            "theta3_singlets": set(t3["blocks"][0]) == {0.0},
            "untwisted_phase_counts": uz}


def chiral_antitriplets(v=b30.V_W) -> int:
    """Net chiral su(3)_F antitriplets: theta^2 minus theta^4 imbalance (0 if vector-like); the
    other sectors carry no antitriplet (theta: triplets, theta^3: singlets, untwisted: 10bar)."""
    c = colour_chiral_content(v)
    return 0 if c["theta2_vectorlike"] else None


# ================================================================ hypercharge

@cache
def commuting_u1s(v=b30.V_W) -> tuple:
    """A basis of I-directions y (charge vectors) orthogonal to the hexagon: U(1)s of the I-span
    that commute with su(3)_W. Q_y(q) = <y, q>."""
    ws = w_roots(v)
    a = sp.Matrix([[sp.Rational(t) for t in w] for w in ws[:2]]) * _gi()
    return tuple(tuple(Fr(int(sp.Rational(t).p), int(sp.Rational(t).q)) for t in y)
                 for y in a.nullspace())


def family_u1_values(v=b30.V_W) -> dict:
    """Values of the commuting U(1)s on the theta^5 triangles (quark (3,3) candidates) and on the
    theta^3 triangles ((1,3bar) candidates)."""
    ys = commuting_u1s(v)
    out = {}
    for k in (5, 3):
        st = fermions(k, HALF, v)
        out[k] = sorted(tuple(ip(y, comp[0]) for y in ys)
                        for comp in components(st, v) if len(comp) == 3)
    return out


def x_on_quarks_forced_zero(v=b30.V_W) -> bool:
    """A universal X = sum x_i Q_i on the three theta^5 triangles (equal values) is 0 on them."""
    vals = family_u1_values(v)[5]
    x = sp.symbols(f"x0:{len(commuting_u1s(v))}")
    exprs = [sum(xi * sp.Rational(t) for xi, t in zip(x, row, strict=True)) for row in vals]
    sol = sp.solve([exprs[0] - exprs[1], exprs[0] - exprs[2]], x, dict=True)
    return all(sp.simplify(exprs[0].subs(s)) == 0 for s in sol)


def lepton_x_search(v=b30.V_W) -> dict:
    """With X = 0 on the quarks (beta = 1/sqrt 3), a lepton (1, 3bar) needs X = -1/3 (doublet
    Y = -1/2). Largest number of theta^3 triangles on which one X in the I-span (zero on the quark
    triangles) takes the value -1/3, and the number of theta^2 antitriplet charges."""
    ys = commuting_u1s(v)
    qv = family_u1_values(v)
    x = sp.symbols(f"x0:{len(ys)}")

    def val(row):
        return sum(xi * sp.Rational(t) for xi, t in zip(x, row, strict=True))

    base = [val(r) for r in qv[5]]
    best = 0
    for size in range(len(qv[3]), 0, -1):
        for sub in itertools.combinations(qv[3], size):
            eqs = base + [val(r) + sp.Rational(1, 3) for r in sub]
            if sp.solve(eqs, x, dict=True):
                best = size
                break
        if best:
            break
    return {"max_leptons": best, "theta3_triangles": len(qv[3]),
            "theta2_antitriplets": len(fermions(2, -HALF, v)), "needed_antiquarks": 9}
