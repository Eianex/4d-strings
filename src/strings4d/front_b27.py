"""Front B-27: the massless spectrum on the Wilson-line-free sub-ball under
su(3)^2 + su(2)^3 + u(1)^5 (notes/front-b-27.md, R1470-R1477).

Author: opus-5.5-high (2026-12-18). Issue #606.

Setting as in strings4d.front_b26: Gamma = H ⊕ Gamma', L = Gamma' ∩ W_R^perp (rank 20, det 4,
roots D4^5), theta = standard lift x e(h0.p). Blocks: F = the theta-fixed D4 (gives su(2)^3 + u(1)),
A and B = the two swapped D4 pairs (each gives su(3) + u(1)^2). I = Gamma^theta = A2(2)^3 is the
theta-fixed Cartan c (6-dim); it splits into three orthogonal 2-planes, one inside each block.

What is computed here:

* R1470 (cross-check of R1460). (a) The standard lift is rebuilt independently (quadratic refinement
  eta of B + Th B Th^T, torus twist fixed by "trivial on I"): its holonomy is 1 on all 24 root
  orbits, and e(|O| h0.alpha) = 1 on all of them, so all 24 orbits carry an invariant current.
  (b) Trace formula: (1/6) sum_j Tr(theta^j) on the 22 left oscillators + 120 roots = 30.
  (c) No twisted sector k = 1..5 has a massless right-moving vector (helicity +-1) among the
  massless right-moving H-momenta: this is moduli-independent, so it also holds at the enhanced
  points of the sub-ball.
* R1471. Untwisted sector, exact (Lie algebra of D4^5 with the automorphism): the theta-eigenspaces
  e(j/6) of the 140-dim weight-one space decompose as 30 = adjoint; e(+-1/6): 3 (3_A) + 3 (3_B);
  e(+-1/3): 1 + 3 (3_A) + 3 (3_B) + (2,2,2); e(1/2): 4 + 8_A + 8_B. Triplets are 3bar on e(1/6) and
  e(2/3), 3 on e(1/3) and e(5/6) (one convention). The untwisted chiral matter is anomaly-free for
  both su(3)s by itself, and nothing is charged under an su(3) and an su(2) at once.
* R1472. Family (theta) sector, moduli-independent: per family 27 states. Rigorous singlets of
  su(2)^3 and su(3)_A (no su(2) pair, no su(3)_A unit triangle in the I-charges); the 9 states in
  the three su(3)_B unit triangles (3bar orientation) are triplets or singlets: I-charges alone do
  not decide. Net family number 3 (the three fixed points of H) is unchanged.
* R1473. theta^2 (6 I-charges) and theta^3 (on the sub-ball: 264 momenta of norm 1 in M* + 3h,
  M = L^{theta^3}, rank 12, det 1024, plus p = 0) sectors: no pattern of a (3, 2) of any su(3) x
  su(2), and no su(3)_A x su(3)_B bifundamental pattern, in any sector. Hence no quark doublet on
  the sub-ball: the non-abelian factors are not a Standard-Model group, and no k_Y arises.
* R1474. Method lesson: a root whose I-weight joins two massless twisted weights does not imply a
  non-zero matrix element. In the family sector su(3)_A would then act on 2-element weight sets,
  which no su(3) representation allows; the same happens in a toy (one D4 with theta^2). Only full
  weight patterns (unit triangles, root pairs) are used as necessary conditions here.
* R1475. theta^3 sector under so(8)_F (the fixed D4 is theta^3-invariant, its roots act by lattice
  shifts): exactly 8_v + 8_s + 8_c at zero complement (24 of the 264 momenta), the rest so(8)_F
  singlets; NSV degeneracy D_3 = 2. N = 2 coefficient of so(8)_F in the <theta^3> sub-orbifold:
  2 C(so8) - sum_hyp T = 12 - 3 = 9, so b'_{su(2)_i} = 9/3 = 3 for all three su(2) (index 1).
* R1476. N = 1 coefficients: b(su(2)_i) = 6 - 2 (untwisted (2,2,2)) - T_i(theta^3), where theta
  acts on the 24 states as the Kac element x = (1/2, 1/2, 1/6, 1/6) of so(8): the T_i depend on
  which eigenvalue the two degenerate theta^3 ground states select; the options allowed by
  universality of the mixed u(1)_F - su(2)_i^2 anomaly give b = (4,2,2), (2,2,2), (0,2,2),
  (7/2)^3, (4,3,3) or (3,4,4). su(3)_A, su(3)_B have Kac-Moody level 2 and b <= 3 (untwisted
  T = 6), su(3)_B <= -3/2 if the family triangles are triplets.
* R1477. Racetrack in T: with W_a ∝ exp(-24 pi^2 k_a S / b_a) eta(T)^{6 b'_a / b_a}, the two
  terms balance at Im T* = 48 pi Re S (k1/b1 - k2/b2) / (b'1/b1 - b'2/b2) (log|eta| ≈ -pi Im T/12).
  For two su(2)s (equal k = 1 and b' = 3) Im T* = 16 pi Re S ≈ 100 at Re S = 2: far beyond the
  hierarchy window Im T ≈ 1.9-3.3. Reaching it would need Re S ≈ 0.05 or |b'| ≈ 10^2.
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache

import numpy as np
import scipy.linalg as sl
import sympy as sp

from strings4d import front_b12 as f12
from strings4d import front_b24 as b24
from strings4d import front_b26 as b26
from strings4d import z6ii_chirality as zc
from strings4d.front_b7 import _left_kernel

BLOCK = {0: "F", 1: "A", 2: "A", 3: "B", 4: "B"}


# ================================================================ lattice data

@cache
def lattice_data() -> dict:
    """L = Gamma' ∩ W_R^perp in the LLL basis of front_b26 (rows ambient), with the I-charges
    (alpha.b_i, b = basis of I = Gamma^theta) of the 120 roots."""
    from strings4d.front_b11 import lll_gram

    d = b24.setup()
    f, gp = d["form"], d["Gp"]
    wr = next(p for p in d["pieces"] if p["name"].startswith("WR"))["rows"]
    left = _left_kernel(gp * f * wr.T) * gp
    left = sp.Matrix(lll_gram(left * f * left.T)) * left
    s = b26.subball_left_roots()
    amb = sp.Matrix(s["R"].tolist()) * left
    ic = amb * f * d["b1"].T
    m = f12.leech_model(f12.CHIRAL)
    _, g1 = zc.invariant_basis(m, 1)
    return {"left": left, "form": f, "b1": d["b1"], "theta": d["theta"], "g1": g1,
            "h": sp.Matrix([f12.chiral_shift()]) * g1 / 6,
            "h_amb": sp.Matrix([f12.chiral_shift()]) * d["b1"] / 6,
            "Ic": [tuple(ic.row(i)) for i in range(ic.rows)]}


def _ip(x, y) -> sp.Rational:
    """Inner product of two I-charge vectors (coordinates p.b_i)."""
    gi = lattice_data()["g1"].inv()
    return (sp.Matrix([list(x)]) * gi * sp.Matrix([list(y)]).T)[0]


# ================================================================ R1470: cross-check of R1460

def standard_lift_holonomies() -> dict:
    """Independent standard lift on L: eta(a) = (-1)^{a cu a} (cu = upper triangle of
    B + Th B Th^T mod 2), times e(a.G.v) with v in the theta-fixed space chosen so that the lift is
    trivial on I. Returns the orbit holonomies of the standard lift and of the physical lift
    (standard x e(h0.p)), and whether eta is a character on I."""
    s = b26.subball_left_roots()
    r, g, th = s["R"], s["G"], s["Th"]
    ld = lattice_data()
    x = (ld["b1"] * ld["form"] * ld["left"].T) * sp.Matrix(g.tolist()).inv()
    assert all(t.is_integer for t in x)
    ib = np.array(x.tolist(), dtype=int)
    assert (ib @ th == ib).all()
    b = np.triu(g, 1) + np.diag(np.diag(g) // 2)
    cu = np.triu((b + th @ b @ th.T) % 2, 1)

    def eta(a):
        return (-1) ** int(a @ cu @ a)

    character = all(eta(ib[i] + ib[j]) == eta(ib[i]) * eta(ib[j])
                    for i in range(6) for j in range(6))
    fix = sl.null_space(th.T - np.eye(20))
    tgt = np.array([0.0 if eta(v) == 1 else 0.5 for v in ib])
    v = fix @ np.linalg.solve(ib @ g @ fix, tgt)

    def std(a):
        return eta(a) * np.exp(2j * np.pi * (a @ g @ v))

    orbs = b26._orbits(r, th)
    hstd = [complex(np.prod([std(r[i]) for i in o])) for o in orbs]
    hphys = []
    for o in orbs:
        w = ld["Ic"][o[0]]
        hphys.append(hstd[len(hphys)] * np.exp(2j * np.pi * len(o) * float(_ip(ld["h"], w))))
    return {"eta_character_on_I": character,
            "std_on_I": [complex(std(v_)) for v_ in ib],
            "std": hstd, "physical": hphys, "orbit_sizes": [len(o) for o in orbs]}


def vector_count_trace_formula() -> int:
    """(1/6) sum_j Tr(theta^j) on the untwisted left weight-one space (22 oscillators + 120 roots),
    with the root phases of the physical lift: only roots fixed by theta^j contribute (theta^3 on
    the 24 roots of size-3 orbits, phase e(3 h0.alpha))."""
    s = b26.subball_left_roots()
    r, th = s["R"], s["Th"]
    ld = lattice_data()
    # theta on the 22 left directions: H_L (2, rotation by 120 degrees) + L (20)
    th_h = np.array([[np.cos(2 * np.pi / 3), -np.sin(2 * np.pi / 3)],
                     [np.sin(2 * np.pi / 3), np.cos(2 * np.pi / 3)]])
    total = 0.0
    for j in range(6):
        tr = np.trace(np.linalg.matrix_power(th_h, j)) + np.trace(np.linalg.matrix_power(th, j))
        for i, a in enumerate(r):
            if (a @ np.linalg.matrix_power(th, j) == a).all():
                tr += np.cos(2 * np.pi * j * float(_ip(ld["h"], ld["Ic"][i])))
        total += tr
    return int(round(total / 6))


def twisted_vectors_any_point() -> dict[int, int]:
    """Number of massless right-moving states with helicity +-1 in sector theta^k (k = 1..5):
    a massless vector needs one, and the right-moving side does not depend on the moduli."""
    return {k: sum(1 for s in zc.right_massless_states(k) if abs(s[0]) == 1) for k in range(1, 6)}


# ================================================================ the invariant algebra explicitly

@cache
def lie_data() -> dict:
    """D4^5 structure constants, the physical automorphism a (as in front_b26), invariant
    currents J_O (one per orbit), and the simple ideals su(2)_0,1,2 (block F), su(3)_A, su(3)_B."""
    s = b26.subball_left_roots()
    r, g, th = s["R"], s["G"], s["Th"]
    k, n = g.shape[0], len(r)
    f = b26._structure_constants(r, g)
    orbs = b26._orbits(r, th)
    a0 = b26._theta_lift(r, g, th, np.zeros(k))
    fix = sl.null_space(th.T - np.eye(k))
    p = np.array([r[o[0]] @ g @ fix for o in orbs])
    mult = np.array([len(o) for o in orbs])
    c0 = np.array([np.angle(b26.physical_holonomy(o) / b26._holonomy(a0, k, o)) / (2 * np.pi)
                   for o in orbs])
    rows: list[int] = []
    for i in range(len(orbs)):
        if np.linalg.matrix_rank(p[rows + [i]]) > len(rows):
            rows.append(i)
    v = None
    for ns in itertools.product(range(6), repeat=len(rows)):
        cv = np.linalg.solve(p[rows], np.array([(c0[i] + ns[j]) / mult[i]
                                                for j, i in enumerate(rows)]))
        res = mult * (p @ cv) - c0
        if np.abs(res - np.round(res)).max() < 1e-8:
            v = fix @ cv
            break
    assert v is not None
    a = b26._theta_lift(r, g, th, v)
    comp = b26._components(r, g)
    ld = lattice_data()
    cur, wt, blk = {}, {}, {}
    for oi, o in enumerate(orbs):
        x = np.zeros(k + n, complex)
        x[k + o[0]] = 1
        cur[oi] = sum(np.linalg.matrix_power(a, j) @ x for j in range(6))
        wt[oi] = ld["Ic"][o[0]]
        blk[oi] = BLOCK[int(comp[o[0]])]
    neg = {}
    for i in cur:
        if any(wt[i]):
            neg[i] = next(j for j in cur if blk[j] == blk[i] and wt[j] == tuple(-t for t in wt[i]))
    ideals = {}
    seen: set = set()
    for i in cur:
        if blk[i] == "F" and any(wt[i]) and i not in seen:
            j = neg[i]
            seen |= {i, j}
            h = np.einsum("i,j,ijk->k", cur[i], cur[j], f)
            ideals[f"su2_{len(ideals)}"] = np.array([cur[i], cur[j], h]).T
    for name in ("A", "B"):
        ids = [i for i in cur if blk[i] == name and any(wt[i])]
        bb = np.array([cur[i] for i in ids]).T
        br = np.einsum("xa,yb,xyk->abk", bb, bb, f).reshape(-1, k + n).T
        span = np.hstack([bb, br])
        ideals[f"su3_{name}"] = sl.orth(span)[:, :8]
    return {"f": f, "a": a, "J": cur, "wt": wt, "blk": blk, "neg": neg, "ideals": ideals,
            "dim": k + n}


def _ad(x: np.ndarray) -> np.ndarray:
    return np.einsum("i,ijk->kj", x, lie_data()["f"])


def ideal_closure_errors() -> dict[str, float]:
    ld = lie_data()
    f, n = ld["f"], ld["dim"]
    out = {}
    for name, b in ld["ideals"].items():
        bb = np.einsum("xa,yb,xyk->abk", b, b, f).reshape(-1, n).T
        out[name] = float(np.abs(bb - b @ np.linalg.lstsq(b, bb, rcond=None)[0]).max())
    return out


def _casimir(b: np.ndarray, v: np.ndarray) -> np.ndarray:
    ads = [_ad(b[:, i]) for i in range(b.shape[1])]
    kap = np.array([[np.trace(x @ y) for y in ads] for x in ads])
    ki = np.linalg.inv(kap)
    pv = np.linalg.pinv(v)
    rs = [pv @ x @ v for x in ads]
    return sum(ki[i, j] * rs[i] @ rs[j] for i in range(len(rs)) for j in range(len(rs)))


@cache
def untwisted_decomposition() -> dict[int, Counter]:
    """{j: Counter{(C_su2_0, C_su2_1, C_su2_2, C_su3_A, C_su3_B): dim}} on the theta-eigenspace
    e(j/6) of the 140-dim D4^5 weight-one space; Casimirs normalised to 1 on the adjoint, so a
    doublet has 3/8 and a triplet 4/9."""
    ld = lie_data()
    a, n, ideals = ld["a"], ld["dim"], ld["ideals"]
    norm = {nm: float(np.linalg.eigvals(_casimir(b, b)).real.mean()) for nm, b in ideals.items()}
    rng = np.random.default_rng(0)
    out = {}
    for j in range(6):
        v = sl.null_space(a - np.exp(2j * np.pi * j / 6) * np.eye(n))
        cs = {nm: _casimir(b, v) / norm[nm] for nm, b in ideals.items()}
        mix = sum(rng.normal() * c for c in cs.values())
        _, u = np.linalg.eig(mix)
        cnt: Counter = Counter()
        for t in range(u.shape[1]):
            x = u[:, t]
            cnt[tuple(round(float((np.vdot(x, c @ x) / np.vdot(x, x)).real), 4)
                      for c in cs.values())] += 1
        out[j] = cnt
    return out


def _simple_roots(block: str) -> tuple[tuple, tuple, int, int, int]:
    ld = lie_data()
    nz = [i for i in ld["J"] if ld["blk"][i] == block and any(ld["wt"][i])]
    a1 = nz[0]
    a2 = next(j for j in nz if _ip(ld["wt"][a1], ld["wt"][j]) == sp.Rational(-1, 3))
    s12 = next(j for j in nz if ld["wt"][j] == tuple(x + y for x, y in
                                                     zip(ld["wt"][a1], ld["wt"][a2], strict=True)))
    return ld["wt"][a1], ld["wt"][a2], a1, a2, s12


def untwisted_triplet_orientation() -> dict[tuple[str, int], str]:
    """For each su(3) block and eigenspace e(j/6), j = 1, 2, 4, 5: '3' if the highest-weight
    vectors of its triplets are lowered by J_{-alpha1} (weights mu, mu - a1, mu - a1 - a2), '3bar'
    if by J_{-alpha2}. Same convention as family_sector_tests."""
    ld = lie_data()
    a, n = ld["a"], ld["dim"]
    out = {}
    for blk in ("A", "B"):
        _, _, i1, i2, i12 = _simple_roots(blk)
        for j in (1, 2, 4, 5):
            v = sl.null_space(a - np.exp(2j * np.pi * j / 6) * np.eye(n))
            pv = np.linalg.pinv(v)
            up = np.vstack([pv @ _ad(ld["J"][i]) @ v for i in (i1, i2, i12)])
            l1, l2 = (pv @ _ad(ld["J"][ld["neg"][i]]) @ v for i in (i1, i2))
            kinds = set()
            hw = sl.null_space(up)
            for t in range(hw.shape[1]):
                x = hw[:, t]
                n1, n2 = np.linalg.norm(l1 @ x), np.linalg.norm(l2 @ x)
                if n1 > 1e-8 and n2 < 1e-8:
                    kinds.add("3")
                elif n2 > 1e-8 and n1 < 1e-8:
                    kinds.add("3bar")
                elif n1 > 1e-8 and n2 > 1e-8:
                    kinds.add("other")
            out[(blk, j)] = "/".join(sorted(kinds))
    return out


# ======================================================= twisted sectors: I-charge supports

@cache
def theta3_subball_momenta() -> dict:
    """Massless left momenta of the theta^3 sector on the sub-ball: p in M* + 3h with p^2 <= 1,
    M = L^{theta^3} (Gamma^{theta^3} = H ⊕ M; H contributes only p = 0 at generic T).
    Returns the rank and det of M, the list (I-charge, p^2, theta-fixed, ambient p)."""
    s = b26.subball_left_roots()
    ld = lattice_data()
    g, th = sp.Matrix(s["G"].tolist()), sp.Matrix(s["Th"].tolist())
    mm = _left_kernel(th ** 3 - sp.eye(20))
    gm = mm * g * mm.T
    mamb = mm * ld["left"]
    dual = gm.inv() * mamb
    c0 = 3 * ld["h_amb"] * ld["form"] * mamb.T
    gd = dual * ld["form"] * dual.T
    out = []
    for c, nn in zc.shifted_vectors(gd, c0, 1):
        p = c * dual
        out.append((tuple(p * ld["form"] * ld["b1"].T), nn,
                    (p * ld["theta"] - p).is_zero_matrix, p))
    return {"rank": mm.rows, "det": int(gm.det()), "states": out, "M_amb": mamb}


def sector_supports() -> dict[str, set]:
    """I-charges of the massless states of each twisted sector (theta: the 27 family charges;
    theta^2: front_b12.sector_states(2), moduli-independent; theta^3: theta3_subball_momenta)."""
    return {"theta": {tuple(c) for c in f12.family_charges()},
            "theta2": {tuple(q) for q, _, _ in f12.sector_states(2)},
            "theta3": {q for q, _, _, _ in theta3_subball_momenta()["states"]}}


def _root_weights() -> dict[str, list[tuple]]:
    ld = lie_data()
    out: dict = {"F": [], "A": [], "B": []}
    for i, w in ld["wt"].items():
        if any(w):
            out[ld["blk"][i]].append(w)
    return out


def _add(*vs):
    return tuple(sum(x) for x in zip(*vs, strict=True))


def pattern_tests(st: set) -> dict:
    """Necessary conditions on a set of I-charges: su(2) pairs (q, q + r, r an F-root weight),
    su(3)_X unit triangles (q, q + a, q + a + b with a, b, a + b X-root weights), (3,2) patterns
    (a unit triangle all of whose points are also shifted by one F-root weight) and su(3)_A x
    su(3)_B patterns (an A triangle shifted by a B root, or a B triangle shifted by an A root)."""
    rw = _root_weights()
    rset = {x: set(v) for x, v in rw.items()}

    def triangles(x):
        out = []
        for q in st:
            for a, b in itertools.product(rw[x], repeat=2):
                if _add(a, b) in rset[x] and _add(q, a) in st and _add(q, a, b) in st:
                    out.append((q, _add(q, a), _add(q, a, b)))
        return out

    tri = {x: triangles(x) for x in ("A", "B")}
    res = {"su2_pairs": sum(1 for q in st for r in rw["F"] if _add(q, r) in st),
           "tri_A": len(tri["A"]), "tri_B": len(tri["B"])}
    res["(3,2)"] = sum(1 for x in ("A", "B") for t in tri[x] for r in rw["F"]
                       if all(_add(p, r) in st for p in t))
    res["(3,3)_AB"] = sum(1 for x, y in (("A", "B"), ("B", "A")) for t in tri[x] for r in rw[y]
                          if all(_add(p, r) in st for p in t))
    return res


def family_sector_tests() -> dict:
    """Pattern tests on the 27 family charges, plus the orientation of the su(3)_B triangles in
    the convention of untwisted_triplet_orientation."""
    st = sector_supports()["theta"]
    res = pattern_tests(st)
    for blk in ("A", "B"):
        a1, a2, *_ = _simple_roots(blk)
        n3 = sum(1 for c in st if _add(c, tuple(-x for x in a1)) in st
                 and _add(c, tuple(-x for x in a1), tuple(-x for x in a2)) in st
                 and _add(c, a1) not in st and _add(c, a2) not in st)
        n3b = sum(1 for c in st if _add(c, tuple(-x for x in a2)) in st
                  and _add(c, tuple(-x for x in a1), tuple(-x for x in a2)) in st
                  and _add(c, a1) not in st and _add(c, a2) not in st)
        res[f"orient_{blk}"] = (n3, n3b)
    # projection of the 27 charges onto the three planes: multiset of plane norms
    return res


def plane_profile() -> dict[str, Counter]:
    """Norms of the projections of the 27 family charges onto the F, A, B planes of I."""
    rw = _root_weights()
    st = sector_supports()["theta"]
    out = {}
    for x in ("F", "A", "B"):
        basis = []
        for w in rw[x]:
            if sp.Matrix([list(b) for b in basis + [w]]).rank() > len(basis):
                basis.append(w)
        bm = sp.Matrix([list(b) for b in basis])
        gi = lattice_data()["g1"].inv()
        gb = bm * gi * bm.T
        cnt: Counter = Counter()
        for c in st:
            y = gb.inv() * (bm * gi * sp.Matrix([list(c)]).T)
            cnt[(y.T * gb * y)[0]] += 1
        out[x] = cnt
    return out


# ================================================================ R1474: weight-edge paradox

def edge_paradox_count() -> int:
    """Number of (state, bracket) pairs in the family sector where an su(3) root weight joins two
    massless weights q, q + c (c = a + b, [J_a, J_b] ∝ J_c ≠ 0) while neither q + a nor q + b is
    massless: there a non-zero J_c would contradict [J_a, J_b] ∝ J_c, so such edges must vanish."""
    ld = lie_data()
    f, cur, wt = ld["f"], ld["J"], ld["wt"]
    st = sector_supports()["theta"]
    triples = []
    for i, j, l_ in itertools.product(cur, repeat=3):
        if i < j and any(wt[l_]) and _add(wt[i], wt[j]) == wt[l_]:
            b = np.einsum("i,j,ijk->k", cur[i], cur[j], f)
            if abs(np.vdot(cur[l_], b)) > 1e-9:
                triples.append((i, j, l_))
    return sum(1 for q in st for i, j, l_ in triples
               if _add(q, wt[l_]) in st and _add(q, wt[i]) not in st and _add(q, wt[j]) not in st)


def toy_d4_paradox() -> dict:
    """Toy: one D4 of pair A with psi = theta^2 (order 3, fixed algebra su(3) + u(1)^2). For each
    class of D4*/D4, the minimal projected momenta of the psi-twisted module and the number of
    'edge paradoxes' as in edge_paradox_count (non-zero: the edge test is not a valid criterion)."""
    from sympy.matrices.normalforms import hermite_normal_form

    s = b26.subball_left_roots()
    r, g, th = s["R"], s["G"], s["Th"]
    comp = b26._components(r, g)
    rs = r[[i for i in range(len(r)) if comp[i] == 1]]
    t2 = th @ th
    hh = hermite_normal_form(sp.Matrix(rs.tolist()).T).T
    bz = np.array([list(x) for x in hh.tolist() if any(x)], dtype=int)
    gd = bz @ g @ bz.T
    amat = np.round(np.linalg.lstsq(bz.T.astype(float), (bz @ t2).T.astype(float),
                                    rcond=None)[0].T).astype(int)
    assert (amat @ bz == bz @ t2).all()
    fx = sl.null_space((amat - np.eye(4)).T)
    mm = fx.T @ gd @ fx

    def proj(x):
        return fx @ np.linalg.solve(mm, fx.T @ gd @ x)

    def nrm(x):
        return float(x @ gd @ x)

    roots = [proj(np.linalg.lstsq(bz.T.astype(float), x.astype(float), rcond=None)[0]) for x in rs]
    nz = [p for p in roots if nrm(p) > 1e-9]
    tri = [(a, b, c) for a, b, c in itertools.product(nz, repeat=3) if np.allclose(a + b, c)]
    gi = np.linalg.inv(gd)
    out = {}
    for ci, y0 in enumerate([np.zeros(4)] + [gi[i] for i in range(4)]):
        pts = np.unique(np.round(np.array([proj(y0 + np.array(x, float)) for x in
                                           itertools.product(range(-3, 4), repeat=4)]), 9),
                        axis=0)
        ns = np.array([nrm(p) for p in pts])
        mn = ns.min()
        low = pts[np.abs(ns - mn) < 1e-9]

        def has(p, low=low):
            return bool(np.any(np.abs(low - p).max(axis=1) < 1e-6))
        viol = sum(1 for q in low for a, b, c in tri
                   if has(q + c) and not has(q + a) and not has(q + b))
        out[ci] = (round(mn, 9), len(low), viol)
    return out


# ======================================================= R1475-R1476: theta^3 under so(8)_F

@cache
def theta3_so8_content() -> dict:
    """Split the norm-1 theta^3 momenta into their so(8)_F part (projection on the fixed D4) and
    the complement; so(8)_F reps 8_v, 8_s, 8_c have norm-1 weights in D4*."""
    s = b26.subball_left_roots()
    ld = lattice_data()
    comp = b26._components(s["R"], s["G"])
    rf = sp.Matrix([list(s["R"][i]) for i in range(len(s["R"])) if comp[i] == 0]) * ld["left"]
    rows: list = []
    for i in range(rf.rows):
        if sp.Matrix.vstack(*(rows + [rf.row(i)])).rank() > len(rows):
            rows.append(rf.row(i))
    fb = sp.Matrix.vstack(*rows)
    gfi = (fb * ld["form"] * fb.T).inv()
    nf: Counter = Counter()
    comps: Counter = Counter()
    for _, nn, _, p in theta3_subball_momenta()["states"]:
        if nn != 1:
            continue
        pf = ((p * ld["form"] * fb.T) * gfi) * fb
        x = (pf * ld["form"] * pf.T)[0]
        nf[x] += 1
        if x == 1:
            comps[tuple(p - pf)] += 1
    return {"so8_norms": nf, "complements_of_8s": comps}


def nsv_theta3_degeneracy() -> int:
    """D_3 = sqrt(det'(1 - theta^3) on Gamma' / |M*/M|): theta^3 = -1 on 12 real dimensions of
    Gamma' (the -1 and zeta6 eigenspaces of L, 8, and W_R, 4), so det' = 2^12."""
    m = theta3_subball_momenta()
    s = b26.subball_left_roots()
    th = s["Th"]
    t3 = np.linalg.matrix_power(th, 3)
    minus_l = 20 - np.linalg.matrix_rank(t3 + np.eye(20))   # dim of the -1 eigenspace in L
    minus = minus_l + 4                                       # plus W_R
    d2 = sp.Integer(2) ** minus / m["det"]
    return int(sp.sqrt(d2))


def n2_coefficient_so8f() -> int:
    """2 C(so8) - sum over hypers T(R) for so(8)_F in the <theta^3> sub-orbifold: the theta^3
    twisted sector gives D_3 x (8_v + 8_s + 8_c) left Weyl fermions (one R ground state of each
    helicity), i.e. sum_hyp T = (1/2) D_3 x 3; the untwisted theta^3-odd states are so(8)_F singlets
    (eigenspaces e(1/6), e(1/2), e(5/6) carry no su(2) charge)."""
    c = theta3_so8_content()
    n8 = c["so8_norms"][1] // 8
    return 2 * 6 - sp.Rational(nsv_theta3_degeneracy() * n8, 2)


KAC_X = (sp.Rational(1, 2), sp.Rational(1, 2), sp.Rational(1, 6), sp.Rational(1, 6))


def kac_eigen_table() -> dict:
    """theta on so(8)_F is inner of order 3 with fixed su(2)^3 + u(1) (Kac labels (0,0,1,0,1)):
    conjugate to exp(2 pi i x.p), x = (1/2, 1/2, 1/6, 1/6) in the orthonormal D4 basis
    (alpha1 = e1 - e2, alpha2 = e2 - e3, alpha3 = e3 - e4, alpha4 = e3 + e4). For each eigenvalue
    e(x.w) on 8_v + 8_s + 8_c: the doublet counts T_i for su(2)_i with roots e1 - e2 (i = 1),
    e3 - e4 (i = 3), e1 + e2 (i = 0), and the u(1)_F charge y.w, y = (0, 0, 1, 1)."""
    half = sp.Rational(1, 2)
    ws = [tuple(s * (1 if i == j else 0) for i in range(4)) for j in range(4) for s in (1, -1)]
    ws += [tuple(half * s for s in ss) for ss in itertools.product((1, -1), repeat=4)]
    roots = {1: (1, -1, 0, 0), 3: (0, 0, 1, -1), 0: (1, 1, 0, 0)}
    y = (0, 0, 1, 1)
    table: dict = {}
    for w in ws:
        ph = sum(a * b for a, b in zip(KAC_X, w, strict=True)) % 1
        table.setdefault(ph, []).append(w)
    out = {}
    for ph, wl in table.items():
        wset = set(wl)
        t, an = {}, {}
        for i, rt in roots.items():
            # doublets of su(2)_i: weights with w.rt = +-1 paired by rt (each doublet has T = 1/2)
            npair = sum(1 for w in wl if sum(a * b for a, b in zip(w, rt, strict=True)) == 1
                        and tuple(a - b for a, b in zip(w, rt, strict=True)) in wset)
            t[i] = sp.Rational(npair, 2)
            an[i] = sum((sp.Rational(1, 2) * sum(a * b for a, b in zip(w, y, strict=True))
                         for w in wl if sum(a * b for a, b in zip(w, rt, strict=True)) == 1
                         and tuple(a - b for a, b in zip(w, rt, strict=True)) in wset),
                        sp.Integer(0))
        charges = Counter(sum(a * b for a, b in zip(w, y, strict=True)) for w in wl)
        out[ph] = {"dim": len(wl), "T": t, "A": an, "y": dict(charges)}
    return out


def su2_beta_options() -> dict:
    """b(su(2)_i) = 3 C - T(untwisted) - T(theta^3) with C = 2, T(untwisted (2,2,2)) = 2, for each
    pair of eigenvalues selected by the two degenerate theta^3 ground states; keeps the pairs whose
    mixed u(1)_F - su(2)_i^2 anomaly from theta^3 is the same for i = 0, 1, 3 (universality; the
    untwisted (2,2,2) contributes equally to all three). Keys: eigenvalue phases; values: b for
    su(2)_0, su(2)_1, su(2)_3 (Kac labels)."""
    tab = kac_eigen_table()
    out = {}
    for p1, p2 in itertools.combinations_with_replacement(sorted(tab), 2):
        an = {i: tab[p1]["A"][i] + tab[p2]["A"][i] for i in (0, 1, 3)}
        if len(set(an.values())) == 1:
            out[(p1, p2)] = tuple(4 - tab[p1]["T"][i] - tab[p2]["T"][i] for i in (0, 1, 3))
    return out


# ================================================================ R1477: racetrack height

def racetrack_height(re_s: float, k1: float, b1: float, bp1: float, k2: float, b2: float,
                     bp2: float) -> float:
    """Im T where |W_1| = |W_2| for W_a = exp(-24 pi^2 k_a S / b_a) eta(T)^{6 b'_a / b_a}
    (prefactors of order one), using log|eta(T)| = -pi Im T / 12 + O(e^{-2 pi Im T})."""
    num = 24 * np.pi ** 2 * re_s * (k1 / b1 - k2 / b2)
    den = 6 * (bp1 / b1 - bp2 / b2) * np.pi / 12
    return float(num / den)
