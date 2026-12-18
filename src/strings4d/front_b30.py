"""Front B-30: the 3 fixed points as colour. The full su(3)_F content of every sector at P*, its
cubic anomaly, and the search for a weak group and hypercharge (notes/front-b-30.md, R1700-R1708).

Author: opus-5.5-high (2026-12-18). Issue #606.

Setting as in strings4d.front_b28. At the point P* of the Wilson-line 4-ball (v = V_PSTAR) the
theta-fixed D4 (call it D4_F) gives an su(3)_F whose 8 currents carry the 8 non-zero family classes
(Pauli grading), so it acts on the 3 fixed points of the theta sector as a triplet (R1482). Here
su(3)_F is read as colour (R1486) and every sector is checked:

* untwisted: the only su(3)_F-charged weight-one states are the 28 of D4_F. theta has order 3 on
  them: e(0) = 8 (the gauge bosons), e(1/3) and e(2/3) = 10 and 10bar (quadratic Casimir 2 x that
  of the adjoint; cubic trace +-27 x that of the Pauli triplet). One of them gives the left-handed
  untwisted matter (right-moving R ground state of phase e(-+1/3));
* theta / theta^5: per I-charge one triplet of su(3)_F (the fixed points, multiplicity D_1 = 3),
  27 charges, all of one helicity (exact engine, front_a3.Orbifold);
* theta^2 / theta^4: 6 I-charges, each with BOTH helicities and multiplicity 3 (the H Heisenberg
  factor, conjugate pairing -B). The left-moving part of the two helicity states is the same, so
  the pair is vector-like under the whole gauge group: 6 Dirac pairs (3bar, q) + (3, -q);
* theta^3: at P* the 247 massless momenta (M^{theta^3})* + 3h orthogonal to R all have zero D4_F
  component: su(3)_F singlets (on the sub-ball the old D4_F gave 8v + 8s + 8c, R1475).

Cubic anomaly: 27 A(3) + A(10bar) = 27 - 27 = 0 (the relative sign is the one twisted-module
convention not computed here; the other sign would give 54, forbidden by modular invariance).
The chiral su(3)_F content is 27 x 3 + 10bar: no chiral antitriplet.

Weak group. A current that commutes with su(3)_F and acts on the massless theta states must have
family class 0 (a class c != 0 current acts as X (x) sigma_c, which does not commute with an
irreducible su(3) on the fixed points unless X = 0). At P* the class-0 algebra is abelian. On the
locus B^2 of B^4 where D4_F stays massless, a seeded scan finds points (V_W) with gauge algebra
su(3)_F + su(3)_W + u(1)^6, su(3)_W of class 0 with the six su(3)_B weights of the sub-ball: the
theta sector is 3 x (3, 3) + 18 x (3, 1), theta^2 is su(3)_W-singlet. No isolated class-0 su(2)
with a non-zero I-weight appears in the scan (always the full hexagon). Hypercharge: no linear
function of the I-charges gives Y = 1/6 to three su(2) doublets inside the (3, 3) (su(2) any root
of su(3)_W) and Y = -2/3, 1/3 to the six theta^2 antitriplets.
"""

from __future__ import annotations

import itertools
import json
from collections import Counter
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import scipy.linalg as sl
import sympy as sp
from scipy.optimize import least_squares

from strings4d import front_a3 as fa
from strings4d import front_b26 as b26
from strings4d import front_b27 as b27
from strings4d import front_b28 as b28
from strings4d import z6ii_chirality as zc
from strings4d.front_b7 import _left_kernel

OMEGA = np.exp(2j * np.pi / 3)
HALF = Fr(1, 2)
# A point of the locus B^2 (D4_F massless) with an extra class-0 su(3)_W (seeded scan, seed 1).
V_W = (-3, -9, -6, 9, 9, 10, -5, -2, -6, -2, -5, 0, -6, 2, 4, 3, 4, 5, 3, -4, 0, -7, -4, 5)
# Planes of I = A2(2)^3 in the engine's I-charge coordinates (block-diagonal Gram of orb.I).
ENGINE_PLANES = ((0, 5), (1, 2), (3, 4))


# ================================================================ su(3)_F at P*

@cache
def pstar_lie() -> dict:
    """Roots at P*, structure constants, physical lift, the theta-fixed component D4_F, the
    28-dimensional subalgebra so(8)_F (orthonormal basis V) and the su(3)_F currents J[c], one for
    each non-zero family class c."""
    d = b28.setup()
    g, th = d["G"], d["Th"]
    r = b28.left_roots(np.array(b28.V_PSTAR))
    k, n = g.shape[0], len(r)
    f = b26._structure_constants(r, g)
    a, _ = b28.physical_lift(r)
    comp = b26._components(r, g)
    tidx = {tuple(x): i for i, x in enumerate(r)}
    fixed = [c for c in sorted(set(comp.tolist()))
             if comp[tidx[tuple(r[np.nonzero(comp == c)[0][0]] @ th)]] == c]
    assert len(fixed) == 1
    ridx = np.nonzero(comp == fixed[0])[0]
    e = np.zeros((k + n, len(ridx)))
    for j, i in enumerate(ridx):
        e[k + i, j] = 1
    br = np.einsum("xa,yb,xyk->abk", e, e, f).reshape(-1, k + n).T
    v = sl.orth(np.hstack([e, br]))
    cl = {int(i): b28.family_class(r[i]) for i in ridx}
    cur = {}
    for c in sorted(set(cl.values())):
        mask = np.zeros(k + n, bool)
        for i in ridx:
            mask[k + i] = cl[int(i)] == c
        sub = b28._sub(a, mask)
        assert sub.shape[1] == 1
        cur[c] = sub[:, 0]
    rep = {c: r[next(i for i in ridx if cl[int(i)] == c)] for c in cur}
    return {"r": r, "f": f, "a": a, "k": k, "ridx": ridx, "V": v, "J": cur, "rep": rep}


def _ad(x: np.ndarray) -> np.ndarray:
    return np.einsum("i,ijk->kj", x, pstar_lie()["f"])


def theta_eigenspace(j: int) -> np.ndarray:
    """Eigenspace e(j/6) of theta inside the 28 of D4_F (columns in the full algebra)."""
    p = pstar_lie()
    v = p["V"]
    m = v.conj().T @ p["a"] @ v
    return v @ sl.null_space(m - np.exp(2j * np.pi * j / 6) * np.eye(v.shape[1]))


def untwisted_su3f() -> dict:
    """{j: (dim of e(j/6) in the 28, quadratic Casimir / Casimir of the adjoint)} and the
    invariance error of the 28 under theta."""
    p = pstar_lie()
    v, a = p["V"], p["a"]
    cls = sorted(p["J"])
    jm = np.array([p["J"][c] for c in cls]).T
    pj = np.linalg.pinv(jm)
    adj = [pj @ _ad(p["J"][c]) @ jm for c in cls]
    kap = np.array([[np.trace(x @ y) for y in adj] for x in adj])
    ki = np.linalg.inv(kap)
    cas_adj = float(np.real(np.trace(sum(ki[i, j] * adj[i] @ adj[j]
                                         for i in range(8) for j in range(8)))) / 8)
    out = {}
    for j in range(6):
        w = theta_eigenspace(j)
        if w.shape[1] == 0:
            continue
        pw = np.linalg.pinv(w)
        rho = [pw @ _ad(p["J"][c]) @ w for c in cls]
        cas = sum(ki[s, t] * rho[s] @ rho[t] for s in range(8) for t in range(8))
        ev = np.linalg.eigvals(cas) / cas_adj
        out[j] = (w.shape[1], float(np.real(ev).mean()), float(np.abs(ev - ev.mean()).max()))
    err = float(np.abs(v @ v.conj().T @ a @ v - a @ v).max())
    return {"spaces": out, "theta_invariance_error": err}


def _structure_in_classes() -> tuple[list, np.ndarray]:
    p = pstar_lie()
    cls = sorted(p["J"])
    jm = np.array([p["J"][c] for c in cls]).T
    pj = np.linalg.pinv(jm)
    fc = np.array([[pj @ np.einsum("i,j,ijk->k", p["J"][c], p["J"][e], p["f"]) for e in cls]
                   for c in cls])
    return cls, fc


def heisenberg_matrices(sign: int) -> dict:
    """W_c = X^a Z^b on the 3 fixed points, c = a c1 + b c2 with B(c1, c2) = 1; sign = +1 gives
    the group commutator W_c1 W_c2 W_c1^-1 W_c2^-1 = omega^(-B), sign = -1 its conjugate
    (omega^(+B))."""
    p = pstar_lie()
    cls = sorted(p["J"])

    def add(x, y):
        return tuple((s + t) % 3 for s, t in zip(x, y, strict=True))

    c1 = cls[0]
    c2 = next(c for c in cls if b28.pairing(p["rep"][c1], p["rep"][c]) == 1)
    x = np.roll(np.eye(3), 1, axis=0)
    z = np.diag([1, OMEGA, OMEGA ** 2])
    out = {}
    for s, t in itertools.product(range(3), repeat=2):
        c = (0, 0, 0, 0)
        for _ in range(s):
            c = add(c, c1)
        for _ in range(t):
            c = add(c, c2)
        m = np.linalg.matrix_power(x, s) @ np.linalg.matrix_power(z, t)
        out[c] = m if sign > 0 else m.conj()
    return out


def pauli_triplet(sign: int, seed: int = 0) -> tuple[np.ndarray, float]:
    """A 3-dimensional representation rho of su(3)_F with rho(J_c) = lambda_c W_c (W from
    heisenberg_matrices(sign)), by least squares on the 8 lambda_c. Returns (the 8 matrices in the
    order of sorted classes, max residual of the bracket relations)."""
    cls, fc = _structure_in_classes()
    w = heisenberg_matrices(sign)

    def mats(x):
        lam = x[:8] + 1j * x[8:]
        return [lam[i] * w[cls[i]] for i in range(8)]

    def res(x):
        rho = mats(x)
        out = []
        for i in range(8):
            for j in range(8):
                d = rho[i] @ rho[j] - rho[j] @ rho[i] - sum(fc[i, j, m] * rho[m] for m in range(8))
                out.append(d.ravel())
        o = np.concatenate(out)
        return np.concatenate([o.real, o.imag])

    rng = np.random.default_rng(seed)
    for _ in range(40):
        s = least_squares(res, rng.normal(size=16) * 2, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        lam = s.x[:8] + 1j * s.x[8:]
        err = float(np.abs(res(s.x)).max())
        if np.abs(lam).min() > 1e-3 and err < 1e-9:
            return np.array(mats(s.x)), err
    raise RuntimeError("no Pauli triplet found")


def cubic_index_ratios(seed: int = 1) -> dict:
    """{sign: {j: Tr_{e(j/6)}(Y^3) / Tr_rho(Y^3)}} for a random element Y of su(3)_F, j = 2, 4
    (the 10-dimensional eigenspaces), rho = pauli_triplet(sign): +-27 = the anomaly of 10 or
    10bar in units of a triplet."""
    p = pstar_lie()
    cls = sorted(p["J"])
    z = np.random.default_rng(seed).normal(size=(2, 8))
    y = z[0] + 1j * z[1]
    out = {}
    for sign in (1, -1):
        rho, _ = pauli_triplet(sign)
        y3 = np.tensordot(y, rho, axes=1)
        t3 = np.trace(y3 @ y3 @ y3)
        row = {}
        for j in (2, 4):
            w = theta_eigenspace(j)
            pw = np.linalg.pinv(w)
            yy = sum(y[i] * (pw @ _ad(p["J"][cls[i]]) @ w) for i in range(8))
            row[j] = complex(np.trace(yy @ yy @ yy) / t3)
        out[sign] = row
    return out


# ================================================================ other sectors at P*

def theta3_pstar() -> dict:
    """Massless theta^3 momenta at P*: p = x + 3h, x in (M^{theta^3})* orthogonal to the right
    plane R = span(v, theta v), p^2 <= 1 (right lattice momentum must vanish: the right twisted
    ground state already has (q + 3v)^2 = 1/2). Returns the count, the norm census and the census
    of the norms of the D4_F components."""
    d = b28.setup()
    gs, th = d["Gs"], sp.Matrix(d["Th"].tolist())
    m3 = _left_kernel(th ** 3 - sp.eye(24))
    gm = m3 * gs * m3.T
    dual = gm.inv() * m3
    v = sp.Matrix([list(b28.V_PSTAR)])
    rr = sp.Matrix.vstack(v, v * th)
    c = dual * gs * rr.T
    den = sp.ilcm(*[sp.Rational(x).q for x in c])
    xb = _left_kernel(c * den) * dual
    gx = xb * gs * xb.T
    h = sp.Matrix([[sp.nsimplify(x, rational=True, tolerance=1e-12) for x in d["h0"]]]) * gs.inv()
    assert (h * gs * rr.T).is_zero_matrix
    cen = (3 * h * gs * xb.T) * gx.inv()
    assert (cen * xb - 3 * h).is_zero_matrix
    states = zc.shifted_vectors(gx, cen, 1)
    p = pstar_lie()
    fr = sp.Matrix([list(p["r"][i]) for i in p["ridx"]])
    rows: list = []
    for i in range(fr.rows):
        if sp.Matrix.vstack(*(rows + [fr.row(i)])).rank() > len(rows):
            rows.append(fr.row(i))
    fb = sp.Matrix.vstack(*rows)
    gfi = (fb * gs * fb.T).inv()
    norms: Counter = Counter()
    fnorms: Counter = Counter()
    for cc, nn in states:
        x = cc * xb
        pf = ((x * gs * fb.T) * gfi) * fb
        norms[nn] += 1
        fnorms[(pf * gs * pf.T)[0]] += 1
    return {"rank_M3": m3.rows, "rank_X": xb.rows, "count": len(states), "norms": norms,
            "D4F_norms": fnorms}


# ================================================================ twisted sectors (exact engine)

@cache
def engine_key() -> str:
    """First chiral shift coset of the engine data (all eight give the same profile, R1450)."""
    data = json.loads(fa.DATA.read_text())
    return next(k for k in data["shifts"] if k and any(c != "0" for c in k))


@cache
def engine_sector(a: int) -> dict:
    return fa.leech_model(engine_key()).sector(a)


def helicity_table(a: int) -> dict:
    """{I-charge: Counter(helicity -> multiplicity)} for the fermions of sector a."""
    out: dict = {}
    for (ch, r, _), n in engine_sector(a).items():
        if r[0].denominator == 2:
            out.setdefault(ch, Counter())[r[0]] += n
    return out


def twisted_summary() -> dict:
    """theta sector: number of charges, multiplicities, helicities. theta^2: the same, and whether
    every charge has both helicities with equal multiplicity and equal p_L^2 (same left part)."""
    t1, t2 = helicity_table(1), helicity_table(2)
    pl2 = {}
    for (ch, r, p), _ in engine_sector(2).items():
        if r[0].denominator == 2:
            pl2.setdefault(ch, set()).add(p)
    return {"theta_charges": len(t1),
            "theta_profile": Counter(tuple(sorted(c.items())) for c in t1.values()),
            "theta2_charges": len(t2),
            "theta2_profile": Counter(tuple(sorted(c.items())) for c in t2.values()),
            "theta2_vectorlike": all(c[-HALF] == c[HALF] for c in t2.values()),
            "theta2_same_left": all(len(s) == 1 for s in pl2.values())}


def su3f_anomaly() -> dict:
    """Cubic su(3)_F anomaly in units of a triplet, per sector, for the two relative orientations
    of the theta triplet and the untwisted 10 (s = +1: opposite, s = -1: equal)."""
    ts = twisted_summary()
    n3 = sum(c[-HALF] - c[HALF] for c in helicity_table(1).values()) // 3
    ratio = round(abs(cubic_index_ratios()[1][4].real))
    th3 = theta3_pstar()["D4F_norms"]
    out = {}
    for s in (1, -1):
        parts = {"theta": n3, "untwisted": -s * ratio,
                 "theta2_theta4": 0 if ts["theta2_vectorlike"] else None,
                 "theta3": 0 if set(th3) == {0} else None}
        out[s] = (parts, sum(parts.values()))
    return out


# ================================================================ the locus B^2 and su(3)_W

def locus_point(vm=V_W) -> dict:
    """Gauge algebra at a point of B^4 and its class-0 currents with holonomy 1: their I-weights,
    the hexagons (su(3) weight systems) and lone +-pairs (su(2)), whether su(3)_F (a theta-stable
    component with 8 non-zero classes) is present, and for each hexagon the number of theta-sector
    unit triangles (complete triplet patterns among the 27 charges)."""
    d = b28.setup()
    g, th, ic = d["G"], d["Th"], d["Ic"]
    r = b28.left_roots(np.array(vm))
    alg = b28.point_algebra(r, blocks=True)
    a, _ = b28.physical_lift(r)
    k = g.shape[0]
    wts = []
    for o in b26._orbits(r, th):
        x = r[o[0]]
        if b28.family_class(x) != (0, 0, 0, 0) or abs(b26._holonomy(a, k, o) - 1) > 1e-6:
            continue
        wts.append(tuple(int(round(t)) for t in x @ ic))
    nz = {w for w in wts if any(w)}
    hexes = set()
    for w1, w2 in itertools.product(nz, repeat=2):
        s = b27._add(w1, w2)
        if s in nz and b27._ip(w1, w2) == -b27._ip(w1, w1) / 2:
            hx = frozenset([w1, w2, s] + [tuple(-t for t in x) for x in (w1, w2, s)])
            if hx <= nz:
                hexes.add(hx)
    used = set().union(*hexes) if hexes else set()
    lone = sorted(w for w in nz - used if w > tuple(-t for t in w))
    su3f = [bk for bk in alg["blocks"]
            if sum(1 for c, n in bk["graded"].items() if c != (0, 0, 0, 0) and n > 0) == 8]
    return {"n_roots": len(r), "dim": alg["dim"], "derived": alg["derived"],
            "dim0": alg["dim0"], "derived0": alg["derived0"], "su3F": len(su3f),
            "hexagons": [sorted(h) for h in hexes], "lone_su2": lone,
            "triangles": [len(theta_triangles(h)) for h in hexes],
            "zero_weight_class0": wts.count((0,) * 6)}


def theta_triangles(weights) -> list[frozenset]:
    """Complete su(3) triplet patterns {q, q + w1, q + w1 + w2} among the 27 theta charges for a
    hexagon of root I-weights."""
    st = b27.sector_supports()["theta"]
    w = set(weights)
    out = set()
    for q in st:
        for w1, w2 in itertools.product(w, repeat=2):
            if b27._add(w1, w2) in w and b27._ip(w1, w2) == -b27._ip(w1, w1) / 2:
                t = (q, b27._add(q, w1), b27._add(q, w1, w2))
                if all(x in st for x in t):
                    out.add(frozenset(t))
    return sorted(out, key=sorted)


def doublets(w) -> list[tuple]:
    """Symmetric weight pairs (q, q + w) among the 27 theta charges: 2 q.w + w^2 = 0."""
    st = b27.sector_supports()["theta"]
    ip = b27._ip
    return [(q, b27._add(q, w)) for q in sorted(st)
            if b27._add(q, w) in st and 2 * ip(q, w) + ip(w, w) == 0]


def hypercharge_search(weights=None) -> dict:
    """Linear hypercharges Y(q) = y.q on the I-charges with: Y.w = 0 for the weak root w (any
    root of the hexagon), Y = 1/6 on both members of 3 theta doublets (quark doublets (3, 2)),
    and on the 6 theta^2 charges (left-handed antitriplets) three times -2/3 and three times 1/3.
    Returns the number of systems tried and of solutions."""
    weights = b27._root_weights()["B"] if weights is None else weights
    st2 = sorted(b27.sector_supports()["theta2"])
    t2 = np.array([[float(x) for x in q] for q in st2])
    tried = sols = 0
    for w in weights:
        pairs = doublets(w)
        for trip in itertools.combinations(range(len(pairs)), 3):
            rows, rhs = [[float(t) for t in w]], [0.0]
            for i in trip:
                for x in pairs[i]:
                    rows.append([float(t) for t in x])
                    rhs.append(1 / 6)
            for uc in itertools.combinations(range(6), 3):
                a = np.array(rows + list(t2))
                b = np.array(rhs + [(-2 / 3 if j in uc else 1 / 3) for j in range(6)])
                y = np.linalg.lstsq(a, b, rcond=None)[0]
                tried += 1
                sols += int(np.abs(a @ y - b).max() < 1e-6)
    return {"tried": tried, "solutions": sols}


def family_structure() -> dict:
    """The 27 theta charges as a product over the three planes of I = A2(2)^3 (engine
    coordinates): values per plane and whether every combination occurs."""
    qs = sorted(helicity_table(1))
    per = [sorted({tuple(q[i] for i in pl) for q in qs}) for pl in ENGINE_PLANES]
    combos = {tuple(tuple(q[i] for i in pl) for pl in ENGINE_PLANES) for q in qs}
    return {"values_per_plane": [len(p) for p in per],
            "product": len(combos) == len(qs) == int(np.prod([len(p) for p in per]))}


def scan_su3f_locus(seed: int, n_points: int, max_orbits: int = 2,
                    bound: float = 6.0) -> list[dict]:
    """Random points of the locus B^2 = {v in B^4 : D4_F massless}: D4_F span plus 1..max_orbits
    theta-orbits of class-0 roots of the window (at least one with an su(3)_A or su(3)_B weight,
    the weights that join theta charges) made massless. Each point: locus_point summary."""
    d = b28.setup()
    g, th, lw, tl = d["G"], d["Th"], d["Lw_M"], d["TL"]
    glw = lw @ g @ lw.T
    al, be = np.array(b28.D4_ALPHA), np.array(b28.D4_BETA)
    s_d = np.vstack([al, al @ tl, be, be @ tl]) @ lw
    cand = b28.class0_window(bound)
    ic = d["Ic"]
    rw = b27._root_weights()
    pw = set(rw["A"]) | set(rw["B"])
    good = [i for i, c in enumerate(cand) if tuple(int(round(t)) for t in c @ ic) in pw]
    xs = np.array([b28._proj_lw(c) for c in cand])
    rng = np.random.default_rng(seed)
    out, tries = [], 0
    while len(out) < n_points and tries < 300 * n_points:
        tries += 1
        m = int(rng.integers(1, max_orbits + 1))
        idx = [int(rng.choice(good))] + [int(i) for i in rng.choice(len(cand), size=m - 1,
                                                                    replace=False)]
        s = np.vstack([s_d] + [np.vstack([xs[i], xs[i] @ th]) for i in idx])
        u, sv, _ = np.linalg.svd(s.T, full_matrices=False)
        bsp = u[:, sv > 1e-9]
        if np.linalg.eigvalsh(bsp.T @ g @ bsp).min() < 1e-9:
            continue
        a = lw @ g @ s.T
        arat = sp.Matrix([[sp.nsimplify(t, tolerance=1e-9, rational=True) for t in row]
                          for row in a.T.tolist()])
        ns = arat.nullspace()
        if not ns:
            continue
        c = np.array(sp.Matrix.hstack(*[w * sp.ilcm(*[sp.fraction(t)[1] for t in w])
                                        for w in ns]).T.tolist(), dtype=float)
        gc = c @ glw @ c.T
        v = None
        for _ in range(3000):
            cc = rng.integers(-5, 6, size=len(c))
            if cc @ gc @ cc < -1e-9:
                v = cc @ c
                break
        if v is None:
            continue
        vm = tuple(int(t) for t in np.round(v @ lw).astype(int))
        rec = locus_point(vm)
        rec["v"] = vm
        out.append(rec)
    return out
