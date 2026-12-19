"""Front B-34: the action of k = theta^3_L on the twisted ground states, and the full spectrum of
G = <theta> x <k> on the chiral Leech model (notes/front-b-34.md, R1740-R1747).

Author: opus-5.5-high (2026-12-18). Issue #606.

Setting as in strings4d.front_b33: Gamma (even, unimodular, signature (22, 6)), theta = 6A x
Z6-II with the order-3 chiral shift h0, k = -1 on WLm ⊕ WL6 (theta^3 on the left movers), exact
SL(2, Z) engine front_a3.Orbifold.

The missing traces (front-b-33, R1734) are Z(theta, k) and Z(theta^3, k); their SL(2, Z) orbits
(48 and 6 pairs) give every non-cyclic pair of G. They are derived here from the twisted-module
structure of Bakalov-Kac (arXiv:math/0402315, Sec. 4):

* a sigma-twisted module (sigma = theta^a) is S(h_sigma^-) ⊗ Omega; on Omega the operators U_alpha
  shift the momentum by pi_0(alpha) and obey U_a U_b = eps(a, b) B_{a,b}^{-1} U_{a+b} (4.42) with
  the commutator (4.44): for beta with pi_0(beta) = 0, C_{beta,gamma} =
  exp 2 pi i ((1 - sigma)^{-1} beta | gamma);
* k commutes with theta and fixes h0, so it acts on the (unique) twisted module by an operator K
  with K U_alpha K^-1 = s(alpha) U_{k alpha}. k fixes the momentum (k = 1 on Gamma^sigma for a = 1,
  3). Writing U_{k alpha} = (phase) U_{beta} U_alpha with beta = (k - 1) alpha = -2 pi_W(alpha):
  K is diagonal in the momentum, K|p> = c(p)|p>, with
      c(p + pi_0 alpha) / c(p) = A(alpha) exp 2 pi i (f(alpha) | p),
  where f(alpha) in Gamma^sigma ⊗ Q is fixed (mod Gamma^sigma) by f = -pi_0(lambda), lambda in
  Gamma with pi_perp(lambda) = (1 - sigma)^{-1} beta. So c is a quadratic phase in the momentum:
  c(p) = c0 exp 2 pi i (Q(x) + nu.alpha_x), x = p - a h0, with the polarisation of Q given by
  Phi_ij = (f(e_i) | e_j) (computed: values in Z/2, symmetric mod 1);
* k^2 = 1 and K^2 is a scalar (Schur), so c^2 is constant: nu = -diag(Phi)/2 + eps/2, and c must
  be a function of p (invariant under the lattice L0 = Gamma^sigma + ker pi_0): an affine F2
  system with 2^6 solutions eps (the quadratic refinements). For a = 1 the theta-twisted ground
  space at each momentum is (3 fixed points of H) ⊗ (1 state of Gamma'), K = c(p) on it; for
  a = 3 it is 2-dimensional (defect d = 2) and (k - 1) N lies in Q_sigma, so K = c(p) 1_2.

The 64 refinements are then filtered by the R1734 support test (Z(theta k, theta^-1) = ST Z(theta,
k) must live on the 26 keys of the cyclic theta k sector), by orbit closure and by integrality of
all twelve sector projections; c0 is fixed by integrality.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b12 as f12
from strings4d import front_b33 as b33
from strings4d.leech import _int_row_reduce

HALF = Fr(1, 2)
ELEMENTS = b33.ELEMENTS
FIXED_PIECES = {1: ("B10", "B11", "B12"),
                3: ("B10", "B11", "B12", "K0", "K1", "K2", "H")}


def _fr(x) -> Fr:
    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


# ================================================================ R1740: the ground-state phase


@cache
def twist_data(a: int, conv: str = "theta") -> dict:
    """Bakalov-Kac data of the theta^a-twisted ground states (a = 1, 3) and the action of k.

    Returns phi2 = 2 Phi (integer 28 x 28, Phi_ij = (f(e_i) | e_j)), the lift matrix (momentum ->
    an alpha in Gamma with pi_0 alpha = p - a h0), the F2 solutions eps, and checks:
    lift_exists (lambda exists for every basis alpha), well_defined (f(ker pi_0) in Gamma^sigma),
    symmetric (Phi - Phi^T integral). conv = 'thetainv' uses (1 - sigma^-1)^-1 instead."""
    o = b33.base()
    p = b33.pieces()["proj"]
    th = f12.leech_model().action_in_basis(1) ** a
    g = o.gram_l - o.gram_r
    e = sp.eye(28)
    pf = sum((p[n] for n in FIXED_PIECES[a]), sp.zeros(28, 28))
    pw = p["WLm0"] + p["WL60"]
    assert (pf * th - pf).is_zero_matrix
    _, u, r = _int_row_reduce((th - e).tolist())
    u = sp.Matrix(u)
    ui = u.inv()
    fixed = u[r:, :]
    s = th if conv == "theta" else th.inv()
    minv = (e - s + pf).inv()
    rows, lift_ok = [], True
    for i in range(28):
        x = -2 * e[i, :] * pw * minv                 # (1 - sigma)^-1 (k - 1) e_i
        c = x * ui
        lift_ok &= all(v.is_integer for v in c[:, :r])
        rows.append(c[:, r:] * fixed)                # f(e_i) (mod Gamma^sigma)
    fm = sp.Matrix.vstack(*rows)
    phi = fm * g
    _, u2, r2 = _int_row_reduce((g * fixed.T).tolist())
    ker = sp.Matrix(u2[r2:])                         # pi_0 = 0
    well = all(v.is_integer for v in ker * fm * ui)
    sym = all(v.is_integer for v in phi - phi.T)
    phi2 = np.array((2 * phi).tolist(), dtype=np.int64) if all(
        v.is_integer for v in 2 * phi) else None
    lat = o.lats[math_gcd(a)]
    bl = lat.basis
    t = bl * fixed.T * (fixed * fixed.T).inv()
    assert t * fixed == bl
    wf = (g * u.T).inv()
    lift = (t.T).inv() * wf[r:, :]
    assert lift * g * bl.T == sp.eye(bl.rows)
    l0 = sp.Matrix.vstack(bl, ker)
    eps = _refinements(phi2, l0) if phi2 is not None else []
    det_moving = abs(int((e - th + pf).det()))      # |det'(1 - sigma)| on the moving part
    return {"defect2": Fr(det_moving, lat.det), "a": a, "phi2": phi2, "lift": lift, "lat": lat,
            "eps": eps, "lift_exists": lift_ok,
            "well_defined": well, "symmetric": sym, "half_integral": phi2 is not None,
            "l0_index": abs(int(l0.det()))}


def fixed_points_untouched() -> dict:
    """k = 1 on H and Gamma = H ⊕ Gamma': the theta-twisted ground space is (3 fixed points of H)
    ⊗ (Gamma' part), and K acts on the first factor trivially. With the Gamma' defect 1 (a = 1),
    K is a scalar on the 3 fixed points: the three families survive or vanish together."""
    p = b33.pieces()["proj"]
    k = b33.kmat()
    td = twist_data(1)
    return {"k_trivial_on_H": k * p["H"] == p["H"] and p["H"] * k == p["H"],
            "defect2_theta": td["defect2"], "defect2_H": Fr(9),
            "defect2_Gamma_prime": td["defect2"] / 9, "defect2_theta3": twist_data(3)["defect2"]}


def math_gcd(a: int) -> int:
    from math import gcd
    return gcd(a, 6)


def _q4(phi2: np.ndarray, a: np.ndarray) -> int:
    """4 Q(a) mod 4 with Q(a) = sum_i Phi_ii a_i^2 / 2 + sum_{i<j} Phi_ij a_i a_j."""
    d = np.diag(phi2)
    tot = int(np.sum(d * a * a))
    up = np.triu(phi2, 1)
    tot += 2 * int(a @ up @ a)
    return tot % 4


def _nu4(phi2: np.ndarray, eps) -> np.ndarray:
    """4 nu with nu = -diag(Phi)/2 + eps/2."""
    return (-np.diag(phi2) + 2 * np.asarray(eps)) % 4


def _refinements(phi2: np.ndarray, l0: sp.Matrix) -> list[tuple[int, ...]]:
    """All eps in F2^28 with Q(rho) + nu.rho = 0 mod 1 on the lattice L0 (c is a function of the
    momentum and periodic in Gamma^sigma)."""
    a_rows, rhs = [], []
    for row in l0.tolist():
        a = np.array([int(x) for x in row], dtype=np.int64)
        val = (_q4(phi2, a) + int(_nu4(phi2, np.zeros(28, dtype=np.int64)) @ a)) % 4
        assert val % 2 == 0, val                    # 4(Q + nu0.rho) even: eps-solvable
        a_rows.append(a % 2)
        rhs.append((-(val // 2)) % 2)
    mx = np.hstack([np.array(a_rows), np.array(rhs)[:, None]]) % 2
    piv, rr = [], 0
    for c in range(28):
        pr = [i for i in range(rr, len(mx)) if mx[i, c]]
        if not pr:
            continue
        mx[[rr, pr[0]]] = mx[[pr[0], rr]]
        for i in range(len(mx)):
            if i != rr and mx[i, c]:
                mx[i] ^= mx[rr]
        piv.append(c)
        rr += 1
    assert not any(mx[i, 28] for i in range(rr, len(mx))), "no refinement"
    free = [c for c in range(28) if c not in piv]
    out = []
    for bits in itertools.product((0, 1), repeat=len(free)):
        ev = np.zeros(28, dtype=np.int64)
        for c, b in zip(free, bits, strict=True):
            ev[c] = b
        for i, c in enumerate(piv):
            ev[c] = (mx[i, 28] - sum(mx[i, cc] * ev[cc] for cc in free)) % 2
        out.append(tuple(int(x) for x in ev))
    return sorted(out)


@cache
def _lifts(a: int, conv: str = "theta") -> dict:
    """{MU key: (alpha, 4 Q(alpha) mod 4)} for the momentum classes of Z(theta^a, 1)."""
    o = b33.base()
    td = twist_data(a, conv)
    lat = td["lat"]
    d = o._D[lat_index(a)]
    g = o.gram_l - o.gram_r
    h = sp.Matrix([[a * x for x in o.h]])
    lift = td["lift"]
    out = {}
    for lv in o.Z(a, 0).values():
        for mu in lv.MU:
            key = tuple(int(x) for x in mu)
            if key in out:
                continue
            p = sp.Matrix([[Fr(int(x), d) for x in mu]]) * lat.basis
            z = (p - h) * g * lat.basis.T
            assert all(v.is_integer for v in z)
            al = np.array([int(x) for x in z * lift], dtype=np.int64)
            out[key] = (al, _q4(td["phi2"], al))
    return out


def lat_index(a: int) -> int:
    return math_gcd(a)


def ground_phase(a: int, eps, conv: str = "theta") -> dict:
    """{MU key: m} with c(p) = i^m (c0 = 1): the trace of k on the Gamma' ground state at p."""
    td = twist_data(a, conv)
    nu4 = _nu4(td["phi2"], eps)
    return {k: (q + int(nu4 @ al)) % 4 for k, (al, q) in _lifts(a, conv).items()}


def seed(a: int, eps, conv: str = "theta") -> dict:
    """Z(theta^a, k): Z(theta^a, 1) with -1 on the twisted WLm/WL6 oscillators and the quadratic
    ground-state phase c(p) (c0 = 1)."""
    z = b33._modify_seed(b33.base().Z(a, 0))
    ph = ground_phase(a, eps, conv)
    out = {}
    for key, lv in z.items():
        c = np.array([1j ** ph[tuple(int(x) for x in mu)] for mu in lv.MU])
        out[key] = fa.LatVec(lv.lat, lv.D, lv.MU, lv.NU, lv.C * c)
    return out


def _keys(z: dict) -> set:
    return {(ch, r, pl2) for (ch, pl2, r) in b33._expand_z(z)}


@cache
def _theta_k_keys() -> frozenset:
    return frozenset(b33.cyclic_trace((1, 1), (0, 0)))


def support_test(eps, conv: str = "theta") -> tuple[int, int]:
    """R1734 test: (#keys of Z(theta k, theta^-1) = S T Z(theta, k) inside the 26 keys of the
    cyclic theta k sector, #outside)."""
    z = fa.Orbifold.apply(fa.Orbifold.apply(seed(1, eps, conv), "T"), "S")
    ks = _keys(z)
    cyc = _theta_k_keys()
    return len(ks & cyc), len(ks - cyc)


@cache
def support_scan(conv: str = "theta") -> dict:
    """{eps: (inside, outside)} over the 64 refinements (a = 1)."""
    return {e: support_test(e, conv) for e in twist_data(1, conv)["eps"]}


# ================================================================ orbits and sectors


@cache
def orbit(a: int, eps, conv: str = "theta") -> dict:
    """SL(2, Z) orbit of the seed Z(theta^a, k): {'Z': {pair: z}, 'closure': worst defect}."""
    return b33._orbit(((a, 0), (0, 1)), seed(a, eps, conv))


def _orbit_trace(orb: dict, g1, g2) -> dict:
    out: dict = defaultdict(complex)
    for (ch, pl2, r), c in b33._expand_z(orb["Z"][(g1, g2)]).items():
        out[(ch, r, pl2)] += c
    return out


def which_orbit(g1, g2) -> int | None:
    """None (cyclic pair), 1 (generates G: orbit of (theta, k)), 3 (generates <theta^3, k>)."""
    if b33.cyclic_source(g1, g2) is not None:
        return None
    sub = {(0, 0)}
    frontier = [(0, 0)]
    while frontier:
        x = frontier.pop()
        for y in (g1, g2):
            z = b33._mul(x, y)
            if z not in sub:
                sub.add(z)
                frontier.append(z)
    return 1 if len(sub) == 12 else 3


@cache
def sector_parts(g1, e1, e3, conv: str = "theta") -> tuple[dict, dict, dict]:
    """(cyclic sum, sum over the theta-orbit pairs, sum over the theta^3-orbit pairs) of Z(g1, g2)
    over g2 in G, on massless keys (charge, r, pL^2/2), unnormalised."""
    parts = (defaultdict(complex), defaultdict(complex), defaultdict(complex))
    for g2 in ELEMENTS:
        w = which_orbit(g1, g2)
        if w is None:
            tr = b33.cyclic_trace(g1, g2)
            idx = 0
        elif w == 1:
            tr = _orbit_trace(orbit(1, e1, conv), g1, g2)
            idx = 1
        else:
            tr = _orbit_trace(orbit(3, e3, conv), g1, g2)
            idx = 2
        for k, c in tr.items():
            parts[idx][k] += c
    return tuple(dict(p) for p in parts)


def project(parts, c1: complex, c3: complex, strict: bool = True) -> dict | None:
    """Multiplicities (1/12)(A + c1 B1 + c3 B3) with the fermion sign; None if not a non-negative
    integer on every key (strict=False) or raises (strict=True)."""
    a, b1, b3 = parts
    out = {}
    for k in set(a) | set(b1) | set(b3):
        c = (a.get(k, 0) + c1 * b1.get(k, 0) + c3 * b3.get(k, 0)) / 12
        if k[1][0].denominator == 2:
            c = -c
        n = round(c.real)
        if abs(c - n) > 1e-3 or n < 0:
            if strict:
                raise AssertionError((k, c))
            return None
        if n:
            out[k] = n
    return out


ROOTS = [complex(np.exp(2j * np.pi * j / 12)) for j in range(12)]


def admissible_c(g1, e1, e3, which: int, others=None, conv: str = "theta") -> list[int]:
    """Indices j (c = exp(2 pi i j/12)) for which the sector g1 projects to non-negative integers,
    scanning the constant of orbit `which` (1 or 3) with the other constant given by `others`."""
    parts = sector_parts(g1, e1, e3, conv)
    out = []
    for j, c in enumerate(ROOTS):
        c1, c3 = (c, others) if which == 1 else (others, c)
        if project(parts, c1 if c1 is not None else 0, c3 if c3 is not None else 0,
                   strict=False) is not None:
            out.append(j)
    return out


@cache
def _sector_keys(g) -> frozenset:
    """Massless keys of the cyclic sector g (no insertion), from its cyclic engine."""
    return frozenset(b33.cyclic_trace(g, (0, 0)))


def support_test3(eps, conv: str = "theta") -> dict:
    """The theta^3 analogue of R1734's test: S Z(theta^3, k) = Z(k, theta^3) must live on the keys
    of the cyclic k sector (engine <theta^2 k>) and S T Z(theta^3, k) = Z(theta^3 k, theta^3) on
    those of the cyclic theta^3 k sector (engine <theta k>). {g: (inside, outside)}."""
    s = seed(3, eps, conv)
    out = {}
    for g, z in (((0, 1), fa.Orbifold.apply(s, "S")),
                 ((3, 1), fa.Orbifold.apply(fa.Orbifold.apply(s, "T"), "S"))):
        ks, cyc = _keys(z), _sector_keys(g)
        out[g] = (len(ks & cyc), len(ks - cyc))
    return out


# ================================================================ the spectrum of G


def element_name(g) -> str:
    j, k = g
    s = {0: "1", 1: "θ"}.get(j, f"θ{'⁰¹²³⁴⁵'[j]}")
    if k:
        s = "k" if j == 0 else s + "k"
    return s


def spectrum(e1, c1: complex, e3, c3: complex, conv: str = "theta") -> dict:
    """{g: massless states {(charge, r, pL^2/2): n}} for all twelve sectors of G."""
    return {g: project(sector_parts(g, e1, e3, conv), c1, c3) for g in ELEMENTS}


def right_twist(g) -> int:
    """b in theta_L^a theta_R^b: the power of theta on the right movers (k is left-only)."""
    return g[0]


def heisenberg(g) -> int:
    """Fixed-point (H) charge of the sector: j mod 3 (k = 1 on H); 0 = no fixed points."""
    return g[0] % 3


def chirality_table(spec: dict) -> dict:
    """Per sector: fermion charges, helicity counts (-1/2 = the helicity of theta, called
    left-handed), multiplicities, scalars, vectors."""
    out = {}
    for g, st in spec.items():
        c = Counter()
        mult = Counter()
        charges = set()
        for (ch, r, _), n in st.items():
            if r[0].denominator == 2:
                c[r[0]] += n
                mult[n] += 1
                charges.add(ch)
            elif r[0] == 0:
                c["S"] += n
            elif r[0] == 1 and not any(r[1:]):
                c["V"] += n
        out[g] = {"L": c[-HALF], "R": c[HALF], "S": c["S"], "V": c["V"],
                  "charges": len(charges), "mult": dict(mult)}
    return out


def weyl(spec: dict) -> Counter:
    """All helicity +1/2 Weyl fermions of the 12 sectors, by U(1)^6 charge."""
    out = Counter()
    for st in spec.values():
        for (ch, r, _), n in st.items():
            if r[0] == HALF:
                out[ch] += n
    return out


def u1_anomaly(spec: dict) -> dict:
    """Cubic and mixed-gravitational U(1)^6 anomalies, and whether they have the Green-Schwarz
    form A(x) = kappa L(x) <x, x> (one anomalous U(1)), tested on random rational directions."""
    f = weyl(spec)
    cub, lin = fa.anomaly_tensors(f)
    o = b33.base()
    gm = o.I.basis * (o.gram_l - o.gram_r) * o.I.basis.T
    gm = [[_fr(x) for x in row] for row in gm.tolist()]
    rng = np.random.default_rng(7)
    ratios = set()
    for _ in range(6):
        x = [Fr(int(v)) for v in rng.integers(-5, 6, 6)]
        a = sum(n * sum(q[i] * x[i] for i in range(6)) ** 3 for q, n in f.items())
        lx = sum(n * sum(q[i] * x[i] for i in range(6)) for q, n in f.items())
        # charges q_i = p.b_i, so q.x = p.v with v = sum x_i b_i, the current of norm v.v
        nx = sum(x[i] * gm[i][j] * x[j] for i in range(6) for j in range(6))
        if lx and nx:
            ratios.add(a / (lx * nx))
        elif a:
            ratios.add(None)
    return {"cubic_nonzero": len(cub), "linear_nonzero": len(lin), "gs_ratios": ratios,
            "free": not cub and not lin}


def fixed_point_anomaly(spec: dict) -> dict:
    """su(3)_F reading 'colour = fixed points' (front-b-28/30/32): every state of a sector with
    fixed points (j != 0 mod 3) is a triplet (3 if j = 1 mod 3, 3bar if 2), multiplicity 3 = one
    triplet. Left-handed = helicity -1/2; a +1/2 fermion counts as its left-handed CPT conjugate
    (conjugate representation). Returns {g: cubic anomaly in units of A(3)} and the total."""
    out = {}
    for g, st in spec.items():
        h = heisenberg(g)
        if not h:
            continue
        s = 1 if h == 1 else -1
        tot = 0
        for (_, r, _), n in st.items():
            if r[0] == -HALF:
                tot += s * n
            elif r[0] == HALF:
                tot -= s * n
        assert tot % 3 == 0
        out[g] = tot // 3
    return {"by_sector": out, "total": sum(out.values())}


def orbit_support(a: int, eps, conv: str = "theta") -> dict:
    """Full support test: for every pair (g1, g2) of the orbit of Z(theta^a, k), the massless keys
    of Z(g1, g2) must be keys of the cyclic sector g1 (no insertion). Returns the number of pairs
    and of keys outside, and the closure defect."""
    ob = orbit(a, eps, conv)
    bad_pairs, outside = 0, 0
    for (g1, _g2), z in ob["Z"].items():
        ks = _keys(z) - _sector_keys(g1)
        if ks:
            bad_pairs += 1
            outside += len(ks)
    return {"pairs": len(ob["Z"]), "bad_pairs": bad_pairs, "outside": outside,
            "closure": ob["closure"]}


def pair_chirality(spec: dict) -> dict:
    """Net chirality of each conjugate pair of sectors {g, g^-1}: per U(1)^6 charge, (#helicity
    -1/2) - (#helicity +1/2 with the opposite charge) counted in g (its CPT partners live in g^-1).
    Returns {g: (charges with net left, charges with net right, net left states)} for one
    representative g of each pair, and whether every pair g = g^-1 (theta^3, k, theta^3 k, 1) is
    vector-like charge by charge."""
    out = {}
    for g, st in spec.items():
        if g in out or b33._neg(g) in out:
            continue
        lt, rt = Counter(), Counter()
        for (ch, r, _), n in st.items():
            if r[0] == -HALF:
                lt[ch] += n
            elif r[0] == HALF:
                rt[ch] += n
        net = Counter()
        for ch in set(lt) | set(rt):
            net[ch] = lt[ch] - rt[ch]
        out[g] = {"net_left_charges": sum(1 for v in net.values() if v > 0),
                  "net_right_charges": sum(1 for v in net.values() if v < 0),
                  "net_left": sum(net.values())}
    return out


def yukawa_channels(spec: dict) -> dict:
    """Q u^c H couplings allowed by G (b33.right_twist_triples: left powers (a1, a2, a3), right
    1/6 + 1/3 + 1/2 = 1) with left-handed (helicity -1/2) Q and u^c and a scalar H, and U(1)^6
    charge conservation. Sector theta^j k^l has left power j + 3l (mod 6)."""
    by_left = {}
    for j, kk in ELEMENTS:
        by_left[(j, (j + 3 * kk) % 6)] = (j, kk)

    def charges(g, boson):
        out = set()
        for (ch, r, _), _n in spec[g].items():
            if (boson and r[0] == 0) or (not boson and r[0] == -HALF):
                out.add(ch)
        return out

    res = {}
    for a1, a2, a3 in b33.right_twist_triples():
        g1, g2, g3 = by_left[(1, a1)], by_left[(2, a2)], by_left[(3, a3)]
        q1, q2, q3 = charges(g1, False), charges(g2, False), charges(g3, True)
        ch = [(x, y) for x in q1 for y in q2
              if tuple(-s - t for s, t in zip(x, y, strict=True)) in q3]
        res[(element_name(g1), element_name(g2), element_name(g3))] = {
            "Q": len(q1), "uc": len(q2), "H": len(q3), "channels": len(ch),
            "Q_coupled": len({x for x, _ in ch}), "uc_coupled": len({y for _, y in ch})}
    return res


# ================================================================ the consistent completion


@cache
def solution(conv: str = "theta") -> dict:
    """The unique completion: the refinements eps1 (a = 1) and eps3 (a = 3) that pass the full
    orbit support test, and the constants (c1, c3) (12th roots, index j) that make all twelve
    sectors integral. Very slow (about 60 min with one CPU: 1024 refinements for a = 3)."""
    e1s = [e for e, (_i, out) in support_scan(conv).items()
           if out == 0 and orbit_support(1, e, conv)["outside"] == 0]
    e3s = [e for e in twist_data(3, conv)["eps"]
           if all(v[1] == 0 for v in support_test3(e, conv).values())
           and orbit_support(3, e, conv)["outside"] == 0]
    sols = []
    for e1 in e1s:
        for e3 in e3s:
            for j1 in admissible_c((1, 0), e1, e3, 1, others=0, conv=conv):
                c1 = ROOTS[j1]
                ok = [j3 for j3 in range(12) if all(
                    j3 in admissible_c(g, e1, e3, 3, others=c1, conv=conv)
                    for g in ((3, 0), (0, 1), (3, 1)))]
                sols += [(e1, e3, j1, j3) for j3 in ok]
    return {"eps1": e1s, "eps3": e3s, "solutions": sols}


# The scan (scripts/front_b34_report.py --full, about 50 min with one CPU) leaves exactly one
# refinement for each seed; they are recorded here and re-checked by the tests.
EPS1 = (0, 1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1) + (0,) * 16
EPS3 = (1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1) + (0,) * 16
# (j1, j3): c1 = exp(2 pi i j1/12), c3 = exp(2 pi i j3/12); the two differ by the discrete
# torsion of Z6 x Z2 (c1, c3) -> (-c1, -c3).
TORSIONS = {"+": (4, 0), "-": (10, 6)}


@cache
def model(torsion: str = "+") -> dict:
    """The full spectrum of G for one discrete torsion."""
    j1, j3 = TORSIONS[torsion]
    return spectrum(EPS1, ROOTS[j1], EPS3, ROOTS[j3])


def neighbours3(eps=EPS3) -> list[tuple[int, ...]]:
    """The 10 refinements eps ^ b (b in a basis of the solution space of the F2 system, a = 3):
    every other refinement is reached by sums of these."""
    sols = twist_data(3)["eps"]
    zero = sols[0]
    diffs = [tuple(x ^ y for x, y in zip(e, zero, strict=True)) for e in sols]
    basis: list = []
    rank_rows: list = []
    for d in diffs:
        v = np.array(d)
        trial = np.array(rank_rows + [v]) if rank_rows else v[None, :]
        if _rank2(trial) > len(rank_rows):
            rank_rows.append(v)
            basis.append(d)
    return [tuple(x ^ y for x, y in zip(eps, b, strict=True)) for b in basis]


def _rank2(a: np.ndarray) -> int:
    a = a.copy() % 2
    r = 0
    for c in range(a.shape[1]):
        p = [i for i in range(r, a.shape[0]) if a[i, c]]
        if not p:
            continue
        a[[r, p[0]]] = a[[p[0], r]]
        for i in range(a.shape[0]):
            if i != r and a[i, c]:
                a[i] ^= a[r]
        r += 1
    return r
