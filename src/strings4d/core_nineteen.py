"""R410-R413: the chiral su(3)_B of the balanced form 1^7 2^-5 3^-5 6^7 -- a chi-free check, the
residual Z/3 ambiguity of the shift, and the light spectrum of the R389 vacuum.

Author: opus-5.5-high (2026-12-16). Note: notes/core-19.md. Only the primes 2 and 3.

Part A (R410): what can be checked without the shift chi. In the original frame (core_twelve:
sigma = standard lift of g on the weight-one currents, no Kac form, no chi) the Cartan h0 of g0,
its roots and the sigma-eigenspaces E_j are computed numerically; the two A2 components of g0 are
told apart by their support (su(3)_A on the 12 roots of A2 + A2, su(3)_B on 72 roots of an E6);
the su(3) weights of E_j are decomposed into irreps. The same decomposition in the Kac frame
(core_fourteen, with chi) must agree. Su(3)_B cubic anomaly bookkeeping: the untwisted part is
chi-free, so the twisted sectors must carry minus it (anomaly freedom, R399).

Part B (R411): the 12 shift candidates of R386. (i) Twining identities Tr sigma'^m = Tr sigma^m
on the *full* Narain lattice (left and right momenta, resolved by B1 charge, p_R and (h_L, h_R)),
m = 1, 2, 3: R386 tested only the purely left lattice. (ii) The five alcove-reduced candidates
(R386) are compared through their complete massless spectra (every sector, every r, the g0 roots
and the untwisted matter): an explicit integral isometry of the g0 Cartan (charge coordinates on
the basis of I1) fixing t_A and B1 maps one spectrum onto another (backtracking on a basis of 18
weights, then checked on every state).

Part C (R412-R413): the light spectrum in the R389 vacuum. The chiral multiplets are decomposed
into irreps of the unbroken group su(2)^6 + su(3)_A + su(3)_B + u(1)^6 (the broken su(2)_7 Cartan
and the u(1)^7 kept as abelian charges). Four fields are eaten (the two vev fields and their
su(2)_7 partners: four broken generators). A mass term X Y phi_1^a phi_2^b (a, b >= 0, a + b >= 1)
is allowed if X, Y are conjugate under the unbroken group, the abelian charges add to
-(a q(phi_1) + b q(phi_2)) (gauge invariance), the sectors add to 0 mod 6, and for a + b = 1 the
bosonic H-momenta add to (1, 1, 1) (rules of R389). Generic coefficients: the light fields are the
kernel of a random symmetric mass matrix, block by block. Since the rules are necessary, not
complete, the light spectrum is a lower bound on what stays light. Checks: every anomaly of the
light spectrum under the unbroken group vanishes.

Conventions as core_eighteen. Charges of a weight mu: (mu . v_i) on the basis v_i of I1.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_eighteen as c18
from strings4d import core_fourteen as c14
from strings4d import core_twelve as ct

F = Fraction
BALANCED = c18.BALANCED
HALF = F(1, 2)

# R386: the 12 shift candidates (exponents mod 6 on the basis of I1) and the five classes after
# reduction by the affine Weyl group of the roots of I1 orthogonal to B1 (alcove, ~40 s each).
CANDIDATES = (
    (3, 4, 0, 1, 2, 4, 0, 1, 4, 3, 2, 1, 0, 5, 5, 2, 1, 3),
    (3, 4, 0, 1, 2, 4, 0, 1, 4, 3, 2, 1, 2, 5, 5, 2, 1, 1),
    (3, 4, 0, 1, 2, 4, 0, 1, 4, 3, 2, 1, 4, 5, 5, 2, 1, 5),
    (4, 3, 0, 0, 3, 5, 0, 5, 4, 3, 2, 1, 0, 5, 5, 3, 1, 3),
    (4, 3, 0, 0, 3, 5, 0, 5, 4, 3, 2, 1, 2, 5, 5, 3, 1, 1),
    (4, 3, 0, 0, 3, 5, 0, 5, 4, 3, 2, 1, 4, 5, 5, 3, 1, 5),
    (4, 4, 0, 1, 2, 4, 0, 1, 3, 4, 1, 1, 0, 5, 5, 2, 1, 3),
    (4, 4, 0, 1, 2, 4, 0, 1, 3, 4, 1, 1, 2, 5, 5, 2, 1, 1),
    (4, 4, 0, 1, 2, 4, 0, 1, 3, 4, 1, 1, 4, 5, 5, 2, 1, 5),
    (5, 3, 0, 1, 2, 4, 0, 1, 4, 4, 2, 5, 0, 5, 5, 2, 1, 3),
    (5, 3, 0, 1, 2, 4, 0, 1, 4, 4, 2, 5, 2, 5, 5, 2, 1, 1),
    (5, 3, 0, 1, 2, 4, 0, 1, 4, 4, 2, 5, 4, 5, 5, 2, 1, 5),
)
_RED = (3, 2, 0, 1, 2, 4, 2, 3, 3, 2, 4, 3)
REDUCED = tuple(_RED + tail for tail in ((0, 1, 1, 2, 5, 1), (2, 1, 1, 2, 5, 5),
                                         (0, 1, 1, 2, 5, 3), (4, 1, 1, 2, 5, 3),
                                         (2, 1, 1, 2, 5, 1)))


# ------------------------------------------------- Part A: su(3) content without the shift


def _su3_irreps(weights: Counter, fkey: int = 8, key: tuple = BALANCED) -> Counter:
    """Decompose a multiset of su(3) Dynkin labels into irreps {(a, b): multiplicity}."""
    w = Counter({k: v for k, v in weights.items() if v})
    out: Counter = Counter()
    while w:
        assert all(v > 0 for v in w.values()), "negative multiplicity"
        top = max(w, key=lambda lb: (lb[0] + lb[1], lb[0]))  # height in simple roots
        assert min(top) >= 0
        m = w[top]
        out[top] += m
        for lb, mult in c14._irrep_weights(fkey, top, key).items():
            w[lb] -= m * mult
        w = Counter({k: v for k, v in w.items() if v})
    return out


def _orient(dec: Counter) -> dict:
    """Net triplets and sextets of an su(3) decomposition, convention 3 = (1, 0)."""
    return {"net3": dec[(1, 0)] - dec[(0, 1)], "net6": dec[(2, 0)] - dec[(0, 2)],
            "anomaly": dec[(1, 0)] - dec[(0, 1)] + 7 * (dec[(2, 0)] - dec[(0, 2)])}


def untwisted_su3_original(key: tuple = BALANCED, seed: int = 11) -> dict:
    """Chi-free: su(3) irreps of the untwisted chiral matter E_j (j = 1, 2, 3) under each A2
    component of g0, in the original frame (sigma = standard lift of g on the currents).
    Returns {name: {j: Counter}} with name 'A' (supported on the A2 + A2 roots) or 'B' (on an
    E6). Floating point on an exact algebra (tolerance 1e-6)."""
    from strings4d.rootless_spectrum import e

    ca = ct.current_algebra(key)
    ga = ct.gauge_algebra(key)
    ads = ct.fixed_subalgebra(key)["ads"]
    cart, al, nh = ga["cartan"], ga["alphas"], ca["nh"]
    adc = [ct._ad_of(cart[:, i], ads) for i in range(cart.shape[1])]
    kil = np.array([[np.trace(a @ b) for b in adc] for a in adc])
    kinv = np.linalg.pinv(kil, rcond=1e-8)
    w, vecs = np.linalg.eig(ca["sigma"])
    rng = np.random.default_rng(seed)
    x = cart @ (rng.normal(size=cart.shape[1]) + 1j * rng.normal(size=cart.shape[1]))
    mus = {}
    for j in (1, 2, 3):
        q, _ = np.linalg.qr(vecs[:, np.abs(w - e(ct.V[j])) < 1e-8])
        m = np.linalg.lstsq(q, ct._ad_of(x, ads) @ q, rcond=None)[0]
        _, v = np.linalg.eig(m)
        mus[j] = [np.array([np.vdot(q @ v[:, i], a @ (q @ v[:, i])) / np.vdot(q @ v[:, i],
                                                                           q @ v[:, i])
                            for a in adc]) for i in range(v.shape[1])]
    out = {}
    z = rng.normal(size=al.shape[1]) + 1j * rng.normal(size=al.shape[1])
    for comp in ga["comps"]:
        if len(comp) != 6:
            continue
        supp = int(np.sum(np.max(np.abs(ga["rootvec"][nh:, comp]), axis=1) > 1e-8))
        sub = al[comp]
        pos = [a for a in sub if (a @ z).real > 0]
        simple = [a for a in pos if not any(np.allclose(a - b, c) for b in pos for c in pos)]
        # order the two simple roots so that the result is a fixed convention (3 = (1, 0) is
        # whatever the first simple root makes it: only relative signs are meaningful)
        name = "A" if supp == 12 else "B"
        res = {}
        for j in (1, 2, 3):
            lab = Counter(tuple(int(round((2 * (mu @ kinv @ s) / (s @ kinv @ s)).real))
                                for s in simple) for mu in mus[j])
            res[j] = _su3_irreps(lab, 8, key)
        out[name] = res
    return out


def untwisted_su3_kac(key: tuple = BALANCED) -> dict:
    """The same decomposition in the Kac frame (core_fourteen, stored chi): su(3)_A = factor 7,
    su(3)_B = factor 8 of g0_structure."""
    gm = c14._gm(key)
    fac = c14.g0_structure(key)["factors"]
    out: dict = {}
    for name, fi in (("A", 7), ("B", 8)):
        simple = fac[fi]["simple"]
        res = {}
        for j in (1, 2, 3):
            lab = Counter(tuple(int(2 * c14._dot(w, s, gm) / c14._dot(s, s, gm)) for s in simple)
                          for w, ex in c14.untwisted_states(key) if ex == j)
            res[j] = _su3_irreps(lab, fi, key)
        out[name] = res
    return out


def su3b_sector_anomalies(key: tuple = BALANCED) -> dict:
    """Kac frame: su(3)_B net triplets, net sextets and cubic anomaly per group of sectors."""
    lf = c14.left_fermions(key)
    gm = c14._gm(key)
    simple = c14.g0_structure(key)["factors"][8]["simple"]
    out = {}
    for name in ("untwisted", "theta1+theta5", "theta2+theta4", "theta3"):
        lab = Counter(tuple(int(2 * c14._dot(p, s, gm) / c14._dot(s, s, gm)) for s in simple)
                      for p in lf[name])
        out[name] = _orient(_su3_irreps(lab, 8, key))
    return out


# --------------------------------------------- Part B: the 12 candidates of the shift


def _setup_full(key: tuple) -> dict:
    from strings4d.lattice_lift import integer_kernel

    mb = ct.model_basis(key)
    kf = c14.kac_frame(key)
    gm = sp.Matrix(mb["gram"].tolist())
    pl = ct.gepner_planes(key)
    a = gm * pl.T * (pl * gm * pl.T).inv() * pl * gm  # p a p^T = p_R . p_R (<= 0)
    b1 = sp.Matrix(kf["b1"].tolist())
    return {"gm": gm, "g": sp.Matrix(mb["g"].tolist()), "gp": sp.Matrix(kf["gp"].tolist()),
            "pl": pl, "A": a, "proj": gm * b1.T * (b1 * gm * b1.T).inv(),
            "kl": integer_kernel(gm * pl.T)}


def _enum_full(lat: sp.Matrix, d: dict, hl: int, hr: int) -> list:
    """Vectors of the indefinite lattice `lat` (rows) with h_L = p_L^2/2 <= hl and
    h_R = p_R^2/2 <= hr, via the majorant p_L^2 + p_R^2."""
    from strings4d.leech import lll_gram, short_vectors_exact

    gm, a = d["gm"], d["A"]
    maj = lat * gm * lat.T - 2 * (lat * a * lat.T)
    t, red = lll_gram([[F(str(x)) for x in row] for row in maj.tolist()])
    tb = np.array((sp.Matrix(t) * lat).tolist(), dtype=object)
    gmo = np.array(gm.tolist(), dtype=object)
    ao = np.array([[F(str(x)) for x in r] for r in a.tolist()], dtype=object)
    out = []
    for v in short_vectors_exact(red, 2 * (hl + hr)):
        p = np.array(v, dtype=object) @ tb
        n = F(int(p @ gmo @ p))
        r = -(p @ ao @ p)
        if (n + r) / 2 <= hl and r / 2 <= hr:
            out.append((p, (n + r) / 2, r / 2))
    return out


def full_twining(m: int, chis: tuple = CANDIDATES, key: tuple = BALANCED, hl: int = 1,
                 hr: int = 1) -> dict:
    """Tr sigma'^m = Tr sigma^m on the full lattice VOA of Gamma (left and right momenta; the
    right oscillators and fermions are common to both sides and drop out), resolved by
    (h_L, h_R, B1 charge, p_R), for each candidate chi: max error per chi."""
    from strings4d.lattice_lift import StandardLift, integer_kernel
    from strings4d.rootless_spectrum import e

    d = _setup_full(key)
    gm = d["gm"]
    plo = np.array((d["pl"] * gm).T.tolist(), dtype=object)
    projo = np.array([[F(str(x)) for x in r] for r in d["proj"].tolist()], dtype=object)

    def key_of(p, a, b):
        return (a, b, tuple(p @ projo), tuple(p @ plo))

    def orbsum(p, mat, lift):
        v = np.array([int(x) for x in p], dtype=np.int64)
        tot, qs = np.zeros_like(v), 0
        for _ in range(m):
            tot, qs, v = tot + v, qs + lift.q(v), v @ mat
        return tot, qs % 2

    def mul(dd, ser):
        out: dict = {}
        for (h, *k), v in dd.items():
            for j, c in enumerate(ser):
                if c and h + j <= hl:
                    out[(h + j, *k)] = out.get((h + j, *k), 0) + v * c
        return out

    vecs = {w: _enum_full(integer_kernel(mat**m - sp.eye(mat.shape[0])), d, hl, hr)
            for w, mat in (("orig", d["g"]), ("kac", d["gp"]))}
    lo, lp = StandardLift(d["g"], gm), StandardLift(d["gp"], gm)
    gi = np.array(d["g"].tolist(), dtype=np.int64)
    gpi = np.array(d["gp"].tolist(), dtype=np.int64)
    rhs: dict = {}
    for p, a, b in vecs["orig"]:
        k = key_of(p, a, b)
        rhs[k] = rhs.get(k, 0) + (-1) ** orbsum(p, gi, lo)[1]
    rhs = mul(rhs, c14._det_series(d["gp"]**m, d["kl"], gm, hl))
    pre = [(key_of(p, a, b), *orbsum(p, gpi, lp)) for p, a, b in vecs["kac"]]
    num = c14._det_series(d["g"]**m, d["kl"], gm, hl)
    errs = {}
    for chi in chis:
        sg = np.array([c14._fr(x) for x in gm * c18.shift_of(tuple(chi), key).T], dtype=object)
        lhs: dict = {}
        for k, tot, q in pre:
            lhs[k] = lhs.get(k, 0) + (-1) ** q * e(F(np.array(tot, dtype=object) @ sg) % 1)
        lhs = mul(lhs, num)
        errs[tuple(chi)] = max(abs(lhs.get(k, 0) - rhs.get(k, 0)) for k in set(lhs) | set(rhs))
    return {"errors": errs, "vectors": (len(vecs["orig"]), len(vecs["kac"]))}


@cache
def candidate_spectrum(chi: tuple, key: tuple = BALANCED) -> tuple:
    """Complete massless spectrum with the shift chi, in charge coordinates: Counter over
    (label, charges) with label (k, r) for twisted states (|signed count|) and ('u', eigenvalue
    exponent) for the untwisted currents (g0 roots and Cartan: exponent 0); and t_A."""
    mod = c18.kac_copy(chi, key)
    out: Counter = Counter()
    for k in range(1, 6):
        for (p, r), v in mod.invariant_states(k, key).items():
            out[((k, r), c18.charges(p, key))] += abs(v)
    for (w, ex), v in Counter(mod.untwisted_states(key)).items():
        out[(("u", ex), c18.charges(w, key))] += v
    return out, c18.charges(mod.anomalous_u1(key)["t_A"], key)


def _ip_charges(key: tuple):
    g = np.array([[c14._fr(x) for x in r] for r in c14.fixed_lattice(key)["gram"].inv().tolist()],
                 dtype=object)
    return lambda a, b: np.array(a, dtype=object) @ g @ np.array(b, dtype=object)


def spectrum_isometry(chi_a: tuple, chi_b: tuple, key: tuple = BALANCED,
                      max_nodes: int = 200000) -> dict:
    """An isometry phi of the g0 Cartan (charge coordinates, metric of I1^*) with
    phi(t_A(a)) = t_A(b) mapping the complete massless spectrum of chi_a onto that of chi_b
    (labels kept), found by backtracking on 18 independent weights and checked on every state.
    Returns phi (rows act on charge row vectors), its integrality, det, its action on B1."""
    ref, ta = candidate_spectrum(tuple(chi_a), key)
    tgt, tb = candidate_spectrum(tuple(chi_b), key)
    ip = _ip_charges(key)

    def kk(lab, x, t, m):
        return (lab, ip(x, x), ip(x, t), m)

    if Counter(kk(lab, x, ta, m) for (lab, x), m in ref.items()) != \
            Counter(kk(lab, x, tb, m) for (lab, x), m in tgt.items()):
        return {"found": False, "reason": "invariants differ"}
    pool: dict = {}
    for (lab, x), m in tgt.items():
        pool.setdefault(kk(lab, x, tb, m), []).append(x)
    items = sorted(ref.items(), key=lambda t: len(pool[kk(t[0][0], t[0][1], ta, t[1])]))
    basis, mat = [], sp.zeros(0, len(ta))
    for (lab, x), m in items:
        m2 = mat.col_join(sp.Matrix([list(x)]))
        if m2.rank() > mat.rank():
            basis.append((kk(lab, x, ta, m), x))
            mat = m2
        if len(basis) == len(ta):
            break
    found: list = []
    nodes = [0]

    def bt(i, img):
        nodes[0] += 1
        if nodes[0] > max_nodes:
            return False
        if i == len(basis):
            phi = sp.Matrix([list(x) for _, x in basis]).inv() * sp.Matrix([list(y) for y in img])
            po = np.array([[c14._fr(v) for v in r] for r in phi.tolist()], dtype=object)
            mapped: Counter = Counter()
            for (lab, x), m in ref.items():
                mapped[(lab, tuple(np.array(x, dtype=object) @ po))] += m
            if mapped == tgt:
                found.append(phi)
                return True
            return False
        k, x = basis[i]
        for y in pool[k]:
            if all(ip(y, img[j]) == ip(x, basis[j][1]) for j in range(i)) and \
                    ip(y, tb) == ip(x, ta) and bt(i + 1, [*img, y]):
                return True
        return False

    if not bt(0, []):
        return {"found": False, "nodes": nodes[0]}
    phi = found[0]
    b1 = sp.Matrix([list(c18.charges(r, key)) for r in c14.kac_frame(key)["b1"]])
    img = b1 * phi
    on_b1 = img * b1.T * (b1 * b1.T).inv() if b1.col_join(img).rank() == b1.rank() else None
    return {"found": True, "nodes": nodes[0], "phi": phi,
            "integral": all(x.is_integer for x in phi), "det": int(phi.det()),
            "on_b1": on_b1.tolist() if on_b1 is not None else None,
            "t_A": tuple(sp.Matrix([list(ta)]) * phi) == tuple(tb)}


# ------------------------------------------------------ Part C: the R389 vacuum spectrum


@cache
def chiral_weights(key: tuple = BALANCED) -> tuple:
    """Every chiral multiplet weight state (p in Gamma coordinates, sector t, r_B)."""
    out = []
    for w, ex in c14.untwisted_states(key):
        if ex in (1, 2, 3):
            out.append((w, 0, tuple(F(int(i == ex - 1)) for i in range(3))))
    for k in range(1, 6):
        for (p, r), n in c14.invariant_states(k, key).items():
            if r[0] == -HALF:
                out.extend([(p, k, tuple(x + HALF for x in r[1:]))] * (-n))
    return tuple(out)


@cache
def vacuum_data(key: tuple = BALANCED) -> dict:
    """The R389 vevs as (p, t, r_B), the broken su(2) factor and the unbroken factors."""
    st = chiral_weights(key)
    vps = []
    for ch, t, rb in c18.VACUUM_BALANCED:
        vps.append(next(s for s in st if s[1] == t and s[2] == rb
                        and c18.charges(s[0], key) == ch))
    fac = c14.g0_structure(key)["factors"]
    labs = [c14.weight_labels(v[0], key)[0] for v in vps]
    broken = [i for i in range(len(fac)) if any(any(lb[i]) for lb in labs)]
    assert len(broken) == 1
    return {"vevs": vps, "broken": broken[0],
            "unbroken": [i for i in range(len(fac)) if i != broken[0]], "factors": fac}


def _rest(p, key: tuple) -> tuple:
    """Abelian charges after the vevs' breaking: (su(2)_7 Dynkin label, u(1)^7 charges)."""
    vd = vacuum_data(key)
    lab, u = c14.weight_labels(p, key)
    return (F(lab[vd["broken"]][0]), *u)


def _ulab(p, key: tuple) -> tuple:
    vd = vacuum_data(key)
    lab, _ = c14.weight_labels(p, key)
    return tuple(lab[i] for i in vd["unbroken"])


@cache
def unbroken_fields(key: tuple = BALANCED) -> tuple:
    """Chiral multiplets as irreps of the unbroken non-abelian factors: (labels, rest charges,
    t, r_B), one entry per field (multiplicity repeated)."""
    vd = vacuum_data(key)
    fds = [c14._factor_data(vd["factors"][i], c14._gm(key)) for i in vd["unbroken"]]
    ainv = [fd["cart"].inv() for fd in fds]

    def height(lab):
        return sum(sum(c14._fr(x) for x in (sp.Matrix([list(lb)]) * ai))
                   for lb, ai in zip(lab, ainv, strict=True))

    groups: dict = {}
    for p, t, rb in chiral_weights(key):
        groups.setdefault((t, rb), Counter())[(_ulab(p, key), _rest(p, key))] += 1
    fields = []
    for (t, rb), w in sorted(groups.items()):
        w = Counter(w)
        while w:
            assert all(v > 0 for v in w.values())
            top = max(w, key=lambda x: height(x[0]))
            lab, rs = top
            m = w[top]
            fields.extend([(lab, rs, t, rb)] * m)
            chars = [c14._irrep_weights(i, lab[j], key) for j, i in enumerate(vd["unbroken"])]
            for combo in itertools.product(*[c.items() for c in chars]):
                w[(tuple(c[0] for c in combo), rs)] -= m * math.prod(c[1] for c in combo)
            w = Counter({k: v for k, v in w.items() if v})
    return tuple(fields)


def _dims(lab, key) -> list:
    vd = vacuum_data(key)
    return [c14._dim(i, lab[j], key) for j, i in enumerate(vd["unbroken"])]


def _conj(lab, key) -> tuple:
    vd = vacuum_data(key)
    return tuple(c14._conj_labels(vd["factors"][i], lab[j]) if vd["factors"][i]["rank"] > 1
                 else lab[j] for j, i in enumerate(vd["unbroken"]))


def coupling(x: tuple, y: tuple, key: tuple = BALANCED) -> tuple | None:
    """(a, b) if X Y phi_1^a phi_2^b passes the selection rules (see the module docstring)."""
    vd = vacuum_data(key)
    if _conj(x[0], key) != y[0]:
        return None
    (p1, t1, rb1), (p2, t2, rb2) = vd["vevs"]
    r1, r2 = _rest(p1, key), _rest(p2, key)
    tot = [a + b for a, b in zip(x[1], y[1], strict=True)]
    try:
        sol = sp.Matrix([list(r1), list(r2)]).T.gauss_jordan_solve(
            sp.Matrix([-v for v in tot]))[0]
    except ValueError:
        return None
    a, b = sol[0], sol[1]
    if not (a.is_integer and b.is_integer and a >= 0 and b >= 0 and a + b >= 1):
        return None
    a, b = int(a), int(b)
    if (x[2] + y[2] + a * t1 + b * t2) % 6:
        return None
    if a + b == 1 and [x[3][i] + y[3][i] + a * rb1[i] + b * rb2[i] for i in range(3)] != [1] * 3:
        return None
    return (a, b)


@cache
def light_spectrum(key: tuple = BALANCED, seed: int = 0) -> dict:
    """Generic-rank mass matrix in the R389 vacuum. Returns the eaten fields, the allowed mass
    couplings by (a, b), the light fields by unbroken quantum numbers {(labels, u(1)^6): n} and
    the u(1)^6 basis (null space of the vev rest charges)."""
    vd = vacuum_data(key)
    (p1, t1, rb1), (p2, t2, rb2) = vd["vevs"]
    r1, r2 = _rest(p1, key), _rest(p2, key)
    zero = tuple((0,) * vd["factors"][i]["rank"] for i in vd["unbroken"])
    eaten = [(zero, r1, t1, rb1), (zero, r2, t2, rb2),
             (zero, (r1[0] - 2, *r1[1:]), t1, rb1), (zero, (r2[0] + 2, *r2[1:]), t2, rb2)]
    fl = list(unbroken_fields(key))
    for x in eaten:
        fl.remove(x)  # the vevs are highest / lowest weights of su(2)_7 doublets
    n = len(fl)
    rng = np.random.default_rng(seed)
    mass = np.zeros((n, n))
    allowed: Counter = Counter()
    for i in range(n):
        for j in range(i + 1, n):
            c = coupling(fl[i], fl[j], key)
            if c is not None:
                allowed[c] += 1
                mass[i, j] = mass[j, i] = rng.normal()
    nm = sp.Matrix.hstack(*sp.Matrix([list(r1), list(r2)]).nullspace())

    def u6(rs):
        return tuple(sp.Matrix([list(rs)]) * nm)

    cls: dict = {}
    for i, f in enumerate(fl):
        cls.setdefault((f[0], u6(f[1])), []).append(i)
    light: Counter = Counter()
    for c, idx in cls.items():
        jdx = cls.get((_conj(c[0], key), tuple(-x for x in c[1])), [])
        r = int(np.linalg.matrix_rank(mass[np.ix_(jdx, idx)])) if jdx else 0
        if len(idx) > r:
            light[c] = len(idx) - r
    return {"eaten": eaten, "fields": n + len(eaten), "allowed": dict(allowed), "light": light,
            "u1_basis": nm, "massive_fields": n - sum(light.values())}


def light_checks(key: tuple = BALANCED) -> dict:
    """Anomalies of the light spectrum under the unbroken group (u(1)^6 cubic and mixed, gravity,
    T(R) q for every unbroken factor) and the su(3) contents."""
    ls = light_spectrum(key)
    vd = vacuum_data(key)
    items = [(c, v, _dims(c[0], key), [F(str(x)) for x in c[1]]) for c, v in ls["light"].items()]
    n6 = len(items[0][3])

    def tr(fn):
        return sum(v * fn(d, q, c) for c, v, d, q in items)

    cubic = max(abs(tr(lambda d, q, c, a=a, b=b, e=e_: math.prod(d) * q[a] * q[b] * q[e])) for
                a in range(n6) for b in range(n6) for e_ in range(n6))
    grav = max(abs(tr(lambda d, q, c, a=a: math.prod(d) * q[a])) for a in range(n6))

    def index(i, lb):  # sum of squared first Dynkin labels over weights, fundamental-normalised
        w = c14._irrep_weights(i, lb, key)
        fund = c14._irrep_weights(i, (1,) + (0,) * (vd["factors"][i]["rank"] - 1), key)
        return F(sum(m * x[0]**2 for x, m in w.items()), sum(m * x[0]**2 for x, m in fund.items()))

    mixed = 0
    for j, i in enumerate(vd["unbroken"]):
        for a in range(n6):
            val = tr(lambda d, q, c, j=j, i=i, a=a: index(i, c[0][j]) * q[a]
                     * math.prod(x for k, x in enumerate(d) if k != j))
            mixed = max(mixed, abs(val))
    su3 = {}
    for name, fi in (("A", 7), ("B", 8)):
        j = vd["unbroken"].index(fi)
        dec: Counter = Counter()
        for c, v, d, _ in items:
            dec[c[0][j]] += v * math.prod(x for k, x in enumerate(d) if k != j)
        su3[name] = _orient(dec)
    su2 = {}
    for j, i in enumerate(vd["unbroken"]):
        if vd["factors"][i]["rank"] != 1:
            continue
        net: Counter = Counter()
        tot = 0
        for _c, v, d, q in items:
            if d[j] != 2:
                continue
            rest = math.prod(x for k, x in enumerate(d) if k != j)
            tot += v * rest
            qq, neg = tuple(q), tuple(-x for x in q)
            if qq != neg:
                net[min(qq, neg)] += v * rest * (1 if qq < neg else -1)
        su2[i] = {"doublets": tot, "unpaired_charges": sum(1 for x in net.values() if x),
                  "net": sum(abs(x) for x in net.values())}
    return {"cubic": cubic, "gravity": grav, "mixed": mixed, "su3": su3, "su2": su2,
            "light_fields": sum(ls["light"].values()),
            "light_dof": sum(math.prod(_dims(c[0], key)) * v for c, v in ls["light"].items())}


def bifundamentals(key: tuple = BALANCED) -> Counter:
    """Light fields charged under at least one su(3) and at least one su(2) (quark doublets
    would be such fields)."""
    vd = vacuum_data(key)
    out: Counter = Counter()
    for c, v in light_spectrum(key)["light"].items():
        d = _dims(c[0], key)
        three = any(d[j] > 1 for j, i in enumerate(vd["unbroken"]) if i in (7, 8))
        two = any(d[j] > 1 for j, i in enumerate(vd["unbroken"]) if i not in (7, 8))
        if three and two:
            out[tuple(d)] += v
    return out


def hypercharge_candidates(color: int = 8, key: tuple = BALANCED) -> list:
    """Directions Y in the unbroken u(1)^6 giving every light colour triplet a quark-singlet
    hypercharge (3: -1/3 or 2/3; 3bar: 1/3 or -2/3, both orientations of the colour factor).
    Returns (orientation, number of free parameters, Y with free parameters set to 0)."""
    vd = vacuum_data(key)
    j = vd["unbroken"].index(color)
    trip, anti = set(), set()
    for c, _ in light_spectrum(key)["light"].items():
        d = _dims(c[0], key)
        if d[j] == 3 and all(x == 1 for k, x in enumerate(d) if k != j):
            (trip if c[0][j] == (1, 0) else anti).add(tuple(sp.Rational(str(x)) for x in c[1]))
    trip, anti = sorted(trip), sorted(anti)
    out = []
    for flip in (False, True):
        t3, a3 = (anti, trip) if flip else (trip, anti)
        for yt in itertools.product([sp.Rational(-1, 3), sp.Rational(2, 3)], repeat=len(t3)):
            for ya in itertools.product([sp.Rational(1, 3), sp.Rational(-2, 3)], repeat=len(a3)):
                try:
                    sol, par = sp.Matrix([list(x) for x in t3 + a3]).gauss_jordan_solve(
                        sp.Matrix(list(yt) + list(ya)))
                except ValueError:
                    continue
                out.append((flip, len(par), tuple(sol.subs({p: 0 for p in par}))))
    return out
