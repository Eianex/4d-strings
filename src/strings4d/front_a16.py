"""Front A-16: the trinification reading of N(E8^3)(a) checked with the exact modular engine,
the breaking SU(3)_L -> SU(2) x U(1), and where its 3 comes from.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-16.md (R1550-...). Issue #605.

Setting as in front_a12 / front_a14: N = N(E8^3), w the Leech-recipe element "E8^3/a" (3A2 in
the first E8, A2 + D4 in the second, D4 in the third), F the D_1 = 3 plane with H1, shift frame
theta = exp(2 pi i V.p) (+) Z6-II, V = V_K + a.K'/6.

``exact_model`` builds the same orbifold in the exact modular engine (front_a3.Orbifold, the
partition function with every twisted sector, its T and S closure and the projection), and
``massless_states`` reads every massless state (vectors, fermions, scalars) with its left
momentum in the orthonormal coordinates of front_a9 (``SCALE`` units).

``decompose`` splits a multiset of weights into irreducible multiplets of the unbroken
non-abelian group (every factor simply laced; the weights that occur are minuscule or roots, the
code checks it) times U(1) charges. ``anomalies`` evaluates every gauge anomaly of a chiral
spectrum (cubic for each SU(n), mixed U(1)-G^2, U(1)^3, U(1)-gravity) and the Green-Schwarz test
for an anomalous U(1).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a9 as a9
from strings4d import front_a12 as a12
from strings4d import front_a14 as a14
from strings4d import front_b11 as b11

SCALE = a9.SCALE
HALF = Fr(1, 2)
PAIR = {0: 0, 1: 1, 5: 1, 2: 2, 4: 2, 3: 3}      # sector k -> its CPT pair (as in front_a9)


# ================================================================ the exact engine


@dataclass
class ExactModel:
    e: a9.ShiftEngine
    a: tuple
    orb: fa.Orbifold
    spec: dict                       # {sector: {(charge, r, pL^2/2): n}}
    conv: np.ndarray                 # charge (I coordinates) -> ortho coordinates


def exact_model(e: a9.ShiftEngine, a) -> ExactModel:
    """The lift a of the shift-frame engine e in the exact modular engine (about 25 s for E8^3)."""
    from strings4d.niemeier_completion import GluedModelNiemeier
    base = GluedModelNiemeier(e.name, e.ku, e.kw, sp.eye(24))
    sm = b11.from_glued(base, list(e.v_root(tuple(a))))
    orb = fa.Orbifold(6, sm.gram_l, sm.gram_r, sm.action, sm.h, (), fa.Z6II_ANGLES, fa.Z6II_V)
    spec = fa.spectrum(orb)
    inv = orb.I
    gi = (inv.basis * (orb.gram_l - orb.gram_r) * inv.basis.T).inv()
    conv = a9._f(gi * inv.basis * sm.ambient * e.root_to_ortho)
    return ExactModel(e, tuple(int(t) for t in a), orb, spec, conv)


def massless_states(m: ExactModel) -> list[tuple]:
    """[(sector k, helicity, right label r, x label (ortho x SCALE, ints), n)] of every massless
    state of the exact engine."""
    out = []
    for k, st in m.spec.items():
        for (ch, r, _), n in st.items():
            x = np.array([float(t) for t in ch]) @ m.conv * SCALE
            lab = tuple(int(round(t)) for t in x)
            assert max(abs(x - lab)) < 1e-6
            out.append((k, r[0], r, lab, n))
    return out


def exact_net(m: ExactModel) -> dict[int, Counter]:
    """Net chiral index per CPT pair of sectors {0, (1, 5), (2, 4), 3}: {label: n > 0}, as
    #(helicity +1/2, x) - #(helicity +1/2, -x) within the pair."""
    plus: dict = defaultdict(Counter)
    for k, h, _, lab, n in massless_states(m):
        if h == HALF:
            plus[PAIR[k]][lab] += n
    out = {}
    for p in (0, 1, 2, 3):
        c = plus[p]
        out[p] = Counter({x: c[x] - c.get(_neg(x), 0) for x in c if c[x] > c.get(_neg(x), 0)})
    return out


def exact_total_net(m: ExactModel) -> Counter:
    """Net chiral index over all sectors together."""
    acc: Counter = Counter()
    for _k, h, _, lab, n in massless_states(m):
        if h == HALF:
            acc[lab] += n
    return Counter({x: acc[x] - acc.get(_neg(x), 0) for x in acc if acc[x] > acc.get(_neg(x), 0)})


def exact_scalars(m: ExactModel) -> dict[int, Counter]:
    """Massless spacetime scalars (helicity 0) per sector pair, {label: n} (real d.o.f.: x and -x
    both appear)."""
    out: dict = defaultdict(Counter)
    for k, h, _, lab, n in massless_states(m):
        if h == 0:
            out[PAIR[k]][lab] += n
    return dict(out)


def exact_vectors(m: ExactModel) -> Counter:
    """Massless vectors (helicity 1, internal r = 0) by label, all sectors."""
    out: Counter = Counter()
    for _k, h, r, lab, n in massless_states(m):
        if h == 1 and not any(r[1:]):
            out[lab] += n
    return out


def _neg(x):
    return tuple(-t for t in x)


# ================================================================ representations


@dataclass
class Group:
    """Unbroken group: simple factors (type, simple roots in chain order, plane projector) and an
    orthonormal basis of the U(1) directions (span of L minus the roots)."""
    factors: list
    u1: np.ndarray                         # rows: orthonormal U(1) directions

    @classmethod
    def of(cls, e: a9.ShiftEngine, roots: np.ndarray) -> Group:
        fac = [(t, s, a14._span_projector(s)) for t, s in a14.simple_factors(roots)]
        lb = a14._span_basis(a14.lattice_basis(e, 0))          # columns: span of L
        pr = a14._span_projector(roots)
        rest = lb - pr @ lb
        return cls(fac, a14._span_basis(rest.T).T)


def _factor_weights(xf: np.ndarray, simp: np.ndarray, roots: np.ndarray) -> list:
    """Weight system [(vector, multiplicity)] of the irrep of a simply-laced factor whose highest
    weight is xf (in the factor plane): minuscule -> its Weyl orbit; a root -> the roots plus the
    zero weight with multiplicity the rank. Anything else raises."""
    ip = np.rint(roots @ xf).astype(int)
    if np.all(np.abs(ip) <= 1):
        kind = "min"
    elif round(float(xf @ xf)) == 2 and np.max(np.abs(ip)) == 2:
        kind = "adj"
    else:
        raise ValueError("non-minuscule, non-adjoint weight")
    seen = {a14._key(xf): xf}
    front = [xf]
    while front:
        nf = []
        for v in front:
            for r in simp:
                y = v - (v @ r) * r
                k = a14._key(y)
                if k not in seen:
                    seen[k] = y
                    nf.append(y)
        front = nf
    out = [(v, 1) for v in seen.values()]
    if kind == "adj":
        out.append((np.zeros_like(xf), len(simp)))
    return out


def irrep_name(typ: str, simp: np.ndarray, xf: np.ndarray, dim: int) -> str:
    """'1', '3', '3b', '6', '15b', '8', '2', ... (bar when the N-ality exceeds N/2)."""
    if dim == 1:
        return "1"
    if typ.startswith("A"):
        n = len(simp) + 1
        c = a14.factor_class(xf, typ, simp)
        return f"{dim}b" if c > n / 2 else str(dim)
    return f"{typ}:{dim}"


def decompose(states: Counter, grp: Group, roots: np.ndarray) -> Counter:
    """{(irrep names per factor, U(1) charges as rounded tuple): multiplicity} of a multiset of
    weights {label (ortho x SCALE): n} that is a sum of complete multiplets (net counts may be
    negative only if they cancel multiplet by multiplet)."""
    comps = a9.components(roots)
    croots = []
    for _t, _simp, pr in grp.factors:
        sel = [c for c in comps if np.allclose(pr @ c[0], c[0], atol=1e-9)]
        croots.append(sel[0])
    left = Counter()
    vec = {}
    for lab, n in states.items():
        x = np.array(lab, dtype=float) / SCALE
        k = a14._key(x)
        left[k] += n
        vec[k] = x
    rho = sum((c[(c @ np.linspace(1, 2, c.shape[1])) > 0].sum(axis=0) for c in croots),
              np.zeros(len(next(iter(vec.values())))) if vec else 0)
    out: Counter = Counter()
    while True:
        live = [k for k, n in left.items() if n != 0]
        if not live:
            break
        top = max(live, key=lambda k: (round(float(vec[k] @ rho), 6), k))
        x, n = vec[top], left[top]
        parts, names = [], []
        rest = x.copy()
        for (typ, simp, pr), cr in zip(grp.factors, croots, strict=True):
            xf = pr @ x
            rest = rest - xf
            w = _factor_weights(xf, simp, cr)
            parts.append(w)
            names.append(irrep_name(typ, simp, xf, sum(m for _, m in w)))
        # all weights of the multiplet: rest + sum of factor weights
        cur = [(rest, 1)]
        for w in parts:
            cur = [(v1 + v2, m1 * m2) for v1, m1 in cur for v2, m2 in w]
        for v, mult in cur:
            k = a14._key(v)
            vec.setdefault(k, v)
            left[k] -= n * mult
        q = tuple(round(float(t), 4) + 0.0 for t in grp.u1 @ x)
        out[(tuple(names), q)] += n
    return +out if all(v > 0 for v in out.values()) else out


# ================================================================ anomalies


def anomalies(net: Counter, grp: Group, roots: np.ndarray, rng_seed: int = 7) -> dict:
    """Gauge anomalies of the net chiral spectrum {label: n} (helicity +1/2 states):
    'cubic': per factor, Tr (x.h)^3 for a generic h in its plane (0 for SU(2), D, E);
    'grav': Tr Q (vector over the U(1) basis); 'mixed': per factor, Tr Q (x.a)^2 / 4 for a root
    a (the index-weighted mixed anomaly, fundamental index 1/2); 'cubic_u1': the symmetric
    tensor Tr Q_i Q_j Q_k. Plus the Green-Schwarz test: the anomalous direction u_A (along
    Tr Q), and whether the ratios Tr(Q_A T_f^2), Tr Q_A / 24 and Tr Q_A^3 / (3 k_A),
    k_A = 2 |u_A|^2 for Q_A = x.u_A, agree."""
    rng = np.random.default_rng(rng_seed)
    xs = np.array([np.array(k, dtype=float) / SCALE for k in net])
    ns = np.array([net[k] for k in net], dtype=float)
    q = xs @ grp.u1.T
    out = {"cubic": [], "mixed": []}
    for _typ, simp, _pr in grp.factors:
        h = rng.normal(size=len(simp)) @ simp
        out["cubic"].append(float(ns @ (xs @ h) ** 3))
        out["mixed"].append((ns * (xs @ simp[0]) ** 2 / 4) @ q)
    out["grav"] = ns @ q
    out["cubic_u1"] = np.einsum("s,si,sj,sk->ijk", ns, q, q, q)
    t = out["grav"]
    if np.linalg.norm(t) < 1e-9:
        out["gs"] = None
        return out
    ua = t / np.linalg.norm(t)                    # unit direction in the U(1) basis
    qa = q @ ua
    u_amb = ua @ grp.u1
    ka = 2 * float(u_amb @ u_amb)
    gs = {"trQ/24": float(ns @ qa) / 24, "trQ3/3k": float(ns @ qa**3) / (3 * ka),
          "mixed": [float(ns @ (qa * (xs @ simp[0]) ** 2 / 4)) for _t, simp, _p in grp.factors],
          "u_A": u_amb}
    perp = np.linalg.svd(np.eye(len(ua)) - np.outer(ua, ua))[0][:, :len(ua) - 1]
    qp = q @ perp
    gs["mixed_u1"] = [float(ns @ (qa * qp[:, i] ** 2)) / 2 for i in range(qp.shape[1])]
    gs["off"] = float(np.max(np.abs(np.einsum("s,s,si->i", ns, qa**2, qp)))) if qp.size else 0.0
    out["gs"] = gs
    return out


def engine(key: str = "E8^3/a") -> a12.GenericEngine:
    return a12.leech_recipe_engine(key)


def block_of(e: a9.ShiftEngine, simp: np.ndarray) -> int:
    sup = np.nonzero(np.abs(simp).sum(axis=0) > 1e-9)[0]
    blk = {i for i, (lo, hi) in enumerate(e.blocks) if any(lo <= j < hi for j in sup)}
    assert len(blk) == 1
    return blk.pop()


def chiral_lifts(e: a9.ShiftEngine, n: int = 1, seed: int = 3, pool: int = 40) -> list[tuple]:
    """The first n lifts with 81 net 1/6-sector states and no coset vector below norm 2 (the
    chiral lifts of front_a14's tests, same seeds)."""
    lifts = a12.sample(e, pool, seed=seed)
    out = [tuple(int(t) for t in a) for a in lifts if a12.lift_profile(e, a) == (81, ())]
    assert len(out) >= n
    return out[:n]


# ================================================================ R1552-: hypercharge, Higgsing


def chiral_superfields(m: ExactModel) -> Counter:
    """Left-handed chiral superfields {(sector, label): n}: helicity +1/2 fermions that are not
    gauginos (untwisted gauginos have r.v integral, as in front_a3.supersymmetries)."""
    out: Counter = Counter()
    for k, h, r, lab, n in massless_states(m):
        if h != HALF:
            continue
        if k == 0 and sum(p * q for p, q in zip(r, fa.Z6II_V, strict=True)).denominator == 1:
            continue
        out[(k, lab)] += n
    return out


def good_hypercharges(e: a9.ShiftEngine, s: a9.Spectrum, colour: tuple, su2: np.ndarray) -> list:
    """The anomaly-free solutions of front_a14.hypercharge_search, sorted by (k_Y, y) (rounded,
    so the order does not depend on the search order)."""
    r = a14.hypercharge_search(e, s, colour, su2)
    good = [x for x in r["solutions"] if not any(x["anom"])]
    return sorted(good, key=lambda x: (x["kY"], tuple(np.round(x["y"], 6))))


def factor_components(y: np.ndarray, grp: Group) -> list[float]:
    """|P_f y| for every simple factor f (which non-abelian factors Y fails to commute with)."""
    return [float(np.linalg.norm(pr @ y)) for _t, _s, pr in grp.factors]


def fractional_colourless(labels: Counter, y: np.ndarray, colour_pr: np.ndarray,
                          su2: np.ndarray, hidden_prs: list) -> tuple[int, Counter]:
    """(number of colourless states with non-integer Q = T3 + Y, Counter over the tuple of
    hidden factors (indices into hidden_prs) under which they are charged)."""
    n, by = 0, Counter()
    for lab, mult in labels.items():
        x = np.array(lab, dtype=float) / SCALE
        if np.linalg.norm(colour_pr @ x) > 1e-9:
            continue
        q = float(x @ su2) / 2 + float(x @ y)
        if abs(q - round(q)) < 1e-6:
            continue
        n += mult
        by[tuple(i for i, p in enumerate(hidden_prs) if np.linalg.norm(p @ x) > 1e-9)] += mult
    return n, by


def charge_quantisation_ok(labels: Counter, y: np.ndarray, colour: tuple, su2: np.ndarray,
                           quark_triality: int) -> bool:
    """Q + t/3 integral for every state, t the colour triality counted from the quark side
    (t = 1 for the triplet that contains Q): the Standard-Model charge lattice."""
    a1, a2 = colour
    for lab in labels:
        x = np.array(lab, dtype=float) / SCALE
        t = int(round(float(x @ (a1 + 2 * a2)))) % 3
        t = t if quark_triality == 1 else (-t) % 3
        q = float(x @ su2) / 2 + float(x @ y) + t / 3
        if abs(q - round(q)) > 1e-6:
            return False
    return True


def colourless_reps(sf: Counter, grp: Group, roots: np.ndarray, colour_idx: int,
                    l_idx: int) -> Counter:
    """{irrep of factor l_idx: number of multiplets} over the colourless chiral superfields
    (every sector) that are charged under that factor."""
    states: Counter = Counter()
    for (_k, lab), n in sf.items():
        states[lab] += n
    out: Counter = Counter()
    for (names, _q), n in decompose(states, grp, roots).items():
        if names[colour_idx] == "1" and names[l_idx] != "1":
            out[names[l_idx]] += n
    return out


def su2_breaking_obstructed(reps: Counter) -> bool:
    """Lemma (R1553): if every colourless superfield charged under an SU(3) is a triplet (or
    every one an antitriplet), no D-flat vev of colourless fields breaks that SU(3) while
    keeping an SU(2) inside it. Proof: D^a = Tr(T^a M) = 0 for all a with M = sum phi phi^dag
    forces M = c 1; an unbroken SU(2) leaves every vev along its singlet direction e, so M is
    proportional to e e^dag, of rank <= 1, hence c = 0 and all vevs vanish."""
    return set(reps) <= {"3"} or set(reps) <= {"3b"}


def dflat_su3_breaking_lp(sf: Counter, grp: Group, colour_pr: np.ndarray, l_simp: np.ndarray,
                          y: np.ndarray, u_a: np.ndarray) -> dict:
    """Cartan-level test of the same question, independent of the lemma: is there n >= 0 on the
    colourless, SU(2)-singlet (x.b = 0), Y = 0 weights with sum n x = -lam u_A (lam real, the
    FI term of the anomalous U(1), either sign) and with some weight off the SU(2)
    plane inside SU(3)_L? Returns the number of such weights and the LP optimum of the
    SU(3)_L-breaking weight (0 = impossible)."""
    from scipy.optimize import linprog
    b = l_simp[0]
    pl = a14._span_projector(l_simp)
    xs, brk = [], []
    for (_k, lab), _n in sf.items():
        x = np.array(lab, dtype=float) / SCALE
        if np.linalg.norm(colour_pr @ x) > 1e-9 or abs(x @ b) > 1e-9 or abs(x @ y) > 1e-9:
            continue
        xs.append(x)
        brk.append(float(np.linalg.norm(pl @ x)) > 1e-9)
    if not xs:
        return {"weights": 0, "breaking": 0, "opt": 0.0}
    a = np.array(xs).T
    n = a.shape[1]
    a_eq = np.hstack([a, u_a.reshape(-1, 1)])
    c = -np.r_[np.array(brk, dtype=float), 0.0]
    r = linprog(c, A_eq=a_eq, b_eq=np.zeros(a.shape[0]), bounds=[(0, 1)] * n + [(None, None)],
                method="highs")
    return {"weights": n, "breaking": int(sum(brk)), "opt": float(-r.fun) if r.status == 0 else 0.0}


# ================================================================ R1554: discrete Wilson lines


def lift_groups(e: a9.ShiftEngine) -> dict:
    """{gauge group (sorted type counts): [lifts]} over every admissible lift (the discrete
    Wilson lines mu = a.K'/6 of the shift frame)."""
    out: dict = {}
    for a in e.admissible:
        u = e.unbroken(a)
        key = tuple(sorted(Counter(a9.component_type(c) for c in a9.components(u)).items()))
        out.setdefault(key, []).append(tuple(int(t) for t in a))
    return out


def genuine_su2_quark_doublets(e: a9.ShiftEngine, a) -> int:
    """max over (A2 factor, A1 factor) of the net number of (3, 2) multiplets."""
    if not any(len(c) == 2 for c in a9.components(e.unbroken(tuple(a)))):
        return 0                                   # no A1 factor
    s = e.spectrum(tuple(a))
    tot = a14.total_net(s)
    fac = a14.simple_factors(s.roots)
    best = 0
    for t1, c in fac:
        if t1 != "A2":
            continue
        for t2, w in fac:
            if t2 != "A1":
                continue
            tab = a14.sm_table(tot, (c[0], c[1]), w[0])
            best = max(best, abs(tab.get(("3", "d"), 0) - tab.get(("3b", "d"), 0)))
    return best


# ================================================================ R1555: running


def ky_windows() -> dict:
    """One-loop k_Y windows (core_sixtyfour.ky_interval, delta = 1, alpha_string <= 1/4) with
    the model's own Standard-Model-charged vector-like states (3 D, 3 L, 3 E pairs, as in
    R1552), with and without superpartners, and with the generic menu of core-64."""
    from strings4d import core_sixtyfour as c64
    own = {"D": (3, 1, Fr(-1, 3)), "L": (1, 2, Fr(-1, 2)), "E": (1, 1, Fr(1))}
    rows = {"SM": ({}, 0, False), "MSSM": ({}, 0, True),
            "SM + own VL": ({k: (*v, "vl") for k, v in own.items()}, 3, False),
            "MSSM + own VL": ({k: (*v, "chiral_pair") for k, v in own.items()}, 3, True),
            "SM + generic VL": (c64.MENU_VL, 3, False),
            "MSSM + generic VL": (c64.MENU_SUSY, 3, True)}
    return {k: c64.ky_interval(m, n, susy=su) for k, (m, n, su) in rows.items()}


# ================================================================ R1556: the copies


def sixth_sector_copies(s: a9.Spectrum, grp: Group) -> dict:
    """The 1/6-sector states grouped by U(1) charge: number of groups, and for the colour
    antitriplets (factor 0) the three states with one non-abelian weight: pairwise norms of
    their differences and whether the differences form a Z3 progression modulo L."""
    pr_all = sum(p for _t, _s, p in grp.factors)
    xs = [np.array(k, dtype=float) / SCALE for k in s.net[1]]
    groups = Counter(a14._key(x - pr_all @ x) for x in xs)
    col = grp.factors[0][2]
    cs = [x for x in xs if np.linalg.norm(col @ x) > 1e-9]
    first = min(a14._key(pr_all @ x) for x in cs)
    same = sorted((x for x in cs if a14._key(pr_all @ x) == first), key=a14._key)
    d = [same[j] - same[i] for i in range(len(same)) for j in range(i + 1, len(same))]
    return {"groups": len(groups), "sizes": sorted(Counter(groups.values()).items()),
            "copies": len(same), "diff_norms": sorted(round(float(v @ v), 6) for v in d),
            "same": same}


def in_lattice(v: np.ndarray, basis: np.ndarray) -> bool:
    c = np.linalg.lstsq(basis.T, v, rcond=None)[0]
    return bool(np.allclose(basis.T @ c, v, atol=1e-6) and np.allclose(c, np.round(c), atol=1e-6))

