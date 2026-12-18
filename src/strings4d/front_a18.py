"""Front A-18: the SU(6) reading of N(E8^3)(a): hypercharge, D- and F-flat breaking, cubic Yukawas.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-18.md (R1820-R1829). Issue #605.

Same model as front_a15 (N(E8^3)/a, R1541-R1543) and front_a16 (E8^3(a), R1550-R1557): the
engine ``front_a12.leech_recipe_engine("E8^3/a")`` and its chiral lifts, gauge group
SU(3)^3 (3A2 block) x SU(6) x SU(3)' (A2 + D4 block) x SU(2)^3 (D4 block) x U(1)^6.
front_a16 put colour in the 3A2 block (trinification reading). Here colour and weak isospin sit
inside SU(6) (SU(6) reading): 6 = (3,1) + (1,2) + (1,1), the families are 3 x (15 + 6bar + 6bar)
(front_a15) and SU(3)' is the gauge family group.

Notation. ``Su6Frame`` holds the six weights e_1..e_6 of the 6 (projections on the SU(6) plane,
e_i - e_(i+1) = the chain simple roots), colour = (e1-e2, e2-e3), SU(2)_L = e4-e5, and the two
Cartan generators commuting with SU(3) x SU(2): Y5 = diag(-1/3^3, 1/2^2, 0) and
X = diag(1^5, -5). A hypercharge commuting with SU(3)_C x SU(2)_L x SU(3)' and the hidden
factors is Y = (1 - 12 t/5) Y5 + (t/5) X + y_U, y_U in the U(1) space; the (3,2) of the 15 has
Y = 1/6 because the 15 carries no U(1) charge (R1821). t, c_u = y_U.q, c_h = y_U.p (q, p the
U(1) charges of the untwisted and theta^3 6bar) fix Y on every SU(6)-charged state.

Superpotential selection rules (necessary conditions, used for "forbidden" statements): gauge
invariance (left weights add to zero), sectors add to 0 mod 6 (the chiral superfields of the
1/6 pair sit in theta^5), and the bosonic H-momenta q_b = r_f + (1/2, 1/2, 1/2) of the three
internal planes add to (1, 1, 1) for a cubic term (untwisted plane j: q_b = e_j; theta^3:
(1/2, 0, 1/2); theta^5: (1/6, 1/3, 1/2)).
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np

from strings4d import front_a14 as a14
from strings4d import front_a16 as a16

SCALE = a16.SCALE
HALF = Fr(1, 2)


# ================================================================ model and fields


@dataclass
class Model:
    e: object
    a: tuple
    m: object                     # front_a16.ExactModel
    s: object                     # shift-frame spectrum
    grp: a16.Group                # factors ordered: A2 A2 A2 (block 0), A5 A2 (block 1), A1^3
    fields: list                  # chiral superfields [(sector k, q_b (3 Fr), x)]


def model(lift_index: int = 0) -> Model:
    """N(E8^3)(a) at a chiral lift of front_a16 (the first one by default, a = (4,1,2,4,5,2))."""
    e = a16.engine("E8^3/a")
    a = a16.chiral_lifts(e, lift_index + 1)[lift_index]
    m = a16.exact_model(e, a)
    s = e.spectrum(a)
    grp = a16.Group.of(e, s.roots)
    grp = a16.Group(sorted(grp.factors, key=lambda f: (a16.block_of(e, f[1]), -len(f[1]))),
                    grp.u1)
    return Model(e, a, m, s, grp, chiral_fields(m))


def chiral_fields(m) -> list:
    """Every left-handed chiral superfield (one entry per state): (sector, bosonic H-momentum of
    the three internal planes, left weight)."""
    out = []
    for k, h, r, lab, n in a16.massless_states(m):
        if h != HALF:
            continue
        if k == 0 and sum(p * q for p, q in zip(r, a16.fa.Z6II_V, strict=True)).denominator == 1:
            continue                                        # gauginos
        qb = tuple(t + HALF for t in r[1:])
        x = np.array(lab, dtype=float) / SCALE
        out.extend([(k, qb, x)] * n)
    return out


# ================================================================ the SU(6) frame


@dataclass
class Su6Frame:
    E: np.ndarray                 # 6 x dim: weights of the 6
    pr: np.ndarray                # projector on the SU(6) plane
    y5: np.ndarray
    yx: np.ndarray
    colour: tuple                 # (a1, a2)
    b: np.ndarray                 # SU(2)_L root


def su6_frame(grp: a16.Group, idx: int = 3) -> Su6Frame:
    typ, s, pr = grp.factors[idx]
    assert typ == "A5"
    w1 = (5 * s[0] + 4 * s[1] + 3 * s[2] + 2 * s[3] + s[4]) / 6
    e = [w1]
    for i in range(5):
        e.append(e[-1] - s[i])
    e = np.array(e)
    y5 = np.array([-1 / 3] * 3 + [1 / 2] * 2 + [0]) @ e
    yx = np.array([1.0] * 5 + [-5.0]) @ e
    return Su6Frame(e, pr, y5, yx, (s[0], s[1]), s[3])


def occupation(fr: Su6Frame, x: np.ndarray) -> np.ndarray:
    """e_i . x for the six weights: (5/6, -1/6, ...) for e_1 of the 6, +-1/2 for the 20, etc."""
    return fr.E @ (fr.pr @ x)


def su6_content(md: Model) -> Counter:
    """{(sector, q_b, irreps per factor, U(1) charges): multiplets} of the chiral superfields
    charged under SU(6) or SU(3)' (the full spectrum, not only the net one)."""
    by = defaultdict(Counter)
    for k, qb, x in md.fields:
        by[(k, qb)][tuple(np.rint(x * SCALE).astype(int))] += 1
    out: Counter = Counter()
    for (k, qb), st in by.items():
        for (names, q), n in a16.decompose(st, md.grp, md.s.roots).items():
            if names[3] != "1" or names[4] != "1":
                out[(k, qb, names, q)] += n
    return out


def u1_charges(md: Model, fr: Su6Frame) -> tuple[np.ndarray, np.ndarray]:
    """(q, p): U(1) charges (in the grp.u1 basis) of the net 6bar of the untwisted sector and of
    the theta^3 sector, as exact float vectors taken from the states."""
    tot = a14.total_net(md.s)
    q = p = None
    for lab in tot:
        x = np.array(lab, dtype=float) / SCALE
        o = occupation(fr, x)
        if np.linalg.norm(o) < 1e-9 or not np.isclose(sorted(o)[0], -5 / 6):
            continue                                      # keep the 6bar weights
        sec = [k for k, sel in md.s.net.items() if lab in sel]
        u = md.grp.u1 @ x
        if 0 in sec and q is None:
            q = u
        if 3 in sec and p is None:
            p = u
    return q, p


def hypercharge(fr: Su6Frame, grp: a16.Group, q, p, t: float, cu: float, ch: float) -> np.ndarray:
    beta = t / 5
    yu = cu * q / (q @ q) + ch * p / (p @ p)
    return (1 - 12 * beta) * fr.y5 + beta * fr.yx + yu @ grp.u1


# ================================================================ Standard-Model content

FAMILIES = Counter({("3", "2", Fr(1, 6)): 3, ("3b", "1", Fr(-2, 3)): 3, ("3b", "1", Fr(1, 3)): 3,
                    ("1", "2", Fr(-1, 2)): 3, ("1", "1", Fr(1)): 3})
_BAR = {"3": "3b", "3b": "3", "1": "1"}


def sm_net(states: Counter, y: np.ndarray, fr: Su6Frame, quark_triality: int = 1) -> Counter:
    """Net multiplets under SU(3)_C x SU(2)_L x U(1)_Y of a multiset {label: n} (colour counted
    by triality, doublets by their x.b = +1 member), conjugates subtracted; Y=0 singlets
    dropped."""
    a1, a2 = fr.colour
    raw: Counter = Counter()
    for lab, n in states.items():
        x = np.array(lab, dtype=float) / SCALE
        xb = int(round(float(x @ fr.b)))
        if xb < 0:
            continue
        t = int(round(float(x @ (a1 + 2 * a2)))) % 3
        c = {quark_triality: "3", 3 - quark_triality: "3b", 0: "1"}[t]
        yy = Fr(round(float(x @ y) * 36), 36)
        raw[(c, "2" if xb == 1 else "1", yy)] += Fr(n, 3 if c != "1" else 1)
    out: Counter = Counter()
    for (c, w, yy), n in raw.items():
        v = n - raw.get((_BAR[c], w, -yy), 0)
        if v > 0 and not (c == "1" and w == "1" and yy == 0):
            out[(c, w, yy)] = v
    return out


def scan_hypercharges(md: Model, fr: Su6Frame, grid) -> list[tuple]:
    """[(t, c_u, c_h, k_Y)] on the grid for which the net spectrum is exactly three Standard-Model
    families (no chiral exotic anywhere, Y = 0 singlets allowed)."""
    q, p = u1_charges(md, fr)
    tot = a14.total_net(md.s)
    out = []
    for t, cu, ch in itertools.product(grid, repeat=3):
        y = hypercharge(fr, md.grp, q, p, float(t), float(cu), float(ch))
        if sm_net(tot, y, fr) == FAMILIES:
            out.append((Fr(t), Fr(cu), Fr(ch), Fr(round(2 * float(y @ y) * 36), 36)))
    return out


# ================================================================ D- and F-flat breaking


def singlet_candidates(md: Model, fr: Su6Frame, y: np.ndarray) -> list[int]:
    """Indices of the chiral-superfield weights that are SU(3)_C x SU(2)_L x U(1)_Y singlets."""
    pc = a14._span_projector(np.array(fr.colour))
    return [i for i, (_k, _q, x) in enumerate(md.fields)
            if np.linalg.norm(pc @ x) < 1e-9 and abs(x @ fr.b) < 1e-9 and abs(x @ y) < 1e-9]


def cubic_allowed(f1, f2, f3) -> bool:
    """Selection rules for a cubic superpotential term of three chiral-superfield weights."""
    (k1, q1, x1), (k2, q2, x2), (k3, q3, x3) = f1, f2, f3
    if (k1 + k2 + k3) % 6 or np.linalg.norm(x1 + x2 + x3) > 1e-9:
        return False
    return all(q1[j] + q2[j] + q3[j] == 1 for j in range(3))


def _key(x):
    return tuple(np.rint(x * 6 * SCALE).astype(int))


def bad_pairs(md: Model, cand: list[int]) -> set[tuple[int, int]]:
    """Pairs (i <= j) of candidate weights whose product is an F-term of a cubic coupling:
    some field l with W ⊃ phi_i phi_j phi_l (stringent F-flatness: no cancellations)."""
    by: dict = defaultdict(list)
    for i, f in enumerate(md.fields):
        by[_key(f[2])].append(i)
    out = set()
    for a, i in enumerate(cand):
        for j in cand[a:]:
            fi, fj = md.fields[i], md.fields[j]
            if any(cubic_allowed(fi, fj, md.fields[k]) for k in by.get(_key(-fi[2] - fj[2]), [])):
                out.add((i, j))
    return out


def breaking_classes(md: Model, fr: Su6Frame, cand: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """(breaks SU(5), breaks the SU(3) of e4, e5, e6) for each candidate weight: together they
    leave exactly SU(3)_C x SU(2)_L inside SU(6)."""
    o = np.array([occupation(fr, md.fields[i][2]) for i in cand])
    b5 = np.ptp(o[:, :5], axis=1) > 1e-9
    b6 = (np.abs(o[:, 5] - o[:, 3]) > 1e-9) | (np.abs(o[:, 5] - o[:, 4]) > 1e-9)
    return b5, b6


def breaking_milp(md: Model, fr: Su6Frame, y: np.ndarray, u_a: np.ndarray, sign: int,
                  f_flat: bool = True, time_limit: float = 120.0):
    """MILP: non-negative n on the SM-singlet (Y = 0) weights with sum n x = lam u_A (Cartan-level
    D-flatness including the Fayet-Iliopoulos term, sign(lam) = sign or 0), at least one weight
    breaking SU(5) and one breaking SU(3)_(456), and (f_flat) no pair of a cubic F-term in the
    support. Returns (scipy result, candidate list)."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    cand = singlet_candidates(md, fr, y)
    nc = len(cand)
    a = np.array([md.fields[i][2] for i in cand]).T
    b5, b6 = breaking_classes(md, fr, cand)
    nv = 2 * nc + 1
    cons = []
    aeq = np.zeros((a.shape[0], nv))
    aeq[:, :nc], aeq[:, -1] = a, u_a
    cons.append(LinearConstraint(aeq, 0, 0))
    link = np.zeros((nc, nv))
    link[:, :nc], link[:, nc:2 * nc] = np.eye(nc), -np.eye(nc)
    cons.append(LinearConstraint(link, -np.inf, 0))                  # n <= z
    link2 = np.zeros((nc, nv))
    link2[:, :nc], link2[:, nc:2 * nc] = -np.eye(nc), 1e-3 * np.eye(nc)
    cons.append(LinearConstraint(link2, -np.inf, 0))                 # z => n >= 1e-3
    for mask in (b5, b6):
        r = np.zeros(nv)
        r[:nc] = mask
        cons.append(LinearConstraint(r.reshape(1, -1), 0.5, np.inf))
    if f_flat:
        pos = {c: j for j, c in enumerate(cand)}
        for i, j in bad_pairs(md, cand):
            r = np.zeros(nv)
            r[nc + pos[i]] += 1
            r[nc + pos[j]] += 1
            cons.append(LinearConstraint(r.reshape(1, -1), -np.inf, 1))
    c = np.zeros(nv)
    c[nc:2 * nc] = 1
    lo = np.r_[np.zeros(2 * nc), 0.0 if sign > 0 else -1e3]
    hi = np.r_[np.ones(2 * nc), 1e3 if sign > 0 else 0.0]
    integ = np.r_[np.zeros(nc), np.ones(nc), 0]
    res = milp(c, constraints=cons, bounds=Bounds(lo, hi), integrality=integ,
               options={"time_limit": time_limit})
    return res, cand


def unbroken(md: Model, fr: Su6Frame, support: list[int]) -> tuple[int, int, int]:
    """(unbroken roots, unbroken SU(6) roots, unbroken Cartan dimension) for vevs on the weights
    of `support` (a root survives iff it is orthogonal to every vev weight)."""
    xs = np.array([md.fields[i][2] for i in support])
    ur = [r for r in md.s.roots if np.all(np.abs(xs @ r) < 1e-9)]
    u6 = [r for r in ur if np.linalg.norm(fr.pr @ r) > 1e-9]
    return len(ur), len(u6), 22 - int(np.linalg.matrix_rank(xs, tol=1e-8))


def cone_contains_zero(charges: np.ndarray) -> bool:
    """Is 0 a non-trivial non-negative combination of the rows (charges under the commutant
    c(H) of the subgroup H to keep)? The D-flat H-preserving vevs with these H-singlet components
    exist (at the Cartan level) iff it is. R1553 and R1826 are instances."""
    from scipy.optimize import linprog
    c = np.atleast_2d(np.asarray(charges, dtype=float))
    r = linprog(-np.ones(len(c)), A_eq=c.T, b_eq=np.zeros(c.shape[1]),
                bounds=[(0, 1)] * len(c), method="highs")
    return r.status == 0 and -r.fun > 1e-9


def cone_obstruction(md: Model, fr: Su6Frame, y: np.ndarray) -> dict:
    """The (Y5, X) charges (the commutant of SU(3) x SU(2) in SU(6)) of the SU(5)-breaking and
    SU(3)_(456)-breaking candidate weights, by field (sector, q_b, U(1) charge), and the fields
    that enter a cubic F-term with another candidate."""
    cand = singlet_candidates(md, fr, y)
    b5, b6 = breaking_classes(md, fr, cand)
    bad = bad_pairs(md, cand)
    in_bad = {i for pr in bad for i in pr}
    rows = Counter()
    for j, i in enumerate(cand):
        if not (b5[j] or b6[j]):
            continue
        k, qb, x = md.fields[i]
        o = occupation(fr, x)
        y5 = Fr(round(float(o @ np.array([-1 / 3] * 3 + [1 / 2] * 2 + [0])) * 6), 6)
        xx = Fr(round(float(o @ np.array([1.0] * 5 + [-5.0])) * 6), 6)
        rows[(k, qb, y5, xx, i in in_bad)] += 1
    return dict(rows)


# ================================================================ cubic Yukawas


def su6_irrep(o: np.ndarray) -> str:
    """Name of the SU(6) irrep (6, 6b, 15, 15b, 20) from the occupation of one of its weights."""
    so = np.sort(o)
    if np.allclose(np.abs(o), 0.5):
        return "20"
    if np.isclose(so[-1], 5 / 6):
        return "6"
    if np.isclose(so[0], -5 / 6):
        return "6b"
    return "15" if np.isclose(so[-1], 2 / 3) else "15b"


def cubic_terms_su6(md: Model) -> Counter:
    """Cubic superpotential terms among SU(6)-charged multiplets allowed by the selection rules,
    {sorted ((sector, q_b, SU(6) irrep, SU(3)' irrep), ...): number of weight triples}."""
    fr = su6_frame(md.grp)
    tags = {}
    by: dict = defaultdict(list)
    idx = [i for i, f in enumerate(md.fields) if np.linalg.norm(fr.pr @ f[2]) > 1e-9]
    for i in idx:
        k, qb, x = md.fields[i]
        rep = su6_irrep(occupation(fr, x))
        u = tuple(np.round(md.grp.u1 @ x, 3) + 0.0)
        tags[i] = (k, qb, rep, u)
        by[_key(x)].append(i)
    out: Counter = Counter()
    for a, i in enumerate(idx):
        for j in idx[a:]:
            for k in by.get(_key(-md.fields[i][2] - md.fields[j][2]), []):
                if k < j:
                    continue
                if cubic_allowed(md.fields[i], md.fields[j], md.fields[k]):
                    out[tuple(sorted((tags[i], tags[j], tags[k]), key=str))] += 1
    return out


def epsilon_yukawa(h: np.ndarray) -> np.ndarray:
    """Singular values of M_ij = eps_ijk h_k: the 3bar' x 3bar' x 3bar' coupling of SU(3)'."""
    eps = np.zeros((3, 3, 3))
    for i, j, k in itertools.permutations(range(3)):
        eps[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])
    return np.linalg.svd(np.einsum("ijk,k->ij", eps, h), compute_uv=False)


def vector_like_sm(md: Model, fr: Su6Frame, y: np.ndarray) -> Counter:
    """Standard-Model charged vector-like pairs in the full spectrum under Y: {(colour, SU(2),
    |Y|): number of pairs} (multiplets counted once)."""
    allst: Counter = Counter()
    for _k, _q, x in md.fields:
        allst[tuple(np.rint(x * SCALE).astype(int))] += 1
    a1, a2 = fr.colour
    raw: Counter = Counter()
    for lab, n in allst.items():
        x = np.array(lab, dtype=float) / SCALE
        xb = int(round(float(x @ fr.b)))
        if xb < 0:
            continue
        t = int(round(float(x @ (a1 + 2 * a2)))) % 3
        c = {1: "3", 2: "3b", 0: "1"}[t]
        yy = Fr(round(float(x @ y) * 36), 36)
        raw[(c, "2" if xb == 1 else "1", yy)] += Fr(n, 3 if c != "1" else 1)
    out: Counter = Counter()
    for (c, w, yy), n in raw.items():
        m = min(n, raw.get((_BAR[c], w, -yy), 0))
        if m and (c, yy) <= (_BAR[c], -yy) and not (c == "1" and w == "1" and yy == 0):
            out[(c if c != "3b" else "3", w, abs(yy))] += m
    return out
