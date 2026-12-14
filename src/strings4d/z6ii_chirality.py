"""Chirality of the tilted-plane Z6-II heterotic model under shifts.

Author: opus-5.5-high (2026-12-07). Note: notes/z6ii-chirality.md. Builds on
strings4d.leech_plane (GluedModel: Gamma = glue(Lambda ∩ F^perp, (A2 + D4)(-1)), g = 6A + Z6-II).

The orbifold element is g' = g exp(2 pi i h.p), where the shift h lies in the g-fixed left subspace.
A shift component in the moving space is conjugate to zero (translation by a vector mu changes h by
mu - g^{-1} mu). The fixed space carries I = Gamma^g, rank 6 and purely left-moving because theta
has no fixed vector. The untwisted gauge group is U(1)^6: Lambda has no roots, and no lattice vector
is massless.

Structure used (exact arithmetic):

- In the g-twisted sector, g acts as exp(2 pi i (L0 - Lbar0)) (T-transformation), so the
  projection is level matching and the massless spectrum is exact: momenta I* + h with p^2 = 1/3,
  one chiral multiplet each, times the NSV degeneracy D1.
- In the g^k-twisted sectors (k = 2, 3), a g-orbit of momenta of length > 1 contributes vector-like
  matter: the g-invariant subspace has the dimension of one fibre, and that fibre holds both
  right-moving helicities. Chirality can only come from g-fixed momenta, which lie in F_k + k h,
  F_k = (Gamma^{g^k})* ∩ (I ⊗ R).

Results: plane class 1 (det 15552): every level-matched shift lies in I*, and the model is
non-chiral. Plane class 2 (det 1728, D1 = 3): eight order-3 shift cosets give a chiral g-sector
with 3 x 27 multiplets whose charges have the (3,3,3) weight pattern. U(1)^6 anomaly cancellation
then fixes the chirality of the g^3 sector uniquely.
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.leech_plane import GluedModel, a2_2_planes

ORDER = 6

# Left-moving vacuum energy of the g^k-twisted sector (24 transverse bosons, 6A^k cycle shape):
# 6A = 1^2 2^2 3^2 6^2 gives -1/6; 6A^2 = 1^6 3^6 gives -1/3; 6A^3 = 1^8 2^8 gives -1/2.
LEFT_VACUUM = {1: sp.Rational(-1, 6), 2: sp.Rational(-1, 3), 3: sp.Rational(-1, 2)}

# Z6-II right-moving twist vector, with helicity first: (0, 1/6, 1/3, -1/2).
TWIST_V = (sp.Integer(0), sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(-1, 2))


def left_vacuum(cycles: dict[int, int], k: int) -> sp.Rational:
    """E_L = -1 + sum over eigenvalues exp(2 pi i j/d) of g^k on R^24 of eta(1 - eta)/4 per real
    dimension, eta = (j k/d mod 1). Each d-cycle contributes the d-th roots of unity once."""
    e = sp.Integer(-1)
    for d, mult in cycles.items():
        for j in range(d):
            eta = sp.Rational(j * k, d) % 1
            e += mult * eta * (1 - eta) / 4
    return e


def right_massless_states(k: int) -> list[tuple]:
    """Massless right-moving H-momenta q + k v in the theta^k sector, with p_R = 0 and no
    oscillators: (q + k v)^2 = 1 - 2 delta_c with delta_c = sum eta_i (1 - eta_i) / 2 over the
    three internal planes. The NS states have q in Z^4 with odd sum, the R states have q in
    (Z + 1/2)^4 with even sum (the light-cone GSO conventions)."""
    kv = [k * x for x in TWIST_V]
    eta = [x % 1 for x in kv[1:]]
    dc = sum(x * (1 - x) for x in eta) / 2
    target = 1 - 2 * dc
    out = []
    rng = [sp.Rational(n, 2) for n in range(-7, 8)]
    for q in itertools.product(rng, repeat=4):
        integral = all(x.is_integer for x in q)
        half = all((2 * x) % 2 == 1 for x in q)
        if integral and sum(q) % 2 == 1 or half and sum(q) % 2 == 0:
            s = tuple(a + b for a, b in zip(q, kv, strict=True))
            if sum(x * x for x in s) == target:
                out.append(s)
    return out


# ------------------------------------------------------------------ lattices of the model

@cache
def model(det_class: int) -> GluedModel:
    """The glued model for the plane class with det(Lambda^g ∩ F^perp) = det_class."""
    u, w = a2_2_planes()[det_class][0]
    return GluedModel(u, w)


def invariant_basis(m: GluedModel, k: int) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows in coordinates, Gram) of Gamma^{g^k}."""
    a = m.action_in_basis(k)
    mm = np.array([[int(x) for x in row] for row in (a - sp.eye(28)).tolist()], dtype=object)
    _, u, r = _int_row_reduce(mm)
    b = sp.Matrix(u[r:]) * m.coords
    return b, b * m.form * b.T


def fixed_momentum_lattice(m: GluedModel, k: int) -> sp.Matrix:
    """Basis (rows, coordinates) of F_k = (Gamma^{g^k})* ∩ (Gamma ⊗ R)^g."""
    b, gk = invariant_basis(m, k)
    dual = gk.inv() * b
    mx = dual * (m.action(1) - sp.eye(30))
    den = sp.ilcm(*[sp.Rational(x).q for x in mx])
    mi = np.array([[int(x * den) for x in row] for row in mx.tolist()], dtype=object)
    _, u, r = _int_row_reduce(mi)
    return sp.Matrix(u[r:]) * dual


def shifts_level_matched_in_g_sector(m: GluedModel) -> tuple[int, int]:
    """Shifts h = a.b/6 (b = basis of I, a in (Z/6)^6) with g-sector spins in Z/6, i.e.
    q.h + h^2/2 in Z/6 for all q in I*. The linear part holds for all such h (6h in I), so the
    condition is 3 h^2 in Z, i.e. a G a^T = 0 mod 12. Returns (#level matched, #of those not in I*);
    h is in I* iff a G = 0 mod 6."""
    _, g1 = invariant_basis(m, 1)
    g = np.array(g1.tolist(), dtype=np.int64)
    a = np.array(list(itertools.product(range(ORDER), repeat=6)), dtype=np.int64)
    ag = a @ g
    quad = np.einsum("ij,ij->i", ag, a)
    matched = quad % 12 == 0
    in_dual = np.all(ag % 6 == 0, axis=1)
    return int(matched.sum()), int((matched & ~in_dual).sum())


def multiple_of_dual_in_fixed(m: GluedModel, k: int) -> bool:
    """k I* ⊂ F_k (then k h + F_k = F_k for every h in I*)."""
    b1, g1 = invariant_basis(m, 1)
    idual = g1.inv() * b1
    fb = fixed_momentum_lattice(m, k)
    fg = fb * m.form * fb.T
    c = (k * idual) * m.form * fb.T * fg.inv()
    return all(x.is_integer for x in c)


def light_fixed_momenta(m: GluedModel, k: int) -> list[sp.Rational]:
    """Norms of the vectors of F_k with p^2 / 2 <= -E_L(k) (massless candidates; F_k is positive
    definite and purely left-moving)."""
    fb = fixed_momentum_lattice(m, k)
    fg = fb * m.form * fb.T
    vs = short_vectors([[Fraction(str(x)) for x in row] for row in fg.tolist()],
                       float(-2 * LEFT_VACUUM[k]))
    return sorted((sp.Matrix([v]) * fg * sp.Matrix(v))[0] for v in vs)


def _reduced(gram: sp.Matrix) -> tuple[sp.Matrix, sp.Matrix]:
    """(T, T G T^T) with T unimodular and T G T^T LLL-reduced (G rational positive definite)."""
    den = sp.ilcm(*[sp.Rational(x).q for x in gram])
    t, _ = lll_gram([[Fraction(int(x * den)) for x in row] for row in gram.tolist()])
    tm = sp.Matrix(t)
    return tm, tm * gram * tm.T


def shifted_vectors(gram: sp.Matrix, center: sp.Matrix, bound) -> list[tuple[sp.Matrix, object]]:
    """[(c, norm)] for c in center + Z^n with c G c^T <= bound (exact norms)."""
    tm, gr = _reduced(gram)
    cen = center * tm.inv()                       # coordinates in the reduced basis
    vs = short_vectors([[Fraction(str(x)) for x in row] for row in gr.tolist()], float(bound),
                       center=[-x for x in cen])
    out = []
    for v in vs:
        c = (sp.Matrix([v]) + cen) * tm
        nn = (c * gram * c.T)[0]
        if nn <= bound:
            out.append((c, nn))
    return out


def admissible_shifts(m: GluedModel) -> list[tuple[int, ...]]:
    """All a in (Z/6)^6 such that h = a.b/6 passes spin quantisation in the sectors g, g^2, g^3:
    k q.h + k^2 h^2/2 in Z/n_k for q in (Gamma^{g^k})*, n_k = 6/gcd(6, k)."""
    b1, g1 = invariant_basis(m, 1)
    g = np.array(g1.tolist(), dtype=np.int64)
    a = np.array(list(itertools.product(range(ORDER), repeat=6)), dtype=np.int64)
    ag = a @ g
    quad = np.einsum("ij,ij->i", ag, a)           # 36 h^2
    ok = np.ones(len(a), dtype=bool)
    for k in (1, 2, 3):
        n = ORDER // sp.gcd(ORDER, k)
        ok &= (n * k * k * quad) % 72 == 0        # n k^2 h^2 / 2 integral
        b, gk = invariant_basis(m, k)
        c = (gk.inv() * b) * m.form * b1.T        # D_k . b_i
        den = int(sp.ilcm(*[sp.Rational(x).q for x in c]))
        ci = np.array([[int(x * den) for x in row] for row in c.tolist()], dtype=np.int64)
        ok &= np.all((n * k * (a @ ci.T)) % (6 * den) == 0, axis=1)
    return [tuple(int(x) for x in row) for row in a[ok]]


def g_sector_charges(m: GluedModel, a=(0,) * 6) -> list[tuple]:
    """Massless g-sector momenta p in I* + h with p^2 = 1/3 (coordinates in the dual basis of I).
    Each gives one left-handed chiral multiplet per fixed point; p = 0 (only if h in I*) adds
    the two frequency-1/6 oscillator states, which are neutral."""
    _, g1 = invariant_basis(m, 1)
    h = sp.Matrix([a]) * g1 / 6
    return [tuple(c) for c, nn in shifted_vectors(g1.inv(), h, sp.Rational(1, 3))
            if nn == sp.Rational(1, 3)]


def fixed_massless(m: GluedModel, k: int, a=(0,) * 6) -> list:
    """Norms of g-fixed momenta p in F_k + k h with p^2/2 <= -E_L(k)."""
    b1, g1 = invariant_basis(m, 1)
    h = k * sp.Matrix([a]) * b1 / 6
    fb = fixed_momentum_lattice(m, k)
    fg = fb * m.form * fb.T
    c = (h * m.form * fb.T) * fg.inv()
    return sorted(nn for _, nn in shifted_vectors(fg, c, -2 * LEFT_VACUUM[k]))


# ------------------------------------------------------------------ the chiral shifts (class 1728)

def shift_cosets(m: GluedModel) -> dict[tuple, tuple[int, ...]]:
    """Admissible shifts up to I* (the g-sector momenta I* + h depend only on h mod I*):
    {h mod 1 in I-dual coordinates: a representative a}."""
    _, g1 = invariant_basis(m, 1)
    out: dict = {}
    for a in admissible_shifts(m):
        key = tuple(x % 1 for x in sp.Matrix([a]) * g1 / 6)
        out.setdefault(key, a)
    return out


def is_hamming_333(m: GluedModel, charges: list[tuple]) -> bool:
    """The 27 charges have the Gram matrix of {u1 + u2 + u3}, ui one of the three weights of a
    triplet in three orthogonal planes: <w, w'> = 1/3 - d/6 with d the Hamming distance in (Z/3)^3.
    Checked by a graph isomorphism of the 'distance one' graph (<w, w'> = 1/6) with H(3, 3) and the
    affine relation between inner product and graph distance."""
    import networkx as nx

    _, g1 = invariant_basis(m, 1)
    gi = g1.inv()
    vs = [sp.Matrix([c]) for c in charges]
    gr = nx.Graph()
    gr.add_nodes_from(range(len(vs)))
    ips = {}
    for i, j in itertools.combinations(range(len(vs)), 2):
        ips[i, j] = (vs[i] * gi * vs[j].T)[0]
        if ips[i, j] == sp.Rational(1, 6):
            gr.add_edge(i, j)
    ham = nx.Graph()
    for x, y in itertools.combinations(itertools.product(range(3), repeat=3), 2):
        if sum(a != b for a, b in zip(x, y, strict=True)) == 1:
            ham.add_edge(x, y)
    if not nx.is_isomorphic(gr, ham):
        return False
    dist = dict(nx.all_pairs_shortest_path_length(gr))
    return all(v == sp.Rational(1, 3) - sp.Rational(dist[i][j], 6) for (i, j), v in ips.items())


def _cubic(vecs, coefs) -> dict:
    t: dict = {}
    for v, c in zip(vecs, coefs, strict=True):
        for i, j, k in itertools.combinations_with_replacement(range(len(v)), 3):
            t[i, j, k] = t.get((i, j, k), 0) + c * v[i] * v[j] * v[k]
    return t


def g3_charged_fixed_momenta(m: GluedModel) -> list[sp.Matrix]:
    """The charged massless g-fixed momenta of the g^3 sector (norm 1, N_L = 0), as I-dual
    coordinates p.b_i (so they can be compared with g_sector_charges)."""
    b1, _ = invariant_basis(m, 1)
    fb = fixed_momentum_lattice(m, 3)
    fg = fb * m.form * fb.T
    return [(c * fb) * m.form * b1.T for c, nn in shifted_vectors(fg, sp.zeros(1, 6), 1) if nn == 1]


def required_g3_chirality(m: GluedModel, a, d1: int) -> list[dict]:
    """Net chiralities c_v (one per pair ±v of charged g-fixed g^3 momenta) that cancel the U(1)^6
    cubic and mixed-gravitational anomalies of the g sector (d1 fixed points, charges I* + h). The
    g^2 sector and the non-fixed g^3 orbits are vector-like, and the untwisted sector is neutral, so
    these are the only other contributions. Returns sympy's solution list as {v: c_v}."""
    s = [sp.Matrix([c]) for c in g_sector_charges(m, a)]
    reps, seen = [], set()
    for v in g3_charged_fixed_momenta(m):
        if tuple(-v) not in seen:
            seen.add(tuple(v))
            reps.append(v)
    cs = sp.symbols(f"c0:{len(reps)}")
    ag = _cubic(s, [d1] * len(s))
    av = _cubic(reps, cs)
    lin = sum((d1 * v for v in s), sp.zeros(1, 6)) + sum(
        (c * v for c, v in zip(cs, reps, strict=True)), sp.zeros(1, 6))
    eqs = [ag[key] + av[key] for key in ag] + list(lin)
    sols = sp.solve(eqs, cs, dict=True)
    return [{tuple(v): sol.get(c, c) for c, v in zip(cs, reps, strict=True)} for sol in sols]


def required_g3_charges(m: GluedModel, a, d1: int) -> list[sp.Matrix]:
    """The charges that must carry net +1 chirality in the g^3 sector (unique solution of
    required_g3_chirality, oriented so that every coefficient is +1)."""
    (sol,) = required_g3_chirality(m, a, d1)
    out = []
    for v, c in sol.items():
        if c not in (1, -1):
            raise ValueError(f"non-unit chirality {c}")
        out.append(c * sp.Matrix([v]))
    return out
