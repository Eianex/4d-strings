"""Front A-8: the R-symmetry, the vacuum and the Yukawas of model B (front A-5/A-6).

Author: opus-5.5-high (2026-12-17). Note: notes/front-a-8.md (R1160-...). Issue #605.

Model B: N(A5^4 D4), diagonal spacetime plane, shift V = (SM element (1,2,5)/6 in block 1,
0, 0, 0; d = (6, 2, 2, -2)/12), right-moving Z6-II rotation theta = Coxeter(A2) + theta_D4 on the
right lattice N = A2 + D4 (leech_plane.right_lattice). Hypercharge Y3 (k_Y = 3, front A-6 R1152).

1. The R-symmetry (rho_phase). The Narain lattice contains 0 + N (pure right vectors), so the
   parent theory has right-moving SU(3)_1 x SO(8)_1 currents and rho = Coxeter(A2) (with the
   rotation of the right fermions of the 1/3 plane by the same angle, so that T_F is invariant) is
   a symmetry commuting with g. It is not a power of g. Its eigenvalue on a twisted state needs the
   phase of the twisted ground state, which modular invariance alone cannot give: <g^a, rho> is
   not cyclic for 3 not dividing the order of g^a. We get it exactly from Kac's theorem: the lift
   of the Coxeter element of A2 is conjugate, by an inner automorphism of the right SU(3)_1, to the
   principal shift exp(2 pi i delta.P), delta = Weyl vector / 3 (Kac, Infinite dimensional Lie
   algebras, ch. 8). In that frame the A2 part of the g^a sector is a shifted lattice: the A2
   momentum P runs over A2 + c + a delta, with c in A2*/A2 the glue class of the left momentum
   p_L - a V, and the massless states sit at the unique vector of least norm (norm 2/9, the twisted
   vacuum energy 1/9). rho = exp(2 pi i (delta.P + q_2 / 3)), q_2 the H-momentum of the 1/3 plane
   (shifted). Every phase lands in thirds (the ninths of front A-6 were the missing delta.P), and
   the class dependence is quadratic in c, so it is not implied by gauge invariance.
   Selection rule for a superpotential term (Yukawa psi psi phi^(n-2) invariant): the boson phases
   add up to 2 s_2 / 3 mod 1, s the gaugino weight (s_2 = 1/2 here, so 1/3).

2. Couplings (allowed): gauge invariance (weights add to zero in all 28 Cartesian entries), the
   sector rule (sum of sectors = 0 mod 6) and the R rule.

3. The vacuum (flat directions) and the mass matrices: see the functions below.
"""

from __future__ import annotations

import itertools
from collections import defaultdict
from fractions import Fraction as Fr
from functools import cache
from math import floor as math_floor
from math import gcd as math_gcd

import sympy as sp

from strings4d import front_a5 as f5
from strings4d import front_a6 as f6
from strings4d.leech_plane import A2_GRAM, D4_BASIS
from strings4d.niemeier_a5d4 import A5_BASIS

PLANE = "diagonal"
DELTA = (Fr(1, 3), Fr(1, 3))                      # Weyl vector / 3 in simple-root coordinates
PHI_W = Fr(2, 3)                                  # -2 s_2 / 3 with s = (1/2, 1/2, 1/2)


def _fr(x) -> Fr:
    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


def a2_dot(x, y) -> Fr:
    return sum(x[i] * int(A2_GRAM[i, j]) * y[j] for i in range(2) for j in range(2))


# ======================================================================= glue classes

@cache
def gamma_rows():
    """Rows of the Narain lattice as (left Cartesian 28-vector, right N-coordinates 6-vector)."""
    _, _, co, _, _ = f5.gamma(PLANE)
    cart = sp.diag(*([A5_BASIS] * 4), D4_BASIS)
    left = co[:, :24] * cart
    out = []
    for i in range(co.rows):
        out.append((tuple(_fr(x) for x in left.row(i)), tuple(_fr(x) for x in co[i, 24:])))
    return tuple(out)


@cache
def n_dual_classes() -> tuple:
    """Representatives of N*/N (N = A2 + D4) in N coordinates: A2 part in simple roots, D4 part in
    D4_BASIS coordinates."""
    a2 = [(Fr(0), Fr(0)), (Fr(2, 3), Fr(1, 3)), (Fr(1, 3), Fr(2, 3))]
    binv = D4_BASIS.inv()
    d4c = [(0, 0, 0, 0), (1, 0, 0, 0), (Fr(1, 2),) * 4, (Fr(1, 2),) * 3 + (Fr(-1, 2),)]
    d4 = [tuple(_fr(x) for x in (sp.Matrix([list(v)]) * binv)) for v in d4c]
    return tuple((k, j, a + b) for k, a in enumerate(a2) for j, b in enumerate(d4))


@cache
def _gn():
    _, _, _, _, m = f5.gamma(PLANE)
    return [[int(m.gn[i, j]) for j in range(6)] for i in range(6)]


def glue_class(p_left) -> tuple[int, int]:
    """(A2 class k in {0, 1, 2}, D4 class j in {0: 0, 1: v, 2: s, 3: c}) of the right partner of a
    left Cartesian vector p in L'* : the unique class of N*/N with (p, p_R) in Gamma (Gamma is
    unimodular, so exactly one class works). Raises if none does (p not in L'*)."""
    rows = gamma_rows()
    gn = _gn()
    found = []
    for k, j, pr in n_dual_classes():
        ok = True
        for lv, rv in rows:
            x = sum(a * b for a, b in zip(p_left, lv, strict=True))
            x -= sum(pr[i] * gn[i][jj] * rv[jj] for i in range(6) for jj in range(6))
            if x.denominator != 1:
                ok = False
                break
        if ok:
            found.append((k, j))
    if len(found) != 1:
        raise ValueError(f"no unique glue class: {found}")
    return found[0]


def shift_cartesian() -> tuple[Fr, ...]:
    t, d = f6.MODEL_B
    blk = f5.sm_block_vector(t)
    return tuple(Fr(x, 12) for x in blk) + (Fr(0),) * 18 + tuple(Fr(x, 12) for x in d)


# ======================================================================= the R phase

def a2_min_vectors(a: int, k: int) -> list[tuple[Fr, Fr]]:
    """Least-norm vectors of the coset A2 + c_k + a delta (simple-root coordinates)."""
    c = n_dual_classes()[4 * k][2][:2]
    base = (c[0] + a * DELTA[0], c[1] + a * DELTA[1])
    best, out = None, []
    for m1 in range(-4, 5):
        for m2 in range(-4, 5):
            v = (base[0] + m1, base[1] + m2)
            n = a2_dot(v, v)
            if best is None or n < best:
                best, out = n, [v]
            elif n == best:
                out.append(v)
    return out


def ground_phase(a: int, k: int) -> Fr:
    """delta.P mod 1 at the least-norm A2 momentum of sector a, class k (must be unique when the
    A2 part is twisted, i.e. 3 does not divide a; for 3 | a only k = 0 is massless)."""
    vs = a2_min_vectors(a, k)
    if a % 3 and len(vs) != 1:
        raise ValueError("degenerate A2 ground state")
    if a % 3 == 0 and k != 0:
        raise ValueError("A2 untwisted with nonzero class: massive")
    return a2_dot(DELTA, vs[0]) % 1


def rho_phase(sector: int, w, r_f, s=(Fr(1, 2),) * 3) -> Fr:
    """rho eigenvalue exp(2 pi i phase) of the scalar of a chiral state (sector, Cartesian left
    weight w, fermion internal H-momenta r_f): delta.P_min + q_2 / 3 with q = r_f + s."""
    p = tuple(x - sector * v for x, v in zip(w, shift_cartesian(), strict=True))
    k, _ = glue_class(p)
    q2 = r_f[1] + s[1]
    return (ground_phase(sector % 6, k) - q2 / 3) % 1


def naive_phase(sector: int, r_f, s=(Fr(1, 2),) * 3) -> Fr:
    """The phase without the ground-state term: -q_2 / 3 (in ninths in twisted sectors)."""
    return (-(r_f[1] + s[1]) / 3) % 1


# ======================================================================= model data

Y3 = tuple(Fr(x) for x in (
    "0 0 0 -1/6 -1/6 1/3  1/6 1/6 -1/6 -1/6 1/6 -1/6  1/6 1/6 1/6 -1/6 -1/6 -1/6  "
    "0 0 0 0 0 0  -1/2 -1/2 -1/2 1/2").split())


def dot(u, v) -> Fr:
    return sum(x * y for x, y in zip(u, v, strict=True))


@cache
def model_b():
    """(states, gaugino weight, phases) of model B: states = helicity +1/2 (sector, Cartesian
    weight, r_f), one per weight of every irrep; phases = rho phase of the scalar (None for the
    gauginos)."""
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model(PLANE, a5, d)
    spec = f5.fa.spectrum(orb)
    st = f6.chiral_states(PLANE, a5, d, orb, spec)
    s = f6.gaugino_weight(orb, spec)
    ph = tuple(None if tuple(r) == tuple(s) else rho_phase(a, w, r, s) for a, w, r in st)
    return tuple(st), s, ph


def anomalous_direction(states, s) -> tuple[Fr, ...]:
    """t_A = sum of the weights of all chiral (non-gaugino) states: Tr Q_A = |t_A| > 0, so the FI
    term xi = g^2 Tr Q_A / (192 pi^2) is positive in D_A = xi + sum q_A |phi|^2."""
    t = [Fr(0)] * 28
    for _, w, r in states:
        if tuple(r) != tuple(s):
            t = [x + y for x, y in zip(t, w, strict=True)]
    return tuple(t)


def sm_label(w, y=Y3):
    t, _ = f6.MODEL_B
    a5 = f6.a5_of(t)
    blk = 0
    col, iso, _ = f5.sm_indices(a5[blk])
    return f6._sm_label(w, dot(w, y), col, iso, blk)


def neutral_singlets(states, s, y=Y3) -> list[int]:
    """Non-gaugino SM singlets with Y = 0: the fields allowed to take vevs."""
    return [i for i, (_, w, r) in enumerate(states)
            if tuple(r) != tuple(s) and sm_label(w, y) == (0, False, 0)]


def broken_roots(vev_weights, roots) -> list:
    """Roots alpha acted on by some vev (w.alpha != 0): the broken generators."""
    return [r for r in roots if any(dot(r, w) for w in vev_weights)]


# ======================================================================= couplings with the R rule

def allowed(idx, states, phases) -> bool:
    """Gauge (weights add to 0), sector (sum = 0 mod 6) and R (phases add to PHI_W) rules."""
    if any(phases[i] is None for i in idx):
        return False
    if any(sum(states[i][1][c] for i in idx) for c in range(28)):
        return False
    if sum(states[i][0] for i in idx) % 6:
        return False
    return sum(phases[i] for i in idx) % 1 == PHI_W


def by_weight(states, phases) -> dict:
    out = defaultdict(list)
    for i, (_, w, _) in enumerate(states):
        if phases[i] is not None:
            out[w].append(i)
    return out


def f_terms(vevs, states, phases, order: int, max_other: int = 1):
    """Superpotential monomials of degree 2..order made of vev'd states (with repetition) and at
    most one other state (max_other = 1) that pass the three rules: they spoil F-flatness (an
    all-vev term or one with a single other field X gives F_X or F_vev != 0). Returns a list of
    (tuple of vev indices, other index or None)."""
    bw = by_weight(states, phases)
    vevs = sorted(vevs)
    out = []

    def rec(start, chosen, tot, sec, ph):
        m = len(chosen)
        if m >= 1:
            need = tuple(-x for x in tot)
            if m + 1 <= order:
                for j in bw.get(need, ()):
                    if (sec + states[j][0]) % 6 == 0 and (ph + phases[j]) % 1 == PHI_W:
                        out.append((tuple(chosen), j))
        if m == order - 1:
            return
        for k in range(start, len(vevs)):
            i = vevs[k]
            w = states[i][1]
            rec(k, chosen + [i], tuple(a + b for a, b in zip(tot, w, strict=True)),
                sec + states[i][0], ph + phases[i])

    rec(0, [], (Fr(0),) * 28, 0, Fr(0))
    return out


# ======================================================================= effective couplings

def vev_monomials(vevs, states, phases, max_deg: int) -> dict:
    """All multisets of vev'd states of size 0..max_deg, grouped by total weight:
    {weight: [(size, sector sum mod 6, phase sum mod 1, multiset)]}."""
    vevs = sorted(vevs)
    out = defaultdict(list)

    def rec(start, chosen, tot, sec, ph):
        out[tot].append((len(chosen), sec % 6, ph % 1, tuple(chosen)))
        if len(chosen) == max_deg:
            return
        for k in range(start, len(vevs)):
            i = vevs[k]
            rec(k, chosen + [i], tuple(a + b for a, b in zip(tot, states[i][1], strict=True)),
                sec + states[i][0], ph + phases[i])

    rec(0, [], (Fr(0),) * 28, 0, Fr(0))
    return out


def lowest_order(fixed, mono: dict, states, phases):
    """Least number of vevs n such that fixed x (n vevs) passes the three rules; None if no
    such term within the table. fixed: tuple of state indices."""
    if any(phases[i] is None for i in fixed):
        return None
    tot = tuple(-sum(states[i][1][c] for i in fixed) for c in range(28))
    sec = sum(states[i][0] for i in fixed)
    ph = sum(phases[i] for i in fixed)
    best = None
    for n, s6, p, _ in mono.get(tot, ()):
        if (sec + s6) % 6 == 0 and (ph + p) % 1 == PHI_W and (best is None or n < best):
            best = n
    return best


def sm_component(w) -> tuple:
    """The SU(3)_c x SU(2)_L weight of a state: (colour entries minus their mean, isospin
    difference). Conjugate components have opposite values."""
    t, _ = f6.MODEL_B
    col, iso, _ = f5.sm_indices(f6.a5_of(t)[0])
    c = [w[i] for i in col]
    mean = sum(c) / 3
    return tuple(x - mean for x in c), w[iso[0]] - w[iso[1]]


def neg_component(k) -> tuple:
    return tuple(-x for x in k[0]), -k[1]


def states_with(states, phases, label, comp=None) -> list[int]:
    """Non-gaugino states with SM label (colour tag, doublet?, y); optionally with a given
    SU(3)_c x SU(2)_L component (sm_component)."""
    return [i for i, (_, w, _) in enumerate(states) if phases[i] is not None
            and sm_label(w) == label and (comp is None or sm_component(w) == comp)]


def structural_rank(entries: dict, rows, cols) -> int:
    """Generic rank of a matrix with the given nonzero pattern = maximum bipartite matching."""
    import networkx as nx
    g = nx.Graph()
    g.add_nodes_from(("r", r) for r in rows)
    g.add_nodes_from(("c", c) for c in cols)
    g.add_edges_from((("r", r), ("c", c)) for (r, c) in entries)
    m = nx.bipartite.maximum_matching(g, top_nodes=[("r", r) for r in rows])
    return len(m) // 2





# ======================================================================= all orders

def _kernel_vector(vevs, states):
    """(matrix of vev weights as columns, primitive kernel vector or None). Raises ValueError if
    the kernel has dimension > 1 or a non-negative relation exists (a monomial of vevs alone is
    then gauge invariant and the segment method below does not apply)."""
    m = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in states[i][1]]
                   for i in vevs]).T
    ker = m.nullspace()
    if len(ker) > 1:
        raise ValueError("kernel of dimension > 1")
    if not ker:
        return m, None
    v = ker[0] * sp.ilcm(*[sp.Rational(x).q for x in ker[0]])
    g = sp.igcd(*[int(x) for x in v])
    k = [int(x) // g for x in v]
    if all(x >= 0 for x in k) or all(x <= 0 for x in k):
        raise ValueError("non-negative relation: a vev monomial is gauge invariant")
    return m, k


def completions(target, m, k):
    """All integer m >= 0 with sum_i m_i w_i = target (w_i the columns of m, k the kernel vector
    from _kernel_vector): the integer points of a bounded segment m0 + t k."""
    b = sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in target])
    try:
        sol, params = m.gauss_jordan_solve(b)
    except ValueError:
        return []
    m0 = [_fr(x) for x in sol.subs({p: 0 for p in params})]
    if k is None:
        cands = [m0]
    else:
        if any(y == 0 and x < 0 for x, y in zip(m0, k, strict=True)):
            return []
        lo = max(-x / y for x, y in zip(m0, k, strict=True) if y > 0)
        hi = min(-x / y for x, y in zip(m0, k, strict=True) if y < 0)
        cands = []
        if lo <= hi:
            den = 1
            for x in m0:
                den = den * x.denominator // math_gcd(den, x.denominator)
            t = Fr(math_floor(lo * den), den)
            while t <= hi:
                if t >= lo:
                    cands.append([x + t * y for x, y in zip(m0, k, strict=True)])
                t += Fr(1, den)
    return [tuple(int(x) for x in c) for c in cands
            if all(x >= 0 and x.denominator == 1 for x in c)]


def terms_all_orders(fixed, vevs, states, phases, kern=None, r_rule=True):
    """All superpotential terms (fixed fields) x (vevs)^m passing the gauge, sector and R rules,
    to all orders (exact when _kernel_vector applies). Returns a sorted list of (order, m)."""
    if any(phases[i] is None for i in fixed):
        return []
    m, k = kern if kern is not None else _kernel_vector(vevs, states)
    tgt = tuple(-sum(states[i][1][c] for i in fixed) for c in range(28))
    sec0 = sum(states[i][0] for i in fixed)
    ph0 = sum(phases[i] for i in fixed)
    out = []
    for mi in completions(tgt, m, k):
        sec = sec0 + sum(x * states[i][0] for x, i in zip(mi, vevs, strict=True))
        ph = ph0 + sum(x * phases[i] for x, i in zip(mi, vevs, strict=True))
        if sec % 6 == 0 and (ph % 1 == PHI_W or not r_rule):
            out.append((len(fixed) + sum(mi), mi))
    return sorted(out)


def dangerous_all_orders(vevs, states, phases, r_rule=True):
    """Exact all-orders F-flatness test: every term (vevs)^m X, X any chiral state (vev'd or
    not), passing the three rules spoils F-flatness (F_X or F_vev != 0). Returns
    [(X, m, order)]; empty means F-flat to all orders (stringent, weight by weight)."""
    kern = _kernel_vector(vevs, states)
    out = []
    for j in range(len(states)):
        for o, mi in terms_all_orders((j,), vevs, states, phases, kern, r_rule):
            out.append((j, mi, o))
    return out

def unbroken_roots(vevs, states) -> dict:
    """{factor label: surviving roots} of the non-SM factors after the vevs."""
    t, d = f6.MODEL_B
    facs = f6.gauge_factors(PLANE, f6.a5_of(t), d)
    return {lab: [r for r in rs if all(dot(r, states[i][1]) == 0 for i in vevs)]
            for lab, rs in facs.items() if lab not in ("c", "L")}


def fractional_states(vevs, states, phases, y=Y3) -> tuple[int, int]:
    """(colourless non-gaugino states with fractional electric charge Q = T3 + Y, those of them
    that are singlets of every non-abelian factor left unbroken by the vevs: the ones no hidden
    force can confine)."""
    unb = [r for rs in unbroken_roots(vevs, states).values() for r in rs]
    tot = free = 0
    for i, (_, w, _) in enumerate(states):
        if phases[i] is None:
            continue
        tag, _, yy = sm_label(w, y)
        if tag != 0:
            continue
        q = yy + sm_component(w)[1] / 2
        if q.denominator == 1:
            continue
        tot += 1
        if not any(dot(r, w) for r in unb):
            free += 1
    return tot, free


# ======================================================================= D-flatness

def d_flat_point(vevs, states, t_a):
    """Exact D-flat point with the FI term: rational n_i > 0 (|phi_i|^2 in units of xi / |t_A|^2
    up to the common scale) and lambda > 0 with sum_i n_i w_i = -lambda t_A, so every D-term of a
    non-anomalous direction vanishes and D_A = xi + sum q_A |phi|^2 can vanish. Found by a linear
    program (all n_i >= 1, lambda >= 1), then made exact: the float solution is projected on the
    exact null space and rounded. Returns (n, lambda) as Fractions, or None."""
    import numpy as np
    from scipy.optimize import linprog
    cols = [states[i][1] for i in vevs] + [tuple(t_a)]
    a = np.array([[float(x) for x in c] for c in cols]).T
    k = len(cols)
    res = linprog(np.ones(k), A_eq=a, b_eq=np.zeros(28), bounds=[(1, None)] * k, method="highs")
    if res.status != 0:
        return None
    m = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in c] for c in cols]).T
    ns = m.nullspace()
    b = np.array([[float(x) for x in v] for v in ns]).T
    coef, *_ = np.linalg.lstsq(b, res.x, rcond=None)
    x = sum((sp.Rational(Fr(c).limit_denominator(1000).numerator,
                         Fr(c).limit_denominator(1000).denominator) * v
             for c, v in zip(coef, ns, strict=True)), sp.zeros(k, 1))
    xs = [_fr(v) for v in x]
    if any(v <= 0 for v in xs) or m * x != sp.zeros(28, 1):
        return None
    return xs[:-1], xs[-1]


def d4_centralizer_rotations() -> list[tuple]:
    """Automorphisms of D4 commuting with theta_D4 (x1 -> x2 -> x3 -> -x1, x4 -> -x4), acting
    trivially on D4*/D4 (so they extend to the Narain lattice with the identity on the left) and
    preserving the orientation of the -1 eigenplane (so they are rotations of both complex planes
    and can be lifted to the fermions): returned as sorted eigen-angles. Brute force over the
    images of the simple roots (Aut(D4) has order 1152); one entry per element."""
    import numpy as np
    b = np.array(D4_BASIS.tolist(), dtype=float)
    roots = [np.array(v, dtype=float) for i, j in itertools.combinations(range(4), 2)
             for v in ([s1 if k == i else s2 if k == j else 0 for k in range(4)]
                       for s1 in (1, -1) for s2 in (1, -1))]
    g = b @ b.T
    th = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]], dtype=float)
    ev, vec = np.linalg.eig(th.T)
    p3 = np.real(vec[:, np.isclose(ev, -1)])
    q3, _ = np.linalg.qr(p3)
    glue = [np.array(v) for v in ((1, 0, 0, 0), (.5, .5, .5, .5), (.5, .5, .5, -.5))]

    def in_d4(x):
        return np.allclose(x, np.round(x)) and round(x.sum()) % 2 == 0

    out = []
    for img in itertools.product(range(24), repeat=4):
        r = np.array([roots[k] for k in img])
        if not np.allclose(r @ r.T, g):
            continue
        m = np.linalg.solve(b, r)                     # row vectors: v -> v m
        if not np.allclose(m @ th, th @ m):
            continue
        if not all(in_d4(v @ m - v) for v in glue):
            continue
        if np.linalg.det(q3.T @ m.T @ q3) < 0:
            continue
        ang = np.angle(np.linalg.eigvals(m.T)) / (2 * np.pi)
        out.append(tuple(sorted(Fr(float(x)).limit_denominator(12) % 1 for x in ang)))
    return sorted(out)


# ======================================================================= Yukawa patterns

LAB = {"Q": (-1, True, Fr(-1, 6)), "Qbar": (1, True, Fr(1, 6)),
       "u": (1, False, Fr(2, 3)), "d": (1, False, Fr(-1, 3)),
       "L": (0, True, Fr(1, 2)), "e": (0, False, Fr(-1)),
       "Hu": (0, True, Fr(-1, 2)), "Hd": (0, True, Fr(1, 2))}
"""SM labels in the orientation of the listed helicity +1/2 states (the conjugate SM):
Q = (3bar, 2, -1/6), u = (3, 1, 2/3) = (u^c)*, ..., L and H_d share (1, 2, 1/2)."""


def yukawa_pattern(kinds, vevs, states, phases, kern=None):
    """Lowest order of the term kinds[0] kinds[1] kinds[2] x (vevs)^m for one SU(3) x SU(2)
    component of the first field: {(i, j, h): order} over states (i, j, h) of the three kinds
    (h of a doublet kind contracted with the first field's isospin). Exact to all orders."""
    kern = kern if kern is not None else _kernel_vector(vevs, states)
    a = states_with(states, phases, LAB[kinds[0]])
    k0 = sm_component(states[a[0]][1])
    a = [i for i in a if sm_component(states[i][1]) == k0]
    b = states_with(states, phases, LAB[kinds[1]])
    c = states_with(states, phases, LAB[kinds[2]])
    out = {}
    for i in a:
        for j in b:
            for h in c:
                if h in (i, j) or j == i:
                    continue
                s = [sm_component(states[x][1]) for x in (i, j, h)]
                if any(sum(t[0][q] for t in s) for q in range(3)) or sum(t[1] for t in s):
                    continue
                t = terms_all_orders((i, j, h), vevs, states, phases, kern)
                if t:
                    out[(i, j, h)] = t[0][0]
    return out


# ======================================================================= two vacua

def _w(s: str) -> tuple[Fr, ...]:
    return tuple(Fr(x) for x in s.split())


T20 = _w("1/6 1/6 1/6 -1/6 -1/6 -1/6 -1/2 -1/2 1/2 1/2 -1/2 1/2 0 0 0 0 0 0 0 0 0 0 0 0 "
         "0 -1/3 -1/3 1/3")
"""The sector-4 vev that breaks the hidden SU(6) to SU(3) x SU(3): the SU(3) x SU(3)-singlet
component of a 20 (+1/2 on the coordinates 2, 3, 5 of block 2)."""

_COMMON = (
    "-1/3 -1/3 -1/3 0 0 1 0 0 0 0 0 0 1/6 1/6 1/6 -1/6 -1/6 -1/6 1/6 1/6 1/6 -1/6 -1/6 -1/6 "
    "0 1/3 1/3 -1/3",
    "-1/3 -1/3 -1/3 1/3 1/3 1/3 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 -1/3 -1/3 1/3",
    "1/6 1/6 1/6 -1/6 -1/6 -1/6 0 0 0 0 0 0 0 0 0 0 0 0 -1/2 -1/2 -1/2 1/2 1/2 1/2 "
    "-1/2 1/6 1/6 -1/6",
)
VACUUM_A = tuple(_w(s) for s in _COMMON + (
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 -5/6 1/6 1/6 1/6 0 0 0 0 0 0 -1/6 -1/6 5/6 -1/6 -1/6 "
    "-1/6 0 0 0 0",
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 1/6 -5/6 1/6 1/6 0 0 0 0 0 0 -1/6 5/6 -1/6 -1/6 -1/6 "
    "-1/6 0 0 0 0",
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 1/6 1/6 1/6 -5/6 0 0 0 0 0 0 5/6 -1/6 -1/6 -1/6 -1/6 "
    "-1/6 0 0 0 0",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 -1/6 1/3 1/3 1/3 -2/3 1/3 1/3 -1/6 -1/6 "
    "0 1/3 1/3 2/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 -1/6 1/3 1/3 -2/3 1/3 -1/6 1/3 -1/6 "
    "0 -2/3 1/3 -1/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 -1/6 1/3 1/3 1/3 -2/3 -1/6 1/3 -1/6 "
    "0 1/3 -2/3 -1/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 1/3 -1/6 1/3 1/3 -2/3 -1/6 -1/6 1/3 "
    "0 -2/3 1/3 -1/3",
    "1/6 1/6 1/6 0 0 -1/2 0 0 0 0 0 0 1/6 1/6 1/6 -2/3 -1/6 1/3 1/6 1/6 1/6 1/3 -1/6 -2/3 "
    "1/2 -1/6 -1/6 1/6",
    "1/6 1/6 1/6 0 0 -1/2 0 0 0 0 0 0 1/6 1/6 1/6 0 0 -1/2 -5/6 1/6 1/6 0 0 1/2 "
    "1/2 -1/6 -1/6 1/6",
)) + (T20,)
"""Vacuum A: 13 vevs (rank 12: two extra unbroken U(1)s)."""

VACUUM_B = tuple(_w(s) for s in _COMMON + (
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 -5/6 1/6 1/6 1/6 0 0 0 0 0 0 5/6 -1/6 -1/6 -1/6 -1/6 "
    "-1/6 0 0 0 0",
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 1/6 -5/6 1/6 1/6 0 0 0 0 0 0 -1/6 -1/6 5/6 -1/6 -1/6 "
    "-1/6 0 0 0 0",
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 1/6 1/6 1/6 -5/6 0 0 0 0 0 0 -1/6 5/6 -1/6 -1/6 -1/6 "
    "-1/6 0 0 0 0",
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 1/6 1/6 1/6 -5/6 0 0 0 0 0 0 5/6 -1/6 -1/6 -1/6 -1/6 "
    "-1/6 0 0 0 0",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 -1/6 1/3 1/3 -2/3 1/3 1/3 1/3 -1/6 -1/6 "
    "0 1/3 1/3 2/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 -1/6 1/3 -2/3 1/3 1/3 -1/6 1/3 -1/6 "
    "0 1/3 -2/3 -1/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 1/3 -1/6 -2/3 1/3 1/3 -1/6 -1/6 1/3 "
    "0 -2/3 1/3 -1/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 1/3 -1/6 1/3 1/3 -2/3 -1/6 -1/6 1/3 "
    "0 1/3 1/3 2/3",
    "1/6 1/6 1/6 0 0 -1/2 0 0 0 0 0 0 1/6 1/6 1/6 -1/2 0 0 1/6 1/6 -5/6 1/2 0 0 "
    "1/2 -1/6 -1/6 1/6",
    "1/6 1/6 1/6 0 0 -1/2 0 0 0 0 0 0 1/6 1/6 1/6 -1/6 1/3 -2/3 1/6 1/6 1/6 -1/6 -2/3 1/3 "
    "1/2 -1/6 -1/6 1/6",
    "1/6 1/6 1/6 0 0 -1/2 0 0 0 0 0 0 1/6 1/6 1/6 0 -1/2 0 1/6 -5/6 1/6 0 1/2 0 "
    "1/2 -1/6 -1/6 1/6",
)) + (T20,)
"""Vacuum B: 15 vevs (rank 14: no extra unbroken U(1))."""

VACUUM_C = tuple(_w(s) for s in (
    "-1/3 -1/3 -1/3 0 0 1 0 0 0 0 0 0 1/6 1/6 1/6 -1/6 -1/6 -1/6 1/6 1/6 1/6 -1/6 -1/6 -1/6 "
    "0 1/3 1/3 -1/3",
    "1/6 1/6 1/6 -1/6 -1/6 -1/6 0 0 0 0 0 0 0 0 0 0 0 0 -1/2 -1/2 -1/2 1/2 1/2 1/2 "
    "-1/2 1/6 1/6 -1/6",
    "1/6 1/6 1/6 0 0 -1/2 0 0 0 0 0 0 -1/3 -1/3 -1/3 1/3 1/3 1/3 -1/3 -1/3 -1/3 1/3 1/3 1/3 "
    "-1/2 -1/6 -1/6 1/6",
) + tuple(
    "-1/6 -1/6 -1/6 1/3 1/3 -1/6 1/6 1/6 " + b2 + " 0 0 0 0 0 0 -1/6 -1/6 5/6 -1/6 -1/6 -1/6 "
    "0 0 0 0" for b2 in ("-5/6 1/6 1/6 1/6", "1/6 -5/6 1/6 1/6", "1/6 1/6 1/6 -5/6")
) + (
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 -1/6 1/3 1/3 1/3 -2/3 1/3 1/3 -1/6 -1/6 "
    "0 1/3 1/3 2/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 -1/6 1/3 -2/3 1/3 1/3 -1/6 1/3 -1/6 "
    "0 1/3 -2/3 -1/3",
    "0 0 0 -1/6 -1/6 1/3 0 0 0 0 0 0 -1/6 -1/6 -1/6 1/3 1/3 -1/6 1/3 -2/3 1/3 -1/6 -1/6 1/3 "
    "0 -2/3 1/3 -1/3",
) + tuple(
    "1/6 1/6 1/6 0 0 -1/2 0 0 0 0 0 0 1/6 1/6 1/6 " + x + " 1/2 -1/6 -1/6 1/6" for x in (
        "-1/2 0 0 1/6 -5/6 1/6 1/2 0 0", "-1/2 0 0 1/6 1/6 -5/6 1/2 0 0",
        "0 -1/2 0 -5/6 1/6 1/6 0 1/2 0", "0 -1/2 0 1/6 1/6 -5/6 0 1/2 0",
        "0 0 -1/2 1/6 1/6 -5/6 0 0 1/2"))
) + (T20,)
"""Vacuum C: 15 vevs (rank 14), F-flat to all orders even without the R rule (gauge and sector
rules only): robust against an error in the R-symmetry derivation."""


def vacuum_states(weights, states, phases) -> list[int]:
    """The (unique) Y-neutral SM-singlet state of each vev weight."""
    out = []
    for w in weights:
        idx = [i for i, (_, x, _) in enumerate(states) if x == w and phases[i] is not None]
        if len(idx) != 1:
            raise ValueError(f"{len(idx)} states with weight {w}")
        out.append(idx[0])
    return out
