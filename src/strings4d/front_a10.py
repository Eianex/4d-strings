"""Front A-10: light down-type Yukawas, an independent check of the R rule, and the gauge-coupling
fit with the real light content of model B (k_Y = 3).

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-10.md (R1170-R1176). Issue #605.
Builds on front_a8 (R1160-R1167): model B over N(A5^4 D4), Z6-II right rotation, R rule of R1160.

1. Exact all-orders couplings, fast. A superpotential term (fixed fields) x (vevs)^m exists when
   sum_i m_i w_i = -w(fixed) (gauge), the sectors add to 0 mod 6 and the R phases to 2/3. For a
   vacuum whose vev weights admit no non-negative gauge-invariant monomial (pointed cone), the
   non-negative integer solutions m form a bounded polytope; `Completer` enumerates all of them
   for any kernel dimension (front_a8.completions covers dimension <= 1 only): it splits the
   columns into pivots and free ones, bounds each free coordinate by a linear programme and
   solves for the pivots exactly. So every statement "order n" or "no term at any order" is exact.

2. Light fields and Yukawa orders. For one SU(3) x SU(2) component of each Standard-Model class,
   the mass matrix pattern (entry when some all-orders term passes the three rules) gives the light
   fields: those left unmatched by some maximum matching (Dulmage-Mendelsohn), the support of the
   generic massless combinations. The Yukawa matrix between light fields has entries eps^(order - 3)
   with generic coefficients; its k-th singular value is eps^(T_k - T_(k-1) - 3), T_k the least
   total order of a k x k matching (tropical singular values). "Order of the k-th family" =
   T_k - T_(k-1).

3. The R rule in sectors 0 and 3 (r_rule_check): <g^a, rho> is cyclic for a = 0, 3, so the rho
   eigenvalues of the physical untwisted and g^3-twisted states follow from three cyclic orbifolds
   of the engine (front_a3), by u1 = g rho, u2 = g rho^2 and h = g^3 rho (each has u^3 = g^3):
   Tr_{g^a}(g^b rho) for all b. rho acts as the Coxeter rotation of the right A2 lattice with the
   fermions of the 1/3 plane rotated by -2/3 (= 1/3 on bosons; rho^3 = 1 on spinors too).
   Discrete torsion of Z6 x Z3 only changes the rho phase of the g^a sector by omega^(m a),
   trivial for a = 3. Prediction of R1160: phase = sigma (delta.P - q_2 / 3), delta.P = 0 here,
   sigma = +-1 the global orientation (rho or rho^-1: the same selection rule).

4. Running (ky_window): core_sixtyfour's one-loop fit with every light extra multiplet at a mass in
   [m_min, m_max] (front A-6 let masses float up to M_string; R-protected massless states cannot).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a8 as f8

PHI_W = f8.PHI_W


# ======================================================================= exact completions

class PointedConeError(ValueError):
    """A non-negative monomial of vevs is gauge invariant: the completion set is unbounded."""


class Completer:
    """All non-negative integer m with sum_i m_i w_i = target, w_i the vev weights (columns).

    Exact for any kernel dimension, provided the cone {m >= 0, M m = 0} is {0} (checked by a
    linear programme at construction)."""

    def __init__(self, vevs, states):
        from scipy.optimize import linprog
        self.vevs = list(vevs)
        self.states = states
        cols = [states[i][1] for i in self.vevs]
        den = 1
        for c in cols:
            for x in c:
                den = den * x.denominator // math.gcd(den, x.denominator)
        self.den = den
        self.M = sp.Matrix([[int(x * den) for x in c] for c in cols]).T       # 28 x n integer
        n = self.M.cols
        _, piv = self.M.rref()
        self.piv = list(piv)
        self.free = [j for j in range(n) if j not in piv]
        _, rows = self.M.T.rref()
        self.rows = list(rows)
        a = self.M.extract(self.rows, self.piv)
        self.det = int(a.det())
        self.adj = [[int(x) for x in row] for row in a.adjugate().tolist()]
        mf = self.M.extract(self.rows, self.free)
        self.mf = [[int(x) for x in row] for row in mf.tolist()]
        self.Mi = [[int(x) for x in row] for row in self.M.tolist()]
        self.n = n
        # pointed cone: max sum m s.t. M m = 0, 0 <= m <= 1 must be 0
        if self.free:
            mnp = np.array(self.Mi, dtype=float)
            r = linprog(-np.ones(n), A_eq=mnp, b_eq=np.zeros(28), bounds=[(0, 1)] * n,
                        method="highs")
            if r.status == 0 and -r.fun > 1e-9:
                raise PointedConeError("a non-negative vev monomial is gauge invariant")
        self._cache: dict = {}

    def kernel_dim(self) -> int:
        return len(self.free)

    def __call__(self, target) -> list[tuple[int, ...]]:
        key = tuple(target)
        if key in self._cache:
            return self._cache[key]
        out = self._solve(key)
        self._cache[key] = out
        return out

    def _solve(self, target) -> list[tuple[int, ...]]:
        b = []
        for x in target:
            y = x * self.den
            if y.denominator != 1:
                return []
            b.append(int(y))
        if not self.free:
            return self._pivots(b, ())
        from scipy.optimize import linprog
        mnp = np.array(self.Mi, dtype=float)
        bnp = np.array(b, dtype=float)
        ub = []
        for j in self.free:
            c = np.zeros(self.n)
            c[j] = -1.0
            r = linprog(c, A_eq=mnp, b_eq=bnp, bounds=[(0, None)] * self.n, method="highs")
            if r.status != 0:
                return []
            ub.append(int(math.floor(-r.fun + 1e-7)))
        out = []
        for xf in itertools.product(*[range(u + 1) for u in ub]):
            out += self._pivots(b, xf)
        return out

    def _pivots(self, b, xf) -> list[tuple[int, ...]]:
        rhs = [b[r] - sum(self.mf[i][k] * xf[k] for k in range(len(xf)))
               for i, r in enumerate(self.rows)]
        xp = []
        for row in self.adj:
            num = sum(row[i] * rhs[i] for i in range(len(rhs)))
            if num % self.det:
                return []
            v = num // self.det
            if v < 0:
                return []
            xp.append(v)
        x = [0] * self.n
        for k, j in enumerate(self.piv):
            x[j] = xp[k]
        for k, j in enumerate(self.free):
            x[j] = xf[k]
        for r in range(28):
            if sum(self.Mi[r][j] * x[j] for j in range(self.n)) != b[r]:
                return []
        return [tuple(x)]


def terms(fixed, comp: Completer, states, phases, r_rule: bool = True) -> list[tuple[int, tuple]]:
    """All terms (fixed fields) x (vevs)^m passing gauge, sector and R rules, all orders:
    sorted [(order, m)]."""
    if any(phases[i] is None for i in fixed):
        return []
    tgt = tuple(-sum(states[i][1][c] for i in fixed) for c in range(28))
    sec0 = sum(states[i][0] for i in fixed)
    ph0 = sum(phases[i] for i in fixed)
    out = []
    for mi in comp(tgt):
        sec = sec0 + sum(x * states[i][0] for x, i in zip(mi, comp.vevs, strict=True))
        ph = ph0 + sum(x * phases[i] for x, i in zip(mi, comp.vevs, strict=True))
        if sec % 6 == 0 and (not r_rule or ph % 1 == PHI_W):
            out.append((len(fixed) + sum(mi), mi))
    return sorted(out)


def lowest(fixed, comp, states, phases, r_rule=True):
    t = terms(fixed, comp, states, phases, r_rule)
    return t[0][0] if t else None


def f_flat(comp: Completer, states, phases, r_rule: bool = True) -> list:
    """Dangerous terms (vevs)^m X for every chiral state X (all orders): empty = F-flat."""
    out = []
    for j in range(len(states)):
        for o, mi in terms((j,), comp, states, phases, r_rule):
            out.append((j, mi, o))
    return out


# ======================================================================= D-flat directions

def d_flat_directions(states, s, n_obj: int = 600, seed: int = 1, must=(), pool=None) -> list:
    """Vertex D-flat directions with the FI term (sum n_i w_i = -lambda t_A, n >= 0, lambda >= 1)
    among the Y-neutral SM singlets, all containing the fields `must` (n >= 1), found as optima
    of random linear objectives (fixed seed). Returns sorted distinct supports (tuples of state
    indices). Exactness is checked separately (front_a8.d_flat_point)."""
    from scipy.optimize import linprog
    ta = f8.anomalous_direction(states, s)
    pool = list(pool) if pool is not None else f8.neutral_singlets(states, s)
    for i in must:
        if i not in pool:
            pool.append(i)
    a = np.array([[float(x) for x in states[i][1]] for i in pool] + [[float(x) for x in ta]]).T
    k = len(pool)
    bounds = [((1, None) if pool[j] in must else (0, None)) for j in range(k)] + [(1, None)]
    rng = np.random.default_rng(seed)
    found = set()
    for _ in range(n_obj):
        c = np.r_[rng.random(k) + 0.05, 0.0]
        r = linprog(c, A_eq=a, b_eq=np.zeros(28), bounds=bounds, method="highs")
        if r.status != 0:
            continue
        sup = tuple(sorted(pool[j] for j in range(k) if r.x[j] > 1e-7))
        found.add(sup)
    return sorted(found)


def root_conflicts(pool, states, roots) -> list[tuple[int, int]]:
    """Pairs of pool states that are components of one multiplet (same sector and r_f, weights of
    multiplicity one differing by a root): vevs on both leave an off-diagonal D-term
    phi*_(w+alpha) phi_w != 0 that nothing else can cancel."""
    rs = {tuple(r) for r in roots} | {tuple(-x for x in r) for r in roots}
    mult = Counter((a, w, tuple(r)) for a, w, r in states)
    out = []
    for i, j in itertools.combinations(pool, 2):
        (a, w, r), (b, x, q) = states[i], states[j]
        if a != b or tuple(r) != tuple(q):
            continue
        if mult[(a, w, tuple(r))] > 1 or mult[(b, x, tuple(q))] > 1:
            continue
        if tuple(p - y for p, y in zip(w, x, strict=True)) in rs:
            out.append((i, j))
    return out


def d_flat_directions_milp(states, s, n_obj: int = 300, seed: int = 1, must=(), pool=None,
                           roots=None, forbid=()) -> list:
    """As d_flat_directions, with off-diagonal D-flatness built in: binary z_i >= n_i / B and
    z_i + z_j <= 1 for every root_conflicts pair (mixed-integer programme, scipy milp). `forbid`
    excludes further fields."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    ta = f8.anomalous_direction(states, s)
    pool = list(pool) if pool is not None else f8.neutral_singlets(states, s)
    pool = [i for i in pool if i not in forbid]
    for i in must:
        if i not in pool:
            pool.append(i)
    roots = roots if roots is not None else all_roots()
    conf = root_conflicts(pool, states, roots)
    k = len(pool)
    pos = {i: j for j, i in enumerate(pool)}
    big = 1.0e3
    nvar = 2 * k + 1                      # n_0..n_k-1, lambda, z_0..z_k-1
    a = np.zeros((28, nvar))
    for j, i in enumerate(pool):
        a[:, j] = [float(x) for x in states[i][1]]
    a[:, k] = [float(x) for x in ta]
    cons = [LinearConstraint(a, 0, 0)]
    link = np.zeros((k, nvar))
    for j in range(k):
        link[j, j] = 1.0
        link[j, k + 1 + j] = -big
    cons.append(LinearConstraint(link, -np.inf, 0))
    if conf:
        cm = np.zeros((len(conf), nvar))
        for r, (i, j) in enumerate(conf):
            cm[r, k + 1 + pos[i]] = 1.0
            cm[r, k + 1 + pos[j]] = 1.0
        cons.append(LinearConstraint(cm, -np.inf, 1))
    lb = np.zeros(nvar)
    ub = np.full(nvar, np.inf)
    for i in must:
        lb[pos[i]] = 1.0
    lb[k] = 1.0
    ub[k + 1:] = 1.0
    integ = np.r_[np.zeros(k + 1), np.ones(k)]
    rng = np.random.default_rng(seed)
    found = set()
    for _ in range(n_obj):
        c = np.r_[rng.random(k) + 0.05, 0.0, np.zeros(k)]
        r = milp(c, constraints=cons, integrality=integ, bounds=Bounds(lb, ub),
                 options={"time_limit": 20})
        if r.x is None:
            continue
        found.add(tuple(sorted(pool[j] for j in range(k) if r.x[j] > 1e-7)))
    return sorted(found)


def off_diagonal_safe(vevs, states, roots) -> bool:
    """No two vev weights differ by a root: every off-diagonal D-term vanishes whatever multiplets
    the components belong to (sufficient condition)."""
    ws = [states[i][1] for i in vevs]
    rs = {tuple(r) for r in roots} | {tuple(-x for x in r) for r in roots}
    for u, v in itertools.combinations(ws, 2):
        if tuple(a - b for a, b in zip(u, v, strict=True)) in rs:
            return False
    return True


def offdiag_colourable(vevs, states, roots) -> bool:
    """Off-diagonal D-flatness with copies: states with the same (sector, r_f) linked by roots form
    k identical copies of a multiplet, k the multiplicity of their weights. The off-diagonal
    D-terms vanish if the vev weights of each linked class can be shared among its k copies so that
    no copy holds two weights differing by a root (graph colouring with k colours; exact search).
    A sufficient condition; with k = 1 it reduces to off_diagonal_safe on the class."""
    rs = {tuple(r) for r in roots} | {tuple(-x for x in r) for r in roots}
    vw = [states[i] for i in vevs]
    groups = defaultdict(list)
    for a, w, r in vw:
        groups[(a, tuple(r))].append(w)
    for (a, r), ws in groups.items():
        ws = sorted(set(ws))
        edges = [(x, y) for x, y in itertools.combinations(range(len(ws)), 2)
                 if tuple(p - q for p, q in zip(ws[x], ws[y], strict=True)) in rs]
        if not edges:
            continue
        k = min(sum(1 for b, w2, q in states if b == a and tuple(q) == r and w2 == w)
                for w in ws)
        if not any(all(col[x] != col[y] for x, y in edges)
                   for col in itertools.product(range(k), repeat=len(ws))):
            return False
    return True


def all_roots():
    """Every root (Cartesian) of the unbroken 4D gauge group of model B (SM and hidden)."""
    from strings4d import front_a6 as f6
    t, d = f6.MODEL_B
    facs = f6.gauge_factors(f8.PLANE, f6.a5_of(t), d)
    return [tuple(Fr(x) for x in r) for rs in facs.values() for r in rs]


# ======================================================================= light fields

CONJ = {"Q": "Qbar", "u": "ubar", "d": "dbar", "e": "ebar", "D": "Dbar"}
LABELS = {"Q": f8.LAB["Q"], "Qbar": f8.LAB["Qbar"], "u": f8.LAB["u"],
          "ubar": (-1, False, Fr(-2, 3)), "d": f8.LAB["d"], "dbar": (-1, False, Fr(1, 3)),
          "e": f8.LAB["e"], "ebar": (0, False, Fr(1)), "D": f8.LAB["Hd"], "Dbar": f8.LAB["Hu"]}
"""Listed (conjugate-SM) orientation: D = (1, 2, 1/2) holds L and H_d; Dbar = (1, 2, -1/2) holds
H_u (and the partners of vector-like L)."""


def comp_states(states, phases, label, comp) -> list[int]:
    return [i for i, (_, w, _) in enumerate(states) if phases[i] is not None
            and f8.sm_label(w) == label and f8.sm_component(w) == comp]


def mass_pattern(rows, cols, comp, states, phases, r_rule=True) -> dict:
    """{(i, j): lowest order} of the mass terms Phi_i Phibar_j (vevs)^m, all orders."""
    out = {}
    for i in rows:
        for j in cols:
            o = lowest((i, j), comp, states, phases, r_rule)
            if o is not None:
                out[(i, j)] = o
    return out


def max_matching(edges, rows, cols) -> dict:
    """Maximum bipartite matching {row: col} (augmenting paths; small graphs)."""
    adj = defaultdict(list)
    for (r, c) in edges:
        adj[r].append(c)
    match_c: dict = {}

    def aug(r, seen):
        for c in adj[r]:
            if c in seen:
                continue
            seen.add(c)
            if c not in match_c or aug(match_c[c], seen):
                match_c[c] = r
                return True
        return False

    for r in rows:
        aug(r, set())
    return {r: c for c, r in match_c.items()}


def light_sets(edges, rows, cols) -> tuple[list, list, int]:
    """(rows unmatched by some maximum matching, same for columns, rank): the supports of the
    generic massless combinations (Dulmage-Mendelsohn)."""
    m = max_matching(edges, rows, cols)
    mc = {c: r for r, c in m.items()}
    adj_r = defaultdict(list)
    adj_c = defaultdict(list)
    for (r, c) in edges:
        adj_r[r].append(c)
        adj_c[c].append(r)
    lr = set(r for r in rows if r not in m)
    stack = list(lr)
    while stack:                     # row -(non-matching edge)-> col -(matching edge)-> row
        r = stack.pop()
        for c in adj_r[r]:
            r2 = mc.get(c)
            if r2 is not None and r2 not in lr:
                lr.add(r2)
                stack.append(r2)
    lc = set(c for c in cols if c not in mc)
    stack = list(lc)
    while stack:
        c = stack.pop()
        for r in adj_c[c]:
            c2 = m.get(r)
            if c2 is not None and c2 not in lc:
                lc.add(c2)
                stack.append(c2)
    return sorted(lr), sorted(lc), len(m)


def tropical_orders(mat: dict, rows, cols, kmax: int = 3) -> list:
    """Orders of the k-th largest singular value (k = 1..kmax) of a matrix with entries
    eps^order (generic coefficients): T_k - T_(k-1), T_k the least sum of a k-matching; None when
    the generic rank is < k."""
    from scipy.optimize import linear_sum_assignment
    big = 10 ** 6
    out = []
    prev = 0
    for k in range(1, kmax + 1):
        best = None
        for rs in itertools.combinations(rows, k):
            cost = np.array([[mat.get((r, c), big) for c in cols] for r in rs], dtype=float)
            if cost.shape[1] < k:
                continue
            ri, ci = linear_sum_assignment(cost)
            t = cost[ri, ci].sum()
            if t < big and (best is None or t < best):
                best = t
        if best is None:
            out += [None] * (kmax - k + 1)
            break
        out.append(int(best - prev))
        prev = best
    return out


def iso_partner(i, states, phases) -> int | None:
    """The other component of the SU(2) doublet of state i (same sector and r_f, weight differing
    by the SU(2)_L root)."""
    from strings4d import front_a6 as f6
    t, _ = f6.MODEL_B
    from strings4d import front_a5 as f5
    _, iso, _ = f5.sm_indices(f6.a5_of(t)[0])
    a, w, r = states[i]
    sgn = 1 if w[iso[0]] - w[iso[1]] > 0 else -1
    w2 = list(w)
    w2[iso[0]] -= sgn
    w2[iso[1]] += sgn
    w2 = tuple(w2)
    c = [j for j, (b, x, q) in enumerate(states) if x == w2 and b == a and q == r
         and phases[j] is not None]
    return c[0] if len(c) == 1 else None


class VacuumAnalysis:
    """Light fields and Yukawa orders of one flat vacuum (all orders, generic coefficients)."""

    def __init__(self, vevs, states, phases):
        self.v = list(vevs)
        self.st, self.ph = states, phases
        self.comp = Completer(self.v, states)
        q0 = comp_states(states, phases, LABELS["Q"],
                         f8.sm_component(states[[i for i in range(len(states))
                                                 if phases[i] is not None and
                                                 f8.sm_label(states[i][1]) == LABELS["Q"]][0]][1]))
        self.kQ = f8.sm_component(states[q0[0]][1])
        col, iso = self.kQ
        self.comps = {"Q": self.kQ, "u": (tuple(-x for x in col), 0),
                      "d": (tuple(-x for x in col), 0), "D_h": ((Fr(0),) * 3, -iso),
                      "Dbar_h": ((Fr(0),) * 3, -iso), "D_l": ((Fr(0),) * 3, iso),
                      "e": ((Fr(0),) * 3, 0)}
        self._light: dict = {}

    def light(self, name: str, comp) -> tuple:
        """(light fields of class name, light conjugates, rank) for the component comp."""
        key = (name, comp)
        if key not in self._light:
            rows = comp_states(self.st, self.ph, LABELS[name], comp)
            cbar = (tuple(-x for x in comp[0]), -comp[1])
            cols = comp_states(self.st, self.ph, LABELS[CONJ[name]], cbar)
            pat = mass_pattern(rows, cols, self.comp, self.st, self.ph)
            lr, lc, rk = light_sets(pat, rows, cols)
            self._light[key] = (lr, lc, rk, len(rows), len(cols))
        return self._light[key]

    def yukawa_matrix(self, rows, cols, h) -> dict:
        mat = {}
        for i in rows:
            for j in cols:
                o = lowest((i, j, h), self.comp, self.st, self.ph)
                if o is not None:
                    mat[(i, j)] = o
        return mat

    def report(self) -> dict:
        """Per Higgs choice, the orders of the three families: {'u': {h: [o1, o2, o3]}, 'd': ...,
        'e': ...} plus the light counts."""
        c = self.comps
        q_l = self.light("Q", c["Q"])[0]
        u_l = self.light("u", c["u"])[0]
        d_l = self.light("d", c["d"])[0]
        e_l = self.light("e", c["e"])[0]
        hd = self.light("D", c["D_h"])[0]                  # light (1,2,1/2), isospin -t_Q
        hu = self.light("D", c["D_l"])[1]                  # light (1,2,-1/2), isospin -t_Q
        l_l = self.light("D", c["D_l"])[0]                 # light (1,2,1/2), isospin t_Q
        out = {"u": {}, "d": {}, "e": {}}
        for h in hu:
            out["u"][h] = tropical_orders(self.yukawa_matrix(q_l, u_l, h), q_l, u_l)
        for h in hd:
            out["d"][h] = tropical_orders(self.yukawa_matrix(q_l, d_l, h), q_l, d_l)
            p = iso_partner(h, self.st, self.ph)
            rows = [x for x in l_l if x != p]
            out["e"][h] = tropical_orders(self.yukawa_matrix(rows, e_l, h), rows, e_l)
        out["counts"] = {k: (len(v),) for k, v in
                         (("Q", q_l), ("u", u_l), ("d", d_l), ("e", e_l), ("Hd", hd), ("Hu", hu),
                          ("L", l_l))}
        return out


def u_rank_without_r(va: VacuumAnalysis) -> int:
    """Generic rank of the u-type vector-like mass matrix with the gauge and sector rules only."""
    c = va.comps["u"]
    rows = comp_states(va.st, va.ph, LABELS["u"], c)
    cols = comp_states(va.st, va.ph, LABELS["ubar"], (tuple(-x for x in c[0]), -c[1]))
    pat = mass_pattern(rows, cols, va.comp, va.st, va.ph, r_rule=False)
    return len(max_matching(pat, rows, cols))


def score(orders) -> tuple:
    """Sort key of a family order list: (number of missing families, sum of the orders)."""
    miss = sum(1 for x in orders if x is None)
    return miss, sum(x for x in orders if x is not None)


def best(rep: dict, kind: str):
    """(Higgs, orders) with the best score for one Yukawa kind."""
    if not rep[kind]:
        return None, [None, None, None]
    h = min(rep[kind], key=lambda k: score(rep[kind][k]))
    return h, rep[kind][h]


# ======================================================================= light content and running

def light_content(comp: Completer, states, phases, r_rule=True) -> Counter:
    """Light multiplets under SU(3) x SU(2) x U(1)_Y of every class (one SU(3) x SU(2) component
    per class, mass matrix vs the conjugate class at all orders): {(d3, d2, y): number of light
    multiplets}, conjugate classes listed separately (y and -y, 3 vs 3bar)."""
    cls = defaultdict(list)
    for i, (_, w, _) in enumerate(states):
        if phases[i] is None:
            continue
        lab = f8.sm_label(w)
        cls[(lab, f8.sm_component(w))].append(i)
    out = Counter()
    labels = sorted({lab for (lab, _) in cls}, key=str)
    done = set()
    for lab in labels:
        tag, dbl, y = lab
        if tag == 9 or lab in done:
            continue
        clab = (-tag, dbl, -y)
        done.add(lab)
        done.add(clab)
        k = sorted(kk for (ll, kk) in cls if ll == lab)[0]
        ck = (tuple(-x for x in k[0]), -k[1])
        rows = cls[(lab, k)]
        cols = cls.get((clab, ck), [])
        pat = mass_pattern(rows, cols, comp, states, phases, r_rule) if cols else {}
        rk = len(max_matching(pat, rows, cols)) if pat else 0
        d3 = 3 if tag else 1
        d2 = 2 if dbl else 1
        if clab == lab:                       # self-conjugate class (y = 0, colourless)
            out[(d3, d2, y, tag)] += len(rows) - rk
            continue
        out[(d3, d2, y, tag)] += len(rows) - rk
        out[(d3, d2, -y, -tag)] += len(cols) - rk
    return out


def ky_window(menu: dict, counts: dict, susy: bool, m_lo: float, m_hi: float,
              m_susy: float = 2.0e3, delta: float = 1.0, alpha_max: float = 0.25,
              grid: int = 200, k_low: float = 1.0, free=()):
    """core_sixtyfour.ky_interval with every extra copy's mass in [m_lo, m_hi] (instead of
    [m_min, M_string]): states massless in the supersymmetric vacuum get masses only from
    supersymmetry / R breaking, so they cannot be pushed to the string scale. Entries named in
    `free` keep the window [m_lo, M_string] (e.g. states bound by a hidden force)."""
    from scipy.optimize import linprog

    from strings4d import core_sixtyfour as c64
    names = sorted(menu)
    cnt = {k: counts.get(k, 0) for k in names}
    db = np.array([c64._db(*menu[k]) for k in names]).reshape(len(names), 3)
    lo, hi = math.inf, -math.inf
    for a_inv in np.linspace(1 / alpha_max, 80.0, grid):
        ms = c64.KAPLUNOVSKY * math.sqrt(4 * math.pi / a_inv)
        if m_hi > ms:
            continue
        if susy:
            lsm = math.log(m_susy / c64.M_Z) / (2 * math.pi)
            lss = math.log(ms / m_susy) / (2 * math.pi)
            rhs = [c64.ALPHA_INV_MZ[i] - c64.B_SM[i] * lsm - c64.B_MSSM[i] * lss
                   for i in range(3)]
        else:
            ll = math.log(ms / c64.M_Z) / (2 * math.pi)
            rhs = [c64.ALPHA_INV_MZ[i] - c64.B_SM[i] * ll for i in range(3)]
        lmax = math.log(ms / m_lo) / (2 * math.pi)
        lmin = math.log(ms / m_hi) / (2 * math.pi)
        n = len(names)
        a_eq = np.zeros((2, n + 3))
        b_eq = np.zeros(2)
        for row, a in ((0, 1), (1, 2)):
            a_eq[row, :n] = db[:, a] if n else []
            a_eq[row, n + a] = 1.0
            b_eq[row] = rhs[a] - a_inv
        bounds = [(0.0 if k in free else cnt[k] * lmin, cnt[k] * lmax) for k in names] \
            + [(-delta, delta)] * 3
        c = np.zeros(n + 3)
        c[:n] = db[:, 0] if n else []
        c[n] = 1.0
        a_ub = c.reshape(1, -1)
        b_ub = np.array([rhs[0] - k_low * a_inv])
        vals = []
        for sgn in (1, -1):
            r = linprog(sgn * c, A_ub=a_ub, b_ub=b_ub, A_eq=a_eq, b_eq=b_eq, bounds=bounds,
                        method="highs")
            if r.status == 0:
                vals.append(sgn * r.fun)
        if len(vals) < 2:
            continue
        ks = [(rhs[0] - v) / a_inv for v in vals]
        lo, hi = min(lo, *ks), max(hi, *ks)
    return None if lo == math.inf else (lo, hi)


# ======================================================================= the scan (Q1)

def t20_state(states, phases) -> int:
    return f8.vacuum_states((f8.T20,), states, phases)[0]


def scan(states, s, phases, supports, r_rule=True, roots=None) -> list[dict]:
    """For every support: exact D-flat point, pointed cone, all-orders F-flatness, the
    off-diagonal check, and (if flat) the light counts and family Yukawa orders."""
    ta = f8.anomalous_direction(states, s)
    roots = roots if roots is not None else all_roots()
    out = []
    for sup in supports:
        rec = {"vevs": tuple(sup)}
        out.append(rec)
        if f8.d_flat_point(list(sup), states, ta) is None:
            rec["status"] = "no exact D-flat point"
            continue
        try:
            va = VacuumAnalysis(sup, states, phases)
        except PointedConeError:
            rec["status"] = "unbounded"
            continue
        rec["kernel"] = va.comp.kernel_dim()
        if f_flat(va.comp, states, phases, r_rule):
            rec["status"] = "not F-flat"
            continue
        rec["status"] = "flat"
        rec["offdiag_safe"] = offdiag_colourable(sup, states, roots)
        rec["uq_rank"] = (va.light("u", va.comps["u"])[2], va.light("Q", va.comps["Q"])[2],
                          u_rank_without_r(va))
        rep = va.report()
        rec["counts"] = rep.pop("counts")
        rec["yuk"] = rep
        rec["best"] = {k: best(rep, k) for k in "ude"}
    return out


# ======================================================================= the R rule (Q2)

RHO_FERMION = Fr(-2, 3)
"""Rotation of the 1/3-plane right fermions under rho' (= 1/3 on bosons, rho'^3 = 1 on spinors)."""


def element_orbifold(p: int, j: int):
    """The cyclic orbifold (front_a3 engine) of u = g^p rho'^j, g the model-B element: right
    rotation theta^p with an extra Coxeter^j on A2, shift p V, fermion twist p v + j (0, 0, -2/3,
    0). Order 6 for (p, j) = (1, 1), (1, 2), (3, 1)."""
    from strings4d import front_a3 as fa
    from strings4d import front_a5 as f5
    from strings4d import front_a6 as f6
    from strings4d.niemeier_a5d4 import shift_vector
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    gl, gr, co, form, m = f5.gamma(f8.PLANE)
    _, theta = m.gn, m.theta
    cox = theta[:2, :2]
    t4 = theta[2:, 2:]
    rot = sp.diag(sp.eye(24), cox ** (p + j), t4 ** p)
    act = co * rot * form * co.T * m.gram.inv()
    v = shift_vector(a5, d).row_join(sp.zeros(1, 6))
    h = v * form * co.T * m.gram.inv()
    ang = (Fr(p, 6) % 1, Fr(p + j, 3) % 1, Fr(p, 2) % 1)
    fv = tuple(p * x for x in fa.Z6II_V)
    fv = (fv[0], fv[1], fv[2] + j * RHO_FERMION, fv[3])
    return fa.Orbifold(6, gl, gr, act, [p * x for x in h], (), ang, fv,
                       name=f"g^{p} rho^{j}")


def full_vector(orb, ch):
    """(Cartesian left 28-vector, right part in N coordinates) of the projection on I = Gamma^u
    of a state with I-charges ch."""
    from strings4d import front_a5 as f5
    from strings4d.niemeier_a5d4 import A5_BASIS, D4_BASIS
    _, _, co, _, _ = f5.gamma(f8.PLANE)
    inv = orb.I
    gi = inv.basis * (orb.gram_l - orb.gram_r) * inv.basis.T
    vec = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in ch]]) * gi.inv() \
        * inv.basis * co
    cart = sp.diag(*([A5_BASIS] * 4), D4_BASIS)
    left = vec[:, :24] * cart
    return (tuple(f8._fr(x) for x in left), tuple(f8._fr(x) for x in vec[:, 24:]))


INSERTIONS = {0: ((3, 1), 4), 1: ((1, 1), 1), 2: ((1, 2), 2), 3: ((3, 1), 1), 4: ((1, 1), 4),
              5: ((1, 2), 5)}
"""b -> ((p, j), b'): Tr_{g^a}(g^b rho') = Z_u(a, b') of the orbifold of u = g^p rho'^j (u^3 = g^3
and u^0 = 1, so this holds for the sectors a = 0 and a = 3 only)."""


def rho_traces(a: int, orbs=None) -> dict:
    """{(left Cartesian weight, right N part, r): (1/6) sum_b Tr_{g^a}(g^b rho')} on massless
    states (spacetime fermions with the (-1)^F sign removed), for a in (0, 3)."""
    assert a in (0, 3)
    orbs = orbs if orbs is not None else {}
    acc: dict = defaultdict(complex)
    for _b, (pj, b2) in INSERTIONS.items():
        if pj not in orbs:
            orbs[pj] = element_orbifold(*pj)
        orb = orbs[pj]
        for (ch, _pl2, r), c in orb.expand(a, b2).items():
            if r[0].denominator == 2:
                c = -c
            key = full_vector(orb, ch) + (tuple(r),)
            acc[key] += c / 6
    return {k: v for k, v in acc.items() if abs(v) > 1e-9}


def g_multiplicities(a: int, orb=None) -> dict:
    """{(left Cartesian weight, right N part, r): multiplicity} of the physical g^a-sector states
    (the model-B orbifold itself)."""
    from strings4d import front_a5 as f5
    from strings4d import front_a6 as f6
    t, d = f6.MODEL_B
    orb = orb if orb is not None else f5.shift_model(f8.PLANE, f6.a5_of(t), d)
    out = {}
    for (ch, r, _pl2), n in orb.sector(a).items():
        out[full_vector(orb, ch) + (tuple(r),)] = n
    return out


def r_rule_check(a: int, orbs=None, gorb=None) -> dict:
    """Compare the rho' eigenvalue of every physical massless scalar of the g^a sector (a = 0, 3)
    with the R1160 prediction exp(2 pi i sigma (delta.P - r_2 / 3)), delta.P = 0 in these sectors,
    for both orientations sigma = +1, -1 (rho versus rho^-1: the rule "phases add to 2/3" for rho
    is the rule "add to 1/3" for rho^-1, the same selection rule). Returns {'n': number of scalar
    keys, 'r2': Counter of r_2 values, 'sigma': {+1: matches, -1: matches}, 'ground': {x: keys
    matching sigma = -1 with an extra uniform ground phase x}} (x = 1/3, 2/3 tests the power of
    the check)."""
    import cmath
    tr = rho_traces(a, orbs)
    mult = g_multiplicities(a, gorb)
    res = {"n": 0, "r2": Counter(), "sigma": {1: 0, -1: 0}, "ground": {Fr(1, 3): 0, Fr(2, 3): 0}}
    for key, n in mult.items():
        r = key[2]
        if r[0] != 0:
            continue
        res["n"] += 1
        res["r2"][r[2]] += 1
        x = tr.get(key, 0)

        def hit(ph, x=x, n=n):
            return abs(x - n * cmath.exp(2j * math.pi * float(ph % 1))) < 1e-6

        for sg in (1, -1):
            if hit(sg * (-Fr(r[2]) / 3)):
                res["sigma"][sg] += 1
        for g0 in (Fr(1, 3), Fr(2, 3)):
            if hit(g0 + Fr(r[2]) / 3):
                res["ground"][g0] += 1
    return res


def lattice_allowed_all_singlets(triples, states, s, phases) -> bool:
    """True if every term (fixed fields) x (Y-neutral singlets)^m has an integer (not
    necessarily non-negative) solution of the gauge, sector and R conditions when all 75 neutral
    singlets may take vevs: no discrete symmetry of the model itself forbids them."""
    from sympy.matrices.normalforms import smith_normal_decomp
    pool = f8.neutral_singlets(states, s)
    den = 12
    rows = [[int(states[i][1][c] * den) for i in pool] + [0, 0] for c in range(28)]
    rows.append([states[i][0] for i in pool] + [6, 0])
    rows.append([int(3 * phases[i]) for i in pool] + [0, 3])
    a = sp.Matrix(rows)
    d, u, _ = smith_normal_decomp(a)
    uu = [[int(x) for x in row] for row in u.tolist()]
    dd = [int(d[k, k]) if k < min(a.shape) else 0 for k in range(a.rows)]
    for fixed in triples:
        rhs = [-sum(states[i][1][c] for i in fixed) * den for c in range(28)]
        if any(x.denominator != 1 for x in rhs):
            return False
        rhs = [int(x) for x in rhs] + [-sum(states[i][0] for i in fixed),
                                       int(3 * PHI_W - 3 * sum(phases[i] for i in fixed))]
        for row, dk in zip(uu, dd, strict=True):
            x = sum(p * q for p, q in zip(row, rhs, strict=True))
            if (dk == 0 and x) or (dk and x % dk):
                return False
    return True


# ======================================================================= why a term is missing

class Obstruction:
    """Why a term (fixed fields) x (vevs)^m is missing, for one vacuum: 'allowed' if some
    m >= 0 passes the three rules (all orders); 'cone' if an integer m (some entries negative)
    does but no non-negative one, so more vevs that widen the cone can cure it; 'discrete' if no
    integer m does: an unbroken discrete symmetry (a combination of U(1)s, the sector Z6 and R)
    forbids the term to all orders for any vevs in this set. Integer solvability by one Smith
    normal form of [gauge; sector mod 6; R mod 3]."""

    def __init__(self, vevs, states, phases, comp=None):
        from sympy.matrices.normalforms import smith_normal_decomp
        self.v, self.st, self.ph = list(vevs), states, phases
        self.comp = comp if comp is not None else Completer(vevs, states)
        den = self.comp.den
        rows = [[int(states[i][1][c] * den) for i in self.v] + [0, 0] for c in range(28)]
        rows.append([states[i][0] for i in self.v] + [6, 0])
        rows.append([int(3 * phases[i]) for i in self.v] + [0, 3])
        a = sp.Matrix(rows)
        d, u, _ = smith_normal_decomp(a)
        self.u = [[int(x) for x in row] for row in u.tolist()]
        self.d = [int(d[k, k]) if k < min(a.shape) else 0 for k in range(a.rows)]

    def __call__(self, fixed) -> str:
        st, ph = self.st, self.ph
        if terms(fixed, self.comp, st, ph):
            return "allowed"
        den = self.comp.den
        rhs = [-sum(st[i][1][c] for i in fixed) * den for c in range(28)]
        if any(x.denominator != 1 for x in rhs):
            return "discrete"
        rhs = [int(x) for x in rhs]
        rhs.append(-sum(st[i][0] for i in fixed))
        rhs.append(int(3 * PHI_W - 3 * sum(ph[i] for i in fixed)))
        for k, row in enumerate(self.u):
            x = sum(a * b for a, b in zip(row, rhs, strict=True))
            dk = self.d[k]
            if (dk == 0 and x != 0) or (dk and x % dk):
                return "discrete"
        return "cone"


def extras_menu(content: Counter) -> tuple[Counter, Counter]:
    """(vector-like pairs {(d3, d2, |y|): n}, net chiral remainder {(d3, d2, y, tag): n}) of a
    light_content Counter: each class is paired with its conjugate (y -> -y, 3 <-> 3bar)."""
    pairs, net = Counter(), Counter()
    done = set()
    for key, n in content.items():
        if key in done:
            continue
        d3, d2, y, tag = key
        ck = (d3, d2, -y, -tag)
        done.add(key)
        done.add(ck)
        m = content.get(ck, 0) if ck != key else 0
        if ck == key:                         # self-conjugate (y = 0 singlets / doublets)
            if (d3, d2) != (1, 1):
                pairs[(d3, d2, abs(y))] += n // 2
            continue
        k = min(n, m)
        if k and (d3, d2, y) != (1, 1, 0):
            pairs[(d3, d2, abs(y))] += k
        if n > k:
            net[key] += n - k
        if m > k:
            net[ck] += m - k
    return pairs, net
