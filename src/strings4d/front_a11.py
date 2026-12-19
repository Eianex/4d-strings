"""Front A-11: what breaks the R symmetry of model B, the physical Higgs of the best vacuum V_B,
and an anomaly check of the class-dependent R phases.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-11.md (R1180-...). Issue #605.
Builds on front_a10 (R1170-R1176) and front_a8 (R1160-R1167): model B over N(A5^4 D4), k_Y = 3,
Z3 R symmetry rho with superpotential phase PHI_W = 2/3 (R1160).

V_B = front_a10's best vacuum V* (13 vevs); renamed here to avoid confusion with older vacua.

1. Discrete R anomalies (r_anomalies). For every simple factor G, A_G = sum over Weyl fermions of
   q * 2T(r) mod 3, with q = 3 * (rho phase of the fermion), the fermion phase = boson phase - 1/3
   (the superpotential phase 2/3 is twice the theta phase) and the gauginos at +1/3 (q = 1).
   2T(r) is read from the weights: 2T = sum_w (w.alpha)^2 / 2 for one root alpha (norm 2). An
   anomaly-free Z3 needs A_G = 0 mod 3; a Green-Schwarz cancellation needs A_G / k_G universal.
   The sensitivity of A_G to the twisted ground-state phase of each (sector, A2 glue class) is
   linear (anomaly_sensitivity), so the power of the test is a count over F3 (shift_solutions).

2. What protects a light pair, and what lifts it (LatticeOrders). A term (fixed fields) x prod
   phi_v^m_v with integer m of any sign exists in the Kaehler potential (phi-bar for m < 0) when
   gauge charges cancel, the sectors add to 0 mod 6 and the R phases to the target (0 for a
   Kaehler term). Giudice-Masiero: a Kaehler term X Xbar f(phi, phi-bar) with R phase 0 gives a
   superpotential mass m_3/2 f once <W> != 0 (the same holds for <W> X Xbar (vevs)^m in W). The
   minimal sum |m_v| is exact for a one-dimensional integer kernel (weighted median), which is the
   case of V_B.

3. Hidden sector (hidden_flavours, lambda_scale): the unbroken non-abelian factors besides the SM,
   their light flavours and the one-loop scale Lambda = M_s exp(-2 pi alpha_s^-1 / b0), b0 = 3 N
   - N_f for SU(N) with N_f flavours (SUSY).

4. The doublet sector (Q2, higgs_analysis): numeric mass matrices with random O(1) coefficients
   (fixed seed), entries eps^(order - 2) M_s for supersymmetric terms and delta eps^(sum |m|) M_s
   for the R-breaking (Giudice-Masiero) ones, delta = m_3/2 / M_s; mpmath SVD; the light H_u,
   H_d are the singular vectors of the smallest nonzero singular value; Yukawas projected on the
   light subspaces; family orders = log_eps of the singular values.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a8 as f8
from strings4d import front_a10 as fa

V_B = (128, 172, 206, 220, 272, 279, 307, 328, 342, 348, 378, 398, 412)
"""The best vacuum of front A-10 (called V* there): state indices of front_a8.model_b()."""

THETA = Fr(1, 3)
"""rho phase of the superspace coordinate theta: W has 2 theta = 2/3 (PHI_W)."""


# ======================================================================= 1. discrete R anomalies

def fermion_charge(phase) -> Fr:
    """Z3 charge (mod 3) of a Weyl fermion: q = 3 (phase - theta) for a chiral multiplet with
    boson phase `phase`; gauginos (phase None) carry q = 3 theta = 1."""
    if phase is None:
        return Fr(1)
    return 3 * (phase - THETA)


def two_t(w, root) -> Fr:
    """2T contribution of one weight: (w.alpha)^2 / 2 (alpha of norm 2): a fundamental gives 1."""
    x = f8.dot(w, root)
    return x * x / 2


def r_anomalies(states, phases, factors) -> dict:
    """{factor: A_G mod 3} with A_G = sum_fermions q 2T (all massless states of the model)."""
    out = {}
    for lab, rs in factors.items():
        a = rs[0]
        acc = Fr(0)
        for i, (_, w, _) in enumerate(states):
            t = two_t(w, a)
            if t:
                acc += fermion_charge(phases[i]) * t
        out[lab] = acc % 3
    return out


def index_sums(states, phases, factors) -> dict:
    """{factor: sum of 2T over the chiral (non-gaugino) states}: the change of A_G if every
    chiral fermion's charge moved by one unit (tests the theta phase)."""
    return {lab: sum(two_t(w, rs[0]) for i, (_, w, _) in enumerate(states)
                     if phases[i] is not None) for lab, rs in factors.items()}


def glue_classes(states, phases) -> dict:
    """{state: (sector mod 6, A2 glue class k)} for the chiral states (the label of R1160's ground
    phase delta.P_min)."""
    shc = f8.shift_cartesian()
    out = {}
    for i, (a, w, _) in enumerate(states):
        if phases[i] is None:
            continue
        p = tuple(x - a * v for x, v in zip(w, shc, strict=True))
        out[i] = (a % 6, f8.glue_class(p)[0])
    return out


def anomaly_sensitivity(states, phases, factors, classes=None) -> dict:
    """{(sector, class): (sum of 2T of its states per factor, mod 3)}: shifting the ground phase
    of that class by t (in thirds, t in {0, 1, 2}) changes A_G by t times this vector mod 3."""
    classes = classes if classes is not None else glue_classes(states, phases)
    labs = list(factors)
    acc = defaultdict(lambda: [Fr(0)] * len(labs))
    for i, key in classes.items():
        w = states[i][1]
        for n, lab in enumerate(labs):
            acc[key][n] += two_t(w, factors[lab][0])
    return {k: tuple(int(x) % 3 for x in v) for k, v in acc.items()}


def shift_solutions(sens: dict, free: list, cpt: dict | None = None) -> tuple[int, int]:
    """(number of shift assignments t: free -> F3 that keep every A_G unchanged, total number).
    cpt maps a class to (partner, sign): the partner's shift is sign * t (CPT pairs sectors a and
    6 - a with opposite phases); classes absent from `free` and `cpt` are held fixed."""
    cpt = cpt or {}
    nfac = len(next(iter(sens.values())))
    good = 0
    tot = 0
    for ts in itertools.product(range(3), repeat=len(free)):
        tot += 1
        delta = [0] * nfac
        for key, t in zip(free, ts, strict=True):
            for n in range(nfac):
                delta[n] += t * sens.get(key, (0,) * nfac)[n]
            if key in cpt:
                partner, sign = cpt[key]
                for n in range(nfac):
                    delta[n] += sign * t * sens.get(partner, (0,) * nfac)[n]
        if all(x % 3 == 0 for x in delta):
            good += 1
    return good, tot


def phases_with_shifts(phases, classes, shifts) -> tuple:
    """The chiral-state phases with the ground phase of each (sector, class) moved by
    shifts[(sector, class)] (a Fraction, in thirds); gauginos (None) untouched."""
    out = list(phases)
    for i, key in classes.items():
        if key in shifts:
            out[i] = (out[i] + shifts[key]) % 1
    return tuple(out)


SWAP_24 = {(4, 0): Fr(2, 3), (4, 1): Fr(1, 3), (4, 2): Fr(1, 3),
           (2, 0): Fr(1, 3), (2, 1): Fr(2, 3), (2, 2): Fr(2, 3)}
"""Exchange of the 2/9 and 8/9 ground phases in sector 4 (class 0: 2/9 -> 8/9, classes 1, 2:
8/9 -> 2/9) and its CPT image in sector 2 (7/9 <-> 1/9)."""
SWAP_5 = {(5, 0): Fr(1, 3), (5, 1): Fr(2, 3), (5, 2): Fr(2, 3)}
"""The same exchange in sector 5 (7/9 <-> 1/9; its CPT image, sector 1, has no states)."""


# ====================================================================== 2. lattice (Kaehler) orders

class LatticeOrders:
    """Least sum |m_v| over integer m (any sign) with sum m_v w_v = -w(fixed) (gauge), sectors
    adding to 0 mod 6 and rho phases adding to `target` mod 1, for one vacuum. Integer solutions
    by one Smith normal form of [gauge * den; sector | 6; 3 phase | 3]; exact minimisation of the
    L1 norm along a one-dimensional integer kernel (weighted median), brute force in a box for
    higher kernel dimension."""

    def __init__(self, vevs, states, phases, box: int = 12):
        from sympy.matrices.normalforms import smith_normal_decomp
        self.v, self.st, self.ph = list(vevs), states, phases
        den = 1
        for i in self.v:
            for x in states[i][1]:
                den = den * x.denominator // math.gcd(den, x.denominator)
        self.den = den * 6
        n = len(self.v)
        rows = [[int(states[i][1][c] * self.den) for i in self.v] + [0, 0] for c in range(28)]
        rows.append([states[i][0] for i in self.v] + [6, 0])
        rows.append([int(3 * phases[i]) for i in self.v] + [0, 3])
        a = sp.Matrix(rows)
        d, u, vmat = smith_normal_decomp(a)          # d = u a vmat
        self.u = [[int(x) for x in row] for row in u.tolist()]
        self.vm = [[int(x) for x in row] for row in vmat.tolist()]
        diag = [int(d[k, k]) for k in range(min(a.shape))]
        self.r = sum(1 for x in diag if x)
        self.diag = diag
        self.n = n
        self.ncol = n + 2
        self.kernel = [[self.vm[row][k] for row in range(self.ncol)][:n]
                       for k in range(self.r, self.ncol)]
        self.box = box

    def kernel_dim(self) -> int:
        return len(self.kernel)

    def particular(self, fixed, target) -> list[int] | None:
        st, ph = self.st, self.ph
        if any(ph[i] is None for i in fixed):
            return None
        rhs = [-sum(st[i][1][c] for i in fixed) * self.den for c in range(28)]
        if any(Fr(x).denominator != 1 for x in rhs):
            return None
        rhs = [int(x) for x in rhs]
        rhs.append(-sum(st[i][0] for i in fixed))
        r3 = 3 * (Fr(target) - sum(ph[i] for i in fixed))
        if r3.denominator != 1:
            return None
        rhs.append(int(r3))
        ub = [sum(p * q for p, q in zip(row, rhs, strict=True)) for row in self.u]
        y = []
        for k in range(len(ub)):
            dk = self.diag[k] if k < len(self.diag) else 0
            if dk == 0:
                if ub[k]:
                    return None
                continue
            if ub[k] % dk:
                return None
            y.append(ub[k] // dk)
        y += [0] * (self.ncol - len(y))
        x = [sum(self.vm[row][k] * y[k] for k in range(self.ncol)) for row in range(self.ncol)]
        return x[:self.n]

    def order(self, fixed, target=Fr(0)) -> tuple[int, tuple] | None:
        """(least sum |m|, m) or None if no integer solution (an unbroken discrete symmetry)."""
        x0 = self.particular(fixed, target)
        if x0 is None:
            return None
        if not self.kernel:
            return sum(abs(x) for x in x0), tuple(x0)
        if len(self.kernel) == 1:
            k = self.kernel[0]
            pts = sorted((Fr(-x, c), abs(c)) for x, c in zip(x0, k, strict=True) if c)
            tot = sum(w for _, w in pts)
            acc = 0
            med = pts[0][0] if pts else Fr(0)
            for t, w in pts:
                acc += w
                if 2 * acc >= tot:
                    med = t
                    break
            best = None
            for t in (math.floor(med), math.ceil(med)):
                m = tuple(x + t * c for x, c in zip(x0, k, strict=True))
                s = sum(abs(z) for z in m)
                if best is None or s < best[0]:
                    best = (s, m)
            return best
        best = None
        for ts in itertools.product(range(-self.box, self.box + 1), repeat=len(self.kernel)):
            m = tuple(x0[i] + sum(t * kk[i] for t, kk in zip(ts, self.kernel, strict=True))
                      for i in range(self.n))
            s = sum(abs(z) for z in m)
            if best is None or s < best[0]:
                best = (s, m)
        return best


def pair_protection(rows, cols, comp, lat: LatticeOrders, states, phases) -> dict:
    """For a light vector-like block (rows x cols): {'susy': rank with all rules (holomorphic),
    'no_r': holomorphic rank without the R rule, 'gm': rank of the R-breaking matrix (Kaehler
    terms with R phase 0: one unit of <W>), 'gm2': rank with R phase 0 or 1/3 (up to two units),
    'gm_orders': {(i, j): least sum |m|} of the phase-0 entries}."""
    susy = fa.mass_pattern(rows, cols, comp, states, phases)
    nor = fa.mass_pattern(rows, cols, comp, states, phases, r_rule=False)
    gm = {}
    gm2 = {}
    for i in rows:
        for j in cols:
            o = lat.order((i, j), Fr(0))
            if o is not None:
                gm[(i, j)] = o[0]
            o2 = lat.order((i, j), Fr(1, 3))
            if o2 is not None:
                gm2[(i, j)] = o2[0]
    def rk(e):
        return len(fa.max_matching(e, rows, cols))

    return {"susy": rk(susy), "no_r": rk(nor), "gm": rk({**susy, **gm}),
            "gm2": rk({**susy, **gm, **gm2}), "gm_orders": gm}


# ======================================================================= 3. hidden sector

def simple_roots(roots) -> list:
    """Simple roots of a root system (positive w.r.t. a fixed generic vector)."""
    g = [Fr(1000 + 7 * i * i + i, 997) for i in range(28)]
    pos = [r for r in roots if f8.dot(r, g) > 0]
    pos_set = {tuple(r) for r in pos}
    return [r for r in pos if not any(tuple(x - y for x, y in zip(r, a, strict=True)) in pos_set
                                      for a in pos)]


def hidden_flavours(vevs, states, phases, label) -> Counter:
    """{(Dynkin labels of the weight, Y): number of chiral states} of the states charged under the
    unbroken part of the non-SM factor `label` (front_a8.unbroken_roots), gauginos excluded."""
    ub = f8.unbroken_roots(vevs, states)[label]
    sr = simple_roots(ub)
    out = Counter()
    for i, (_, w, _) in enumerate(states):
        if phases[i] is None:
            continue
        dl = tuple(int(f8.dot(w, a)) for a in sr)
        if any(dl):
            out[(dl, f8.sm_label(w)[2])] += 1
    return out


SU3_FUND = {(1, 0), (-1, 1), (0, -1)}
SU3_ANTI = {(0, 1), (1, -1), (-1, 0)}


def su3_flavours(content: Counter) -> tuple[int, int, Counter]:
    """(number of 3, number of 3bar, leftover weights) of an SU(3) content (each fundamental
    multiplet contributes its three weights once)."""
    w3 = Counter()
    w3b = Counter()
    rest = Counter()
    for (dl, y), n in content.items():
        if dl in SU3_FUND:
            w3[(dl, y)] += n
        elif dl in SU3_ANTI:
            w3b[(dl, y)] += n
        else:
            rest[(dl, y)] += n
    n3 = sum(w3.values()) // 3
    n3b = sum(w3b.values()) // 3
    return n3, n3b, rest


def b0_sqcd(nc: int, nf: float) -> float:
    """One-loop coefficient of SU(N_c) SQCD with N_f flavours: b0 = 3 N_c - N_f."""
    return 3 * nc - nf


def lambda_scale(m_s: float, a_inv: float, b0: float) -> float:
    """Lambda = M_s exp(-2 pi alpha^-1(M_s) / b0) (one loop, level-1 hidden factor)."""
    return m_s * math.exp(-2 * math.pi * a_inv / b0)


def m_string(a_inv: float) -> float:
    """M_s = 5.27e17 g_s GeV (Kaplunovsky, arXiv:hep-th/9205070)."""
    from strings4d import core_sixtyfour as c64
    return c64.KAPLUNOVSKY * math.sqrt(4 * math.pi / a_inv)


M_PLANCK_RED = 2.435e18
"""Reduced Planck mass (GeV)."""


def gravitino_mass_needed(m_x: float, m_s: float, c: float = 1.0) -> float:
    """m_3/2 needed for an R-protected state of mass m_x lifted by one unit of <W>: in flat space
    |<W>| = m_3/2 M_P^2 (V = 0 with F != 0), and the mass is c <W> / M_s^2 (superpotential term
    <W> X Xbar / M_s^3 at lowest order) or c m_3/2 (Giudice-Masiero). Returns the smaller of the
    two requirements: m_x / (c max(1, (M_P / M_s)^2))."""
    return m_x / (c * max(1.0, (M_PLANCK_RED / m_s) ** 2))


# ======================================================================= 4. running

def ky_scan(menu: dict, counts: dict, m_susy: float, windows: dict, delta: float = 1.0,
            alpha_max: float = 0.25, grid: int = 200, k_low: float = 1.0,
            k_target: float = 3.0) -> list:
    """The a_inv = alpha_string^-1 values (grid) at which k_Y = k_target fits at one loop, with
    superpartners at m_susy and each entry's copies in its own mass window windows[name] =
    (m_lo, m_hi) (front_a10.ky_window with per-entry windows). Returns [(a_inv, k_lo, k_hi)]."""
    from scipy.optimize import linprog

    from strings4d import core_sixtyfour as c64
    names = sorted(menu)
    db = np.array([c64._db(*menu[k]) for k in names]).reshape(len(names), 3)
    out = []
    for a_inv in np.linspace(1 / alpha_max, 80.0, grid):
        ms = m_string(a_inv)
        if m_susy >= ms:
            continue
        lsm = math.log(m_susy / c64.M_Z) / (2 * math.pi)
        lss = math.log(ms / m_susy) / (2 * math.pi)
        rhs = [c64.ALPHA_INV_MZ[i] - c64.B_SM[i] * lsm - c64.B_MSSM[i] * lss for i in range(3)]
        n = len(names)
        bounds = []
        for k in names:
            lo, hi = windows[k]
            hi = min(hi, ms)
            lo = min(lo, hi)
            bounds.append((counts[k] * math.log(ms / hi) / (2 * math.pi),
                           counts[k] * math.log(ms / lo) / (2 * math.pi)))
        bounds += [(-delta, delta)] * 3
        a_eq = np.zeros((2, n + 3))
        b_eq = np.zeros(2)
        for row, a in ((0, 1), (1, 2)):
            a_eq[row, :n] = db[:, a]
            a_eq[row, n + a] = 1.0
            b_eq[row] = rhs[a] - a_inv
        c = np.zeros(n + 3)
        c[:n] = db[:, 0]
        c[n] = 1.0
        vals = []
        for sgn in (1, -1):
            r = linprog(sgn * c, A_ub=c.reshape(1, -1), b_ub=[rhs[0] - k_low * a_inv],
                        A_eq=a_eq, b_eq=b_eq, bounds=bounds, method="highs")
            if r.status == 0:
                vals.append(sgn * r.fun)
        if len(vals) < 2:
            continue
        ks = sorted((rhs[0] - v) / a_inv for v in vals)
        if ks[0] - 1e-9 <= k_target <= ks[1] + 1e-9:
            out.append((float(a_inv), ks[0], ks[1]))
    return out


# ======================================================================= 5. the doublet sector (Q2)

class Sector:
    """Light-field bookkeeping of one vacuum for the numeric Higgs analysis: the holomorphic
    (R-allowed) all-orders terms from front_a10's Completer and the R-breaking phase-0 Kaehler
    terms from LatticeOrders."""

    def __init__(self, vevs, states, phases):
        self.va = fa.VacuumAnalysis(vevs, states, phases)
        self.lat = LatticeOrders(vevs, states, phases)
        self.st, self.ph = states, phases
        self._hol: dict = {}
        self._gm: dict = {}

    def hol(self, fixed):
        key = tuple(fixed)
        if key not in self._hol:
            self._hol[key] = fa.lowest(key, self.va.comp, self.st, self.ph)
        return self._hol[key]

    def gm(self, fixed):
        key = tuple(fixed)
        if key not in self._gm:
            o = self.lat.order(key, Fr(0))
            self._gm[key] = None if o is None else o[0]
        return self._gm[key]

    def block(self, name: str, comp) -> tuple[list, list]:
        rows = fa.comp_states(self.st, self.ph, fa.LABELS[name], comp)
        cbar = (tuple(-x for x in comp[0]), -comp[1])
        cols = fa.comp_states(self.st, self.ph, fa.LABELS[fa.CONJ[name]], cbar)
        return rows, cols


def _rand(rng, shape):
    """O(1) complex coefficients with |c| in [0.5, 2] (fixed seed)."""
    mag = np.exp(rng.uniform(math.log(0.5), math.log(2.0), shape))
    ph_ = rng.uniform(0, 2 * math.pi, shape)
    return mag * np.exp(1j * ph_)


def mass_matrix(sec: Sector, rows, cols, eps, delta, rng, dps: int = 60):
    """mpmath matrix (rows x cols) of the mass terms in units of M_s: supersymmetric entries
    c eps^(order - 2); R-breaking (Giudice-Masiero, one unit of <W>) entries
    c delta eps^(sum|m|)."""
    import mpmath as mp
    mp.mp.dps = dps
    c1 = _rand(rng, (len(rows), len(cols)))
    c2 = _rand(rng, (len(rows), len(cols)))
    m = mp.matrix(len(rows), len(cols))
    for a, i in enumerate(rows):
        for b, j in enumerate(cols):
            x = mp.mpf(0)
            o = sec.hol((i, j))
            if o is not None:
                x += mp.mpc(c1[a, b]) * mp.mpf(eps) ** (o - 2)
            g = sec.gm((i, j))
            if g is not None:
                x += mp.mpc(c2[a, b]) * mp.mpf(delta) * mp.mpf(eps) ** g
            m[a, b] = x
    return m


def svd(m):
    """(U, S, V) with m = U diag(S) V (mpmath, complex)."""
    import mpmath as mp
    return mp.svd_c(m)


def light_vectors(m, side: str, k: int):
    """The k singular directions of `side` ('row' or 'col') with the smallest singular values
    (including exact zeros when the matrix is not square): list of mpmath column vectors and
    their singular values (0 for the null directions)."""
    import mpmath as mp
    u, s, v = svd(m)
    nr, nc = m.rows, m.cols
    sv = [s[i] for i in range(min(nr, nc))]
    if side == "row":
        n = nr
        vecs = [u[:, i] for i in range(nr)]
    else:
        n = nc
        vh = v.H
        vecs = [vh[:, i] for i in range(nc)]
    vals = sv + [mp.mpf(0)] * (n - len(sv))
    order = sorted(range(n), key=lambda i: vals[i])
    return [vecs[i] for i in order[:k]], [vals[i] for i in order[:k]]


def log_eps(x, eps) -> float:
    import mpmath as mp
    if x == 0:
        return math.inf
    return float(mp.log(abs(x)) / mp.log(eps))


def null_left(m, tol):
    """Orthonormal basis (list of column vectors) of {x : x^T m = 0} up to tol: the light fields
    on the row side of a mass matrix (rows x cols), from the SVD of m^T."""
    import mpmath as mp
    mt = m.T
    u, s, v = mp.svd_c(mt, full_matrices=True)
    vh = v.H
    sv = [s[i] for i in range(min(mt.rows, mt.cols))] + [mp.mpf(0)] * mt.cols
    return [vh[:, i] for i in range(mt.cols) if abs(sv[i]) < tol]


def effective_yukawa(sec: Sector, a_vecs, a_idx, b_vecs, b_idx, h_vec, h_idx, eps, rng,
                     antisym=None):
    """Y[p, q] = sum_{i, j, k} a_p[i] b_q[j] h[k] c_ijk eps^(order(i, j, k) - 3) (all-orders
    holomorphic terms, O(1) random c). antisym = (partner map) for L e H_d: a and h index the
    same doublet multiplets (by their H_d component); the coupling of multiplets (i, k) is
    c_ikj - c_kij, with order from (partner(i), j, k)."""
    import mpmath as mp
    na, nb, nh = len(a_idx), len(b_idx), len(h_idx)
    c = _rand(rng, (na, nb, nh))
    y = mp.matrix(len(a_vecs), len(b_vecs))
    tens = {}
    for i, ai in enumerate(a_idx):
        for k, hk in enumerate(h_idx):
            if abs(h_vec[k]) == 0:
                continue
            for j, bj in enumerate(b_idx):
                if antisym is not None:
                    if ai == hk:
                        continue
                    o = sec.hol((antisym[ai], bj, hk))
                    if ai in h_idx and hk in a_idx:      # c_ikj - c_kij (swap the doublets)
                        coef = c[i, j, k] - c[a_idx.index(hk), j, h_idx.index(ai)]
                    else:
                        coef = c[i, j, k]
                else:
                    o = sec.hol((ai, bj, hk))
                    coef = c[i, j, k]
                if o is not None:
                    tens[(i, j, k)] = mp.mpc(coef) * mp.mpf(eps) ** (o - 3)
    for p, av in enumerate(a_vecs):
        for q, bv in enumerate(b_vecs):
            acc = mp.mpc(0)
            for (i, j, k), t in tens.items():
                acc += av[i] * bv[j] * h_vec[k] * t
            y[p, q] = acc
    return y


def singular_orders(y, eps, k: int = 3) -> list[float]:
    """log_eps of the k largest singular values of y."""
    import mpmath as mp
    s = mp.svd_c(y, compute_uv=False)
    vals = sorted((abs(s[i]) for i in range(len(s))), reverse=True)[:k]
    return [round(log_eps(v, eps), 2) for v in vals]


def higgs_analysis(sec: Sector, eps: float = 0.1, delta: float = 1e-15, seed: int = 1,
                   dps: int = 90) -> dict:
    """The doublet sector after R breaking by one unit of <W> (Giudice-Masiero entries, delta =
    m_3/2 / M_s): mu-matrix D (H_d component) x Dbar (its conjugate component), its singular
    values (log_eps, delta counted separately), the light pair (smallest nonzero singular value):
    weights of H_d and H_u on each state, and the family orders of the up, down and lepton
    Yukawas with that pair and the light Q, u, d, L, e (null spaces of their mass matrices, also
    with the R-breaking entries)."""
    import mpmath as mp
    mp.mp.dps = dps
    rng = np.random.default_rng(seed)
    st, ph = sec.st, sec.ph
    c = sec.va.comps
    tol = mp.mpf(10) ** (-(dps // 2))
    # doublets
    drows, dcols = sec.block("D", c["D_h"])
    mu = mass_matrix(sec, drows, dcols, eps, delta, rng, dps)
    u_, s_, v_ = mp.svd_c(mu, full_matrices=False)
    sv = [abs(s_[i]) for i in range(len(s_))]
    nz = [i for i in range(len(sv)) if sv[i] > tol]
    imin = min(nz, key=lambda i: sv[i])
    hd = u_[:, imin]
    hu = v_.H[:, imin]
    hd = [hd[i] for i in range(len(drows))]
    hu = [hu[i] for i in range(len(dcols))]
    out = {"mu_log_eps": sorted(round(log_eps(sv[i], eps), 2) for i in nz),
           "mu_zero": len(sv) - len(nz),
           "Hd": {drows[i]: float(abs(hd[i]) ** 2) for i in range(len(drows))},
           "Hu": {dcols[i]: float(abs(hu[i]) ** 2) for i in range(len(dcols))}}
    # H_u in the component used by Q u H_u (the other SU(2) component of the same multiplets)
    hu_idx = [fa.iso_partner(j, st, ph) for j in dcols]
    # light Q, u, d
    light = {}
    for name in ("Q", "u", "d"):
        rows, cols = sec.block(name, c[name])
        m = mass_matrix(sec, rows, cols, eps, delta, rng, dps)
        light[name] = (rows, null_left(m, tol))
    qr, qv = light["Q"]
    ur, uv = light["u"]
    dr, dv = light["d"]
    yu = effective_yukawa(sec, qv, qr, uv, ur, hu, hu_idx, eps, rng)
    yd = effective_yukawa(sec, qv, qr, dv, dr, hd, drows, eps, rng)
    out["light"] = {"Q": len(qv), "u": len(uv), "d": len(dv)}
    out["u"] = singular_orders(yu, eps)
    out["d"] = singular_orders(yd, eps)
    # leptons: L = massless D directions (H_d component index), e light
    lvec = null_left(mu, tol)
    erows, ecols = sec.block("e", c["e"])
    me = mass_matrix(sec, erows, ecols, eps, delta, rng, dps)
    ev = null_left(me, tol)
    partner = {i: fa.iso_partner(i, st, ph) for i in drows}
    ye = effective_yukawa(sec, lvec, drows, ev, erows, hd, drows, eps, rng, antisym=partner)
    out["light"].update({"L": len(lvec), "e": len(ev)})
    out["e"] = singular_orders(ye, eps, k=min(len(lvec), len(ev), 6))
    return out


def family_orders(sec: Sector, hu: dict, hd: dict, eps: float = 0.1, delta: float = 0.0,
                  seed: int = 1, dps: int = 90) -> dict:
    """Family orders (log_eps of the singular values, 'order' = value + 3) of the up, down and
    lepton Yukawas between the genuinely light fields (null spaces of the full mass matrices,
    supersymmetric entries plus, if delta > 0, the R-breaking ones) for a given Higgs: hu maps
    H_u states (Dbar, component used by Q u H_u) to amplitudes, hd maps H_d states (D, H_d
    component) to amplitudes. Unlike front_a10.VacuumAnalysis.report (which treats every state
    in the support of a massless combination as a separate light field), two states that share
    one massless combination count once."""
    import mpmath as mp
    mp.mp.dps = dps
    rng = np.random.default_rng(seed)
    st, ph = sec.st, sec.ph
    c = sec.va.comps
    tol = mp.mpf(10) ** (-(dps // 2))
    light = {}
    for name in ("Q", "u", "d", "e"):
        rows, cols = sec.block(name, c[name])
        m = mass_matrix(sec, rows, cols, eps, delta, rng, dps)
        light[name] = (rows, null_left(m, tol))
    drows, dcols = sec.block("D", c["D_h"])
    mu = mass_matrix(sec, drows, dcols, eps, delta, rng, dps)
    lvec = [v for v in null_left(mu, tol)
            if sum(abs(v[i]) ** 2 for i, s in enumerate(drows) if s in hd) < mp.mpf(10) ** -20]
    hu_idx = list(hu)
    hu_vec = [mp.mpf(hu[k]) for k in hu_idx]
    hd_vec = [mp.mpf(hd.get(s, 0)) for s in drows]
    qr, qv = light["Q"]
    ur, uv = light["u"]
    dr, dv = light["d"]
    er, ev = light["e"]
    partner = {i: fa.iso_partner(i, st, ph) for i in drows}
    yu = effective_yukawa(sec, qv, qr, uv, ur, hu_vec, hu_idx, eps, rng)
    yd = effective_yukawa(sec, qv, qr, dv, dr, hd_vec, drows, eps, rng)
    ye = effective_yukawa(sec, lvec, drows, ev, er, hd_vec, drows, eps, rng, antisym=partner)
    cut = 40.0

    def orders(y, k=3):
        return [o + 3 if o < cut else None for o in singular_orders(y, eps, k)]

    return {"light": {"Q": len(qv), "u": len(uv), "d": len(dv), "L": len(lvec), "e": len(ev)},
            "u": orders(yu), "d": orders(yd), "e": orders(ye, 6)}
