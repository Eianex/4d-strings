"""Independent check of the P2 unification claims R225, R230, R231, R241 (R280-R284).

Author: opus-5.5-high (2026-12-16), independent verifier. Note: notes/verify-unif.md.

Written from scratch: it does NOT use strings4d.gauge_running or strings4d.string_thresholds for
the running or for the group theory. The repo is used only to obtain the P2 data (massless
multiplets, roots of the left lattice, the shift vector).

Conventions. alpha_1 = (5/3) alpha_Y (GUT normalisation, k_Y = 5/3 at P2), t = ln(mu / GeV),

  d alpha_i^-1 / dt = -b_i / (2 pi) - sum_j b_ij alpha_j / (8 pi^2) + c_i y_t^2 / (32 pi^3),

which is dg_i/dt = g_i^3 b_i / (16 pi^2) + g_i^3 / (16 pi^2)^2 (sum_j b_ij g_j^2 - c_i y_t^2).
Coefficients (textbook):

* SM, Machacek-Vaughn, Nucl. Phys. B222 (1983) 83 and B236 (1984) 221; in GUT normalisation as
  in Arason et al., Phys. Rev. D46 (1992) 3945: b = (41/10, -19/6, -7),
  b_ij = [[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, -26]], c_t = (17/10, 3/2, 2).
* SUSY, Martin-Vaughn, Phys. Rev. D50 (1994) 2282, arXiv:hep-ph/9311340: for chiral superfields
  in representations R, b_i = sum_R S_i(R) - 3 C(G_i) and
  b_ij = 4 sum_R S_i(R) C_j(R) + delta_ij (2 C(G_i) sum_R S_i(R) - 6 C(G_i)^2); for the MSSM
  this gives b = (33/5, 1, -3), b_ij = [[199/25, 27/5, 88/5], [9/5, 25, 24], [11/5, 9, 14]],
  c_t = (26/5, 6, 4) (checked in the test).
* Top Yukawa at one loop: SM 16 pi^2 dy/dt = y (9/2 y^2 - 17/20 g1^2 - 9/4 g2^2 - 8 g3^2);
  MSSM 16 pi^2 dy/dt = y (6 y^2 - 13/15 g1^2 - 3 g2^2 - 16/3 g3^2); y_MSSM = y_SM / sin(beta).
* DR-bar vs MS-bar at M_SUSY: alpha_DR^-1 = alpha_MS^-1 - C(G)/(12 pi) (Antoniadis-Kounnas-Tamvakis
  1982; Martin-Vaughn hep-ph/9308222).
* Kaplunovsky: M_string = g_string * 5.27e17 GeV, g_string^2 = 4 pi alpha_string
  (arXiv:hep-th/9205070).

Method: run UP from M_Z with given (sin^2 theta_W, alpha_s) and alpha_em^-1(M_Z) = 127.95 to the
self-consistent string scale. Predictions: solve for the (sin^2, alpha_s) that make the three
couplings meet at M_string. Needed shifts: with the measured values, x = a2 - a1 and
y = a3 - a2 at M_string (a_i = alpha_i^-1), i.e. alpha_i^-1(M_string) = alpha_string^-1 + Delta_i.
"""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

M_Z = 91.1876
ALPHA_EM_INV = 127.95
SIN2_EXP = 0.2312
ALPHA_S_EXP = 0.118
YT_MZ = 0.97            # MS-bar SM top Yukawa at M_Z (from m_t(m_t) ~ 163 GeV), O(3%)
TAN_BETA = 10.0
KAPLUNOVSKY = 5.27e17

F = Fraction
C_G = (F(0), F(2), F(3))          # C(G) for U(1)_GUT, SU(2), SU(3)

SM_B = np.array([41 / 10, -19 / 6, -7.0])
SM_BB = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
SM_CT = np.array([17 / 10, 3 / 2, 2.0])
MSSM_CT = np.array([26 / 5, 6.0, 4.0])


def _s_c(d3: int, d2: int, y: Fraction):
    """S_i(R) (Dynkin index times multiplicity of the other factors) and C_i(R)."""
    s = (F(3, 5) * y * y * d3 * d2, (F(1, 2) if d2 == 2 else F(0)) * d3,
         (F(1, 2) if d3 == 3 else F(0)) * d2)
    c = (F(3, 5) * y * y, F(3, 4) if d2 == 2 else F(0), F(4, 3) if d3 == 3 else F(0))
    return s, c


def susy_coefficients(chirals):
    """Exact (b_i, b_ij) for chiral superfields given as (d3, d2, Y, number)."""
    b = [-3 * c for c in C_G]
    bb = [[F(0)] * 3 for _ in range(3)]
    ssum = [F(0)] * 3
    for d3, d2, y, n in chirals:
        s, c = _s_c(d3, d2, F(y))
        for i in range(3):
            b[i] += n * s[i]
            ssum[i] += n * s[i]
            for j in range(3):
                bb[i][j] += 4 * n * s[i] * c[j]
    for i in range(3):
        bb[i][i] += 2 * C_G[i] * ssum[i] - 6 * C_G[i] ** 2
    return b, bb


def mssm_chirals():
    fam = [(3, 2, F(1, 6), 1), (3, 1, F(-2, 3), 1), (3, 1, F(1, 3), 1), (1, 2, F(-1, 2), 1),
           (1, 1, F(1), 1)]
    return [(a, b_, y, 3 * n) for a, b_, y, n in fam] + [(1, 2, F(1, 2), 1), (1, 2, F(-1, 2), 1)]


Q_PAIR = [(3, 2, F(1, 6), 1), (3, 2, F(-1, 6), 1)]


def _num(b, bb):
    return np.array([float(x) for x in b]), np.array([[float(x) for x in r] for r in bb])


def _rhs(susy, b, bb, ct):
    def f(t, z):
        a, yt = z[:3], z[3]
        al = 1.0 / a
        g2 = 4 * math.pi * al
        da = -b / (2 * math.pi) - bb @ al / (8 * math.pi ** 2) + ct * yt ** 2 / (32 * math.pi ** 3)
        if susy:
            gam = 6 * yt ** 2 - 13 / 15 * g2[0] - 3 * g2[1] - 16 / 3 * g2[2]
        else:
            gam = 4.5 * yt ** 2 - 17 / 20 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2]
        return np.concatenate([da, [yt * gam / (16 * math.pi ** 2)]])
    return f


def run_up(sin2, alpha_s, mu_end, m_susy=1e3, m_q=None, two_loop=True, yt=YT_MZ):
    """a_i = alpha_i^-1 (GUT normalised, DR-bar above M_SUSY) at mu_end."""
    a = np.array([0.6 * (1 - sin2) * ALPHA_EM_INV, sin2 * ALPHA_EM_INV, 1 / alpha_s])
    z = np.concatenate([a, [yt]])
    k = 1.0 if two_loop else 0.0
    sb, sbb = _num(*susy_coefficients(mssm_chirals()))
    qb, qbb = _num(*susy_coefficients(mssm_chirals() + Q_PAIR))
    edges = [(math.log(M_Z), math.log(m_susy), False, SM_B, SM_BB, SM_CT)]
    if m_q is None or m_q >= mu_end:
        edges.append((math.log(m_susy), math.log(mu_end), True, sb, sbb, MSSM_CT))
    else:
        edges.append((math.log(m_susy), math.log(m_q), True, sb, sbb, MSSM_CT))
        edges.append((math.log(m_q), math.log(mu_end), True, qb, qbb, MSSM_CT))
    for t0, t1, susy, b, bb, ct in edges:
        if t1 <= t0:
            continue
        if susy and t0 == math.log(m_susy):
            z = z.copy()
            z[:3] -= np.array([0.0, 2.0, 3.0]) / (12 * math.pi)        # MS-bar -> DR-bar
            z[3] /= math.sin(math.atan(TAN_BETA))
        sol = solve_ivp(_rhs(susy, b, k * bb, k * ct), (t0, t1), z, rtol=1e-10, atol=1e-12)
        z = sol.y[:, -1]
    return z[:3]


def string_scale(a_str: float) -> float:
    return math.sqrt(4 * math.pi / a_str) * KAPLUNOVSKY


def needed_shift(m_susy=1e3, two_loop=True, ref=0):
    """(x, y, M_string): Delta_2 - Delta_1 and Delta_3 - Delta_2 at M_string needed by the
    measured couplings; alpha_string^-1 = a[ref] (ref = 0: Delta_1 = 0; ref = 'mean')."""
    ms = 4e17
    for _ in range(30):
        a = run_up(SIN2_EXP, ALPHA_S_EXP, ms, m_susy, two_loop=two_loop)
        a_str = a.mean() if ref == "mean" else a[ref]
        ms = string_scale(a_str)
    return a[1] - a[0], a[2] - a[1], ms


def low_energy(sin2, alpha_s):
    """(alpha_1^-1, alpha_2^-1, alpha_3^-1) at M_Z from alpha_em^-1 = 127.95."""
    return np.array([0.6 * (1 - sin2) * ALPHA_EM_INV, sin2 * ALPHA_EM_INV, 1 / alpha_s])


def needed_shift_low(m_susy=1e3, two_loop=True):
    """(x, y) as shifts of alpha_i^-1(M_Z): measured minus predicted (no thresholds), the
    convention of notes/astra-line11.md (alpha_em fixed, common part absorbed by g_string)."""
    s2, as_, _, _ = predict(m_susy, two_loop=two_loop)
    d = low_energy(SIN2_EXP, ALPHA_S_EXP) - low_energy(s2, as_)
    return d[1] - d[0], d[2] - d[1]


def predict(m_susy=1e3, m_q=None, two_loop=True):
    """(sin^2 theta_W, alpha_s, alpha_string^-1, M_string) with the three couplings meeting at
    M_string = g 5.27e17 GeV."""
    def res(v):
        s2, as_, lms = v
        ms = math.exp(lms)
        a = run_up(s2, as_, ms, m_susy, m_q, two_loop)
        return [a[0] - a[1], a[1] - a[2], lms - math.log(string_scale(a[1]))]
    s2, as_, lms = fsolve(res, [0.22, 0.2, math.log(4e17)], xtol=1e-12)
    ms = math.exp(lms)
    return s2, as_, run_up(s2, as_, ms, m_susy, m_q, two_loop)[1], ms


def q_scan(m_susy=1e3, n=29):
    """Predictions with the Q + Qbar pair at masses from M_SUSY to 1e17 GeV (log grid)."""
    return [(mq, *predict(m_susy, mq)[:2])
            for mq in np.logspace(math.log10(m_susy), 17, n)]


# ------------------------------------------------------------------ group theory of P2

# Dynkin index T(R) by dimension (only the representations present at P2); C(G) adjoint.
T_BY_DIM = {
    "SU(2)": {2: F(1, 2), 3: F(2)},
    "SU(3)": {3: F(1, 2), 6: F(5, 2), 8: F(3)},
    "SU(4)": {4: F(1, 2), 6: F(1), 15: F(4)},
    "SO(8)": {8: F(1), 28: F(6)},
}
C_ADJ = {"SU(2)": 2, "SU(3)": 3, "SU(4)": 4, "SO(8)": 6}


def factor_name(rank: int, n_pos: int) -> str:
    return {(1, 1): "SU(2)", (2, 3): "SU(3)", (3, 6): "SU(4)", (4, 12): "SO(8)"}[(rank, n_pos)]


def b_from_fields(fields, names, k_y=None):
    """N = 1 one-loop b_a = -3 C(G_a) + sum over chiral multiplets of T_a(R) * (dim of the rest),
    and b_Y = sum Y^2 dim / k_Y (default k_Y = 5/3)."""
    k_y = F(5, 3) if k_y is None else k_y
    out = []
    for i, nm in enumerate(names):
        b = F(-3 * C_ADJ[nm])
        for f in fields:
            if f.dims[i] > 1:
                b += T_BY_DIM[nm][f.dims[i]] * int(np.prod([x for j, x in enumerate(f.dims)
                                                             if j != i])) * f.n
        out.append(b)
    out.append(sum(F(f.y) ** 2 * int(np.prod(f.dims)) * f.n for f in fields) / k_y)
    return out


def cartan_type(roots, form):
    """Dynkin type of a simple root system (list of root vectors, bilinear form): simple roots
    from a generic linear functional, Cartan matrix, then the classification by (rank, #roots,
    branching)."""
    rs = [np.asarray(r, float) for r in roots]
    rng = np.random.default_rng(0)
    w = rng.normal(size=len(rs[0]))
    pos = [r for r in rs if r @ w > 0]
    simple = [r for r in pos
              if not any(np.allclose(r, p + q) for p in pos for q in pos)]
    n = len(simple)
    cm = np.array([[2 * (a @ form @ b) / (b @ form @ b) for b in simple] for a in simple])
    deg = [(np.abs(cm[i]) > 1e-9).sum() - 1 for i in range(n)]
    nr = len(rs)
    if nr == n * (n + 1):
        name = f"A{n}"
    elif nr == 2 * n * (n - 1) and max(deg) == 3:
        name = f"D{n}"
    elif n in (6, 7, 8) and nr == {6: 72, 7: 126, 8: 240}[n]:
        name = f"E{n}"
    else:
        name = f"?{n}/{nr}"
    return name, n, cm


def components(roots, form):
    """Connected components (simple factors) of a root system: alpha ~ beta if (alpha, beta) != 0.
    """
    rs = [np.asarray(r, float) for r in roots]
    parent = list(range(len(rs)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(len(rs)):
        for j in range(i):
            if abs(rs[i] @ form @ rs[j]) > 1e-9:
                parent[find(i)] = find(j)
    groups: dict = {}
    for i in range(len(rs)):
        groups.setdefault(find(i), []).append(rs[i])
    return list(groups.values())


def sector_gauge(roots, form, shift, k: int):
    """Simple factors of the roots alpha with k (shift . alpha) integral, each as
    (type, rank, roots)."""
    sel = [r for r in roots if abs(k * (r @ form @ shift) - round(k * (r @ form @ shift))) < 1e-9]
    out = []
    for c in components(sel, form):
        name, rank, _ = cartan_type(c, form)
        out.append((name, rank, c))
    return out
