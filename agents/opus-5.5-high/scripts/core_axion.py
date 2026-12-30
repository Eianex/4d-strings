# ruff: noqa: E501, E741
r"""CORE-74: the axion of step three  (report core-axion.md, R12160 to R12179)

order  : least k for which k times the class of W is neutral, for the right side alone (every string with the right turn (1,1,2)/6 on E6) and for the plane roots one by one
phases : M56: 12 stored sets, the set of 27 values, the set of 21, daughter 110 left out.  Phases of the values, minus broken forces, plus the universal one; order of the symmetry of W left;
         shortest neutral product of values and conjugate values that fixes each further phase (exact integer programme), its size, and the mass it gives
light  : what the hidden condensate leaves of the universal axion: coupling to colour and to light for a hidden group of number C (symbolic, with random family charges as a check)
numbers: decay constant, mass, photon coupling, order of protection asked, effects of the whole angle, angle and inflation scale for dark matter
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_axion.py <command>
"""
import sys

import numpy as np

MP, CHI = 2.435e18, .0755**4                       # reduced Planck mass, GeV; QCD susceptibility (75.5 MeV)^4, arXiv:1511.02867
UNIT, G = 1.94e17, (4 * np.pi / 17.5)**.5          # convention of core_m56: a value is 0.317 g sqrt(X) in units of 1.94e17 g GeV


def order():
    from sixth_shifts_right import PLANE, R
    from sympy import Matrix
    from sympy.matrices.normalforms import smith_normal_form
    rows = np.array([np.r_[np.round(R @ np.linalg.pinv(BASE()))[i], np.eye(3)[a]] for a, p in enumerate(PLANE) for i in p]).astype(int)
    def inside(t):
        A, B = Matrix(rows.tolist()), Matrix(np.vstack([rows, t]).tolist())
        f = lambda m: sorted(abs(int(x)) for x in smith_normal_form(m).diagonal() if x)      # noqa: E731
        return f(A) == f(B)
    z = np.zeros(rows.shape[1] - 3, int)
    for nm, v in (("W", (1, 1, 1)), ("plane 1", (1, 0, 0)), ("plane 2", (0, 1, 0)), ("plane 3", (0, 0, 1)), ("plane 1 - plane 2", (1, -1, 0)), ("plane 1 - plane 3", (1, 0, -1))):
        print(nm, "least k with k times its class neutral:", next((k for k in range(1, 40) if inside(np.r_[z, np.array(v) * k])), "none"))


def BASE():
    from sixth_shifts_right import R
    for i in range(1, len(R)):                      # six simple roots: any six that generate the 72
        r = np.random.default_rng(i).permutation(len(R))[:6]
        B = R[r]
        if np.linalg.matrix_rank(B) == 6:
            y = R @ np.linalg.pinv(B)
            if np.abs(y - np.round(y)).max() < 1e-9:
                return B
    raise ValueError


def shortest(C, on, X, w):
    """successive shortest integer vectors z (values and conjugate values) with sum z p = 0 and right momentum w times that of W, independent of the earlier ones; exact"""
    from core_hidden56 import relations
    from scipy.optimize import Bounds, LinearConstraint, milp
    from sympy import Matrix
    n, R = len(on), relations(C.M.P[on])
    d, pin = len(R), np.linalg.pinv(R)
    V = np.c_[C.M.k, C.M.h][on]
    m = len(C.rows)
    A = np.c_[V.T, -V.T, C.rows[:, C.w:].T]
    U = np.linalg.svd(np.c_[A, C.goal[C.w:]], full_matrices=False)
    U = U[0][:, U[1] > 1e-8].T
    K = np.linalg.svd(R)[2][d:]                     # z in the row space of R
    cons = [LinearConstraint(U @ A, w * U @ C.goal[C.w:] - 1e-6, w * U @ C.goal[C.w:] + 1e-6), LinearConstraint(np.c_[K, -K, np.zeros((len(K), m))], -1e-7, 1e-7)]
    out, Y = [], []
    cost = np.r_[np.ones(2 * n), np.zeros(m)]
    while len(out) < (d if w == 0 else 1):
        ker = np.array(Matrix(Y).nullspace() if Y else np.eye(d, dtype=int).tolist(), dtype=object).reshape(-1, d)
        best = None
        for u in ker:
            u = np.array([float(x) for x in u])
            u = u / np.abs(u[np.abs(u) > 0]).min()
            c = pin @ u
            extra = [] if w else [LinearConstraint(np.r_[c, -c, np.zeros(m)][None], 1e-3, np.inf)]
            q = milp(cost, constraints=cons + extra, integrality=np.ones(2 * n + m), bounds=Bounds(np.r_[np.zeros(2 * n), -np.full(m, 60)], 60), options={"time_limit": 120})
            if q.x is not None and (best is None or q.fun < best[0] - .5):
                best = q.fun, np.round(q.x[:n] - q.x[n:2 * n]).astype(int), q.status
            if w:
                break
        if best is None:
            return out, "none found"
        z = best[1]
        assert np.abs(z @ C.M.P[on]).max() < 1e-5
        Y.append([int(round(t)) for t in z @ pin])
        out.append((int(round(best[0])), float(np.prod((.317 * G * np.sqrt(X))**np.abs(z))), best[2]))
    return out, "complete"


def phases(only=None):
    import json

    from core_charm56 import Case
    from core_forces import load
    C = Case()
    S = [(f"set {i}", {int(k): v for k, v in q["X"].items()}) for i, q in enumerate(q for q in load("core_forces_51.json")["sets"] if q["deg"] == 4 and q["X"])]
    J = load("core_m56.json")
    S += [("27 values", {int(k): v for k, v in J["the same with F to 4 fields solved (coefficients 1): [miss at 1e10, X, miss by m_S, proton]"][1].items()}), ("21 values", {int(k): v for k, v in J["no lone F term to 8 fields"]["X"].items()})]
    f = C.lattice(range(len(C.M.P)))
    print("whole string: least k with k W neutral under every symmetry of the couplings:", next(k for k in range(1, 30) if C_order(C, k)), "; W itself reachable by products of the 310 fields:", f(C.goal))
    out = {}
    for nm, X in S:
        if only and nm != only:
            continue
        on = sorted(X)
        x = np.array([X[i] for i in on])
        r = int(np.linalg.matrix_rank(C.M.P[on], tol=1e-6))
        g = C.lattice(on)
        k = next((k for k in range(1, 200) if g(k * C.goal)), 0)
        a, sa = shortest(C, on, x, 0)
        b, sb = shortest(C, on, x, 1) if k == 1 else ([], "forbidden")
        m = 1e8
        V = [m * m * MP**2 * s for _, s, _ in a]
        o = {"values": len(on), "broken forces": r, "phases left with the universal one": len(on) + 1 - r, "order of the symmetry of W": k, "neutral products: fields": [t[0] for t in a], "their size": [float(f"{t[1]:.0e}") for t in a], "search": sa,
             "least product with the charge of W": b[0][:2] if b else sb, "weakest push over 1e-10 chi (log10)": round(float(np.log10(min(V) / CHI / 1e-10)), 1), "not proved shortest": sum(t[2] != 0 for t in a + b)}
        out[nm] = o
        print(nm, json.dumps(o), flush=True)


def C_order(C, k):
    """is k W in the span of the right roots alone (no field)?"""
    from asym_planes_scan import basis
    B = basis(C.rows)
    y = k * C.goal @ np.linalg.pinv(B)
    return np.abs(y @ B - k * C.goal).max() < 1e-6 and np.abs(y - np.round(y)).max() < 1e-5


def light():
    import sympy as s
    C, n = s.symbols("C n", positive=True)
    # W turns by psi = phi / C; R charge 2 psi / 2 for W = 2.  phi: angle of the hidden force at level 1; colour and weak at level 1, k_Y = 5/3
    psi = 1 / C
    N = 1 - 3 * psi                                  # colour: gluinos (T = 3) and no net quark phase
    E = s.Rational(8, 3) - 2 * psi + 2 * psi         # light: charged wino pair and charged higgsino pair, opposite phases
    print("colour N =", s.factor(N), " light E =", E, " E/N =", s.factor(E / N))
    for c in (6, 5, 4, 3):
        print("   C =", c, "N", N.subs(C, c), "E/N", s.factor(E / N).subs(C, c) if c != 3 else "no coupling to gluons")
    # check: random charges with Yukawas in W, mu of the charge of W (mass from K), B term neutral; masses diagonal
    rng = np.random.default_rng(0)
    from fractions import Fraction as F
    worst = 0
    for _ in range(200):
        r = lambda: F(int(rng.integers(-30, 31)), int(rng.integers(1, 7)))            # noqa: E731
        c = int(rng.integers(3, 8)) if _ else 6
        hu = r()
        hd = -hu                                      # superfield charges, W has 2
        n3, e = F(3), F(2) + (hu - 1) + (hd - 1)      # gluinos; wino pair + higgsino pair
        for _g in range(3):
            q, l = r(), r()
            u, d, ee = 2 - q - hu, 2 - q - hd, 2 - l - hd
            n3 += F(1, 2) * (2 * (q - 1) + (u - 1) + (d - 1))
            e += 3 * (F(4, 9) * (q + u - 2) + F(1, 9) * (q + d - 2)) + (l + ee - 2)
        # vev phases: v_u v_d neutral, so after moving the phase of hu alone (a hypercharge turn) nothing is left
        nn, ek = 1 - n3 / c, F(8, 3) - e / c
        # physical: remove the charges carried by the quark masses through hu, hd: hypercharge invariance makes them cancel
        worst = max(worst, abs(nn - (1 - F(3, c))), abs(ek - F(8, 3)))
    print("200 random sets of family charges: largest difference with the formulas", worst)


def numbers():
    for x in (17.5, 25):
        Fa = MP / x / (2 * np.pi * 2**.5)
        for C in (None, 6, 5):
            N = 1 if C is None else 1 - 3 / C
            en = 8 / 3 / N
            f = Fa / N
            m = 5.691e-6 * 1e12 / f
            gg = (en - 1.92) / 137.036 / 2 / np.pi / f
            print(f"1/alpha {x}: period/2pi of the universal axion {Fa:.2e} GeV;", "no hidden condensate" if C is None else f"C = {C}", f"; f_a {f:.2e} GeV, mass {m * 1e9:.3f} neV = {m / 4.1357e-15 / 1e3:.0f} kHz, E/N {en:.2f}, photon coupling {gg:.1e} / GeV")
    print("least push allowed 1e-10 chi =", f"{CHI * 1e-10:.1e} GeV^4")
    for m in (3e3, 1e5, 1e7, 1e8, 1e9):
        for nm, M in (("Planck", MP), ("string 5.3e17 g", 5.27e17 * G)):
            w = m * MP**2 / M**3
            V0 = m * m * MP**2
            k = np.log(V0 / (CHI * 1e-10)) / -np.log(w)
            V3 = V0 * w**3
            print(f"gravitino {m:.0e} GeV, unit {nm}: W/M^3 {w:.1e}; push with symmetry of order 3 {V3:.1e} GeV^4, over the allowed {V3 / CHI * 1e10:.0e}, mass {V3**.5 / 1.57e16 * 1e9:.1e} eV; order asked {k:.1f}")
    print("gravitino mass allowed by order 3, Planck unit:", f"{(CHI * 1e-10 * MP)**.2:.1f} GeV;  string unit:", f"{(CHI * 1e-10 * (5.27e17 * G)**9 / MP**8)**.2:.2f} GeV")
    for s in (.05, .1, .27, .5):
        for m in (1e7, 1e9):
            print(f"values of size {s}: a term of W with n values, pushed by a gravitino of {m:.0e}, is harmless from n =", int(np.ceil(np.log(m * (UNIT * G)**3 / (CHI * 1e-10)) / -np.log(s))))
    print("effects with the whole angle, exp(-2 pi / alpha), which no symmetry of the right side forbids: push m^2 M_P^2 exp(-2 pi x) over the allowed; second number with the product of values of charge -A/12 of M56, 4e-15")
    for x in (17.5, 21, 25, 30):
        print("   1/alpha", x, "action", round(2 * np.pi * x), {f"{m:.0e}": tuple(f"{m * m * MP**2 * np.exp(-2 * np.pi * x) / CHI * 1e10 * k:.0e}" for k in (1, 4e-15)) for m in (3e3, 1e7, 1e8, 1e9)})
    print("angle that gives all the dark matter (own estimate, factor 2 or so), and the ceiling of the expansion rate in inflation (Planck 2018 X, eq. 89)")
    for f, m, qcd in ((1.57e16, 3.63e-19, 1), (3.13e16, 1.82e-19, 1), (1.57e16, 4.1e-6, 0), (1.57e16, 2.7e4 * 1e-9, 0)):
        print(f"   f {f:.2e} GeV, mass {m * 1e9:.1e} eV: angle {relic(f, m, qcd):.1e}", f"; H below {.86e7 * (f / 1e11)**.408:.1e} GeV" if qcd else "; pinned by the hidden force")


def relic(f, m, qcd):
    """initial angle for rho / s = 4.4e-10 GeV; mass (T / 150 MeV)^-4 above 150 MeV if it comes from QCD; radiation era"""
    from scipy.optimize import brentq
    g = lambda T: 106.75 if T > 100 else 70. if T > .3 else 25. if T > .15 else 10.75       # noqa: E731
    mT = lambda T: m * min(1, (T / .15)**-4) if qcd else m                                 # noqa: E731
    T = np.exp(brentq(lambda t: 3 * 1.66 * g(np.exp(t))**.5 * np.exp(2 * t) / 1.22e19 - mT(np.exp(t)), np.log(1e-3), np.log(1e13)))
    y = .5 * mT(T) * m * f * f / (2 * np.pi**2 / 45 * g(T) * T**3)
    return (4.4e-10 / y)**.5


if __name__ == "__main__":
    {"order": order, "phases": phases, "light": light, "numbers": numbers}[sys.argv[1]](*sys.argv[2:])
