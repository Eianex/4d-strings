# ruff: noqa: E501, E741, N803, N806
r"""One relation between forces, d and lepton masses, mu and the superpartner scale when the neutral number J1 is of order one (task relations-6).

kappa = k_Y / k_2, colour and weak force at the same level.  c = (- (1 + kappa), 1, 1) is the combination of (colour, weak, Y) that loses the axion; a = (5 - 3 kappa) / 6, d = - (1 + 3 kappa) / 6, m = 3 (kappa - 1) / 2:
  charges   sum_a c_a A_a = a N_u + d N_d + N_e + m x(mu) + sum_pairs w_p x_p - 2 r t                                             (N_f: charge of det Y_f; w = -k at kappa = 5/3)
  exact     pi sum c / alpha + ln(g2^2/gs^2) - 3 (1 + kappa)/2 ln(g3^2/gs^2) = 3 (5 + kappa)/2 ln(M_s/p) + a ln det Yu + d ln det Yd + ln det Ye + m ln(mu/M_s) - ln J          at p >= m_S, mu(p) running
  J = mu^m det Yu^a det Yd^d det Ye  prod_p m_p^(w_p)     of the values at M_s, masses in units of M_s; gs = string coupling, M_s = 5.27e17 GeV gs, so that the three couplings are gs at M_s when J = 1.
      Up to numbers and powers of gs, J is holomorphic and neutral under every broken charge.
Functions: check (charge identity in fractions), need (ln J that the measured forces ask for), alpha3 (alpha_3(M_Z) if J = 1; the reserved number), split (superpartners at different masses), programme (extra pairs that meet all three forces and J = 1), orders (W of order 2^a 3^b).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (data/relations6.json)
"""

import itertools
import json
import sys
from fractions import Fraction as Fr
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import relations_rg as rg  # noqa: E402
from triangle import B, string_mass  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data"
FIELD = {"Q": (Fr(1), Fr(3, 2), Fr(1, 6)), "u": (Fr(1, 2), Fr(0), Fr(4, 3)), "d": (Fr(1, 2), Fr(0), Fr(1, 3)), "L": (Fr(0), Fr(1, 2), Fr(1, 2)), "e": (Fr(0), Fr(0), Fr(1)), "H": (Fr(0), Fr(1, 2), Fr(1, 2))}


def exponents(kappa):
    c = (-(1 + kappa), 1, 1)
    w = {p: sum(x * Fr(y) for x, y in zip(c, b, strict=True)) / 2 for p, b in B.items() if p in "QudLe8W"}
    return c, (5 - 3 * kappa) / 6, -(1 + 3 * kappa) / 6, 3 * (kappa - 1) / 2, w


def check(draws=300, seed=1):
    """The identity for random charges, 1 to 6 families, any kappa, class t of W: the difference is zero before any anomaly condition; returns the coefficient of t."""
    rng = np.random.default_rng(seed)
    f = lambda: Fr(int(rng.integers(-40, 41)), int(rng.integers(1, 7)))  # noqa: E731
    for _ in range(draws):
        n, kappa, t = int(rng.integers(1, 7)), Fr(int(rng.integers(1, 30)), 3), f()
        c, a, d, m, w = exponents(kappa)
        q = {k: [f() for _ in range(n)] for k in "QudLe"}
        hu, hd = f(), f()
        A = [Fr(0)] * 3
        for k, v in [*q.items(), ("H", [hu, hd])]:
            for x in v:
                A = [y + z * (x - t / 2) for y, z in zip(A, FIELD[k], strict=True)]                       # fermion charge x - t/2
        A = [A[0] + 3 * t / 2, A[1] + 2 * t / 2, A[2]]                                                      # gauginos
        pairs = [(str(rng.choice(list("QudLe8W"))), f()) for _ in range(4)]
        for p, x in pairs:
            A = [y + Fr(z) / 2 * (x - t) for y, z in zip(A, B[p], strict=True)]                            # pair with mass charge x
        s = {k: sum(v) for k, v in q.items()}
        N = {"u": s["Q"] + s["u"] + n * hu - n * t, "d": s["Q"] + s["d"] + n * hd - n * t, "e": s["L"] + s["e"] + n * hd - n * t}
        left = sum(x * y for x, y in zip(c, A, strict=True))
        # with n families the Higgs charges enter as 1 - n (exponents); equal for the two doublets only if n (kappa - 1) / 2 is used for both
        right = a * N["u"] + d * N["d"] + N["e"] + (1 - n * a) * hu + (1 - n * (d + 1)) * hd + sum(w[p] * (x - t) for p, x in pairs)
        rest = (left - right) / t if t else None
        assert (1 - n * a) == (1 - n * (d + 1)) == 1 + n * (3 * kappa - 5) / 6
        if n == 3:
            assert 1 - n * a == m
        # what is left is a pure multiple of t: gauginos 3 c3 + 2 c2 and the - t/2 of every fermion and Yukawa
        if t:
            assert rest == Fr(3, 2) * c[0] + 1 - Fr(1, 2) - Fr(1, 2) + n * (a + d + 1) - n * sum(x * sum(FIELD[k][i] for k in "QudLe") for i, x in enumerate(c)) / 2, (rest, n, kappa)
    return draws


def classes(kappa, n=3):
    """Coefficients (x of mu, y of t) in x mu = y t for the exact class identity with every other mass from W."""
    c = (-(1 + kappa), 1, 1)
    a = (5 - 3 * kappa) / 6
    y = Fr(3, 2) * c[0] + n * (a - (1 + 3 * kappa) / 6 + 1) - n * sum(x * sum(FIELD[k][i] for k in "QudLe") for i, x in enumerate(c)) / 2
    return 1 + n * (3 * kappa - 5) / 6, -y


# ---------------------------------------------------------------- numbers
def low(p, a3=0.1180):
    """1/alpha (GUT-normalised hypercharge, weak, colour) in the DR scheme and ln det Y (u, d, e) at p, Standard Model, two loops as relations_rg.low."""
    a = np.array([1 / 59.01, 1 / 29.59, a3])
    y = np.array([rg.MASS[k] for k in "ude"]) / 174.1

    def f(_, z):
        g2, w = z[:3], np.exp(z[3:]).reshape(3, 3) ** 2
        t = w.sum(1)
        s = 3 * t[0] + 3 * t[1] + t[2]
        dg = 2 * g2**2 * (rg.S1 / rg.LOOP + (rg.S2 @ g2 - rg.SU * t[0] - rg.SD * t[1] - rg.SE * t[2]) / rg.LOOP**2)
        d = [1.5 * (w[0] - w[1]) + s - 17 / 20 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2], 1.5 * (w[1] - w[0]) + s - g2[0] / 4 - 9 / 4 * g2[1] - 8 * g2[2], 1.5 * w[2] + s - 9 / 4 * (g2[0] + g2[1])]
        return np.r_[dg, np.concatenate(d) / rg.LOOP]
    z = solve_ivp(f, (0, log(p / rg.MZ)), np.r_[4 * pi * a, np.log(y).ravel()], rtol=1e-9, atol=1e-11).y[:, -1]
    return 4 * pi / z[:3] - np.array([0, 2, 3]) / 12 / pi, z[3:].reshape(3, 3).sum(1)


def need(ms, big, kappa=5 / 3, tb=10.0, a3=0.1180, kahler=False):
    """ln J that forces and masses ask for at p = mu = m_S.  kahler: mu not from W, so it is no factor of J and only its running counts."""
    a, det = low(ms, a3)
    g = 4 * pi / a
    al, d, m = (5 - 3 * kappa) / 6, -(1 + 3 * kappa) / 6, 3 * (kappa - 1) / 2
    gs = (big / 5.27e17) ** 2                                                         # gs^2 = (M_s / 5.27e17 GeV)^2
    sb, cb = tb / sqrt(1 + tb**2), 1 / sqrt(1 + tb**2)
    left = pi * (5 / 3 * a[0] + a[1] - (1 + kappa) * a[2]) + log(g[1] / gs) - 1.5 * (1 + kappa) * log(g[2] / gs)
    x = log(big / ms)
    return float(1.5 * (5 + kappa) * x - (0 if kahler else m * x) + al * (det[0] - 3 * log(sb)) + d * (det[1] - 3 * log(cb)) + det[2] - 3 * log(cb) - left)


def error(kappa=5 / 3, each=1.0986, eps=0.4):
    """Order-one coefficients (three masses of each determinant and mu, in quadrature) and an error eps in each 1/alpha (three signs, in quadrature)."""
    al, d, m = (5 - 3 * kappa) / 6, -(1 + 3 * kappa) / 6, 3 * (kappa - 1) / 2
    return each * sqrt(3 * al**2 + 3 * d**2 + 3 + m**2), pi * eps * sqrt(2 + (1 + kappa) ** 2)


def meeting(ms, x):
    """One loop: scale M_U where 1/alpha_2 + 1/alpha_Y = (8/3)/alpha_3 without extra pairs, from the data; and M_U = M_s (mu/M_s)^(1/10) (det Ye/det Yd)^(1/10), what ln J = 0 gives (mu = m_S, determinants at M_s from relations5)."""
    from relations5 import dets
    from triangle import target
    big = string_mass(x)
    _, D, E = dets()
    return [float(f"{v:.3g}") for v in (big, big * exp(-target(big, ms)[0] / 10), big * exp((-log(big / ms) + D - E) / 10))]


def alpha3(ms, x, shift=0.0):
    """alpha_3(M_Z) for which ln J = shift; None if none between 0.04 and 0.9."""
    f = lambda a: need(ms, string_mass(x), a3=a) - shift  # noqa: E731
    grid = np.r_[0.05:0.40:0.01]
    v = [f(a) for a in grid]
    for i in range(len(grid) - 1):
        if v[i] * v[i + 1] < 0:
            return round(brentq(f, grid[i], grid[i + 1]), 4)
    return None


def split():
    """One loop: change of ln J (kappa = 5/3, mu from W) for one e-fold more in the mass of one superpartner alone, p fixed far above."""
    from triangle import PARTNERS
    c = np.array([-8 / 3, 1, 1])
    out = {k: round(float(-c @ np.array([float(z) for z in b]) / 2), 3) for k, b in PARTNERS.items()}
    out["higgsino"] = round(out["higgsino"] + 1, 3)                                                       # mu itself is a factor of J
    return out


def programme(ms, x, light="", kinds="QudLe8W", cap=None):
    """One loop, kappa = 5/3: least sum of logarithms of extra pairs that meet the forces at given x (three equations: k, l and the size of 1/alpha), and ln J that they leave.  light: pairs at m_S besides (then mu is from K and no factor of J)."""
    from triangle import KL, target
    big = string_mass(x)
    T = target(big, ms)
    from relations3_forces import INV, MZ, SM
    r2 = INV[1] - SM[1] * log(big / MZ) / 2 / pi - 25 / 6 * log(big / ms) / 2 / pi
    lx = log(big / ms)
    for p in light:
        T = T - lx * np.array([float(z) for z in KL[p]])
        r2 -= B[p][1] * lx / 2 / pi
    A = [[float(KL[p][0]) for p in kinds], [float(KL[p][1]) for p in kinds], [float(B[p][1]) / 2 / pi for p in kinds]]
    s = linprog(np.ones(len(kinds)), A_eq=A, b_eq=[*T, r2 - x], bounds=(0, cap or lx * 3))
    if s.status:
        return None
    a, det = low(ms)
    return {"light": light, "x": x, "logs": {p: round(float(z), 1) for p, z in zip(kinds, s.x, strict=True) if z > 1e-6}, "ln J": round(float((0 if light else -lx) - 0.0 + det[2] - det[1] + np.array(A[0]) @ s.x), 1)}


def index(kappa=5 / 3):
    """Fields with mass from K at m_S (mu among them): nu = sum of -w over the extra pairs of that kind.  Forces with ln J = 0: nu = need(kahler) / ln(M_s/m_S).  Anomalies: (y - nu) t = 0."""
    out = []
    for ms, x in itertools.product((1e3, 3e3, 1e4, 1e7), (4, 8, 16, 24)):
        big = string_mass(x)
        out.append((ms, x, round(need(ms, big, kappa, kahler=True) / log(big / ms), 2), round(float(np.hypot(*error(kappa))) / log(big / ms), 2)))
    return out


def orders(top=72, most=6):
    """Z_N, N = 2^a 3^b.  (1) orders of the class t of W for which mu = 4 t is allowed in W or neutral, every pair from W, any number of families.  (2) for n families the dangerous operators that some solution allows, one class per kind, LLHuHu allowed, order of t = 3: mu from W, or mu and one d (Q) pair from K."""
    out, good = {}, [N for N in range(1, top + 1) if N == 1 or max(p for p in range(2, N + 1) if N % p == 0 and all(p % q for q in range(2, p))) < 4]
    for N in good:
        for t in range(N):
            out.setdefault(int(N // np.gcd(N, t)) if t else 1, set()).add(("W" if 3 * t % N == 0 else "") + ("K" if 4 * t % N == 0 else ""))
    left = {}
    for n, light in itertools.product(range(1, most + 1), ("mu from W", "mu and d from K", "mu and Q from K")):
        bad, number = set(), 0
        for N in (3, 6, 9, 18, 27):
            for t in (N // 3, 2 * N // 3):
                m = t if light == "mu from W" else 0
                for Q, L, hu in itertools.product(range(N), repeat=3):
                    if (2 * L + 2 * hu - t) % N:
                        continue
                    hd = (m - hu) % N
                    u, d, e = (t - hu - Q) % N, (t - hd - Q) % N, (t - hd - L) % N
                    # weak minus colour: n (3 Q + L) + mu - (2 n + 1) t + 2 t = 2 n Q + n u + n d - 2 n t + 3 t + pairs from K, each - t (b3 - b2)
                    k = {"mu from W": 0, "mu and d from K": 1, "mu and Q from K": -1}[light]
                    if (n * (3 * Q + L) + m - (2 * n - 1) * t - (n * (2 * Q + u + d) - (2 * n - 3) * t - k * t)) % N:
                        continue
                    number += 1
                    bad |= {name for name, v in {"QQQL": 3 * Q + L, "uude": 2 * u + d + e, "udd": u + 2 * d, "QdL": Q + d + L, "LHu": L + hu}.items() if (v - t) % N == 0}
        left[f"{n} families, {light}"] = [number, sorted(bad)]
    return {str(k): sorted(v) for k, v in out.items()}, left


def main():
    out = {"note": __doc__, "identity checked": check()}
    out["x mu = y t"] = {str(k): [str(z) for z in classes(k)] for k in (Fr(5, 3), Fr(8, 3), Fr(11, 3), Fr(17, 3), Fr(29, 3))}
    print(out["x mu = y t"], split())
    out["change of ln J per e-fold"] = split()
    rows = []
    for kahler, ms, x in itertools.product((False, True), (1e3, 3e3, 1e4, 1e5, 1e7), (4, 8, 16, 24)):
        rows.append({"mu from K": kahler, "m_S": ms, "x": x, "ln J asked": round(need(ms, string_mass(x), kahler=kahler), 1)})
    out["kappa = 5/3"] = rows
    for r in rows:
        print(r)
    out["error of ln J (coefficients, 0.4 in 1/alpha)"] = {str(k): [round(z, 1) for z in error(float(k))] for k in (Fr(5, 3), Fr(17, 3))}
    e = float(np.hypot(*error()))
    out["alpha_3"] = [{"m_S": ms, "x": x, "alpha_3 for ln J = 0, +e, -e": [alpha3(ms, x, s) for s in (0, e, -e)]} for ms, x in itertools.product((1e3, 3e3, 1e4), (4, 8, 16, 24))]
    print(out["error of ln J (coefficients, 0.4 in 1/alpha)"])
    for r in out["alpha_3"]:
        print(r)
    out["other kappa, x = 4, 8, 24"] = {str(k): {f"{ms:.0e}": [round(need(ms, string_mass(x), float(k)), 1) for x in (4, 8, 24)] for ms in (3e3, 1e7)} for k in (Fr(4, 3), Fr(5, 3), Fr(8, 3), Fr(11, 3), Fr(17, 3), Fr(29, 3))}
    print(json.dumps(out["other kappa, x = 4, 8, 24"]))
    out["m_S, x, M_s, M_U from the data, M_U if ln J = 0"] = [[ms, x, *meeting(ms, x)] for ms, x in itertools.product((1e3, 3e3, 1e4), (4, 8, 16, 24))]
    for r in out["m_S, x, M_s, M_U from the data, M_U if ln J = 0"]:
        print("M_U", r)
    out["m_S for ln J = 0"] = {x: float(f"{10 ** brentq(lambda z: need(10**z, string_mass(x)), 2, 6):.3g}") for x in (4, 8, 16, 24)}  # noqa: B023
    print("m_S", out["m_S for ln J = 0"])
    best = {}
    for x in (4, 8, 16, 24):
        best[x] = round(brentq(lambda k: need(3e3, string_mass(x), k), 1.2, 4), 3)  # noqa: B023
    out["kappa for J = 1 at 3 TeV"] = best
    print("kappa", best)
    out["pairs that meet the forces"] = [z for light in ("", "d", "Q") for x in range(2, 28, 2) if (z := programme(3e3, x, light))]
    for r in out["pairs that meet the forces"]:
        print(r)
    out["nu of the forces (m_S, x, nu, error)"] = {str(k): index(float(k)) for k in (Fr(5, 3), Fr(17, 3))}
    for k, v in out["nu of the forces (m_S, x, nu, error)"].items():
        print("nu, kappa", k, v)
    out["mu from W or K by order of t"], out["operators left at order 3, by families"] = orders()
    print(out["mu from W or K by order of t"], out["operators left at order 3, by families"])
    (DATA / "relations6.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
