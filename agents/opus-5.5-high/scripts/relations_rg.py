# ruff: noqa: E501
r"""The two charge identities as exact relations between couplings, masses and the proton operator, and what the measured numbers ask of them (task relations).

With X_f the wave function of the light field f, 8 pi^2/g_a^2 + C_a ln g_a^2 + sum T_a ln Z = 8 pi^2 Re f_a - (3 C_a - sum T_a) ln(L/p).  The combination of E1 (electric - 8/3 colour) and that of E2 (weak - colour)
lose every Z in favour of physical masses and couplings, and every heavy pair in favour of J1, J2 (relations_point.py).  Below mu, p <= mu, everything in units of L (the scale where the three 1/g^2 are in the ratio 10/3 : 2 : 2):
  R1   pi (1/alpha_em - 8/(3 alpha_3))(p) + ln g2^2 - 4 ln g3^2 = 9 ln(L/p) + ln(det Ye/det Yd) - ln J1
  R2   2 pi (1/alpha_2 - 1/alpha_3)(p) + 2 ln g2^2 - 3 ln g3^2  = 3 ln(mu/p) + ln K - ln(det Yu det Yd) - ln J2            K = Tr k1 [k2, k3] of Q Q Q L, k in units 1/L
mu from K instead (no mu in W): R1K with 10 ln(L/p) in place of 9 and J1K = J1/mu;  R2K with 4 ln(L/p) in place of 3 ln(mu/p) and J2K = J2/mu^4  (Z of the Higgs pair set to one at L, left out).
Checks: (1) both sides run alike in the supersymmetric Standard Model with complex 3 x 3 matrices, two loops for the gauge couplings; (2) table of ln J1, ln J2 asked by the measured couplings.
Run: python FILE OUT.json
"""

import json
import sys
from math import log, pi

import numpy as np
from scipy.integrate import solve_ivp

B1, B2 = np.array([33 / 5, 1, -3]), np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])
CU, CD, CE = np.array([26 / 5, 6, 4]), np.array([14 / 5, 6, 4]), np.array([18 / 5, 2, 0])
S1, S2 = np.array([41 / 10, -19 / 6, -7]), np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
SU, SD, SE = np.array([17 / 10, 3 / 2, 2]), np.array([1 / 2, 3 / 2, 2]), np.array([3 / 2, 1 / 2, 0])
LOOP, MZ = 16 * pi**2, 91.1876
MASS = {"u": [1.27e-3, 0.619, 171.7], "d": [2.90e-3, 0.055, 2.89], "e": [0.486570161e-3, 0.1027181359, 1.74624]}      # GeV at MZ, arXiv:0712.1419, table of running masses


def mssm(g, yu, yd, ye):
    """(d g^2, one-loop part of d ln g^2, gammas {field: matrix or number}); d ln Z = - gamma, d ln det Y = sum of gammas."""
    h = lambda m: m @ m.conj().T  # noqa: E731
    g2, tr = g**2, lambda m: float(np.trace(m).real)
    t = [tr(h(y)) for y in (yu, yd, ye)]
    one = 2 * g2 * B1 / LOOP
    dg = g2 * (one + 2 * g2 * (B2 @ g2 - CU * t[0] - CD * t[1] - CE * t[2]) / LOOP**2)
    i = np.eye(3)
    a1, a2, a3 = g2
    gm = {"Q": h(yu) + h(yd) - (8 / 3 * a3 + 3 / 2 * a2 + a1 / 30) * i, "u": 2 * h(yu.T) - (8 / 3 * a3 + 8 / 15 * a1) * i, "d": 2 * h(yd.T) - (8 / 3 * a3 + 2 / 15 * a1) * i,
          "L": h(ye) - (3 / 2 * a2 + 3 / 10 * a1) * i, "e": 2 * h(ye.T) - 6 / 5 * a1 * i, "Hu": 3 * t[0] - 3 / 2 * a2 - 3 / 10 * a1, "Hd": 3 * t[1] + t[2] - 3 / 2 * a2 - 3 / 10 * a1}
    return dg, one, {k: z / LOOP for k, z in gm.items()}


def running(rng):
    """Largest |d (left - right) / d ln p| of R1 and R2 for random matrices: with the one-loop d ln g^2 in the logarithms (exact at this order) and with the whole one; and the size of one side."""
    worst, size = np.zeros((2, 2)), np.zeros(2)
    for _ in range(20):
        g = rng.uniform(0.5, 1.2, 3)
        y = [rng.uniform(0.1, 1) * (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) / 3 for _ in "ude"]
        dg, one, gm = mssm(g, *y)
        tr = {k: float(np.trace(z).real) if np.ndim(z) else float(z) for k, z in gm.items()}
        inv = -dg / g**4 * 4 * pi                                             # d(1/alpha)
        det = {"u": tr["Q"] + tr["u"] + 3 * tr["Hu"], "d": tr["Q"] + tr["d"] + 3 * tr["Hd"], "e": tr["L"] + tr["e"] + 3 * tr["Hd"]}
        mu, k = tr["Hu"] + tr["Hd"], 3 * tr["Q"] + tr["L"]
        for n, dl in enumerate((one, dg / g**2)):
            r1 = pi * (5 / 3 * inv[0] + inv[1] - 8 / 3 * inv[2]) + dl[1] - 4 * dl[2] - (-10 + mu + det["e"] - det["d"])          # above mu: 10 ln(L/p) + ln mu
            r2 = 2 * pi * (inv[1] - inv[2]) + 2 * dl[1] - 3 * dl[2] - (-4 + k + 4 * mu - det["u"] - det["d"])                      # above mu: 4 ln(L/p) + 4 ln mu
            worst[n] = np.maximum(worst[n], [abs(r1), abs(r2)])
        size = np.maximum(size, [abs(-10 + mu + det["e"] - det["d"]), abs(-4 + k + 4 * mu - det["u"] - det["d"])])
    return {"one loop in the logarithms": worst[0].tolist(), "two loops in the logarithms": worst[1].tolist(), "size of one side": size.tolist()}


def low(p):
    """Couplings and ln det of the Standard Model at p: two loops for the gauge couplings, one for the diagonal Yukawas; y = m / 174.1 GeV."""
    a = np.array([1 / 59.01, 1 / 29.59, 0.1180])
    y = np.array([MASS[k] for k in "ude"]) / 174.1

    def f(_, z):
        g2, w = z[:3], np.exp(z[3:]).reshape(3, 3) ** 2
        t = w.sum(1)
        s = 3 * t[0] + 3 * t[1] + t[2]
        dg = 2 * g2**2 * (S1 / LOOP + (S2 @ g2 - SU * t[0] - SD * t[1] - SE * t[2]) / LOOP**2)
        d = [1.5 * (w[0] - w[1]) + s - 17 / 20 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2], 1.5 * (w[1] - w[0]) + s - g2[0] / 4 - 9 / 4 * g2[1] - 8 * g2[2], 1.5 * w[2] + s - 9 / 4 * (g2[0] + g2[1])]
        return np.r_[dg, np.concatenate(d) / LOOP]
    z = solve_ivp(f, (0, log(p / MZ)), np.r_[4 * pi * a, np.log(y).ravel()], rtol=1e-9, atol=1e-11).y[:, -1]
    return 4 * pi / z[:3], z[3:].reshape(3, 3).sum(1)


def asked(ms, lam, tb=10.0, kappa=None):
    """ln J of the four relations at p = mu = m_S; KAPPA: size of each entry of Q Q Q L in units 1/L (None: K left out)."""
    a, det = low(ms)
    sb, cb = tb / (1 + tb**2) ** 0.5, 1 / (1 + tb**2) ** 0.5
    du, dd, de = det[0] - 3 * log(sb), det[1] - 3 * log(cb), det[2] - 3 * log(cb)
    g = 4 * pi / a
    left1 = pi * (5 / 3 * a[0] + a[1] - 8 / 3 * a[2]) + log(g[1]) - 4 * log(g[2])
    left2 = 2 * pi * (a[1] - a[2]) + 2 * log(g[1]) - 3 * log(g[2])
    x = log(lam / ms)
    k = 3 * log(kappa) if kappa else 0.0
    return {"R1, mu in W": 9 * x + de - dd - left1, "R1K, mu from K": 10 * x + de - dd - left1, "R2, mu in W": k - du - dd - left2, "R2K, mu from K": 4 * x + k - du - dd - left2, "det Yu Yd": du + dd, "det Ye/Yd": de - dd}


def main(out):
    res = {"running": running(np.random.default_rng(0)), "asked": []}
    print(json.dumps(res["running"]))
    for lam in (1.3e18, 2e16):
        for ms in (1e3, 3e3, 1e5, 1e7, 1e9, 1e11):
            # the largest QQQL that the proton allows: kappa/(M m_S) 2.7e-3 <= 1e-31 GeV^-2 (reports/local-wide2-chosen.md), at most 1
            kap = min(1.0, 1e-31 / 2.7e-3 * lam * ms)
            r = asked(ms, lam, kappa=kap) | {"L": lam, "m_S": ms, "kappa allowed": kap}
            z = asked(ms, lam, kappa=None)
            r["kappa if J2K = 1"] = float(np.exp(-z["R2K, mu from K"] / 3))
            res["asked"].append(r)
            print({k: round(v, 1) if abs(v) > 0.05 and abs(v) < 1e4 else float(f"{v:.1e}") for k, v in r.items()})
    for name, key, slope in (("mu in W", "R1, mu in W", 9), ("mu from K", "R1K, mu from K", 10)):
        res["L if J1 = 1, " + name] = {f"{ms:.0e}": float(1.3e18 * np.exp(-asked(ms, 1.3e18)[key] / slope)) for ms in (1e3, 3e3, 1e5, 1e7, 1e9, 1e11)}
        print("L where J1 = 1,", name, {k: f"{v:.1e}" for k, v in res["L if J1 = 1, " + name].items()})
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
