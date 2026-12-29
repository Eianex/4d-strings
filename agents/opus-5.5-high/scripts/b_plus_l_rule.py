# ruff: noqa: E501, E741
r"""One U(1) X that commutes with the Standard Model: proton, neutrinos and anomalies tied together  (task b-plus-l, step 1)

Imposed: three families with charges q u d l e, one light Higgs pair hu hd, every Yukawa neutral, N = 1 supersymmetry.
algebra(): identities for the charges of the operators and for the anomalies of the families, with sympy, for N families.
sets(): the smallest sets of extra pairs, chiral under X by one unit of the breaking charge, that cancel the anomalies of three families for X = B + L (mu neutral, no Green-Schwarz part).
forces(): one loop, no thresholds: those pairs at the breaking scale v in place of the three (1,2)_0 and six (1,1)_1/2 of M34, everything else as in M34 with one coloured pair at the string scale: largest m_S.
window(): one value v: mass of the neutrino and life of the proton (sizes heuristic).
Run: python FILE OUT.json [window]     (window: without the sets)
"""
import itertools
import json
import sys

import numpy as np
import sympy as sp
from a2cubed_5_proton import LIMIT
from m32_forces import bare, top
from scipy.optimize import linprog

KIND = {"Q": (1 / 3, 3, 2), "u": (8 / 3, 0, 1), "d": (2 / 3, 0, 1), "L": (1, 1, 0), "e": (2, 0, 0), "(1,2)_0": (0, 1, 0), "(1,1)_1/2": (1 / 2, 0, 0), "(3,1)_1/6": (1 / 6, 0, 1)}


def algebra():
    q, l, hu, hd, N = sp.symbols("q l h_u h_d N")
    u, d, e, n = -q - hu, -q - hd, -l - hd, -l - hu
    p, h = 3 * q + l, hu + hd
    F = sp.Rational
    ident = {
        "X(uude) = -X(QQQL) - 2 X(mu)": 2 * u + d + e + p + 2 * h,
        "X(QQ u+ e+) = X(QL u+ d+) = X(QQQL) + X(mu)": sp.Matrix([2 * q - u - e - p - h, q + l - u - d - p - h]).norm()**2,
        "X(QLd) = X(LLe) = X(LHu) - X(mu)": sp.Matrix([q + l + d - (l + hu) + h, 2 * l + e - (l + hu) + h]).norm()**2,
        "X(udd) = -X(QQQL) + X(LHu) - 2 X(mu)": u + 2 * d - (-p + (l + hu) - 2 * h),
        "X(uddLHu) = -X(QQQL) + 2 X(LHu) - 2 X(mu)": u + 2 * d + l + hu - (-p + 2 * (l + hu) - 2 * h),
        "one value S with u u d e S and N N S neutral: u d d L Hu is neutral": (u + 2 * d + l + hu).subs(l, sp.solve((2 * u + d + e) - 2 * n, l)[0]),
        "one value S with Q Q Q L S and N N S neutral: X(uddLHu) = -2 X(QQQL) - 2 X(mu)": (u + 2 * d + l + hu + 2 * p + 2 * h).subs(l, sp.solve(p - 2 * n, l)[0]),
        "colour anomaly (families, T = 1/2) = -N X(mu) / 2": N * (2 * q + u + d) / 2 + N * h / 2,
        "weak anomaly (families) = N X(QQQL) / 2": N * (3 * q + l) / 2 - N * p / 2,
        "Y^2 anomaly (families) = -N X(QQQL) / 2 - 4 N X(mu) / 3": N * (q / 6 + F(4, 3) * u + d / 3 + l / 2 + e) + N * p / 2 + F(4, 3) * N * h,
        "cubic and gravity anomaly with N of each family (h_u = h_d = 0)": sp.Matrix([(6 * q**3 + 3 * u**3 + 3 * d**3 + 2 * l**3 + e**3 + n**3).subs({hu: 0, hd: 0}), (6 * q + 3 * u + 3 * d + 2 * l + e + n).subs({hu: 0, hd: 0})]).norm()**2}
    # anomalies with one light Higgs pair; A = common Green-Schwarz part (levels 1, 1, k_Y).  D3, D2, DY = what the extra pairs must add (T = 1/2 and Y^2 traces)
    A, kY = sp.symbols("A k_Y")
    D3, D2, DY = A + N * h / 2, A - N * p / 2 - h / 2, kY * A + N * p / 2 + F(4, 3) * N * h - h / 2
    sol = sp.solve([3 * q + l - 2, hu, hd + 2], [q, hu, hd], dict=True)[0]                                   # p = 2, h = -2: the charges of E6
    ident["mu charged with h = -p = -2, N = 3, A = 0: three d pairs and two H pairs of charge -2"] = sp.Matrix([(D3 - F(1, 2) * 3 * -2), (D2 - F(1, 2) * 2 * -2), (DY - (3 * F(1, 3) * -2 + 2 * F(1, 2) * -2))]).subs({N: 3, A: 0}).subs(sol).norm()**2
    gs = sp.solve([D3.subs(N, 3), D2.subs(N, 3)], [A, l], dict=True)[0]
    ident["no chiral extras: A = -3 h / 2, p = -4 h / 3, u u d e = -2 h / 3 and k_Y = 1"] = sp.Matrix([gs[A] + F(3, 2) * h, (p + F(4, 3) * h).subs(gs), (2 * u + d + e + F(2, 3) * h).subs(gs), sp.simplify(DY.subs(N, 3).subs(gs) / h).subs(kY, 1)]).norm()**2
    a, b = sp.symbols("a b")                                              # charges of ~d and d of an extra pair of parity +
    ident["exchange of a d pair: X(QQ~d) + X(QLd) = X(QQQL) + X(mass)"] = (2 * q + a) + (q + l + b) - p - (a + b)
    ident["the same for (u e ~d)(u d d) and u u d e"] = (u + e + a) + (u + d + b) - (2 * u + d + e) - (a + b)
    return {k: str(sp.simplify(v)) for k, v in ident.items()}


def sets(most=(1, 2, 3, 3, 6, 3, 8, 4), total=10):
    """Signed numbers s_j of pairs with mass-term charge 2 s: weak -3, colour 0, sum y s = 3 (units of N X(QQQL) / 2 = 3)."""
    out = []
    names = list(KIND)
    for s in itertools.product(*[range(-m, m + 1) for m in most]):
        if not 0 < sum(map(abs, s)) <= total:
            continue
        y, w, c = (sum(a * KIND[k][i] for a, k in zip(s, names, strict=True)) for i in range(3))
        if w == -3 and c == 0 and abs(y - 3) < 1e-9:
            out.append({k: a for k, a in zip(names, s, strict=True) if a})
    minimal = [a for a in out if not any(b is not a and all(abs(a.get(k, 0)) >= abs(v) and a.get(k, 0) * v > 0 for k, v in b.items()) for b in out)]
    return sorted(minimal, key=lambda a: (sum(map(abs, a.values())), str(a)))


def miss(s, v, ms, kY, heavy=1, xs=None):
    """Least error of the forces: the set s at v; the X-neutral extra pairs of M34 free between m_S and the string scale, `heavy` of its 6 d pairs at the string scale."""
    best = (9e9, 0)
    free = [("d", 6 - heavy), ("(3,1)_1/6", 2), ("e", 2), ("L", 2), ("(1,2)_0", 6), ("(1,1)_1/2", 24 + 15 * .16)]
    M = np.array([KIND[k] for k, _ in free])
    B = sum(abs(a) * np.array(KIND[k]) for k, a in s.items())
    for x in np.arange(1, 40, 1.) if xs is None else xs:
        T, Tv = np.log(top(x) / ms) / 2 / np.pi, np.log(top(x) / max(v, ms)) / 2 / np.pi
        r = bare(x, ms) - x * np.array([kY, 1, 1]) - B * Tv
        z = linprog([0] * len(free) + [1], A_ub=np.c_[np.vstack([M.T, -M.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*((0, n * T) for _, n in free), (0, None)])
        best = min(best, (float(z.fun), float(x)))
    return best


def largest(s, v, kY, heavy=1):
    lo, hi = 3., 12.
    if miss(s, v, 1e3, kY, heavy)[0] > .5:
        return None
    while hi - lo > .1:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if miss(s, v, 10**m, kY, heavy)[0] < .5 else (lo, m)
    return round(float(lo), 1)


def window(kD, n, ms, g=.8, a=.25, c=1., ex=None):
    """One value v = a_v M_s (a_v = sqrt X): seesaw mass y^2 v_H^2 / (g v), y = g a^kD; proton: coefficient c g^2 a^n v / M_s^2 of u u d e, dressed by one loop, g^2 / 16 pi^2 / m_S.  ex: mass of the exchanged pair, order n of the other values."""
    Ms = 5.27e17 * g
    v = np.logspace(6, 17, 1101)
    m = (g * a**kD)**2 * 174.**2 / (g * v) * 1e9                          # eV
    C5 = c * g**2 * a**n * v / Ms / (ex or Ms)
    C6 = C5 * g**2 / 16 / np.pi**2 / ms
    lim = LIMIT
    tau = 2.4e34 * (lim / C6)**2
    i = np.argmin(abs(m - .05))
    return {"v for 0.05 eV": float(v[i]), "life of the proton there (years)": float(tau[i]), "largest v allowed by the proton": float(v[tau > 2.4e34].max()) if (tau > 2.4e34).any() else None, "life x (0.05 eV / m)^2 is constant": float(np.ptp(np.log(tau / m**2))) < 1e-6}


if __name__ == "__main__":
    out = {"identities (0 = holds)": algebra()}
    for k, v in out["identities (0 = holds)"].items():
        print(v, "|", k)
    S = [] if len(sys.argv) > 2 else sets()
    print(len(S), "minimal sets")
    out["sets"] = []
    for s in S:
        n = sum(abs(a) * (KIND[k][1] + 2 / 3 * KIND[k][2] - KIND[k][0]) for k, a in s.items())
        out["sets"].append({"set": s, "help": round(n, 2)})
    out["sets"].sort(key=lambda r: -r["help"])
    for r in out["sets"]:
        if sum(map(abs, r["set"].values())) <= 7 and not (r["set"].get("L", 0) * r["set"].get("(1,2)_0", 0) < 0):
            r["largest log10 m_S, by k_Y and v"] = {f"{kY:.2f}": {f"{v:.0e}": largest(r["set"], v, kY) for v in (1e10, 1e12, 1e14)} for kY in (5 / 3, 31 / 15, 7 / 3)}
            print(r, flush=True)
    if not S:
        del out["sets"]
    m34 = {"(1,2)_0": -3, "(1,1)_1/2": 6}
    out["M34 set"] = {f"{kY:.2f}": {f"{v:.0e}": largest(m34, v, kY) for v in (1e10, 1e12, 1e14)} for kY in (5 / 3, 31 / 15, 7 / 3)}
    print("M34 set", out["M34 set"])
    out["window"] = {}
    for nm, a in {"M34 set A, direct": dict(kD=2, n=2), "M34 set X, direct": dict(kD=2, n=4), "M34 set A, exchange of the pair at order 7": dict(kD=2, n=5, ex="7"), "M34 set X, exchange of the pair at order 6": dict(kD=2, n=5, ex="6"), "no suppression, direct": dict(kD=0, n=0)}.items():
        for ms in (1e5, 1e9, 1e11):
            b = dict(a)
            if "ex" in b:
                b["ex"] = 1.94e17 * .8 * .25**int(b["ex"])
            w = window(ms=ms, **b)
            out["window"][f"{nm}, m_S {ms:.0e}"] = w
            print(nm, f"{ms:.0e}", w)
    json.dump(out, open(sys.argv[1], "w"), indent=0)
