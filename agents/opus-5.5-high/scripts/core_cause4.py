"""core-cause4: does a condensate prefer four large directions?

Part 1 recomputes the model of W. Yin, arXiv:2607.28615 (sizes L5 = t, L4 = L; units M_5 = 1).
Part 2 asks the same of a closed string, where the common strength is a field too.
Order-one coefficients are marked; nothing here builds a string.  Output: data/core_cause4.txt
"""

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

PI = np.pi
ok = []


def check(name, good):
    ok.append(bool(good))
    print(f"  [{'ok' if good else 'FAIL'}] {name}")


# ---------------------------------------------------------------- 1. Yin
AA, BB = (0.10, 0.15), (1e-12, -3e-12)
SWITCH = {
    "exp(-x)": (lambda x: np.exp(-x), lambda x: -np.exp(-x)),
    "exp(-x^2)": (lambda x: np.exp(-x * x), lambda x: -2 * x * np.exp(-x * x)),
    "1/(1+x^8)": (lambda x: 1 / (1 + x**8), lambda x: -8 * x**7 / (1 + x**8) ** 2),
}


def yin(L, t, scale=1.0, switch="exp(-x)", planck=True, a=AA, b=BB, dsb=1.0):
    """3D Einstein-frame energy times L0^-3.  planck: divide the condensate part by M4^2 = t."""
    s, ds = SWITCH[switch]
    W = WL = Wt = pos = 0.0
    for ai, bi in zip(a, b, strict=False):
        bi = bi * scale
        lam = (abs(bi) * np.exp(-ai * t)) ** (1 / 3)
        x = L * lam
        w = bi * np.exp(-ai * t)
        W += (1 - s(x)) * w
        WL += -ds(x) * x * w  # d/d ln L
        Wt += -ai * (1 - s(x)) * w - ds(x) * x * (-ai / 3) * w  # d/dt
        pos += dsb * s(x) * (8 * PI**2 / (ai * t)) ** 3  # N g4^2 = 8 pi^2 / (a t), tree level
    k = (2 * t) ** -1.5
    P, Pr, Pt = k * W, k * (WL - W), k * (Wt - 1.5 * W / t)  # e^rho P and its derivatives
    v4 = Pr**2 + 4 * t * t / 3 * Pt**2 - 4 * P**2
    return v4 / L**2 / (t if planck else 1) + pos / L**6


def yin_min(**kw):
    """Scan L at each t, then polish."""
    lam = (kw.get("scale", 1) * 1e-12) ** (1 / 3)
    best = None
    for t in np.linspace(15, 45, 61):
        for lnL in np.linspace(np.log(0.2 / lam), np.log(400 / lam), 300):
            v = yin(np.exp(lnL), t, **kw)
            if best is None or v < best[0]:
                best = (v, lnL, t)
    s0 = abs(best[0])
    r = minimize(
        lambda p: yin(np.exp(p[0]), p[1], **kw) / s0,
        best[1:],
        method="Nelder-Mead",
        options=dict(xatol=1e-9, fatol=1e-13, maxiter=4000),
    )
    return np.exp(r.x[0]), r.x[1], r.fun * s0


print("1. YIN'S MODEL, his numbers (published: L4 = 9.52e5, L5 = 27.47, V3 = -1.63e-46)")
ref = {}
for pl in (True, False):
    L, t, v = yin_min(planck=pl)
    ref[pl] = (L, t, v)
    print(
        f"  condensate {'divided by M4^2 = L5' if pl else 'as printed       '}: L4 = "
        f"{L:.3e}  L5 = {t:.2f}  V3 = {v:.3e}"
    )
L, t, v = ref[True]
check(
    "the published minimum comes back within 2 %",
    abs(L / 9.52e5 - 1) < 0.02 and abs(t / 27.47 - 1) < 0.02 and abs(v / -1.63e-46 - 1) < 0.02,
)
lam = [(abs(b) * np.exp(-a * t)) ** (1 / 3) for a, b in zip(AA, BB, strict=False)]
print(
    f"  L4 x Lambda = {L * lam[0]:.1f} and {L * lam[1]:.1f}; N g4^2 at 1/L5 = "
    + ", ".join(f"{8 * PI**2 / (a * t):.1f}" for a in AA)
)
W = sum(b * np.exp(-a * t) for a, b in zip(AA, BB, strict=False))
ads = np.sqrt((2 * t) ** 3 * t) / abs(W)
print(f"  curvature length of the 4D space = {ads:.1e} = {ads / L:.1e} x L4")
check(
    "the fourth direction is far shorter than the curvature length: at the longest "
    "distances the world has D = 3",
    ads / L > 1e6,
)
fac = [np.exp(a * t / 3) for a in AA]
print(
    f"  L4/L5 = {L / t:.3g}: hand-set prefactor gives {1e-12 ** (-1 / 3):.0f}, the "
    f"exponential only {fac[0]:.2f} and {fac[1]:.2f}"
)
print("  prefactors x      L4/L5     L4 x Lambda_1")
rat = []
for sc in (1, 1e3, 1e6, 1e9, 1e12):
    l2, t2, _ = yin_min(scale=sc)
    rat.append(l2 / t2)
    print(
        f"  {sc:8.0e}   {l2 / t2:10.3g}   {l2 * (1e-12 * sc * np.exp(-0.1 * t2)) ** (1 / 3):6.1f}"
    )
check("with prefactors of order one the hierarchy falls below 10", rat[-1] < 10)
for name in SWITCH:
    l2, t2, v2 = yin_min(switch=name)
    print(
        f"  crossover {name:10s}: L4 = {l2:.2e}, L4/L5 = {l2 / t2:.2e}, L4 x Lambda_1 = "
        f"{l2 * (1e-12 * np.exp(-0.1 * t2)) ** (1 / 3):.1f}"
    )
# one condensate only: V4 = |A|^2 e^{-2at}(4 a^2 t^2/3 + 4 a t)/(8 t^3) > 0
tt = np.geomspace(0.1, 1e3, 2000)
one = np.exp(-0.2 * tt) * (4 * 0.01 * tt**2 / 3 + 0.4 * tt) / (8 * tt**3)
check(
    "one condensate alone: positive, falls with L5 (and as 1/L4^2): everything opens, D = 5",
    (one > 0).all() and (np.diff(one) < 0).all(),
)

print("\n2. EINSTEIN FRAME: energy density of D dimensions, one circle L closed, d = D - 1")
print(
    "  constant energy goes as L^(-2/(d-2)); Casimir as L^(-d(d-1)/(d-2)); push = sign "
    "of the energy, in every D"
)
for d in (3, 4, 5, 9):
    print(
        f"  D = {d + 1:2d} -> {d}:  constant L^-{2 / (d - 2):.3g}   Casimir "
        f"L^-{d * (d - 1) / (d - 2):.3g}"
    )
print("  d = 2: exponent infinite, no Einstein frame: the comparison of 3 with 2 cannot be made")
rmax = (1 / (120 * PI**2 * 3.25e-47)) ** 0.25 * 1.97327e-16
print(
    f"  our world, photon + graviton against the measured vacuum energy: turning size "
    f"{rmax * 1e6:.1f} micron (hep-th/0703067: 14)"
)
check("14 micron", abs(rmax * 1e6 - 14) < 0.5)

print(
    "\n3. COLOUR AGAINST CASIMIR WITHOUT SUPERSYMMETRY, circle R, V_colour = -Lambda^4 "
    "(order one), Casimir 0.0788 per state"
)
z5 = sum(n**-5.0 for n in range(1, 4000))
cas = 3 * z5 / (4 * PI**2)
print(f"  Casimir = {cas:.4f} / (2 pi R)^4 per state; (Lambda R)^4 = exp(-8 pi/(b alpha(1/R)))")
print("  b      1/alpha=15     1/alpha=25     1/alpha needed for a tie (at least 2 dim G states)")
for nm, b, n in (("7  our colour", 7, 16), ("22 SO(8) alone", 22, 56), ("110 E8 alone", 110, 496)):
    r = [np.exp(-8 * PI * x / b) * (2 * PI) ** 4 / (n * cas) for x in (15, 25)]
    tie = b / (8 * PI) * np.log((2 * PI) ** 4 / (n * cas))
    print(f"  {nm:16s} {r[0]:.1e}      {r[1]:.1e}      {tie:.2f}")
    if b == 7:
        check(
            "our colour loses to the Casimir energy by more than 1e30 at 1/alpha = 25", r[1] < 1e-30
        )
x5 = 25.0  # 1/alpha at 2 pi R = 1 string length, fixed five-dimensional strength
rr = np.linspace(1, 6, 50)
q = np.exp(-8 * PI * x5 * rr / 7)
check("at fixed 5D strength the ratio only falls when the circle grows", (np.diff(q) < 0).all())

print(
    "\n4. SUPERSYMMETRIC HIDDEN FORCE IN A CLOSED STRING: W = exp(-c S) / eta(T)^(2p), "
    "K = -ln 2S - sum ln 2T_i"
)


def lneta(T):
    n = np.arange(1, 400)
    return -PI * T / 12 + np.log1p(-np.exp(-2 * PI * n * T)).sum()


def dlneta(T, h=1e-5):
    return (lneta(T + h) - lneta(T - h)) / (2 * h)


def vT(T, p, planes, cS):
    """Energy at fixed S over a constant.

    'planes' equal planes have exponent p; the others do not feel the force.
    """
    f = 1 + 4 * p * T * dlneta(T)
    return (
        np.exp(-4 * p * planes * lneta(T))
        / T**planes
        * ((2 * cS + 1) ** 2 - 3 + (3 - planes) + planes * f * f)
    )


def cs(x, b):  # c S = 3 x 2 pi/(b alpha), since W = Lambda^3
    return 6 * PI * x / b


grid = np.geomspace(1, 12, 1200)
for x, b in ((25, 18), (15, 18), (25, 90)):
    for p, pl in ((1, 3), (1, 1), (0.5, 1), (0.25, 1), (0, 1), (-0.5, 1)):
        val = np.array([np.log(vT(T, p, pl, cs(x, b))) for T in grid])
        i = int(val.argmin())
        where = (
            f"held at R^2 = {grid[i]:.2f}"
            if 0 < i < len(grid) - 1
            else ("held at R^2 = 1" if i == 0 else "OPENS")
        )
        print(f"  1/alpha {x}, b {b}: p = {p:5}, planes {pl}: {where}")
        if (x, b, p, pl) == (25, 18, 1, 3):
            check(
                "three planes, p = 1: held at the self-dual size while the force runs away", i == 0
            )
        if p in (0.5, 0.25):
            check("held near R^2 = 3/(pi p), about 1/p", abs(grid[i] * p * PI / 3 - 1) < 0.02)
        if p == 0:
            check(
                "p = 0 (plane never left still by a power of the turn): opens", i == len(grid) - 1
            )
r = minimize_scalar(
    lambda T: np.exp(-12 * lneta(T)) / T**3 * (3 * (1 + 4 * T * dlneta(T)) ** 2 - 3),
    bounds=(1.05, 2),
    method="bounded",
)
print(f"  limit where the dilaton term vanishes: R^2 = {r.x:.3f} (published 1.23)")
check("1.23", abs(r.x - 1.23) < 0.01)

print("\n5. WHICH WAY DOES ONE FORCE PUSH?  slopes d ln V at 1/alpha = 25, b = 18")
c = cs(25, 18)


def f1(y):
    return np.log(((2 * c * y + 1) ** 2) / y) - 2 * c * y  # y = S/S0, V ~ e^K |W|^2 (2cS+1)^2


h = 1e-5
slopeS = (f1(1 + h) - f1(1 - h)) / (2 * h)
sT = [
    (np.log(vT(np.exp(np.log(T) + h), 1, 1, c)) - np.log(vT(np.exp(np.log(T) - h), 1, 1, c)))
    / (2 * h)
    for T in (2.0, 4.0, 8.0)
]
print(f"  towards weaker force, d ln V / d ln S = {slopeS:.1f}")
print(
    "  size at fixed 4D strength, d ln V / d ln R^2 = "
    + ", ".join(f"{s:+.2f} (R^2 = {T:.0f})" for s, T in zip(sT, (2, 4, 8), strict=False))
)
print(
    f"  size at fixed 5D strength: S grows with R, d ln V / d ln R = {slopeS:.1f} + 2 x "
    f"(the line above): opens"
)
check(
    "same force: pulls in at fixed 4D strength, pushes out at fixed 5D strength",
    min(sT) > 0 and slopeS + 2 * max(sT) < 0,
)
Rb = brentq(
    lambda T: (
        2 * (np.log(vT(T * (1 + h), 1, 1, c)) - np.log(vT(T * (1 - h), 1, 1, c))) / (2 * h) + slopeS
    ),
    8,
    60,
)
print(
    f"  (the two pushes would tie at R^2 = {Rb:.0f}; there the threshold has eaten the "
    f"coupling: formula not valid)"
)
print(f"\n{sum(ok)} of {len(ok)} checks")
raise SystemExit(0 if all(ok) else 1)
