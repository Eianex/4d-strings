# ruff: noqa: E501
r"""core-signcount: does the sign of (light fermion states - light boson states) say which directions open?

A closed direction of length L in a flat world of D dimensions; one loop, free fields, s = N_f - N_b.
  1. phases round the circle   2. which strength is held   3. steepest path   4. counts of the strings
  5. M50: count against its own bulk energy, compared with the stored exact integral   6. known particles
Reads data/core_m50.txt (stored energies of M50); builds no string.  Output: data/core_signcount.txt
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/core_signcount.py [path of core_m50.txt]
"""

import itertools
import math
import re
import sys
from pathlib import Path

import mpmath as mp
import nosusy_torus as N
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import kn

ok = []


def check(name, good):
    ok.append(bool(good))
    print(f"  [{'ok' if good else 'FAIL'}] {name}")


def weight(D, x):
    """sum cos(2 pi n x)/n^D over zeta(D): energy of a boson with phase x over that of a periodic boson."""
    return mp.re(mp.polylog(D, mp.expjpi(2 * x))) / mp.zeta(D) if D > 2 else 1 - 6 * x + 6 * x * x


print("1. phase round the circle: energy relative to a periodic boson (which is negative)")
for D in (2, 4, 5, 10):
    w = [weight(D, mp.mpf(1) / k) for k in (1, 2, 3, 6)]
    a, b = 1 - mp.mpf(2) ** (1 - D), 1 - mp.mpf(3) ** (1 - D)
    check(f"D = {D}: phases 1, 1/2, 1/3, 1/6 give {[mp.nstr(x, 5) for x in w]} = 1, -a, -b/2, ab/2",
          max(abs(u - v) for u, v in zip(w, (1, -a, -b / 2, a * b / 2), strict=True)) < 1e-9)
    print(f"      one periodic + two turned by 1/2: {mp.nstr(w[0] + 2 * w[1], 5)};  + three by 1/3: {mp.nstr(w[0] + 3 * w[2], 5)}")
check("D = 2, one side: 1/24 times those weights = 1/24, -1/48, -1/72, 1/144",
      all(abs(weight(2, sp.Rational(1, k)) / 24 - v) == 0 for k, v in
          ((1, sp.Rational(1, 24)), (2, -sp.Rational(1, 48)), (3, -sp.Rational(1, 72)), (6, sp.Rational(1, 144)))))

print("2. n closed directions of length L, d = D - n left; energy in Planck units of d dimensions")
d, n = sp.symbols("d n", positive=True)
D = d + n
frame = n * d / (d - 2)  # held in D: M_d^(d-2) grows as L^n, energy divided by M_d^d
bulk, cas = n, n - D
print(f"  held in d: bulk L^({bulk}), Casimir L^({sp.simplify(cas)})")
print(f"  held in D: bulk L^({sp.factor(sp.simplify(bulk - frame))}), Casimir L^({sp.factor(sp.simplify(cas - frame))})")
check("bulk term: exponent n > 0 against -2 n/(d - 2) < 0, the push changes direction",
      sp.simplify(bulk - frame + 2 * n / (d - 2)) == 0)
check("Casimir with n = 1: -d(d - 1)/(d - 2), same direction as -d",
      sp.simplify((cas - frame).subs(n, 1) + d * (d - 1) / (d - 2)) == 0)
check("Casimir falls with L in both for d = 3..9, n = 1..7",
      all((cas - f).subs({d: i, n: j}) < 0 for i, j in itertools.product(range(3, 10), range(1, 8)) for f in (0, frame)))

print("3. steepest path of a positive bulk energy, strength free")
# (1/2)[R - 4/(d-2) (d phi_d)^2 - sum (d ln L_i)^2], V = exp(2 d phi_d/(d-2)) prod L_i
dphi, dlen = -(2 * d / (d - 2)) / (4 / (d - 2)), -1
dphiD = sp.simplify(dphi + n * sp.Rational(1, 2) * dlen)
planck = sp.simplify(dlen - sp.Rational(2) / (D - 2) * dphiD)
print(f"  per step: ln(length/string) {dlen}, ln g_D {sp.simplify(dphiD)}, ln(length/Planck_D) {sp.factor(planck)}")
check("shorter in string lengths, longer in Planck lengths of D, for every d and n: only D appears",
      sp.simplify(planck - 2 / (D - 2)) == 0)

print("4. counts (states), N_f - N_b")
so16_b, so16_f = 8 * 8 + 8 * (16 + 2 * 112), 8 * (16 * 16) + 8 * (2 * 128)
s10 = so16_f - so16_b
check(f"SO(16) x SO(16), D = 10: {so16_f} fermions, {so16_b} bosons, s = {s10}", (so16_f, so16_b, s10) == (4096, 1984, 2112))
print("  supersymmetric E8 x E8 or SO(32), D = 10: 8 x 504 = 4032 of each, s = 0; bosonic D = 26: 24 x 24 = 576 bosons, s = -576")
kb = {"graviton": 2, "photon": 2, "gluons": 16, "W": 6, "Z": 3, "Higgs": 1}
kf = {"quarks": 6 * 3 * 4, "charged leptons": 3 * 4}
nb, nf = sum(kb.values()), sum(kf.values())
print(f"  known particles, D = 4: bosons {nb}, fermions {nf} + neutrinos 6 (Majorana) or 12 (Dirac): s = {nf + 6 - nb} or {nf + 12 - nb}")
print("  graviton, photon, three neutrinos: s = 2 or 8;  graviton and photon alone: s = -4")

print("5. M50: V(size) = [bulk energy x volume + Casimir of the 2112]/3; turned pieces are constant")
root = Path(__file__).resolve().parents[1]
text = Path(sys.argv[1] if len(sys.argv) > 1 else root / "data/core_m50.txt").read_text()
stored = {(float(a), float(b)): float(c) for a, b, c in re.findall(r"T = (-?[\d.]+)\+([\d.]+)j: V_torus ([\d.]+)", text)}
norms = {}
for a, b in itertools.product(range(-9, 10), repeat=2):
    norms[a * a + a * b + b * b] = norms.get(a * a + a * b + b * b, 0) + 1
S = sum(p * q * r / (i + j + k) ** 5 for (i, p), (j, q), (k, r) in itertools.product(norms.items(), repeat=3) if 0 < i + j + k)
A = .5 * 725.967 / (2 * math.pi) ** 4  # bulk energy of the ten-dimensional string times volume (4 pi^2 T)^3
# length^2 of the shortest vector 8 pi^2 T/sqrt(3); -(N_b - N_f)/2 Gamma(5)/pi^5 sum 1/|w|^10
C = s10 / 2 * 24 / math.pi**5 * S * (4 * math.pi**2) ** 3 / (8 * math.pi**2 / math.sqrt(3)) ** 5
H = math.sqrt(3) / 2


def exact(t, n=24, top=2.5):
    """energy of SO(16) x SO(16) on the torus at B = 0; beyond tau2 = top the massless level with its whole momentum tower"""
    inner = N.energy(1j * t, n, n, top, limit=0, gap=1e30)  # nothing beyond the cut
    tower = np.array(sorted(norms.items()), float)
    tail = quad(lambda y: ((tower[:, 1] * np.exp(-np.pi * y * tower[:, 0] / (t * H))).sum()) ** 3 / y**3, top, np.inf)[0]
    return (inner - s10 * tail) * -.5 / (2 * math.pi) ** 4


print("   area T   bulk    Casimir   sum      stored exact (B = -1/2, B = 0)   exact with the momentum tower in the tail (B = 0)")
miss = []
for t in (1.1258, 1.3856, 1.7321, 2.2, 2.8):
    e = [stored.get((b, t), float("nan")) for b in (-.5, 0.)]
    v = A * t**3 + C / t**2
    x = exact(t)
    miss.append(v / x - 1)
    print(f"   {t:.4f}  {A * t**3:.4f}  {C / t**2:.4f}   {v:.4f}   {e[0]:.4f}  {e[1]:.4f}   {x:.4f}  ({100 * miss[-1]:+.2f} %)")
check("integral stable under more nodes and another cut (1e-4)", all(abs(exact(t, 32, 2.) / exact(t) - 1) < 1e-4 for t in (1.7321, 2.8)))
check("the two terms approach the exact energy as the size grows, below 0.1 % at the largest", miss == sorted(miss, reverse=True) and abs(miss[-1]) < 1e-3)
turn = (2 * C / 3 / A) ** .2
print(f"  4D strength held: the fermion push equals the bulk pull at T = {turn:.2f} (circle radius {math.sqrt(2 * turn / math.sqrt(3)):.2f} string lengths); above it the bulk pulls inwards")
line = [stored[-.5, t] for t in (.8660, .8833, .9526, 1.1258, 1.3856, 1.7321)]
check("stored exact energy only grows with size: inwards at held 4D strength", line == sorted(line))
ten = [v / t**6 for v, t in zip(line, (.8660, .8833, .9526, 1.1258, 1.3856, 1.7321), strict=True)]
check("same numbers at held 10D strength (divide by volume squared) only fall: outwards", ten == sorted(ten, reverse=True))

print("6. our world with one closed direction, periodic, Newton's constant of 3D held; lengths in micrometres")
K = np.arange(1, 400)
HC, LAM = 1.973269804e5, 2.24e3 ** 4  # micro-eV micrometre; (2.24 meV)^4 in micro-eV^4


def cas4(m, L):
    """minus the energy density of one real boson; m in micro-eV, L in micrometres"""
    x = L / HC
    if m == 0:
        return math.pi**2 / 90 / x**4
    return 2 * m**4 / (4 * math.pi**2) * float((kn(2, K * m * x) / (K * m * x) ** 2).sum())


m2, m3 = math.sqrt(7.5e-5) * 1e6, math.sqrt(2.5e-3) * 1e6
worlds = {"no neutrinos": [], "Majorana, lightest 0": [(2, 0.), (2, m2), (2, m3)], "Dirac, lightest 0": [(4, 0.), (4, m2), (4, m3)]}


def VE(L, nu, sign=1, lam=LAM):
    return (lam - 4 * cas4(0, L) + sign * sum(g * cas4(m, L) for g, m in nu)) / L**2


grid = [10 ** (k / 100) for k in range(-100, 301)]
found = {}
for lam, tag in ((LAM, "measured energy"), (0., "energy zero")):
    for name, nu in worlds.items():
        for sign, per in ((1, "periodic"), (-1, "antiperiodic*")):
            if not nu and sign < 0:
                continue
            up = [VE(b, nu, sign, lam) < VE(a, nu, sign, lam) for a, b in itertools.pairwise(grid)]
            cuts = [round(grid[i], 1) for i in range(1, len(up)) if up[i] != up[i - 1]]
            found[tag, name, sign] = (up[0], cuts, up[-1])
            print(f"  {tag}, {name}, {per}: {'opens' if up[0] else 'closes'} at 0.1, changes at {cuts}, {'opens' if up[-1] else 'closes'} at 1000")
print("  (energy zero, Dirac with one massless: s = 0 far away, a tie; the last sense there is rounding)")
print("  (* sign of the fermions reversed, full weight instead of 7/8: enough for the sense)")
r = found["measured energy", "no neutrinos", 1][1][0]
check(f"graviton and photon only: change at {r} um; by hand (12 pi^2/90 / Lambda)^(1/4) = {HC * (12 * math.pi**2 / 90 / LAM) ** .25:.1f} um",
      abs(r / (HC * (12 * math.pi**2 / 90 / LAM) ** .25) - 1) < .03)
check("reversing the phase of the fermions reverses the short-distance sense", found["measured energy", "Majorana, lightest 0", 1][0] and not found["measured energy", "Majorana, lightest 0", -1][0])
print(f"{sum(ok)} of {len(ok)} checks passed")
