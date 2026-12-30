# ruff: noqa: E501, E741
r"""core-seen24: what the axion of the graviton tells an observer in four dimensions  (report core-seen24.md, R14320 to R14329)

  sides     exact: content (left, right), spin level and first cost of the known closed strings; the two rules
              c_L - c_R = 12 (k_R - k_L)     tangent and normal parts of p1 come with the same coefficient
              c = 24 h on each side          the graviton is the first vibration of the line
  root      with a plain left side: 24 - 24 h = 12 k and h >= (D - 3) / (2 (k + D - 4)) leave k = 1, h = 1/2 only
  fermions  the same 12 read from the charges of the massless fermions of our strings: ratio r of the cubic sum to (sum p) p^2, c_L - c_R = 3 / r
  sizes     light, gravitational waves and tension, orders of magnitude
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_seen24.py   (under a minute)
"""
import time
from fractions import Fraction as F
from math import pi

import numpy as np


def ch2(charges):
    """normal part of the anomaly of complex fermions of these charges about the axis, in units of c1(N)^2"""
    return sum((F(q)**2 for q in charges), F(0)) / 2


def sides():
    print("1. sides")
    psi, spinor = [1], [F(1, 2)] * 4                                           # one side, D = 4: transverse psi, or the eight spinor fermions of the light cone
    assert ch2(psi) == ch2(spinor) == F(1, 2)
    print("   normal part of the right side, two writings:", ch2(psi), ch2(spinor))
    plain, spin = (F(24), 0, F(1)), (F(12), 1, F(1, 2))                        # content, spin level, first cost
    for name, L, R in (("bosonic", plain, plain), ("heterotic", plain, spin), ("type II", spin, spin)):
        assert L[0] - R[0] == 12 * (R[1] - L[1])
        assert all(c == 24 * h and 2 * h + k == 2 for c, k, h in (L, R))
        print(f"   {name:10s} left {L[0]}, right {R[0]}, coupling kappa = {(L[0] - R[0]) / 12}, tangent {(L[0] - R[0]) / 24}, normal {F(R[1] - L[1], 2)}")
    print("   ceiling of D, plain side: 24 / 1 + 2 =", 24 + 2, "; side with a spin fermion per direction: 12 / (3/2) + 2 =", F(12) / F(3, 2) + 2)
    for D in (10, 6, 4):
        print(f"   D = {D}: left inside {26 - D}, right inside {12 - F(3, 2) * (D - 2)}, left - right {24 - 12}")


def root():
    print("2. root: allowed spin levels k of the right side, left side plain")
    for D in range(4, 11):
        h = lambda k: F(D - 3) / (2 * (k + D - 4))  # noqa: B023, E731        # least cost of a vector of SO(D - 2) at level k; 1/(2k) in D = 4
        gap = lambda k: (24 - 12 * k) - 24 * h(k)  # noqa: B023, E731          # content left by the axion minus the least content
        step = [F(n, 100) for n in range(1, 401)] if D == 4 else [F(n) for n in range(1, 5)]
        ok = [k for k in step if gap(k) >= 0]
        assert ok == [1] and gap(F(1)) == 0
        assert all(gap(k) * (k + D - 4) == -12 * (k - 1) * (k + D - 5) for k in step)
        print(f"   D = {D}: k = {ok[0]}, cost {h(F(1))}, right content {24 * h(F(1))}; roots 1 and {5 - D}")
    k = F(3)
    print(f"   cost 1/6 for the spin itself (k = 3 in D = 4): left - right = {24 - 24 / (2 * k)} against 12 k = {12 * k}: excluded")


def read(P, n):
    """ratio r with sum n (p.t)^3 = r (A.t) t^2 for every t; A = sum n p.  None if A = 0"""
    A = n @ P
    t = np.random.default_rng(3).normal(size=(12, P.shape[1]))
    c, l = np.array([n @ (P @ x)**3 for x in t]), np.array([(A @ x) * (x @ x) for x in t])
    if np.abs(A).max() < 1e-6:
        return None, float(np.abs(c).max())
    r = c @ l / (l @ l)
    return r, float(np.abs(c - r * l).max() / np.abs(l).max())


def fermions(limit=25.):
    print("3. fermions: left - right read from the massless fermions, 3 / r")
    import core_m50 as M
    orb, pairs = M.lines()
    order = np.random.default_rng(24).permutation(len(pairs))
    t0, seen, none, worst = time.time(), {}, 0, 0.
    todo = [("M50", [])] + [(int(i), [np.array([orb[pairs[i][0]][0], orb[pairs[i][1]][0]]) / 3]) for i in order[:30]]
    for name, As in todo:
        if time.time() - t0 > limit:
            break
        fer = M.split(M.spectrum(As))[1]
        r, bad = read(np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer], float))
        worst = max(worst, bad)
        if r is None:
            none += 1
        else:
            seen[name] = 3 / r
    v = np.array(list(seen.values()))
    print(f"   no supersymmetry, M50 and daughters of one line: {len(seen) + none} strings, {len(seen)} readable, {none} with zero sum of charges; 3 / r from {v.min():.9f} to {v.max():.9f}; worst failure {worst:.1e}")
    assert np.abs(v - 12).max() < 1e-6 and worst < 1e-6


def sizes():
    print("4. sizes")
    al, E = 1 / 137.036, 8 / 3
    hbar, H0, Mp = 6.582e-25, 1.44e-42, 2.435e18
    print(f"   light around the line: (k_2 + k_Y) alpha / 2 = {E * al / 2:.2e} rad = {np.degrees(E * al / 2):.2f} degrees with k_2 + k_Y = 8/3")
    q = 2 * pi * 100 * hbar
    print(f"   gravitational waves of 100 Hz, axion turning once per age of the universe: q H0 / (4 pi^2 M_P^2) = {q * 2 * pi * H0 / (4 * pi**2 * Mp**2):.0e}")
    print(f"   tension: G mu = alpha k / (16 pi) = {1 / 25 / (16 * pi):.1e} with 1/alpha = 25; limit 1.1e-7 (arXiv:1603.01275)")


if __name__ == "__main__":
    sides()
    root()
    fermions()
    sizes()
