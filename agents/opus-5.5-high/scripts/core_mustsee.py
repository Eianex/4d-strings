# ruff: noqa: E501, E741
r"""core-mustsee: what a world that obeys the chain of core-whole must and cannot contain  (report core-mustsee.md, R14540 to R14559)

The inner side enters only through its contents (22 left, 9 right), positive norms, separate energies and one vacuum.

light    : colour and weak representations a light elementary particle can have, level by level, and the least level that admits each one
hidden   : least share of each known particle that lies outside our three forces, for any level; contents left for the hidden side
m1       : M1 = 551D40AD725A, a string whose left side also turns: is there a known-like field with no extra charge?  (CORE_DATA = folder with the field file)
charge   : whole free charge at every mass: A (4/alpha_3 + 3/alpha_em) = 12 n, with A = level x alpha; string mass that follows
tower    : string mass and common mass of the first spinning copies, and the limiting temperature, from G and A
growth   : the limiting temperature read from exact state counts of 24 bosons and of 8 bosons + 8 fermions
dilaton  : photon over gluon strength of the tree-level dilaton
Representations in exact fractions; the running at one loop, no thresholds.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_mustsee.py <command> ...   (seconds)
"""
import json
import os
import sys
from fractions import Fraction as Q
from math import ceil, log, pi, sqrt
from pathlib import Path

import numpy as np
from core_tests import A2, A3, AY, B2, B3, BY, MZ, c3, dim3, ms

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
BSM, BSUSY = (BY, B2, B3), (11.0, 1.0, -3.0)          # one loop, hypercharge without the 5/3
KNOWN = {"Q": (3, 2, Q(1, 6)), "u": (3, 1, Q(2, 3)), "d": (3, 1, Q(1, 3)), "L": (1, 2, Q(1, 2)), "e": (1, 1, Q(1))}


def light():
    print("cost of colour (p, q) at level k: C/(k + 3), needs p + q <= k ; of weak spin j: j(j + 1)/(k + 2), needs 2 j <= k ; light means cost <= 1")
    for k in range(1, 8):
        col = [(dim3(p, q), str(c3(p, q) / (k + 3))) for p in range(k + 1) for q in range(p + 1) if 0 < p + q <= k and c3(p, q) <= k + 3]
        weak = [(d, str(Q(d * d - 1, 4) / (k + 2))) for d in range(2, k + 2) if Q(d * d - 1, 4) <= k + 2]
        print(f" level {k}: colour", ", ".join(f"{d} [{c}]" for d, c in sorted(col)), "| weak", ", ".join(f"{d} [{c}]" for d, c in weak))
    print("least level that admits each one (any hypercharge):")
    print("  colour", ", ".join(f"({p},{q}) dim {dim3(p, q)}: {max(p + q, ceil(c3(p, q) - 3))}" for p in range(6) for q in range(p + 1) if p + q and dim3(p, q) < 65))
    print("  weak  ", ", ".join(f"{d}: {max(d - 1, ceil(Q(d * d - 1, 4) - 2))}" for d in range(2, 9)))


def cost(c, w, y, k3, k2, ky):
    return (Q(4, 3) / (k3 + 3) if c == 3 else 0) + (Q(3, 4) / (k2 + 2) if w == 2 else 0) + y * y / ky


def hidden():
    print("the light electron asks k_Y >= 1.  Share outside our forces = 1 - cost:")
    for n, x in KNOWN.items():
        print(f"  {n}: least for any level {1 - cost(*x, 1, 1, Q(1))!s} ; levels (1, 1, 5/3) {1 - cost(*x, 1, 1, Q(5, 3))!s} ; levels (2, 2, 10/3) {1 - cost(*x, 2, 2, Q(10, 3))!s}")
    for k in (1, 2, 3, 10, 50):
        print(f"  level {k}: our forces fill {Q(8 * k, k + 3) + Q(3 * k, k + 2) + 1!s} of 22 ; left {float(21 - Q(8 * k, k + 3) - Q(3 * k, k + 2)):.2f}")


def m1():
    d = json.load(open(DATA / "a2cubed_551D40AD725A_fields.json"))
    G = np.array(d["gram"], float)
    r, y = np.array(d["sm roots a, b, w"]) / 432, np.array(d["6Y functional (6 q gram y / 432)"])
    B = np.vstack([r, y])
    P = np.linalg.solve(B @ G @ B.T, B @ G)
    seen = {}
    for f in d["fields"]:
        q = np.array(f["charge"]) / 432
        a, b, w = (round(float(2 * (v @ G @ q) / (v @ G @ v))) for v in r)
        Y = round(float(6 * q @ G @ y), 6)
        x = q - (P @ q) @ B
        t = (abs(a) + abs(b) > 0, w != 0, round(6 * Y))
        seen.setdefault(t, []).append(round(float(x @ G @ x), 6))
    print("rank", d["rank"], "; (colour, weak, 6Y): fields, least and largest squared length of the extra charge")
    for t, v in sorted(seen.items()):
        if any(t):
            print("  ", t, len(v), min(v), max(v))
    print("charged fields without extra charge:", sum(sum(1 for x in v if x < 1e-6) for t, v in seen.items() if any(t)))


def inv(M, b, mS):
    lo, hi = log(min(M, mS) / MZ), log(max(M / mS, 1))
    return [a - (s * lo + t * hi) / (2 * pi) for a, s, t in zip((AY, A2, A3), BSM, b, strict=True)]


def charge():
    print("n = k3/3 + (k2 + k_Y)/4 whole ; n = 1 is an extra force carrier ; A = 12 n / (4/alpha_3 + 3/alpha_em) at the string mass")
    for name, b, mS in (("known particles only", BSM, 1e3), ("superpartners at 1 TeV", BSUSY, 1e3), ("superpartners at 1e7 GeV", BSUSY, 1e7), ("superpartners at 1e10 GeV", BSUSY, 1e10)):
        for n in (1, 2, 3):
            A = .04
            for _ in range(200):
                x = inv(ms(A), b, mS)
                S = 4 * x[2] + 3 * (x[0] + x[1])
                A = 12 * n / S
            print(f"  {name}, n = {n}: 4/a3 + 3/aem = {S:.0f}, A = {A:.4f} = 1/{1 / A:.1f}, string mass {ms(A):.2e} GeV ; levels would be k3 {A * x[2]:.2f}, k2 {A * x[1]:.2f}, kY {A * x[0]:.2f}")
    for k in ((1, 1, Q(5, 3)), (1, 1, Q(17, 3)), (2, 2, Q(10, 3)), (1, 1, Q(3)), (1, 1, Q(7, 3)), (1, 1, Q(3, 2))):
        print("  levels", *k, ": n =", Q(k[0]) / 3 + (k[1] + k[2]) / 4)


def tower():
    print("G M_s^2 = A/8 ; first spinning copies M = 2 M_s, so G M^2 = A/2 ; limiting temperature M_s / (pi (2 + sqrt 2))")
    for A in (1 / 48, .04, 24 / 514, 1.0):
        print(f"  A = 1/{1 / A:.1f}: M_s {ms(A):.2e}, copies {2 * ms(A):.2e}, temperature {ms(A) / (pi * (2 + sqrt(2))):.2e} GeV")


def series(bos, fer, step, N):
    """coefficients of prod (1 + x^r)^fer / (1 - x^n)^bos, n = step, 2 step.. ; r = 1, 3, 5.. (half-integers when step = 2)"""
    c = [1] + [0] * N
    for n in range(step, N + 1, step):
        for _ in range(bos):
            for i in range(n, N + 1):
                c[i] += c[i - n]
    for n in range(1, N + 1, 2) if fer else ():
        for _ in range(fer):
            for i in range(N, n - 1, -1):
                c[i] += c[i - n]
    return c


def growth():
    # ln c(n) = a sqrt(n) - p ln n + const ; three points give a
    def slope(c, u, pts):
        M = np.array([[sqrt(n / u), -log(n / u), 1] for n in pts])
        return np.linalg.solve(M, [log(c[n]) for n in pts])[0]
    left = slope(series(24, 0, 1, 400), 1, (200, 300, 400))
    right = slope(series(8, 8, 2, 800), 2, (400, 600, 800))
    print(f"left {left:.3f} (4 pi = {4 * pi:.3f}) ; right {right:.3f} (4 pi / sqrt 2 = {4 * pi / sqrt(2):.3f}) ; M_s / temperature = (sum)/2 = {(left + right) / 2:.3f} (pi (2 + sqrt 2) = {pi * (2 + sqrt(2)):.3f})")


def dilaton():
    # shift every level/A by the same step d: 1/alpha_i -> 1/alpha_i + k_i d ; ln Lambda_3 -> ln Lambda_3 - (2 pi / b0) k3 d, b0 = 9 (three light quarks) to 7 (six); quark masses held fixed
    x = inv(ms(.04), BSM, 1e3)
    for n, r in (("levels (1, 1, 5/3)", 8 / 3), ("measured strengths at the string mass", (x[0] + x[1]) / x[2])):
        lo, hi = ((r / 137.04) * b / (2 * pi) for b in (7, 9))
        print(f"  {n}: d ln alpha_em / d ln Lambda = {lo:.3f} to {hi:.3f}")


if __name__ == "__main__":
    for name in sys.argv[1:]:
        print(f"== {name}")
        globals()[name]()
