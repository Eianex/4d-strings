# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-m70two: M70 with its hidden SU(6) broken to SU(2) instead of SU(3) (report build-m70two.md)

window : before any vacuum: 1/alpha asked by the brake of SU(2) and SU(3), and 1/alpha left by three light families of E6 (two loops)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m70two.py <command>
"""
import sys

import build_sixthree as Z
import numpy as np
from scipy.optimize import brentq

G, Q = Z.G, Z.Q
B0 = np.array([33 / 5, 1, -3]); BB = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])                          # MSSM
D0, DD = np.array([2 / 5, 0, 1]), np.array([[8 / 75, 0, 32 / 15], [0, 0, 0], [4 / 15, 0, 34 / 3]])                                     # one pair D + Dc
L0, LL = np.array([3 / 5, 1, 0]), np.array([[9 / 25, 9 / 5, 0], [3 / 5, 7, 0], [0, 0, 0]])                                              # one more pair of doublets


def grav(x, N, P=1.0):
    """gravitino (GeV) of one hidden SU(N) at level one below two copies of our forces; P = the rebate; and the hidden scale"""
    M, a = G.scale(x)[1], np.pi * x / N; return P * M**3 / Q.MP**2 * np.exp(-a) * 2 * a / np.sqrt(x / 4 / np.pi), M * (P * np.exp(-a)) ** (1 / 3)


def asked(m, N, P=1.0): return brentq(lambda x: np.log(grav(x, N, P)[0] / m), 1.5, 90)


def loops(x, ms, mf, nd=3, nl=2):
    """1/alpha (hypercharge / (5/3), weak, colour) at the string for nd pairs D and nl pairs of doublets at ms: one loop, and with the second loop of the pairs and of the known part above ms"""
    M = G.scale(x)[1]; one = G.bare(x, ms, mf) / np.array([5 / 3, 1, 1]); t = np.log(M / ms); b, bb = B0 + nd * D0 + nl * L0, BB + nd * DD + nl * LL; one_ = one - (nd * D0 + nl * L0) * t / 2 / np.pi
    def second(b, bb):
        y0 = one + B0 * t / 2 / np.pi; y = y0.copy(); n = 400; d = np.zeros(3)
        for _ in range(n): k = -bb @ (1 / y) / 8 / np.pi**2; y = y + t / n * (-b / 2 / np.pi + k); d += t / n * k
        return d
    return one_, one_ + second(b, bb) - second(B0, BB)


def window():
    print("1/alpha asked by the brake, two copies of ours, rebate P = 1, prefactor 1; then with prefactor 3 and 1/3")
    for N in (2, 3): print("  SU(%d)" % N, {f"{m:.0e}": [round(asked(m, N, p), 1) for p in (1, 3, 1 / 3)] for m in (1e6, 1e7, 1e8)}, "; hidden scale (GeV; over the string)", {f"{m:.0e}": [f"{(h := grav(asked(m, N), N)[1]):.0e}", f"{h / G.scale(asked(m, N))[1]:.0e}"] for m in (1e6, 1e8)})
    print("  SU(2) with a rebate, gravitino 1e7:", {p: round(asked(1e7, 2, p), 1) for p in (1, .1, .01, 1e-3)})
    print("three light families of E6 (three D, two more pairs of doublets at the superpartner scale), nothing else: 1/alpha fixed by hypercharge alone, and the three at that point; one and two loops")
    for ms in (1e6, 1e7, 1e8):
        for nm, mf in (("gauginos 3 TeV", 3e3), ("1/20", ms / 20)):
            r = []
            for i in (0, 1): x = brentq(lambda x, i=i: loops(x, ms, mf)[i][0] - x, 4, 60); r.append((round(x, 1), np.round(loops(x, ms, mf)[i], 1).tolist()))  # noqa: B023
            print(f"   {ms:.0e} {nm}", *r, "; SU(2) asks", round(asked(ms, 2), 1))
        print("     without them, one loop", round(brentq(lambda x: loops(x, ms, 3e3, 0, 0)[0][0] - x, 4, 60), 1))  # noqa: B023


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); globals()[sys.argv[1]](*sys.argv[2:])
