"""One loop: what the octet and weak triplet left by a single 24 do to the forces, and how many
whole SU(5) multiplets may stay below the string scale.

Between their common mass m and the unification scale they add (0, 2, 3) to (b1, b2, b3).  Whole
pairs 5 + 5b (10 + 10b) add (1, 1, 1) (3, 3, 3) above their mass.  Supersymmetry from 3 TeV.  Two
loops and string thresholds are not included.  String scale at level 3:
5.27e17 GeV * g_10d with 1/alpha_unified = 3 / alpha_string (as in m26_forces.py).
Run: python su5su2_forces.py
"""

import numpy as np

MZ, SUSY = 91.19, 3000.0
START = np.array([59.0, 29.57, 8.47])
SM, MSSM, REST = np.array([4.1, -19 / 6, -7]), np.array([6.6, 1, -3]), np.array([0, 2, 3.0])


def inverse(scale, m, pairs=0.0, mass=1.0):
    out = START - SM / (2 * np.pi) * np.log(SUSY / MZ) - MSSM / (2 * np.pi) * np.log(scale / SUSY)
    out = out - REST / (2 * np.pi) * max(np.log(scale / max(m, SUSY)), 0)
    return out - pairs / (2 * np.pi) * max(np.log(scale / mass), 0)


def meet(m, **k):
    grid = np.geomspace(1e14, 1e20, 2401)
    a = np.array([inverse(s, m, **k) for s in grid])
    i = int(np.ptp(a, axis=1).argmin())
    return grid[i], a[i]


def string_scale(inv):
    return 5.27e17 * (4 * np.pi * 3 / inv) ** 0.5


def main():
    print("mass of octet and triplet | scale | inverse couplings | string scale | spread")
    for m in (3e3, 1e5, 1e8, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16):
        s, a = meet(m)
        print(f"  {m:.0e} {s:.1e}", np.round(a, 1), f"{string_scale(a.mean()):.1e} {np.ptp(a):.2f}")
    s, a = meet(1e12)
    for frac in (0.1, 0.01, 1e-3, 1e-4):
        print(
            f"units of b that whole pairs at {frac} of the scale can add before 1/alpha = 1:",
            round((a.mean() - 1) * 2 * np.pi / -np.log(frac), 1),
        )


if __name__ == "__main__":
    main()
