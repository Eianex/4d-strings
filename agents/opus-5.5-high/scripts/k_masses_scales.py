# ruff: noqa: E501
"""Forces at one loop with every pair that W leaves massless at one common scale, and the reheating temperature a stable charge 1/2 tolerates (task k-masses).

Forces: t2_vacuum_forces.miss (Standard Model to m_S, then superpartners and extra pairs, string scale 5.27e17 GeV g, no thresholds).  A coupling that reaches 1/alpha = 0 below the string
scale is reported with the energy where it does.  Relic: number per baryon n / n_B with n_B / s = 8.7e-11, asked to be below 1.15e-22 (hep-ex/0209060); (a) equilibrium at the reheating
temperature, no annihilation later; (b) only the Standard Model is reheated and the pairs come from its collisions, sigma v = pi alpha^2 c / m^2.  Taking the Earth as a fair sample is an assumption.
Run: python FILE OUT.json
"""

import json
import sys
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from t2_vacuum_forces import A0, EXTRA, miss

EXTRA["t"] = (1 / 6, 0, 1)
CONTENT = {  # pairs beyond three families and one Higgs pair, from k_masses.py; k_Y
    "T1": (8 / 3, {"f": 6, "n": 1, "d": 2, "e": 3, "L": 5}), "X": (5 / 3, {"f": 24, "n": 8, "t": 8, "d": 5, "L": 2}), "A": (5 / 3, {"n": 1, "t": 1}),
    "P34": (5 / 3, {"f": 8, "n": 2, "t": 4, "d": 2, "L": 1}), "P36": (5 / 3, {"f": 8, "n": 3, "t": 4, "d": 2, "L": 1}), "P44": (5 / 3, {"f": 10, "n": 4, "t": 6, "d": 2}),
    "P29": (5 / 3, {"f": 10, "n": 3, "t": 3, "L": 1}), "P53": (5 / 3, {"f": 12, "n": 4, "t": 4, "d": 5, "L": 2}), "two f": (5 / 3, {"f": 2}), "two f, two Higgs pairs": (5 / 3, {"f": 2, "L": 1}),
    "weight 22": (5 / 3, {"f": 4, "n": 1, "t": 2, "d": 2, "L": 1}),
}  # fmt: skip


def run(k, extra, ms, mx):
    """(miss, 1/alpha of colour, weak and Y/k at the string scale, string scale) or the first coupling to diverge and where."""
    m = 4e17
    a = A0 - np.array([41 / 6, -19 / 6, -7]) * log(ms / 91.19) / (2 * pi)
    b = np.array([11, 1, -3], float)
    bx = b + sum(n * np.array(EXTRA[x]) for x, n in extra.items())
    at = a - b * log(mx / ms) / (2 * pi)
    pole = {f: mx * exp(2 * pi * at[i] / bx[i]) if bx[i] > 0 and at[i] > 0 else np.inf for i, f in enumerate(("Y", "weak", "colour"))}
    first = min(pole, key=pole.get)
    end = 5.27e17 * sqrt(4 * pi / 1.0)  # string scale at alpha = 1: beyond it no perturbative string
    if pole[first] < end:
        z = at - bx * log(min(m, 0.999 * pole[first]) / mx) / (2 * pi)
        if pole[first] < m or z.min() < 1:
            return {"perturbative": False, "diverges": first, "at GeV": float(f"{pole[first]:.1e}")}
    f, z, m, _ = miss(k, extra, ms, dict.fromkeys(extra, mx))
    z = z * np.array([k, 1, 1])
    if z.min() < 1:
        return {"perturbative": False, "diverges": first, "at GeV": float(f"{pole[first]:.1e}")}
    return {"perturbative": True, "miss": round(float(f), 2), "1/alpha colour, weak, Y/k": [round(float(x), 1) for x in (z[2], z[1], z[0] / k)], "string scale": float(f"{m:.1e}")}


def lowest(k, extra, ms=3e3):
    """Lowest common mass of the pairs with every coupling perturbative at the string scale."""
    for x in np.arange(log(ms) / log(10), 17.5, 0.05):
        if run(k, extra, ms, 10**x)["perturbative"]:
            return float(f"{10**x:.0e}")
    return None


MP, NB, BOUND = 1.22e19, 8.7e-11, 1.15e-22


def reheat(m, c=2.1, alpha=1 / 128, dof=4, g=100.0):
    """m / T_R that brings n / n_B to BOUND: (a) equilibrium start, (b) production only.  dof = particle and antiparticle, two spins each."""
    s = lambda t: 2 * pi**2 / 45 * g * t**3  # noqa: E731
    neq = lambda t, d: d * (m * t / (2 * pi)) ** 1.5 * exp(-m / t)  # noqa: E731
    a = brentq(lambda x: log(neq(m / x, dof) / s(m / x) / NB / BOUND), 20, 300)
    sv = pi * alpha**2 * c / m**2

    def made(x):
        t = np.geomspace(m / x / 30, m / x, 4000)
        f = np.array([2 * sv * neq(z, dof / 2) ** 2 / (s(z) * 1.66 * sqrt(g) * z**2 / MP * z) for z in t])
        return float(((f[1:] + f[:-1]) / 2 * np.diff(t)).sum())

    return round(a, 1), round(brentq(lambda x: log(made(x) / NB / BOUND), 8, 200), 1)


if __name__ == "__main__":
    out = {"forces": {}, "reheating": {}}
    for name, (k, x) in CONTENT.items():
        out["forces"][name] = {f"{ms:.0e}": run(k, x, ms, ms) for ms in (3e3, 1e4, 1e5, 1e6)} | {"lowest common mass, partners at 3 TeV": lowest(k, x)}
        print(name, json.dumps(out["forces"][name]))
    for m in (1e3, 3e3, 1e4, 1e5):
        a, b = reheat(m)
        out["reheating"][f"{m:.0e}"] = {"m / T_R, equilibrium": a, "T_R GeV": round(m / a, 1), "m / T_R, produced": b, "T_R GeV, produced": round(m / b, 1)}
        print(m, out["reheating"][f"{m:.0e}"])
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
