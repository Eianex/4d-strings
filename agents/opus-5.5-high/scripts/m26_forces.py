"""One-loop forces of the vacuum of string 122 (level 3), with every heavy state at its own mass.

The states without mass at the orders computed (rest of the adjoints and of the pair G2) sit at one
common mass m, which is free.  Low energy: Standard Model up to 3 TeV, then its supersymmetric
extension with one pair of Higgs doublets.  Two-loop and string thresholds are not included.
Run: python m26_forces.py [SEED]
"""

import contextlib
import io
import sys

import m26_s122 as m
import numpy as np

MZ, SUSY = 91.19, 3000.0
START = np.array([59.0, 29.57, 8.47])  # inverse couplings at MZ, SU(5) normalisation of Y
SM, MSSM = np.array([41 / 10, -19 / 6, -7]), np.array([33 / 5, 1, -3])


def index(q):
    """Contribution of one component to (b1, b2, b3) of a chiral multiplet."""
    t3l, y = (q[3] - q[4]) / 2, (q[3] + q[4]) / 2 - (q[0] + q[1] + q[2]) / 3
    return np.array([0.6 * y**2, t3l**2, ((q[0] - q[1]) / 2) ** 2])


def bracket(v):
    return np.array([[np.trace((v @ x - x @ v) @ y) / 2 for x, _ in m.GEN] for y, _ in m.GEN])


def spectrum(seed, g=0.72):
    """(b of the light leftovers, [(mass, b)] of the heavy states); masses in units of the scale."""
    with contextlib.redirect_stdout(io.StringIO()):
        th, phi, hb, _, q = m.main(seed)
    keys = [m.label(x) for x in q]
    b = np.array([index(x) for x in q])
    left, heavy = np.zeros(3), []
    for key in set(keys):
        idx = [i for i, k in enumerate(keys) if k == key]
        opp = tuple(-c + 0.0 for c in key[0]), -key[1] + 0.0, -key[2] + 0.0
        jdx = [i for i, k in enumerate(keys) if k == opp]
        s = np.linalg.svd(hb[np.ix_(idx, jdx)])[1]
        s = np.concatenate([s, np.zeros(len(idx) - len(s))])
        mean = b[idx].mean(0)
        left += mean * (s <= 1e-10).sum()
        heavy += [(float(x), mean) for x in s if x > 1e-10]
    # heavy vectors: -3 T, and + T of the eaten chiral states, which leave the light count
    vec = np.array([x @ phi for x in th.small]) / 2**0.5
    lam, u = np.linalg.eigh(2 * g**2 * (vec.conj() @ vec.T).real)
    ad = [bracket(m.GEN[m.cartan(k)][0]) for k in range(5)]
    comb = [
        0.6**0.5 * ((ad[3] + ad[4]) / 2 - (ad[0] + ad[1] + ad[2]) / 3),
        (ad[3] - ad[4]) / 2,
        (ad[0] - ad[1]) / 2,
    ]
    for i in np.nonzero(lam > 1e-12)[0]:
        t = np.array([np.linalg.norm(c @ u[:, i]) ** 2 for c in comb])
        heavy.append((lam[i] ** 0.5, -2 * t))
        left -= t
    return left - np.array([33 / 5, 7, 6]), heavy


def run(scale, light, left, heavy):
    """Inverse couplings at the scale, leftovers at the mass light * scale."""
    out = START - SM / (2 * np.pi) * np.log(SUSY / MZ) - MSSM / (2 * np.pi) * np.log(scale / SUSY)
    out = out + left / (2 * np.pi) * np.log(light)
    for x, b in heavy:
        out = out + b / (2 * np.pi) * min(np.log(x), 0)
    return out


def main(seed=0):
    left, heavy = spectrum(seed)
    print("leftovers: extra (b1, b2, b3) =", np.round(left, 3))
    print("total of heavy b", np.round(sum(b for _, b in heavy), 3))
    fix = sum(b / (2 * np.pi) * min(np.log(x), 0) for x, b in heavy)
    print("shift of the inverse couplings by the heavy states", np.round(fix, 2))
    print("leftover mass / scale | best scale (GeV) | inverse couplings there | string scale")
    for light in (1, 0.1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4):
        grid = np.geomspace(1e13, 1e19, 601)
        a = np.array([run(s, light, left, heavy) for s in grid])
        k = int(np.ptp(a, axis=1).argmin())
        mean = a[k].mean()
        text = f"{5.27e17 * (4 * np.pi * 3 / mean) ** 0.5:.1e}" if mean > 0 else "no"
        print(f"  {light:7.0e} {grid[k]:.1e}", np.round(a[k], 1), text)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
