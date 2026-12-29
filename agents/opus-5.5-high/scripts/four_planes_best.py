"""The chosen string M26: SO(10) at level 3 x SU(3) x U(1)^3, three net families, three adjoints.

Prints the exact spectrum, the anomalies, the cubic couplings and the first-order quark masses when
the adjoints take values along T3R and B-L.
Run: python four_planes_best.py OUT.json
"""

import json
import sys
from collections import Counter

import four_planes_cycle as cy
import four_planes_spectrum as sp
import numpy as np
from four_planes_engine import INV6, REPS6

ZERO2, THIRD = np.zeros(2), np.array([1.0, 0.0]) / 3
S0 = np.array([2, 3, 4, 6, 5, 4]) / 9
MODEL = (S0, ZERO2, THIRD), (2 * REPS6[1] / 3, ZERO2, THIRD)
TORSION = (48, 60)
# (T3R, B-L) of the fields of one 16 and weights of the two scalars of a 10
PARTS = {
    "Q": (0, 1 / 3),
    "u": (-1 / 2, -1 / 3),
    "d": (1 / 2, -1 / 3),
    "L": (0, -1),
    "nu": (-1 / 2, 1),
    "e": (1 / 2, 1),
}


def build():
    assert abs(INV6 @ np.linalg.inv(INV6) - np.eye(6)).max() < 1e-9
    first = (np.array([1, 0, 0, 0, 0, 0]) / 3, ZERO2, ZERO2), (np.zeros(6), ZERO2, ZERO2)
    tab = cy.table(first)
    alg, sectors = sp.spectrum(MODEL, tab, TORSION)
    fs = sp.fields(MODEL, alg, sectors)
    singlet = sp.Invariants(alg)
    return alg, fs, sp.cubic(fs, singlet), singlet


def index_of(dim):
    """Dynkin index of SO(10), 1 for the vector."""
    return {1: 0, 10: 1, 16: 2, 45: 8}[dim]


def anomalies(fs):
    """Largest failure of the sums that must vanish (no anomalous U(1) in this string)."""
    q = np.array([f[4] for f in fs])
    n = np.array([f[5] for f in fs])
    ten = np.array([f[3][0] for f in fs])
    hidden = np.array([f[3][1] for f in fs])
    dim = n * ten * hidden
    mixed = n * hidden * np.array([index_of(int(t)) for t in ten])
    cube = np.einsum("a,ai,aj,ak->ijk", dim, q, q, q)
    return {
        "gravity": abs(dim @ q).max(),
        "SO(10)": abs(mixed @ q).max(),
        "cubic": abs(cube).max(),
        "triplets of the hidden SU(3)": int((n * (hidden == 3)).sum()),
    }


def names(fs):
    out = []
    count = Counter()
    for f in fs:
        d = f[3][0]
        kind = {45: "S", 10: "H", 1: "N"}.get(d) or ("F" if f[2][0][2] else "G")
        count[kind] += 1
        out.append(f"{kind}{count[kind]}")
    return out


def adjoint_masses(fs, cubics, part, vev, rng):
    """Mass matrix G (16) x F (16bar, the families) for one part of the multiplet."""
    f = [(a, c) for a, x in enumerate(fs) if x[3][0] == 16 and x[2][0][2] for c in range(x[5])]
    g = [(a, c) for a, x in enumerate(fs) if x[3][0] == 16 and x[2][0][3] for c in range(x[5])]
    m = np.zeros((len(g), len(f)))
    t3r, bl = PARTS[part]
    for t in cubics:
        dims = [fs[a][3][0] for a in t]
        third = [a for a in t if fs[a][3][0] in (1, 45)]
        if (
            sorted(dims)[1:] != [16, 45]
            and sorted(dims) != [16, 16, 45]
            and sorted(dims) != [1, 16, 16]
        ):
            continue
        x = third[0]
        if fs[x][3][0] == 1 and np.abs(np.array(fs[x][4])).max() > 1e-3:
            continue
        a = next(i for i in t if fs[i][3][0] == 16 and fs[i][2][0][3])
        b = next(i for i in t if fs[i][3][0] == 16 and fs[i][2][0][2])
        for i, (p, r) in enumerate(g):
            for j, (q, s) in enumerate(f):
                if (p, q) == (a, b):
                    for c in range(fs[x][5]):
                        u, v, w = vev[x]
                        m[i, j] += rng[(a, b, x, r, s, c)] * (
                            u * t3r + v * bl if fs[x][3][0] == 45 else w
                        )
    return m, g, f


def kernel(m):
    _, s, v = np.linalg.svd(m)
    return v[int((s > 1e-9).sum()) :], int((s > 1e-9).sum())


class Couplings(dict):
    """Unknown couplings of order one, the same for every part of a multiplet."""

    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)

    def __missing__(self, key):
        self[key] = float(self.rng.uniform(0.5, 1.5) * self.rng.choice([-1, 1]))
        return self[key]


def yukawa(fs, cubics, higgs, f, rng):
    """Symmetric matrix F F H for one Higgs multiplet (its first copy)."""
    y = np.zeros((len(f), len(f)))
    for t in cubics:
        if higgs not in t:
            continue
        rest = [a for a in t if a != higgs]
        if not all(fs[a][3][0] == 16 and fs[a][2][0][2] for a in rest):
            continue
        for i, (a, r) in enumerate(f):
            for j, (b, s) in enumerate(f):
                if sorted((a, b)) == sorted(rest):
                    y[i, j] = rng[("y", higgs, *sorted(((a, r), (b, s))))]
    return y


def masses(fs, cubics, higgs, vev, seed=0):
    """Light fields of each part and singular values of the up, down and lepton matrices."""
    rng = Couplings(seed)
    light, rank = {}, {}
    for part in PARTS:
        m, _, f = adjoint_masses(fs, cubics, part, vev, rng)
        light[part], rank[part] = kernel(m)
    y = yukawa(fs, cubics, higgs, f, rng)
    out = {}
    for name, (a, b) in {"up": ("Q", "u"), "down": ("Q", "d"), "lepton": ("L", "e")}.items():
        out[name] = np.linalg.svd(light[a] @ y @ light[b].T)[1]
    return {k: len(v) for k, v in light.items()}, out


def main(path):
    alg, fs, cubics, _ = build()
    nm = names(fs)
    print(alg.names, "U(1)s:", alg.neutral - 7)
    rows = []
    for n, x in zip(nm, fs, strict=True):
        rows.append(
            {
                "name": n,
                "sector": list(x[0]),
                "copies": x[5],
                "SO(10)": x[3][0],
                "hidden SU(3)": x[3][1],
                "H thirds": list(x[1]),
                "charges": list(x[4]),
            }
        )
        print(n, x[0], x[5], x[3], x[1], np.round(np.array(x[4])[[0, 6, 7, 8, 9]] * 18, 1))
    an = {k: float(v) for k, v in anomalies(fs).items()}
    print(an)
    trip = [[nm[a] for a in t] for t in cubics]
    for t in trip:
        print("  ", *t)
    result = {
        "model": [[list(map(float, x)) for x in y] for y in MODEL],
        "torsion": TORSION,
        "group": alg.names,
        "fields": rows,
        "anomalies": an,
        "cubic": trip,
        "masses": {},
    }
    first = next(i for i, x in enumerate(fs) if x[3][0] == 45 and x[0] == (1, 2))
    second = next(i for i, x in enumerate(fs) if x[3][0] == 45 and x[0] == (2, 1))
    neutral = [i for i, x in enumerate(fs) if x[3][0] == 1 and np.abs(np.array(x[4])).max() < 1e-3]
    n1 = next(i for i in neutral if fs[i][0] == (1, 2))
    n2 = next(i for i in neutral if fs[i][0] == (2, 1))
    cases = {
        "general": {first: (1, 0.7, 0), second: (0.6, 1, 0), n1: (0, 0, 0.8), n2: (0, 0, 0.9)},
        "first adjoint along T3R": {
            first: (1, 0, 0),
            second: (0.6, 1, 0),
            n1: (0, 0, 0),
            n2: (0, 0, 0.9),
        },
        "first adjoint along B-L": {
            first: (0, 1, 0),
            second: (0.6, 1, 0),
            n1: (0, 0, 0),
            n2: (0, 0, 0.9),
        },
        "no adjoint (SO(10) whole)": {
            first: (0, 0, 0),
            second: (0, 0, 0),
            n1: (0, 0, 1),
            n2: (0, 0, 1),
        },
    }
    for case, vev in cases.items():
        for h, x in enumerate(fs):
            if x[3][0] != 10:
                continue
            count, sv = masses(fs, cubics, h, vev)
            if max(v.max() for v in sv.values()) < 1e-9:
                continue
            show = {k: [round(float(t), 3) for t in v] for k, v in sv.items()}
            result["masses"][f"{case}, Higgs in {nm[h]}"] = {"light": count, **show}
            print(case, "| Higgs", nm[h], "| light", count, show)
    if path:
        json.dump(result, open(path, "w"))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
