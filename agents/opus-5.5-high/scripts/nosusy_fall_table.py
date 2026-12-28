# ruff: noqa: E501
"""Exact one-loop slope of the untwisted flat directions for every possible h on N(E6^4) minus an A2  (task nosusy-fall).

h acts on each E6 trivially (E6), as half a root (A5 A1) or as half the sum of two orthogonal roots (D5 U1), and on each A2 trivially or as half a root (A1 U1).
The slope depends only on h and on the factor that contains the three charges.  Units g_a^2 M_s^2 / (48 pi^2).   Run: python FILE
"""
import itertools

import nosusy_fall_lattice as nf
import numpy as np

R2, R3 = np.r_[np.zeros(3), 1, -1, 0, np.zeros(3)], np.r_[np.zeros(6), 1, -1, 0]
KIND = {"E6": np.zeros(9), "A5": R2 / 2, "D5": (R2 + R3) / 2}


class Type(nf.Fall):
    """h given by its action on the five components; the plane of the three charges is the first plane of component c."""

    def __init__(self, kinds, a2, c):
        self.L, self.c, self.memo = nf.L6, c, {}
        root = np.array([1., -1, 0]) / 2
        self.d = np.concatenate([*(KIND[k] for k in kinds), *(root * k for k in a2)])
        self.g = self.d @ self.d - 1
        self.o = slice(self.L.off[c], self.L.off[c + 1])


def tachyon(f):
    """Lowest n_R - 1 of the h scalars without right momentum: -1 if there is a vector of norm 1 in L + delta kept by h."""
    e = nf.eight(5.)
    return f.lowest(e, np.zeros(3))


if __name__ == "__main__":
    E0 = nf.eight(12.)
    print("h on E6, E6, E6 | A2, A2 | lowest h scalar (< 0: tachyon) | N_b - N_f of the parent | slope by factor of the plane")
    for kinds in itertools.combinations_with_replacement(("E6", "A5", "D5"), 3):
        for m in range(3):
            a2 = [1] * m + [0] * (2 - m)
            f = Type(kinds, a2, 0)
            if abs(f.g - round(f.g)) > 1e-6 or not any(a2) and set(kinds) == {"E6"}:
                continue
            low = tachyon(f)
            row = {}
            for c in range(5):
                k = kinds[c] if c < 3 else "A2" if not a2[c - 3] else None
                if k and k not in row and low > -1e-6:
                    t = Type(kinds, a2, c)
                    row[k] = round(float(-t.second(E0) / 8 / np.pi**2), 2)
            lv, d, _ = f.states(E0, np.zeros(3), .1)
            print(*kinds, "|", *a2, "|", round(low, 3), "|", round(d[np.abs(lv) < 1e-6].sum()), "|", row, flush=True)
