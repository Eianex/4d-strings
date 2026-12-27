# ruff: noqa: E501
r"""How much room do the measured forces and quarks need on the left side of the heterotic string?  (task origin-8, part A)

Room for currents in D dimensions: 26 - D.  A force G at level k takes k dim G / (k + h).
forces(): least and largest room of SU(3) x SU(2) x U(1) over all levels, exact.
matter(k3, k2, ky): weight h of every measured field; what is left, 1 - h, must come from the rest of the left side.
witness(): one E8 at level 1 (room 8) already holds the forces at (1, 1, 5/3), every field of a family and the Higgs pair at total weight 1, and the couplings Q u Hu, Q d Hd, L e Hd.
controls(): stored strings in D = 10, 8, 6, 4 at their symmetric points.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
from fractions import Fraction as F

import numpy as np

DIM = {"A": lambda n: (n * (n + 2), n + 1), "D": lambda n: (n * (2 * n - 1), 2 * n - 2), "E": lambda n: {6: (78, 12), 7: (133, 18), 8: (248, 30)}[n]}
FIELDS = {"Q": (3, 2, F(1, 6)), "u": (3, 1, F(-2, 3)), "d": (3, 1, F(1, 3)), "L": (1, 2, F(-1, 2)), "e": (1, 1, F(1)), "Hu": (1, 2, F(1, 2)), "Hd": (1, 2, F(-1, 2))}
CONTROLS = {
    "D = 10, E8 x E8": (10, [("E", 8, 1)] * 2, 0),
    "D = 10, E8 level 2": (10, [("E", 8, 2)], 0),
    "D = 8, SU(9)^2 x U(1)^2": (8, [("A", 8, 1)] * 2, 2),
    "D = 8, SO(10)^3 x U(1)^3": (8, [("D", 5, 1)] * 3, 3),
    "D = 6, E7 x SU(2) x SU(9)": (6, [("E", 7, 1), ("A", 1, 1), ("A", 8, 1)], 0),
    "D = 4, M1 with its neutral pair on": (4, [("A", 2, 2), ("A", 2, 1), ("A", 1, 2), ("A", 1, 1)], 11),
}


def c(kind, n, k):
    d, h = DIM[kind](n)
    return F(k * d, k + h)


def forces():
    """(least, at levels 2, supremum) of the room of the three measured forces."""
    return c("A", 2, 1) + c("A", 1, 1) + 1, c("A", 2, 2) + c("A", 1, 2) + 1, F(8 + 3 + 1)


def matter(k3=1, k2=1, ky=F(5, 3)):
    return {f: (F(4, 3) / (k3 + 3) if a == 3 else 0) + (F(3, 4) / (k2 + 2) if b == 2 else 0) + y * y / ky for f, (a, b, y) in FIELDS.items()}


def least_ky():
    """h(e) <= 1 at any level needs k_Y >= 1; no field gives an upper bound on the room."""
    return max(y * y for _, _, y in FIELDS.values())


def witness():
    """Roots of E8 seen by SU(3) x SU(2) x U(1) inside the first SU(5) of SU(5) x SU(5)'."""
    e = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=8) if sum(map(abs, v)) == 2]
    e += [np.array(v) / 2 for v in itertools.product((-1, 1), repeat=8) if np.prod(v) == 1]
    e = np.array(e, float)
    a1, a2, w = np.array([1, -1, 0, 0, 0, 0, 0, 0.0]), np.array([0, 1, -1, 0, 0, 0, 0, 0.0]), np.array([0, 0, 0, 1, -1, 0, 0, 0.0])
    y = np.array([-1 / 3, -1 / 3, -1 / 3, 1 / 2, 1 / 2, 0, 0, 0])
    t = np.array([1, 1, 1, 1, 1, 0, 0, 0.0])                        # outside SU(5): tells 10 from its conjugate
    lab = np.rint(np.c_[e @ a1, e @ a2, e @ w, 6 * e @ y, 2 * e @ t]).astype(int)
    hw = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6), "Hu": (0, 0, 1, 3)}
    copies = {f: int((lab[:, :4] == h).all(1).sum()) for f, h in hw.items()}
    sets = {f: [e[(lab[:, 0] * (2 if f == "Q" else 0) == (2 * lab[:, 0] if f == "Q" else 0)) & (lab[:, 3] == h[3]) & ((e @ a1 != 0) | (e @ a2 != 0) if f in "Qud" else (e @ a1 == 0) & (e @ a2 == 0)) & ((e @ w != 0) if f in ("Q", "L", "Hu") else (e @ w == 0))]][0] for f, h in hw.items()}
    sets["Hd"] = sets["L"]

    def coupled(x, y, z):
        return any(np.abs((sets[z] + p + q)).sum(1).min() < 1e-9 for p in sets[x] for q in sets[y])

    return {"copies of each field": copies, "Q u Hu": coupled("Q", "u", "Hu"), "Q d Hd": coupled("Q", "d", "Hd"), "L e Hd": coupled("L", "e", "Hd"), "room used by E8": c("E", 8, 1)}


def controls():
    return {k: (sum(c(*f) for f in fs) + u, 26 - d) for k, (d, fs, u) in CONTROLS.items()}


if __name__ == "__main__":
    lo, two, hi = forces()
    print("room of the measured forces: least", lo, "| levels 2:", two, "| any levels: below", hi)
    for d in (10, 8, 6, 5, 4):
        print(f"D = {d}: room {26 - d}; hidden currents needed to exclude it: above {26 - d - hi} at any level, above {26 - d - two} at levels 2, above {26 - d - lo} at level 1")
    for lev in ((1, 1, F(5, 3)), (2, 2, F(10, 3))):
        print("levels", *lev, {f: f"{h} (left {1 - h})" for f, h in matter(*lev).items()})
    print("least k_Y", least_ky())
    print(witness())
    for k, (a, b) in controls().items():
        print(k, "takes", a, "=", round(float(a), 2), "of", b)
