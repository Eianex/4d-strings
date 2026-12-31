"""core-split12: weights and mass gaps for forces shared between two sides of 12 (exact fractions).

It checks numbers and lists corners by weights. It does not prove the lemma of the report.
Side A: the quark is Ramond there (own spin 1/2). Side B: the quark is Neveu-Schwarz there.
"""

from fractions import Fraction as F
from math import pi, sqrt

# name: (dimension, dual Coxeter number)
GROUPS = {"SU(2)": (3, 2), "SU(3)": (8, 3), "SU(4)": (15, 4), "SO(5)": (10, 3), "G2": (14, 4)}
RHO2 = {"SU(2)": F(1, 2), "SU(3)": F(2), "SU(4)": F(5), "SO(5)": F(5, 2), "G2": F(14, 3)}
TOP = 400  # residual levels scanned; contents grow with the level, weights fall


def content(dim, h, r):
    """Content of a force with partners and residual level r (total level r + h)."""
    return F(dim, 2) + F(dim * r, r + h)


def room(dims):
    return 15 - F(3 * dims, 2)


def ramond_room(dims):
    """Interior weight of a massless state with own spin 1/2: content / 24."""
    return room(dims) / 24


def gap(name, r, casimir=F(0)):
    """Least excess over massless on side A: dim/16 + casimir/k - content/24."""
    dim, h = GROUPS[name]
    return F(dim, 16) + casimir / (r + h) - content(dim, h, r) / 24


def levels(test):
    out = [r for r in range(TOP) if test(r)]
    if not out:
        return "none"
    return f"{out[0]}..{out[-1]}" if out[-1] < TOP - 1 else f"{out[0]}.. (all)"


def main():
    print("1. Excess of the lightest state of side A over massless = rho^2 / (2 k) > 0")
    for name, (_, h) in GROUPS.items():
        assert all(gap(name, r) == RHO2[name] / (2 * (r + h)) for r in range(TOP))
        print(f"   {name}: residual level 0: {gap(name, 0)}; times k: {gap(name, 0) * h}")

    print("2. Same side (both on B): quark doublet, residual levels a, b >= 1, by D")
    for dims in range(4, 11):
        fit = [
            (a, b, str(F(4, 3) / (a + 3) + F(3, 4) / (b + 2)))
            for a in range(1, 60)
            for b in range(1, 60)
            if content(8, 3, a) + content(3, 2, b) <= room(dims)
        ]
        assert all(F(w) > F(1, 2) for _, _, w in fit)
        fit = fit or "none"
        print(f"   D = {dims}: room {room(dims)}, least content 17/2; fit: {fit}; limit 1/2")

    print("3. By weights only, carriers with partners. A allows (10 - D)/16")
    for dims in range(4, 11):
        left, cont = ramond_room(dims), room(dims)
        assert left == F(10 - dims, 16)
        weak_a = F(3, 16) <= left and content(3, 2, 0) <= cont
        colour_a = F(8, 16) <= left and content(8, 3, 0) <= cont
        col_b = levels(lambda a, cont=cont: a >= 1 and content(8, 3, a) <= cont)
        diag = levels(lambda a, cont=cont: a >= 1 and content(8, 3, a) + content(3, 2, 0) <= cont)
        split = weak_a and col_b != "none"
        both = weak_a and diag != "none"
        print(
            f"   D = {dims}: A allows {left}, room {cont}; weak on A 3/16: {weak_a}; "
            f"colour on A 1/2: {colour_a}; colour on B, residual levels {col_b}; "
            f"SPLIT passes: {split}; weak on both sides passes: {both}"
        )

    print("4. Least tree mass, force on the spin side, g^2 k = 32 pi G / alpha', 1/alpha = 45")
    planck, coupling = 1.22e19, sqrt(4 * pi / 45)
    for name, (_, h) in GROUPS.items():
        if name in ("SU(2)", "SU(3)"):
            ratio = 4 * gap(name, 0) * h  # alpha' m^2 k
            mass = coupling * planck * sqrt(float(ratio) / (32 * pi))
            print(f"   {name}, any level: m^2 = {ratio} g^2 / (32 pi G); {mass:.1e} GeV")
    ratio = 4 * (F(25, 48) - F(1, 2)) * 4
    mass = coupling * planck * sqrt(float(ratio) / (32 * pi))
    print(f"   same side, 25/48, weak level 4: m^2 = {ratio} g^2 / (32 pi G): {mass:.1e} GeV")


if __name__ == "__main__":
    main()
