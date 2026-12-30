"""Bookkeeping for reports/core-law.md: one list of premises for 26 -> 10 -> 4.

1. Which dimensions survive when one premise or one observed fact is removed. The rules below are
   the lemmas of the report; the program checks who uses what, NOT the lemmas themselves.
2. In the covariant class (ghosts x X x psi x interior) the change of phase of an inner carrier
   follows from locality of the whole operator; no common factor has to be assumed.
3. Exact fractions: cost, content and bounds in every even D, and the owner's formula.

Run: python agents/opus-5.5-high/scripts/core_law.py   (less than a second)
"""

from fractions import Fraction as F

# name -> what it uses. Anything that is not a key is a premise or a fact.
STRING = ["weak", "flat and constant", "interior apart", "separate energies", "one vacuum"]
NORMS = ["positive probabilities", "positive after rotating time"]
RULES = ["local rules, weight <= 2", "one energy", "usual ghosts, Q^2 = 0",
         "hermitian Q, nondegenerate pairing"]
LEMMAS = {
    "form": [*STRING, *NORMS, *RULES, "graviton at a point", "overlap with J",
             "same surface, local own spin", "projector keeps S, J, pairs of G"],
    "content": ["form", "linear closure"],
    "class": ["form", "linear closure", "forces and quarks too"],  # local vertices, NS -1, R -1/2
    "carriers <= 6": ["class", "content", "path irrelevant"],
    "carriers <= 2": ["class", "content", "path irrelevant", "quark spin 1/2"],
    "parity": ["class"],
    "no mixing": ["class"],
    "colour on 24": ["carriers <= 6", "carriers <= 2", "parity", "no mixing", "colour SU(3)"],
    "one two-form": ["closed", "class"],
    "26": ["content"],
    "10": ["content", "quark spin 1/2", "forces and quarks too"],
    "odd": ["flat and constant", "weak force tells left quark from left antiquark"],
    "2, 6, 10": ["flat and constant", "weak force tells left quark from left antiquark"],
    "8": ["colour on 24", "carriers <= 2", "one two-form", "charge sums close (loops)",
          "weak force tells left quark from left antiquark", "weak force is SU(2)",
          "as many left antiquarks as quarks", "handed colour only 3 and 3bar"],
}
UNUSED = ["P4: each side counts separately", "P3: local density of the push",
          "gravity waves turn 2", "D >= 3 or 4", "no tachyon"]
TOP = 40


def premises():
    out = []
    for need in LEMMAS.values():
        out += [x for x in need if x not in LEMMAS and x not in out]
    return out


def holds(name, removed):
    if name not in LEMMAS:
        return name != removed
    return all(holds(x, removed) for x in LEMMAS[name])


def survivors(removed=None):
    ok = {x: holds(x, removed) for x in ("26", "10", "odd", "2, 6, 10", "8")}
    return [d for d in range(2, TOP + 1)
            if not (ok["26"] and d > 26 or ok["10"] and d > 10 or ok["odd"] and d % 2
                    or ok["2, 6, 10"] and d % 4 == 2 or ok["8"] and d == 8)]


def short(ds):
    return ", ".join(map(str, ds[:6])) + (", ..." if len(ds) > 6 else "")


def inner_phase(kind):
    """Exponent mod 1 that the inner factor needs so that the whole exponent is whole.

    Superghost e^{q phi} e^{q' phi}: -q q'. The factor e^{ikX} is common to both sides, and a
    carrier from the side of 12 has no psi of its own on that side.
    """
    carrier = F(-1)
    other = {"carrier": F(-1), "graviton": F(-1), "spin 1/2": F(-1, 2)}[kind]
    return (carrier * other) % 1


def psi_phase(kind):
    return {"graviton": F(0), "carrier": F(0), "spin 1/2": F(1, 2)}[kind]


def far_side_12(ramond):
    """Ghost plus psi exponents of a carrier's index (e^{-phi} psi) on a far side of 12."""
    ghost = F(-1, 2) if ramond else F(-1)
    return [ghost + x for x in ((F(-1, 2), F(1, 2)) if ramond else (F(-1), F(0), F(1)))]


def main():
    assert survivors() == [4]
    print("1. all premises and facts: D =", survivors())
    for p in premises():
        left = survivors(p)
        assert 4 in left and left != [4], p
        print(f"   without '{p}': D = {short(left)}")
    for p in UNUSED:
        assert survivors(p) == [4]
    print("   not used by any lemma:", "; ".join(UNUSED))

    print("2. phase of an inner carrier chi around another string, against psi")
    for kind in ("graviton", "carrier", "spin 1/2"):
        need = -inner_phase(kind) % 1
        assert need == psi_phase(kind)
        print(f"   {kind:9s} chi {need}   psi {psi_phase(kind)}")

    assert all(x.denominator == 1 for r in (True, False) for x in far_side_12(r))
    print("   far side of 12, around spin 1/2: ghost + psi =", *map(str, far_side_12(True)))

    print("3. side of 12: D, inner content, spin + inner cost, carriers <=, with spin 1/2 <=")
    for d in (10, 8, 6, 4):
        n = d - 2
        c = 12 - F(3, 2) * n
        inner = F(1, 2) - F(n, 16)
        assert inner == c / 24 and 2 * c == 3 * (10 - d) and 16 * inner == 10 - d
        print(f"   {d:2d}  {str(c):>2s}  {F(n, 16)} + {inner} = 1/2   {2 * c}  {16 * inner}")
    assert 24 * F(1, 2) / (1 + F(1, 2)) == F(24, 1 + 2) == 8
    print("   step 2: 24 x 1/2 / (1 + 1/2) = 24 / (1 + 2) = 8")
    for planes in (1, 2, 3):
        cost = F(1, 2 * planes)
        print(f"   {planes} inner planes, D = {10 - 2 * planes}: 24 x {cost} = {24 * cost}")
    four = F(1, 24) + F(1, 48) + F(1, 72) + F(1, 144)
    assert four == F(1, 12) and F(1, 6) / four == F(24, (1 + 2) * (1 + 3)) == 2
    print("   step 3 as arithmetic: (1/6) / (1/12) = 24 / [(1 + 2) x (1 + 3)] = 2")


if __name__ == "__main__":
    main()
