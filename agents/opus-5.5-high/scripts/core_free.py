"""core-free: does D = 4 in step three need free inner fields? Exact, about one second."""

from fractions import Fraction as F
from itertools import product
from math import factorial, prod

out = []


def say(*a):
    out.append(" ".join(str(x) for x in a))


# 1. Hand of the antiparticle, dimension by dimension (no interior anywhere).
say("1. D, transverse directions, signs of spin, hand of the antiparticle, room left (right side)")
for D in range(10, 1, -1):
    t, n = D - 2, (D - 2) // 2
    if t % 2:
        kind = "no hand"
    else:
        flips = {prod(s) * prod(-x for x in s) for s in product((1, -1), repeat=n)}
        assert len(flips) == 1
        kind = "same" if flips == {1} else "opposite"
    say(f"   {D:2d} {t} {n} {kind:9s} room {F(15) - F(3 * D, 2)}  left {26 - D}")


# 2. D = 8: fifth powers of the charges, any content, any levels.
def charges(rep, basis):
    """Weights of an SU(3) or SU(2) representation as values on a Cartan element."""
    a = basis
    fund = list(a)
    if rep == "1":
        return [F(0)]
    if rep in ("3", "2"):
        return fund
    if rep == "3b":
        return [-x for x in fund]
    if rep in ("6", "w3"):  # symmetric square: sextet of colour, triplet of weak
        return [fund[i] + fund[j] for i in range(len(a)) for j in range(i, len(a))]
    if rep == "6b":
        return [-x for x in charges("6", a)]
    raise ValueError(rep)


C = [F(2), F(5), F(-7)]
W = [F(3), F(-3)]


def tr(v, n):
    return sum((x**n for x in v), F(0))


def fifth(content, c, w):
    s = F(0)
    for mult, col, weak in content:
        s += mult * sum((x + y) ** 5 for x in charges(col, c) for y in charges(weak, w))
    return s / factorial(5)


def split(content):
    """Coefficients (pure, mixed): I = pure trC2 trC3 + mixed trC3 trW2."""
    pure = fifth(content, C, [F(0), F(0)]) / (tr(C, 2) * tr(C, 3))
    mixed = (fifth(content, C, W) - fifth(content, C, [F(0), F(0)])) / (tr(C, 3) * tr(W, 2))
    c2, w2 = [F(1), F(4), F(-5)], [F(11), F(-11)]
    lhs = fifth(content, c2, w2)
    assert lhs == pure * tr(c2, 2) * tr(c2, 3) + mixed * tr(c2, 3) * tr(w2, 2)
    return pure, mixed


assert tr(C, 5) == F(5, 6) * tr(C, 2) * tr(C, 3)
say()
say("2. D = 8. One two-form gives (k3 trC2 + k2 trW2 + ...) x alpha trC3, so k2 pure = k3 mixed")
for name, content in {
    "Q": [(1, "3", "2")],
    "net 3": [(1, "3", "1")],
    "net 6": [(1, "6", "1")],
    "(6,2)": [(1, "6", "2")],
    "(3b,3)": [(1, "3b", "w3")],
    "quarks, Q + 2 (3b,1)": [(1, "3", "2"), (2, "3b", "1")],
    "quarks + 12 (3,1)": [(1, "3", "2"), (10, "3", "1")],
    "4 Q + (3b,3) + 5 (3b,1)": [(4, "3", "2"), (1, "3b", "w3"), (5, "3b", "1")],
}.items():
    p, m = split(content)
    say(f"   {name:26s} pure {str(p):7s} mixed {str(m):6s}")
p3, _ = split([(1, "3", "1")])
_, mq = split([(1, "3", "2")])
say("   net triplets per quark doublet = (k3/k2) x", mq / p3)
assert mq / p3 == 12
assert split([(1, "3", "2"), (2, "3b", "1")]) == (0, F(1, 12))
assert split([(4, "3", "2"), (1, "3b", "w3"), (5, "3b", "1")]) == (0, 0)

# 3. Force of non-abelian type on the side with partners: lowest Ramond energy, any interior.
# bosonic level k - h; energy = C/k + dim/16 - ((k - h) dim/k + dim/2)/24 = |lambda + rho|^2/2k
say()
say("3. Lowest energy of a fermion if a non-abelian force lives on the side with partners")
for name, h, dim, cas in (("SU(2)", 2, 3, [F(0), F(3, 4)]), ("SU(3)", 3, 8, [F(0), F(4, 3)])):
    for k in range(h, h + 4):
        for c in cas:
            e = c / k + F(dim, 16) - (F((k - h) * dim, k) + F(dim, 2)) / 24
            assert e == (c + F(h * dim, 24)) / k and e > 0
    say(f"   {name}: energy = (C + {F(h * dim, 24)}) / k > 0 for every k: no massless fermion")

# 4. Curling the extra directions plainly: every charge comes with both hands of four dimensions.
say()
say("4. Fermion of one hand in D, seen in four dimensions after plain curling: left, right")
for D in (10, 8, 6):
    n = (D - 2) // 2
    st = [s for s in product((1, -1), repeat=n) if prod(s) == 1]
    left, right = sum(s[0] == 1 for s in st), sum(s[0] == -1 for s in st)
    assert left == right
    say(f"   {D}: {left} {right}")

# 5. Neutral states: what is counted only with free inner fields.
say()
say(f"5. Free fields: 24 x 8 = {24 * 8} = {24 * 2} + {24 * 6}; {24 * 6} = {2 * 6} + {22 * 6}")
say(f"   Any interior: {2 * 2} universal states and at most {22 * 2} photon states")

if __name__ == "__main__":
    print("\n".join(out))
