# ruff: noqa: E501
"""core-statement: the arithmetic of every link of the chain 26 -> 10 -> 4, in exact fractions

  steps    D = 26 and 10, room for a quark on the side with partners, vacuum of the turns
  hand     which D keep the hand of the antiparticle; a still inner direction gives twins
  eight    the anomaly left in D = 8 by N quark doublets with balanced colour
  states   the 192 neutral products left x right: what the turn of six directions keeps
  charges  closed list of light charges as k_Y grows, and the net numbers the anomalies allow
  hidden   Astra's R8392: the same with a hidden weak-like force
  drop     redundancies and counterexamples used in the table of the report
  tip      sign of the scalar mass at the symmetric point if only the dilaton breaks supersymmetry

No string is built and nothing is searched.  Run: python core_statement.py [part ...]
"""
import sys
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

import sympy as sp

H = F(1, 2)


def check(ok, text):
    print(("ok    " if ok else "FAILS ") + text)
    assert ok, text


# ---- vacuum energies ------------------------------------------------------------------------
def plane(t):
    """Two bosons and two partners (antiperiodic) turned by t of a turn, 0 <= t <= 1/2."""
    return -F(1, 12) + t * (1 - t) / 2 - F(1, 24) + t * t / 2


def steps():
    check(1 / F(1, 24) + 2 == 26, "step 1: 24 x 1/24 = 1, D = 26")
    check(H / (F(1, 24) + F(1, 48)) + 2 == 10, "step 2: 8 x (1/24 + 1/48) = 1/2, D = 10")
    check(F(15) / F(3, 2) == 10, "step 2, second count: price 15, each direction 3/2")
    fits, best = [], {}
    for a in range(0, 60):                          # levels left after the free partners
        for b in range(0, 60):
            room = F(8 * a, a + 3) + 4 + F(3 * b, b + 2) + F(3, 2)
            if a and b and room <= 9:
                w = F(4, 3) / (a + 3) + F(3, 4) / (b + 2)
                fits.append((a, b))
                best[a, b] = w
    print("      side with partners, D = 4, room 9: levels that fit", fits, [str(w) for w in best.values()])
    check(min(best.values()) > H, "a quark doublet costs more than 1/2 there: the charge side keeps 24")
    for name, turn, want in (("a third", (0, F(1, 3), F(1, 3), F(1, 3)), 0), ("a half turn", (0, 0, H, H), 0),
                             ("(1,1,2)/6", (0, F(1, 6), F(1, 6), F(1, 3)), -F(1, 6)), ("none", (0,) * 4, -H)):
        v = sum(plane(F(t)) for t in turn)
        check(v == want, f"right vacuum with {name}: {v}")


# ---- hand and antiparticle ------------------------------------------------------------------
SPINOR = [s for s in product((H, -H), repeat=4) if sum(x < 0 for x in s) % 2 == 0]


def hand(s, space):
    return sp.prod([1 if x > 0 else -1 for x in s[:space]])


def hand_part():
    for t in range(5):                              # t planes turned, 4 - t planes are space
        space = 4 - t
        same = all(hand(s, space) == hand([-x for x in s], space) for s in SPINOR)
        print(f"      {t} planes turned, D = {2 + 2 * space:2d}: antiparticle has the {'same' if same else 'other'} hand")
        check(same == (t % 2 == 0), "it is the same exactly when the number of turned planes is even")
    # D = 4, plane 3 still under everything: every charge under the turns comes with both hands
    twin, alone = {}, {}
    for s in SPINOR:
        twin.setdefault((s[1], s[2]), set()).add(hand(s, 1))
        alone.setdefault(s[1:], set()).add(hand(s, 1))
    check(all(len(h) == 2 for h in twin.values()), "D = 4 with one inner plane still: both hands for every phase")
    check(all(len(h) == 1 for h in alone.values()), "D = 4 with the three planes turned: one hand for each inner state")


# ---- eight dimensions -----------------------------------------------------------------------
def eight():
    a, b, w = sp.symbols("a b w")
    col, weak = (a, b, -a - b), (w, -w)
    q = sum((c + x) ** 5 for c in col for x in weak) - 2 * sum(c ** 5 for c in col)
    c2, c3, w2 = sum(c ** 2 for c in col), sum(c ** 3 for c in col), sum(x ** 2 for x in weak)
    check(sp.expand(q / 120 - c3 * w2 / 12) == 0, "D = 8: one doublet and two singlet antiquarks leave tr C^3 tr W^2 / 12")
    check(sp.expand(sum(c ** 5 for c in col) - sp.Rational(5, 6) * c2 * c3) == 0,
          "tr C^5 = 5/6 tr C^2 tr C^3: unbalanced colour could pay it, so balanced colour is a real input")


# ---- neutral states -------------------------------------------------------------------------
W3 = -H                                              # cos of a third of a turn


def mean(elements):
    """Average of (trace on the left inner six + still charges) x (trace on the right inner six)."""
    return sum((lt + 16) * rt for lt, rt in elements) / F(len(elements))


def states():
    parts = {"space x space": 2 * 2, "space x inner": 2 * 6, "charges x space": 22 * 2, "charges x inner": 22 * 6}
    print("      24 left x 8 right =", parts)
    check(sum(parts.values()) == 24 * 8 == 192, "192 neutral products")
    check(2 * 2 + 22 * 2 == 24 * 2 == 48, "turning the six on the right keeps 24 x 2 = 48: graviton, dilaton, axion (4) and 22 charges (44)")
    check(2 * 6 + 22 * 6 == 24 * 6 == 144, "and removes 24 x 6 = 144, the 132 sizes among them")
    third = [6, 6 * W3, 6 * W3]
    halves = [6, -2, -2, -2]
    check(mean([(6, 6)]) == 132, "no turn: 132 sizes")
    check(mean([(x, x) for x in third]) == 18, "third on both sides: 18")
    check(mean([(x, x) for x in halves]) == 12, "two half turns on both sides: 12")
    check(mean([(6, x) for x in third]) == mean([(6, x) for x in halves]) == 0, "either of them on the right only: 0")
    check(mean([(6, 6), (6, -2)]) == 44, "one half turn on the right only: 44, so it is not enough")
    check(F(2, 2) == 1, "a force whose carriers have charge^2 = 2 in a lattice moved only by phases has level 2/2 = 1")


# ---- closed list and anomalies --------------------------------------------------------------
# class: (colour 0, 1, -1; weak 1 or 2; hidden 1 or 2; 6Y), left-handed
KNOWN = {(0, 1, 1, 6): "e", (0, 2, 1, -3): "L", (-1, 1, 1, 2): "d", (-1, 1, 1, -4): "u", (1, 2, 1, 1): "Q",
         (1, 2, 1, -5): "X"}
FAMILY = {"e": 1, "L": 1, "d": 1, "u": 1, "Q": 1}


def weight(c, k):
    return F(abs(c[0]), 3) + F(c[1] - 1, 4) + F(c[2] - 1, 4) + F(c[3] ** 2, 36) / k


def light(k, hidden=(1,), unit=6):
    """Classes of weight at most one, one of each conjugate pair, whole charge once colour (and the hidden force) bind."""
    out = []
    for c, w, h, y in product((0, 1, -1), (1, 2), hidden, range(-30, 31)):
        if (y + 2 * c + 3 * (w - 1) + 3 * (h - 1)) % unit or (c == 0 and y == 0):
            continue
        pair = ((c, w, h, y), (-c, w, h, -y))
        if weight(pair[0], k) <= 1 and not any(x in out for x in pair):
            out.append(next((x for x in pair if x in KNOWN), pair[0]))
    return sorted(out)


def anomalies(classes):
    rows = [[], [], [], [], [], []]
    for c, w, h, y in classes:
        n = 3 if c else 1
        rows[0].append(c * w * h)
        rows[1].append(abs(c) * w * h * y)
        rows[2].append((w == 2) * n * h * y)
        rows[3].append(n * w * h * y)
        rows[4].append(n * w * h * y ** 3)
        rows[5].append((h == 2) * n * w * y)
    return sp.Matrix(rows)


def pairing(classes):
    """Net number of each charge left by the electroweak breaking, for each colour and hidden charge."""
    slots = {}
    for i, (c, w, h, y) in enumerate(classes):
        for q in ((y + 3, y - 3) if w == 2 else (y,)):
            if (c, q) == (0, 0):
                continue
            key, s = ((c, h, q), 1) if (c, q) > (0, 0) and c >= 0 else ((-c, h, -q), -1)
            slots.setdefault(key, [0] * len(classes))[i] += s
    return sp.Matrix(list(slots.values()))


def names(classes):
    return [KNOWN.get(c, c) for c in classes]


def solutions(classes, extra=False):
    m = anomalies(classes)
    if extra:
        m = m.col_join(pairing(classes))
    return m.nullspace()


def charges():
    grid = [F(1, 2), F(2, 3), F(99, 100), F(1), F(5, 4), F(3, 2), F(5, 3), F(2), F(263, 100), F(8, 3), F(3)]
    for k in grid:
        cl = light(k)
        sol = solutions(cl)
        print(f"      k_Y = {str(k):7s} {len(cl)} charged classes {names(cl)}: {len(sol)} independent handed set(s)")
        want = 0 if k < 1 else 1 if k < F(8, 3) else 2
        check(len(sol) >= want and (k >= F(8, 3) or len(sol) == want), "as stated")
        if 1 <= k < F(8, 3):
            got = {n: v / max(sol[0]) for n, v in zip(names(cl), sol[0], strict=True)}
            check(all(got.get(n, 0) == FAMILY.get(n, 0) for n in got), "it is one whole family")
    check(weight((0, 1, 1, 6), F(1)) == 1, "the electron needs k_Y >= 1 exactly")
    full = [c for c, n in KNOWN.items() if n != "X"]
    check((pairing(full) * sp.ones(5, 1)).is_zero_matrix, "a whole family leaves nothing charged without a partner")
    eq3 = anomalies(full)[2, :]
    print("      weak^2 x Y: Q", eq3[full.index((1, 2, 1, 1))], " L", eq3[full.index((0, 2, 1, -3))], "(units 1/6): 3 x 1/6 = 1/2")


def hidden_part():
    q, quarks = (1, 2, 2, -2), {(1, 2, 1, 1): 4, (-1, 1, 1, -4): 4, (-1, 1, 1, 2): 4}
    extra = {q: 1, (-1, 1, 2, -1): 1, (-1, 1, 2, 5): 1}
    cl = list(quarks) + list(extra)
    n = sp.Matrix(list(quarks.values()) + list(extra.values()))
    check((anomalies(cl) * n).is_zero_matrix, "R8392: four quark families and three hidden doublets, no leptons: six anomalies cancel")
    check((pairing(cl) * n).is_zero_matrix, "and every charged component has a partner")
    print("      weights at 5/3:", [str(weight(c, F(5, 3))) for c in extra])
    for k in (F(1), F(5, 4), F(166, 100), F(5, 3), F(2), F(263, 100)):
        cl = light(k, (1, 2))
        a, b = len(solutions(cl)), len(solutions(cl, True))
        print(f"      k_Y = {str(k):7s} sets with anomalies only: {a}; with partners too: {b}")
        check(b == (1 if k < F(5, 3) else 2), "one below 5/3, two from 5/3 to 8/3")
        if k == F(5, 4):
            v = next(v for v in solutions(cl) if any(v[i] for i, c in enumerate(cl) if c[2] == 2))
            v -= v[cl.index((1, 2, 1, 1))] * sp.Matrix([FAMILY.get(KNOWN.get(c), 0) for c in cl])
            v *= sp.ilcm(*[x.q for x in v])
            print("      without asking for partners:", {n: int(x) for n, x in zip(names(cl), v, strict=True) if x})
            check((anomalies(cl) * v).is_zero_matrix and not (pairing(cl) * v).is_zero_matrix,
                  "below 5/3 a second set has no anomaly but leaves charged components alone: partners are a separate hypothesis")
        if b == 2:
            iq, il, ih = (cl.index(c) for c in ((1, 2, 1, 1), (0, 2, 1, -3), q)) if q in cl else (0, 0, 0)
            if q in cl:
                check(all(v[iq] - v[il] == 4 * v[ih] for v in solutions(cl, True)), "n_Q - n_L = 4 n_hidden")


# ---- redundancies ---------------------------------------------------------------------------
def multiplet(c, y6):
    """A doublet of 6Y = y6 and the two singlets the Higgs joins to it."""
    return [(c, 2, 1, y6), (-c, 1, 1, -y6 - 3), (-c, 1, 1, -y6 + 3)]


def drop():
    cl = multiplet(1, 0)
    n = sp.ones(3, 1)
    check((anomalies(cl) * n).is_zero_matrix and (pairing(cl) * n).is_zero_matrix,
          "one quark multiplet with y = 0: no anomaly, all can be heavy, charges in sixths")
    check(max(weight(c, F(5, 3)) for c in cl) <= 1, "and it fits at 5/3: 'nothing charged massless' does not give whole charges")
    v2 = F(5, 3) / 2 + H + F(2, 3)
    check(v2 == 2, "free-charge vector at 5/3 has square 2 (SU(5) or fractional charges)")
    check(F(3) / (1 + 1) == F(3, 2) and F(1, 3) + F(1, 4) < 1, "SU(5) at level 1 holds colour and weak force at level 1 without being separate")
    # the 2 and 3 of the chain
    for n in range(1, 5):
        print(f"      n = {n}: 8 = {8 - 2 * n} + {n} + {n}, D = {10 - 2 * n}")
    check([n for n in range(1, 5) if n % 2 and n > 1] == [3], "odd number of planes other than 1, at most 4: only 3")
    found = [c for c in combinations_with_replacement((F(0), F(1, 6), F(1, 3), H), 3) if sum(map(plane, (F(0),) + c)) == 0]
    print("      turns by sixths of three planes with right vacuum 0:", [[str(x) for x in c] for c in found])


def tip():
    x, c, m = sp.symbols("x c m", positive=True)     # x = |F_S|^2 term over |W|^2, c = |C|^2, m = gravitino^2 at C = 0
    v = m * sp.exp(c) * (x - 3 + c)
    m2 = sp.simplify(sp.diff(v, c).subs(c, 0))
    check(sp.simplify(m2 - m * (x - 2)) == 0, "scalar mass^2 at the tip = gravitino^2 x (x - 2)")
    check(m2.subs(x, 3) == m, "with zero energy, x = 3, it is + gravitino^2 for every untwisted charged scalar without a mass in W")
    # one loop, usual running with m^2 : A^2 : M^2 = 1 : 3 : 3 and T = sum over pairs of |coupling|^2
    t, g2c = sp.symbols("T g2C", positive=True)
    beta = sp.expand(t * (3 + 3) - 8 * g2c * 3)
    check(beta == sp.expand(12 * (t / 2 - 2 * g2c)), "16 pi^2 dm^2/dln(mu) = 12 (T/2 - 2 g^2 C) gravitino^2")
    for low in (1e7, 1e8, 1e9):
        print(f"      running from 8.6e17 to {low:.0e} GeV: the sign can only change if T/2 - 2 g^2 C > {float(16 * sp.pi ** 2 / 12 / sp.log(8.6e17 / low)):.2f}")


PARTS = {"steps": steps, "hand": hand_part, "eight": eight, "states": states, "charges": charges,
         "hidden": hidden_part, "drop": drop, "tip": tip}

if __name__ == "__main__":
    for name in sys.argv[1:] or PARTS:
        print(f"== {name}")
        PARTS[name]()
