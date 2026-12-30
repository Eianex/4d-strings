"""core-mattercost: step 3 in the language of cost and content (exact fractions, two seconds).

Right side of step 2: 4 planes, content 12. n of them are inner, D = 10 - 2n. A right state is
r = (outer; inner). q = sum of the inner numbers, a charge of level n, costs q^2 / (2n).
Spin costs (outer)^2 / 2. The rest is what is left up to 1/2.

Part 1  the 24 massless right states for n = 1..4: spin + charge + rest.
Part 2  does "space + partners + common charge" alone close the account of matter?  (R10786 again)
Part 3  turned sectors in D = 4, both spin signs: what every massless state pays.
Part 4  M50 (no spacetime supersymmetry), all massless fermions.
Part 5  n = 1: phases of the two hands when the plane is turned by t.
Part 6  the right start of a turned sector against the 1/6 of matter.

Usage: PYTHONPATH=agents/opus-5.5-high/scripts python core_mattercost.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

import core_classes as cc

H = F(1, 2)


def pay(r, n):
    """(spin, charge) paid by a weight r whose last n numbers are the inner planes."""
    outer, inner = r[: 4 - n], r[4 - n:]
    q = sum(inner, F(0))
    return sum((x * x for x in outer), F(0)) / 2, q * q / (2 * n), q


def show(d):
    return ", ".join(f"{k} x{v}" for k, v in sorted(d.items(), key=str))


def part1():
    print("PART 1. spin + charge + rest = 1/2")
    for n in range(1, 5):
        table = Counter()
        for kind in "VSC":
            for r in cc.RIGHT[kind]:
                s, c, q = pay(r, n)
                name = {"V": "boson", "S": "fermion", "C": "fermion, other sign"}[kind]
                table[(name, f"|q|={abs(q)}", f"{s} + {c} + {H - s - c}")] += 1
        print(f" n = {n}, D = {10 - 2 * n}")
        for k, v in sorted(table.items()):
            print("   ", *k, f"  states {v}")


def part2():
    print("PART 2. matter pays 1/(2n) in spin + charge; the fields of space and charge weigh c/24")
    for n in range(1, 5):
        c = F(3, 2) * (8 - 2 * n) + 1
        print(f" n = {n}: 24 x 1/(2n) = {F(12, n)}; content of space + charge = {c}; "
              f"rest {24 * F(n - 1, 2 * n)} against {12 - c}; D = {10 - 2 * n}")
    print("  closes: 3n^2 - 13n + 12 = (n - 3)(3n - 4) = 0.   24/(2n) = D: (n - 2)(n - 3) = 0")


def sector(turn, sign):
    """Massless right states of a sector: (kind, r, bosonic quantum); sign flips the projection."""
    zero = sum((a % 1) * (1 - a % 1) / 2 for a in turn)
    out = []
    quanta = {F(0): 1}
    for a in turn:
        for e in (a % 1, 1 - a % 1):
            for m in range(1, 7):
                if 0 < m * e <= H:
                    quanta[m * e] = 1
    for half in (F(0), H):
        grids = [[half + t + j for j in range(-3, 4)] for t in (F(0), *turn)]
        for r in product(*grids):
            odd = sum(a - t for a, t in zip(r, (F(0), *turn), strict=True)) % 2
            want = (1 if half == 0 else 0) if not sign else (0 if half == 0 else 1)
            left = H - zero - cc.dot(r, r) / 2
            if odd == want and left in quanta:
                out.append(("fermion" if half else "boson", r, left))
    return out


TURNS = [("(1,1,-2)/3", (1, 1, -2), 3), ("(1,1,-2)/6", (1, 1, -2), 6),
         ("(1,2,-3)/6", (1, 2, -3), 6),
         ("(1,1,-2)/4", (1, 1, -2), 4), ("(1,1,1)/2", (1, 1, 1), 2), ("(1,1,1)/4", (1, 1, 1), 4)]


def part3():
    print("PART 3. turned sectors, D = 4: q and spin + charge of every massless state")
    for name, v, order in TURNS:
        for sign in (0, 1):
            seen = Counter()
            for kind, r, osc in sector([F(x, order) for x in v], sign):
                s, c, q = pay(r, 3)
                extra = f" + position quantum {osc}" if osc else ""
                seen[f"{kind} q={q} pays {s + c}{extra}"] += 1
            print(f"  {name}, sign {sign}: {show(seen)}")


def part4():
    print("PART 4. M50, no spacetime supersymmetry: massless fermions")
    zero7 = (F(0),) * 7
    t = F(1, 3)
    signop = ((*zero7, F(1), *zero7, F(1)), (F(1), F(0), F(0), F(0)), 2)
    third = ((t,) * 6 + (F(0),) * 2 + (t,) * 6 + (F(0),) * 2, (F(0), t, t, -2 * t), 3)
    for phase in ((0, t), (0, -t)):
        cc.OSC = phase
        got = cc.spectrum([signop, third], [(k, m) for k in range(2) for m in range(3)],
                          lambda s: (s[1] * t,) * 3)
        vec = sum(m for _, _, tag, r, m in got if abs(r[0]) == 1 and tag != "space") // 2
        if vec == 84:
            break
    # charges -> hand -> number; p is the left weight, opposite hand counted by its antiparticle
    count, hands = Counter(), defaultdict(Counter)
    for sec, p, _, r, m in got:
        if r[0].denominator == 2:
            s, c, q = pay(r, 3)
            mult = m * (27 if sec[1] else 1)
            count[(abs(q), s + c)] += mult
            hands[p, abs(q)][r[0]] += mult
    print("   (|q|, spin + charge): states, both hands:",
          {(str(a), str(b)): v for (a, b), v in count.items()})
    for q in (H, F(3, 2)):
        net = sum(abs(h[H] - h[-H]) for (p, k), h in hands.items() if k == q)
        print(f"   |q| = {q}: net hand summed over charges: {net}")


def part5():
    print("PART 5. n = 1: phase of the right spinor for hand + and hand -")
    for t in (F(1), F(1, 3)):
        ph = defaultdict(set)
        for r in cc.RIGHT["S"]:
            hand = "+" if sum(x < 0 for x in r[:3]) % 2 == 0 else "-"
            ph[hand].add(str(r[3] * t % 1))
        print(f"   turn {t}:", {k: sorted(v) for k, v in ph.items()})


def part6():
    print("PART 6. right start before projection, its q, and the rest of start and matter")
    for name, v, order in TURNS[:4]:
        turn = [F(x, order) for x in v]
        zero = sum((a % 1) * (1 - a % 1) / 2 for a in turn)
        states = sorted((cc.dot(r, r) / 2 + zero - H, r) for r in
                        product(*[[t + j for j in range(-2, 3)] for t in turn]))
        low = states[0][0]
        info = {(str(sum(r, F(0))), str(e + H - sum(r, F(0)) ** 2 / 6))
                for e, r in states if e == low}
        print(f"   {name}: start {low}, (q, rest) = {sorted(info)}")


if __name__ == "__main__":
    for part in (part1, part2, part3, part4, part5, part6):
        part()
