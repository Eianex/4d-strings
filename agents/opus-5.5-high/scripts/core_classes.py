"""core-classes: are the right classes of step 3 'spin sign x charge modulo 3'? (exact)

Conventions: r = (r0; r1, r2, r3) is the SO(8) weight of the right side, r0 the plane of space,
F = 2 r0 mod 2.  With n inner planes q is the sum of their weights and
c = q - n r0 mod n (the supercharge (1/2)^4 has c = 0).

Part 1  n = 0..4 inner planes: massless right states by class, and what the turn (1/n)^n measures.
Part 2  M50, every massless state: classes, twins with the same left side, hands of class 0.
Part 3  the rival without a 3: half turn in the three planes, order 4 on spinors.
Part 4  version B: what each power of (1,1,-2)/6 measures.
Part 5  24 / (ways to close) against 8 - 2 n.

Usage: PYTHONPATH=agents/opus-5.5-high/scripts python core_classes.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

H, T = F(1, 2), F(1, 3)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), F(0))


def right_weights():
    """The 24 weights of length one of SO(8): vector V, spinors S (gravitino) and C (sign class)."""
    out = {"V": [], "S": [], "C": []}
    for i in range(4):
        for s in (1, -1):
            out["V"].append(tuple(F(s) if j == i else F(0) for j in range(4)))
    for s in product((H, -H), repeat=4):
        out["S" if sum(s) % 2 == 0 else "C"].append(s)
    return out


RIGHT = right_weights()


def cls(r, n):
    """(F, c): spin sign and charge class modulo n; the inner planes are the last n."""
    return int(2 * r[0]) % 2, (sum(r[4 - n:], F(0)) - n * r[0]) % n if n else 0


def part1():
    print("PART 1. Massless right states (V, S) by class (F, c); D = 10 - 2n")
    for n in range(5):
        count = Counter(cls(r, n) for k in "VS" for r in RIGHT[k])
        text = ", ".join(f"F={f} c={c}: {m}" for (f, c), m in sorted(count.items()))
        print(f"n = {n}, D = {10 - 2 * n}: {text}")
        if n:
            phase = {}
            for k in "VSC":
                for r in RIGHT[k]:
                    phase.setdefault(cls(r, n), set()).add((sum(r[4 - n:], F(0)) / n) % 1)
            single = all(len(p) == 1 for p in phase.values())
            seen = {min(p) for p in phase.values()}
            print(f"   turn (1/{n})^{n}: phase fixed by (F, c): {single}; phases {len(seen)} for "
                  f"{len(phase)} classes: {sorted(map(str, seen))}")
        if n in (1, 2, 3):
            hands = defaultdict(Counter)
            for k in "VS":
                for r in RIGHT[k]:
                    outer = r[:4 - n]
                    sign = 0 if k == "V" else (1 if sum(x < 0 for x in outer) % 2 == 0 else -1)
                    if k == "S" or not any(outer):
                        name = ("fermion hand", sign) if k == "S" else ("scalar", 0)
                        hands[sum(r[4 - n:], F(0))][name] += 1
            for q in sorted(hands):
                print(f"   q = {q}: {dict(hands[q])}")


def e8_shifted(shift, top):
    """Vectors P + shift of E8 with length^2 <= top."""
    out = []

    def go(i, left, acc, half):
        if i == 8:
            p = [a - s for a, s in zip(acc, shift, strict=True)]
            if sum(p) % 2 == 0:
                out.append(tuple(acc))
            return
        base = shift[i] + half
        lo = base - (base.numerator // base.denominator) - 3
        for a in (lo + j for j in range(7)):
            if a * a <= left:
                go(i + 1, left - a * a, [*acc, a], half)

    for half in (F(0), H):
        go(0, F(top), [], half)
    return out


def spectrum(ops, sectors, planes_left):
    """Massless states: list of (sector, left weight, left oscillator, r, multiplicity).

    ops = [(V, v, order)], generalised shifts; the right lattice is V + S.
    planes_left(sector) = turn of the three planes on the left in that sector (fractions).
    """
    out = []
    for sec in sectors:
        shift = [sum(k * op[0][i] for k, op in zip(sec, ops, strict=True)) for i in range(16)]
        turn = [sum(k * op[1][i] for k, op in zip(sec, ops, strict=True)) for i in range(4)]
        angles = planes_left(sec)
        zero = sum((a % 1) * (1 - a % 1) / 2 for a in angles)
        rights = []
        for half in (F(0), H):
            grids = []
            for t in turn:
                b = t + half
                f = b.numerator // b.denominator
                grids.append([b - f + j for j in range(-3, 3)])
            for r in product(*grids):
                w = [a - t for a, t in zip(r, turn, strict=True)]
                if dot(r, r) / 2 + zero == H and sum(w) % 2 == (1 if half == 0 else 0):
                    rights.append(r)
        # left: length^2 / 2 + oscillators + zero = 1
        bound = 2 * (1 - zero)
        first = e8_shifted(shift[:8], bound)
        second = e8_shifted(shift[8:], bound)
        by = defaultdict(list)
        for p in second:
            by[dot(p, p)].append(p)
        lefts = []
        for p in first:
            for n2, ps in by.items():
                rest = 1 - zero - (dot(p, p) + n2) / 2
                if rest < 0:
                    continue
                for tag, energy, phase, mult in oscillators(angles):
                    if energy == rest:
                        lefts += [((*p, *x), tag, phase, mult) for x in ps]
        for p, tag, phase, mult in lefts:
            for r in rights:
                ok = True
                for j, (v, t, _) in enumerate(ops):
                    x = dot(p, v) - dot(r, t) - (dot(v, shift) - dot(t, turn)) / 2 + phase * OSC[j]
                    ok &= x.denominator == 1
                if ok:
                    out.append((sec, p, tag, r, mult))
    return out


OSC = (0, 0)


def oscillators(angles):
    """(name, energy, phase in units of the turn, multiplicity); 18 = 16 charges + 2 of space."""
    yield "", F(0), 0, 1
    if all(a % 1 == 0 for a in angles):
        yield "charge", F(1), 0, 16
        yield "space", F(1), 0, 2
        yield "z", F(1), 1, 3
        yield "zbar", F(1), -1, 3
    else:
        a = angles[0] % 1
        for e, s in ((a, 1), (1 - a, -1)):
            yield f"twisted {e}", e, s, 3


def report(states, fixed, n=3):
    """Counts, classes and twins; the left side is (sector, weight, oscillator)."""
    table, left = Counter(), defaultdict(set)
    for sec, p, tag, r, mult in states:
        k = (sec, "fermion" if r[0].denominator == 2 else ("vector" if r[0] else "scalar"),
             "+" if r[0] > 0 else "-" if r[0] < 0 else "0", (sum(r[1:], F(0)) - 3 * r[0]) % 3)
        table[k] += mult * fixed(sec)
        left[(sec, p, tag)].add((k[1], k[2], k[3], sum(r[1:], F(0))))
    for k, m in sorted(table.items(), key=str):
        print(f"   sector {k[0]} {k[1]:8} hand {k[2]} class {k[3]}: {m}")
    two = [x for x, s in left.items() if len({c for *_, c, _ in s}) > 1]
    print(f"   left sides: {len(left)}; carrying two different classes: {len(two)}")
    hand = {x: {h for kind, h, *_ in s if kind == "fermion"} for x, s in left.items()}
    both = [x for x in left if len(hand[x]) == 2]
    print("   left sides with fermions of both hands, by class:",
          dict(Counter(str(sorted({int(c) for *_, c, _ in left[x]})) for x in both)))
    one = [x for x in left if len(hand[x]) == 1]
    print("   left sides with fermions of one hand, by class:",
          dict(Counter(str(sorted({int(c) for *_, c, _ in left[x]})) for x in one)))
    charges = defaultdict(set)
    for (_, p, tag), s in left.items():
        charges[(p, tag)] |= {c for *_, c, _ in s}
    again = sum(len(c) > 1 for c in charges.values())
    print("   same left charges in two classes, all sectors together:", again)
    anti = {x: {(h, c, q) for kind, h, c, q in s if kind == "fermion"} for x, s in left.items()}
    alike = [x for x in one for y in [(tuple(-a for a in x[1]), x[2])]
             if any(anti.get((sec, *y)) == anti[x] for sec in {k[0] for k in left})]
    print("   one-hand left sides whose opposite charges have the same hand and class:", len(alike))
    scal = [x for x, s in left.items() if len({q for kind, _, _, q in s if kind == "scalar"}) > 1]
    print("   left sides whose scalars have both q = +1 and q = -1:", len(scal))
    return table


def part2():
    global OSC
    print("PART 2. M50 = sign x third, every massless state")
    zero7 = (F(0),) * 7
    sign = ((*zero7, F(1), *zero7, F(1)), (F(1), F(0), F(0), F(0)), 2)
    third = ((T,) * 6 + (F(0),) * 2 + (T,) * 6 + (F(0),) * 2, (F(0), T, T, -2 * T), 3)
    for osc in ((0, T), (0, -T)):
        OSC = osc
        sectors = [(k, m) for k in range(2) for m in range(3)]
        got = spectrum([sign, third], sectors, lambda s: (s[1] * T,) * 3)
        fixed = lambda s: 27 if s[1] else 1  # noqa: E731
        vec = sum(m for s, p, tag, r, m in got if abs(r[0]) == 1 and tag != "space") // 2
        fer = sum(m * fixed(s) for s, p, tag, r, m in got if r[0] == H)
        sca = sum(m * fixed(s) for s, p, tag, r, m in got if r[0] == 0)
        print(f" oscillator phase {osc[1]}: forces {vec}, one-hand fermions {fer},"
              f" complex scalars {F(sca, 2)}"
              " (known: 84, 896, 369 + 9)")
        if (vec, fer, sca) == (84, 896, 756):
            report(got, fixed)
            break


def part3():
    global OSC
    print("PART 3. Half turn in the three planes (order 4 on spinors), no supersymmetry, unturned")
    q = F(1, 4)
    v = (H, H, H, *(F(0),) * 5, *(q,) * 7, -q)
    turn = (F(0), H, H, H)
    print("   order x (V^2 - v^2) =", 4 * (dot(v, v) - dot(turn, turn)), "(even = consistent)")
    OSC = (H,)
    got = spectrum([(v, turn, 4)], [(0,)], lambda s: (F(0),) * 3)
    print("   forces:", sum(m for s, p, tag, r, m in got if r[0] == 1 and tag != "space"))
    phases = {k: dict(Counter(str(dot(r, turn) % 1) for r in RIGHT[k])) for k in "VS"}
    print("   phases of the operation:", phases)
    report(got, lambda s: 1)


def part4():
    print("PART 4. Version B: turn (1,1,-2)/6; phase of each power on the massless right states")
    for j in range(1, 4):
        turn = (F(0), F(j, 6), F(j, 6), F(-2 * j, 6))
        seen = defaultdict(set)
        for k in "VS":
            for r in RIGHT[k]:
                seen[tuple(int(x) for x in cls(r, 3))].add(str(dot(r, turn) % 1))
        print(f"   power {j}:", {k: sorted(v) for k, v in sorted(seen.items())})


def ways(level):
    out, m, p = F(level), level, 2
    while m > 1:
        if m % p == 0:
            out *= F(p + 1, p)
            while m % p == 0:
                m //= p
        p += 1
    return int(out)


def part5():
    print("PART 5. 24 / ways against 8 - 2n")
    for n in range(4):
        one = 1 if n == 0 else n
        cyclic = 2 * n if n % 2 else 2  # order of the turn (1/n)^n on the spinors
        both = ways(2 * one)  # order 2 joined with order n
        print(f"   n = {n}: free {8 - 2 * n}; the turn alone, order {cyclic}: 24/{ways(cyclic)} = "
              f"{F(24, ways(cyclic))}; sign and n: 24/{both} = {F(24, both)}")
    print("   ways by class of an order-6 operation:", {"g, g5": 6, "g2, g4": 3, "g3": 2, "1": 1})
    print("   phases of order 6, 3, 2, 1 in Z6:", [2, 2, 1, 1])


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    part5()
