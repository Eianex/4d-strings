"""Bookkeeping for reports/core-law.md, fourth edition: the law without imposing premise 3.

1. Which dimensions survive when one condition or fact is removed. The table of who uses what is
   written by hand from the reports; the program follows it, it does NOT prove the lemmas.
2. What becomes of each condition of the third edition (reports/core-law3.md), and both counts under
   the same marks and the same splitting.
3. Exact numbers of the four lines: sides, ceilings, room of colour in even D, the 12 + 12 corner.

31 Dec 2026, integration 95: rows 2, 3, 4, 7, 9, 12, 13 and F3, F4 follow core-review19,
core-review20, core-balance and core-measured; the hand now also uses row 9.
31 Dec 2026, integration 96: rows 2 and 4 have one more piece each (core-repair1) and row 13 is the
sentence of core-review22; the draft is now the fourth edition.
31 Dec 2026, integration 97: words of F2, F3 and F4 from core-review24, core-facts and
core-lean2; a run of
neighbouring dimensions is printed with its end, so that F2 reads 2 to 10 (R15766).
31 Dec 2026, integration 98: "oriented" leaves row 1 (-1 piece, core-rows); the regular pull of row
2 is exchanged for covariant factorisation (0, core-regular); that the first term of the series
approximates our world only spells out "weak, also inside" (0, core-review28); row 4 counts states
also in the vacuum of the rest (+1, core-review26); row 11 says sums of pieces and one speed (+2,
core-review25). 21 pieces become 23; rows stay 12.

Run: python agents/opus-5.5-high/scripts/core_law4.py   (less than a second)
"""

from fractions import Fraction as F

IMPOSED, EXTRA, OBS = "imposed", "observed in 4D, extrapolated", "observed"
DEDUCED = "deduced (R15241), not a condition"  # core-lasttwo, 31 Dec 2026

# name -> (mark, number of separate pieces the row holds)
NEW = {
    "1 closed": (IMPOSED, 1),
    "2 weak, not zero, also inside; poles that split into covariant vertices": (IMPOSED, 3),
    "3 flat, constant, one time and one space at least, no walls": (EXTRA, 1),
    "4 small part apart, also for the discards; finitely many states, its vacuum included": (
        IMPOSED,
        4,
    ),
    "5 positive probabilities": (IMPOSED, 1),
    "6 antiparticles: local, positive energy": (EXTRA, 1),
    "7 gravity, massless, is a vibration of that same string": (IMPOSED, 1),
    "8 forces and quarks are vibrations": (IMPOSED, 1),
    "9 collisions obey relativity, any mass and any D": (EXTRA, 1),
    "10 gravity reads no second conserved turn": (DEDUCED, 1),
    "11 one fast observer: three motions are sums of pieces, one speed, length = push": (
        IMPOSED,
        6,
    ),
    "12 three strings join at a point, no mark": (IMPOSED, 2),
    "13 the handed one-loop part obeys rows 5, 6 and 9, so charge sums close": (IMPOSED, 1),
}
FACTS = {
    "F1 quarks have spin 1/2": OBS,
    "F2 same flight and turn: the weak force feels some quark, no antiquark, no other colour": OBS,
    "F3 SU(3), SU(2), all coloured but the gluons has its own mass, colour whole": OBS,
    "F4 quarks and W light, not massless; weak force at the string like ours": EXTRA,
}
# third edition: name -> (mark, pieces, fate)
OLD = {
    "1a closed and oriented": (IMPOSED, 2, "stays"),
    "1b weak": (IMPOSED, 1, "stays"),
    "1c flat, constant, one time, no walls": (EXTRA, 1, "stays"),
    "1d small part apart, energies, one vacuum": (IMPOSED, 3, "stays"),
    "1e norms, also after rotating time": (IMPOSED, 2, "shorter: row 5"),
    "1e antiparticles": (EXTRA, 1, "stays"),
    "2a gravity at a point, overlap with J": (IMPOSED, 2, "shorter: rows 7 and 9"),
    "2b local representatives with ghosts": (IMPOSED, 2, "shorter: row 8"),
    "2c the path does not matter": (IMPOSED, 1, "shorter: row 12"),
    "3 one surface for all, own spin local": (IMPOSED, 2, "now a consequence of rows 9, 11 and 12"),
    "3' discards respect sides, motions, turns": (IMPOSED, 2, "out"),
    "4a local rules, no index, weight <= 2": (IMPOSED, 3, "out"),
    "4b one energy": (IMPOSED, 1, "out: inside row 11"),
    "4c Q^2 = 0, rules act on all strings": (IMPOSED, 2, "out"),
    "4d the usual polynomial Q": (IMPOSED, 4, "out"),
    "4e hermitian Q, nothing lost": (IMPOSED, 2, "out"),
    "one loop: charge sums close": (IMPOSED, 1, "stays"),
}

ROW = {name.split()[0]: name for name in (*NEW, *FACTS)}
LEMMAS = {
    "10": ["2", "3", "4", "5", "7", "9"],  # R15241: no second conserved turn
    "sides": ["1", "2", "3", "4", "5", "7", "9", "10", "11", "12"],
    "ceiling 26": ["sides"],
    "ceiling 10": ["sides", "8", "F1"],
    "hand": ["3", "9", "F2"],  # core-review19: relativity also here
    "odd": ["hand"],
    "2, 6, 10": ["hand", "6"],
    "colour not on 12": ["sides", "8", "12", "F3"],
    "24 + 24 out": ["sides", "8", "F1"],
    "D = 8": ["colour not on 12", "24 + 24 out", "hand", "6", "13", "F3", "F4"],
}
TOP = 40


def holds(name, removed):
    if name not in LEMMAS:
        return name != removed
    return all(holds(x, removed) for x in LEMMAS[name])


def survivors(removed=None):
    ok = {x: holds(x, removed) for x in ("ceiling 26", "ceiling 10", "odd", "2, 6, 10", "D = 8")}
    return [d for d in range(2, TOP + 1)
            if not (ok["ceiling 26"] and d > 26 or ok["ceiling 10"] and d > 10
                    or ok["odd"] and d % 2 or ok["2, 6, 10"] and d % 4 == 2
                    or ok["D = 8"] and d == 8)]


def short(ds):
    if len(ds) > 2 and ds == list(range(ds[0], ds[-1] + 1)):
        return f"all from {ds[0]}" if ds[-1] == TOP else f"all from {ds[0]} to {ds[-1]}"
    return ", ".join(map(str, ds[:6])) + (", ..." if len(ds) > 6 else "")


def count(rows):
    out = {}
    for mark, pieces, *_ in rows.values():
        n, p = out.get(mark, (0, 0))
        out[mark] = (n + 1, p + pieces)
    return out


def content(dim, dual, level):
    return F(level * dim, level + dual)


def main():
    print("1. remove one row: dimensions not excluded by this chain (up to 40)")
    assert survivors() == [4]
    for key, name in ROW.items():
        if key == "10":
            print(f"   {name}: deduced, not a condition")
            continue
        left = survivors(key)
        assert 4 in left and left != [4], key
        print(f"   {name}: {short(left)}")

    print("2. fate of the third edition")
    for name, (mark, _, fate) in OLD.items():
        print(f"   {name} [{mark}]: {fate}")
    for label, rows in (("third edition", OLD), ("fourth edition", NEW)):
        c = count({k: v for k, v in rows.items() if v[0] != DEDUCED})
        total = tuple(map(sum, zip(*c.values(), strict=True)))
        print(f"   {label}: rows {total[0]}, pieces {total[1]};",
              "; ".join(f"{m} {n} rows, {p} pieces" for m, (n, p) in c.items()))
    print("   F4 (R15065) is in both lists and in neither count")

    print("3. numbers")
    print("   2 x cost + least level of own spin that carries the graviton, allowed 2")
    # the graviton half without an oscillator turns s with s^2 / (2 level) <= cost
    for label, cost, spin in (("24", F(1), 0), ("12", F(1, 2), 1),
                              ("18 of 18 + 6", F(3, 4), F(3, 2)),
                              ("6 of 6 + 6", F(1, 4), 1)):
        level = F(spin) ** 2 / (2 * cost)
        total = 2 * cost + level
        assert (total == 2) == (label in ("24", "12"))
        print(f"     side {label}: {2 * cost} + {level} = {total}")
    assert 24 + 2 == 26 and F(12) / (1 + F(1, 2)) + 2 == 10
    print("   ceilings: 24 + 2 = 26; 12 / (3/2) + 2 = 10")
    need = content(8, 3, 3)
    assert need == F(8, 2) == 4
    print("   colour needs 8 / 2 =", need, "on a side of 12; room there:")
    for d in (10, 8, 6, 4):
        room = 12 - F(3, 2) * (d - 2)
        word = "fits" if room >= need else "does not fit"
        print(f"     D = {d}: 12 - {d - 2} x 3/2 = {room}; colour {word}")
        assert (room >= need) == (d in (4, 6))
    # own spin so(n) at level one fills exactly 1/2 per direction, so a second own spin has no place
    for n in (4, 6, 8):
        assert content(F(n * (n - 1), 2), n - 2, 1) == F(n, 2)
    print("   the whole own spin at level 1 takes 1/2 per direction (n = 4, 6, 8)")
    corner, there = 3 * F(1, 16), F(1, 2) - F(6, 16)
    assert corner > there
    print(f"   12 + 12 corner: three carriers cost {corner}, there is {there}")


if __name__ == "__main__":
    main()
