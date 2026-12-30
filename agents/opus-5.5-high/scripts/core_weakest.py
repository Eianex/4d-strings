"""core-weakest: exact sums of the chain 26 -> 10 -> 4 and the Z8-I control.

No string is built.
"""
from fractions import Fraction as F


def boson(t):
    """Vacuum energy of one complex boson turned by t of a full turn, 0 <= t <= 1."""
    return F(-1, 12) + t * (1 - t) / 2


def fermion(t):
    """Vacuum energy of its NS partner, |t| <= 1/2."""
    return F(-1, 24) + t * t / 2


def vacuum(angles):
    return sum(boson(t) + fermion(t) for t in angles)


def main():
    out = []
    say = out.append
    assert boson(F(0)) / 2 == F(-1, 24) and fermion(F(0)) / 2 == F(-1, 48)
    say(f"per still direction: 1/24 + 1/48 = {F(1, 24) + F(1, 48)}")
    say(f"step 1: 1 / (1/24) = {1 / F(1, 24)}; step 2: (1/2) / (1/16) = {F(1, 2) / F(1, 16)}")
    s = F(1, 24) + F(1, 48) + F(1, 72) + F(1, 144)
    say(f"owner's step 3: sum {s}, (1/6) / sum = {F(1, 6) / s}")
    b, f = boson(F(1, 6)) / 2, fermion(F(1, 6)) / 2
    say(f"plane turned 1/6, per real direction: boson {b}, fermion {f}")
    b, f = boson(F(1, 3)) / 2, fermion(F(1, 3)) / 2
    say(f"plane turned 1/3, per real direction: boson {b}, fermion {f}")
    say("right turn (one still plane first) | vacuum | share per open direction | debt / (1/16)")
    turns = ((3, (1, 1, 1)), (6, (1, 1, 2)), (8, (1, 2, 3)), (7, (1, 2, 3)))
    for n, parts in turns:
        name = " ".join(f"{k}/{n}" for k in parts)
        turn = tuple(F(k, n) for k in parts)
        e = vacuum((F(0),) + turn)
        assert e == F(-1, 2) + sum(turn) / 2
        say(f"  {name} | {e} | {-e / 2} | {-e / F(1, 16)}")
    # handed quark (3,2) with colour otherwise balanced: exp(C + W) in D dimensions
    say(f"D = 8, five places C^3 W^2: 1/(3! 2!) = {F(1, 12)} per quark, nothing else carries both")
    say(f"D = 4, three places C^3: 2 - 1 - 1 = {2 - 1 - 1}")
    # with only 3 and 3bar handed the D = 4 cubic sum is n3 - n3bar: no anomaly = balance
    print("\n".join(out))


if __name__ == "__main__":
    main()
