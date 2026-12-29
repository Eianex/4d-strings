# ruff: noqa: E501
"""CORE-8: why the left side stays at step 1, and which observed facts use the primes 2 and 3 (report core-left.md, R10840 to R10859).

  turns   all turns of a rank-6 lattice that keep one still plane and one charge of each kind: vacuum, first modes, det(1 - g), order
  type2   room for colour, weak force and hypercharge on a side that has climbed to step 2 (exact fractions)
  chiral  net families of the standard embedding of a turn, from fixed points: the 2 alone and the 3 alone both give handed matter
  split   the third equation from the common charge of m inner planes, without any turn
  cycle   M26 (left cycle of three E6, two generators) and the order-3 elements of E6: commuting fields of a plane
  flat    rank lost on the left and commuting untwisted fields per plane, for stored strings whose left side turns (R8420 method)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_left.py turns | type2 | chiral | split | cycle | flat
"""
import itertools
import json
import sys
from fractions import Fraction as F
from math import gcd, prod

import numpy as np

H = F(1, 2)


def phi(n):
    return sum(gcd(k, n) == 1 for k in range(1, n + 1))


def lattice_turns(rank=6):
    """Angles of the planes (0 < t <= 1/2) of every finite-order integer matrix of this rank with no fixed vector and determinant 1."""
    ds = [d for d in range(2, 200) if phi(d) <= rank]
    out = {}
    for n in range(1, rank + 1):
        for c in itertools.combinations_with_replacement(ds, n):
            if sum(map(phi, c)) == rank and c.count(2) % 2 == 0:
                t = sorted(F(k, d) for d in c if d > 2 for k in range(1, d // 2 + 1) if gcd(k, d) == 1) + [H] * (c.count(2) // 2)
                out[tuple(t)] = c
    return out


def at_one(d):
    """Cyclotomic polynomial of order d > 1 at 1: p if d is a power of the prime p, else 1."""
    p = next(q for q in range(2, d + 1) if d % q == 0)
    while d % p == 0:
        d //= p
    return p if d == 1 else 1


def turns():
    rows = []
    for t, c in lattice_turns().items():
        if any((a * t[0] + b * t[1] + t[2]).denominator == 1 for a in (1, -1) for b in (1, -1)):       # S and Q kept: a +- b +- c integer
            rows.append((-H + sum(t) / 2, t, prod(map(at_one, c)), np.lcm.reduce(c)))
    print("vacuum  angles  det(1 - g)  order  first boson, fermion mode")
    for v, t, det, n in sorted(rows):
        print(f"{v!s:>6}  {', '.join(map(str, t)):>18}  {det:>3}  {n:>3}   {min(t)}  {H - max(t)}")
        assert v == -(H - max(t)) or v == 0
    best = [r for r in rows if r[0] == min(x[0] for x in rows)]
    assert len(best) == 1 and best[0][1] == (F(1, 6), F(1, 6), F(1, 3)) and best[0][0] == F(-1, 6)
    assert sorted(r[1] for r in rows if r[2] == 3) == [(F(1, 12), F(1, 3), F(5, 12)), (F(1, 6), F(1, 6), F(1, 3))]
    print(len(rows), "turns; the lowest vacuum belongs to one only")


def type2():
    """A side at step 2 in D = 4 has 9 inner units.  A force G there takes dim G / 2 (one partner per boson) + the part of level k', k' dim / (k' + h)."""
    def units(dim, h, k):
        return F(dim, 2) + F(k * dim, k + h)
    c3, c2, y = units(8, 3, 1), units(3, 2, 1), F(3, 2)
    print("inner units: colour with triplets", c3, " weak with doublets", c2, " hypercharge", y, " total", c3 + c2 + y, " room", 9)
    assert (c3, c2, y) == (6, F(5, 2), F(3, 2)) and c3 + c2 + y == 10 > 9
    # spinor (R) states of that side: L0 >= dim/16 + (rest)/24 with |lambda + rho|^2 / k' >= |rho|^2 = h dim / 12 in the level part
    for name, dim, h in (("SU(2)", 3, 2), ("SU(3)", 8, 3), ("SU(5)", 24, 5)):
        for k in range(0, 40):
            kk = k + h
            c = units(dim, h, k)
            low = F(dim, 16) + (9 - c) / 24                                                   # trivial representation of the level part
            assert low - F(9, 24) == F(h * dim, 24 * kk) > 0                                  # = |rho|^2 / (2 (k' + h)), strange formula
        print(name, "on that side: its spinors have energy above zero by at least |rho|^2/(2k) at every level")
    left = 2 + 1 + 1
    print("on a side at step 1 the same forces take", left, "of 22 units")


def chiral():
    """Net 27 of the standard embedding = chi / 2, chi = (1/N) sum over pairs of the number of points fixed by both (0 if a plane is fixed)."""
    for n, w in ((4, (1, 1, 2)), (8, (1, 2, 5)), (8, (1, 3, 4)), (3, (1, 1, 1)), (6, (1, 1, 4)), (6, (1, 2, 3)), (12, (1, 4, 7))):
        assert sum(w) % n == 0
        fixed = {}
        for g in range(1, n):
            v = 1.0
            for a in w:
                v *= abs(1 - np.exp(2j * np.pi * a * g / n)) ** 2
            fixed[g] = round(v)
            assert abs(v - fixed[g]) < 1e-9
        fixed[0] = 0
        tot = sum(fixed[gcd(gcd(a, b), n) % n] for a in range(n) for b in range(n))
        assert tot % (2 * n) == 0
        print(f"turn {w}/{n}: chi {tot // n}, net families of E6 {tot // (2 * n)}")


def split():
    """m inner planes with one supersymmetric charge of each kind: a scalar of matter costs 1/(2m) in the common charge."""
    for m in range(1, 5):
        n = 8 - 2 * m
        vac, cost = -F(n, 16) - F(1, 24), F(1, 2 * m)
        rest = -F(3 * m - 1, 24) + H - cost
        print(f"inner planes {m}, D = {n + 2}: cost {cost}, vacuum of space + partners + common charge {vac}, sum {vac + cost}, all the rest {rest}")
        assert vac + cost + rest == 0 and (vac + cost == 0) == (m == 3)
    per = F(1, 24) + F(1, 48) + F(1, 72) + F(1, 144)
    assert per == F(1, 24) + F(1, 48) + F(1, 24) / 2 and F(1, 6) / per == 2


def cycle():
    """A field of a plane under the cycle a -> (a, z a, z^2 a) is one element a of E6 with the phase of omega; phi^3 acts as 1 on the roots (3 u is a weight)."""
    import origin4_planes as pl
    from four_planes_best import MODEL
    alg, rng = pl.Algebra(pl.E6), np.random.default_rng(1)

    def count(h):
        g = alg.shift(h)
        g0 = pl.eigenspace([g], [0])
        return g0.shape[1], [pl.flat(alg, g0, pl.eigenspace([g], [t]), rng) for t in (1 / 3, -1 / 3)]
    (s0, _, _), (u0, _, _) = MODEL
    assert np.abs(3 * (alg.R @ pl.E6 @ u0) - np.round(3 * (alg.R @ pl.E6 @ u0))).max() < 1e-9
    dim, c = count(s0)
    assert dim == 46                                                                             # SO(10) x U(1), level 3
    a2 = np.array([[1, 0], [0, 1], [-1, -1]])                                                    # roots a, b, -a-b; the last A2 is only shifted
    ph = {i: round(float(3 * (r @ pl.A2 @ (np.array([1.0, 0.0]) / 3)))) % 3 for i, r in enumerate(np.vstack([a2, -a2]))}
    print("M26: unbroken block", dim, " fields of the plane phases 1/3, -1/3 on the three E6 (fields, commuting):", c, " phases (thirds) of the roots of the shifted A2:", ph)
    print("order-3 elements of one E6 (labels, unbroken dimension, (fields, commuting) at 1/3 and -1/3):")
    marks = (1, 2, 2, 3, 2, 1)
    for m in itertools.product(range(4), repeat=6):
        s = 3 - sum(x * y for x, y in zip(m, marks, strict=True))
        if s >= 0:
            print("  ", (s, *m), *count(np.linalg.inv(pl.E6) @ np.array(m) / 3))


def flat():
    import origin4_planes as pl
    rng = np.random.default_rng(5)

    def report(name, alg, maps, phases, gens=()):
        full = pl.commutant(alg, np.eye(alg.n, dtype=complex), list(gens))
        def part(p):
            m = np.vstack([(g - np.exp(2j * np.pi * f) * np.eye(alg.n)) @ full for g, f in zip(maps, p, strict=True)])
            return full @ pl.null(m)
        g0 = part([0] * len(maps))
        x = g0 @ (rng.normal(size=g0.shape[1]) + 1j * rng.normal(size=g0.shape[1]))
        s = np.linalg.svd(pl.commutant(alg, g0, [x]), compute_uv=False)
        rank = int((s > 1e-7).sum())
        print(f"{name}: unbroken dimension {g0.shape[1]}, rank {rank}; per plane (fields, commuting) {[pl.flat(alg, g0, part(p), rng) for p in phases]}", flush=True)
        return rank

    for name in ("SU(3)^7", "M1"):
        alg, maps, phases, _ = pl.MODELS[name]()
        report(name, alg, maps, phases)
    # one generator only: N(E6^4) minus an A2, blocks 0 and 1 exchanged, block 3 reflected (data/e6_next_class.json)
    d = json.loads((pl.DATA / "e6_next_class.json").read_text())
    e6, p6 = pl.E6, [5, 1, 4, 3, 2, 0]
    pair, one = pl.Algebra(pl.block(e6, e6)), pl.Algebra(e6)
    swap = np.zeros((12, 12), int)
    swap[:6, 6:], swap[6:, :6] = np.eye(6, dtype=int), np.eye(6, dtype=int)
    refl = np.eye(6, dtype=int)[p6]
    for i, x in enumerate(d["direct"]):
        if x["twist"] != "Z6-I":
            continue
        h = np.array(x["18 h"]) / 18
        print(i, x["case"], x["group"], "net", x["readings"][0]["net"])
        parts = [(pair, swap, h[:12], ()), (one, np.eye(6, dtype=int), h[12:18], "A"), (one, refl, h[18:], "B")]
        for alg, nu, hh, k in parts:
            gens = []
            if k == x["case"]:
                for n in (1, 3):
                    e = np.zeros(alg.n, complex)
                    e[alg.rank + alg.ix[tuple(np.eye(6, dtype=int)[n])]] = 1
                    gens += [e, alg.dag(e)]
            report("   block " + ("exchanged" if alg is pair else k), alg, [alg.shift(hh) @ alg.lift(nu)], [[1 / 6], [1 / 6], [-1 / 3]], gens)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
