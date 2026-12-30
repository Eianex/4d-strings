# ruff: noqa: E501
"""core-halves: the two roads from 10 to 4, two half turns against one third of a turn (exact fractions)

Right side: 8 transverse directions = 4 planes, plane 0 is space.  Per real direction, with
its partner in the NS sector: still -(1/24 + 1/48) = -1/16; a plane turned by t <= 1/2 has
boson -1/24 + t(1-t)/4 and partner -1/48 + t^2/4 per direction.

  classes  vacuum of each class, term by term; lowest modes; still planes; supercharges kept
  average  still directions as the average trace, and who pays the vacuum energy
  hands    pairs (g, h) without a common axis, hand and phases of the turned classes
  houses   right lattices of rank six on which a right-only group fits, and copies per class
  points   16 and 8 points per class (27 and 9 for the third) as left weights times right copies
  masses   which three-field terms the right side allows for one Q and one u per class
  forces   two half turns as phases on one E8: which root systems stay; lines of order two

No new string is built.  Run: python agents/opus-5.5-high/scripts/core_halves.py [part ...]
"""
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import isqrt

import numpy as np

H = F(1, 2)
Z = (F(0),) * 4
G1, G2, G3 = (F(0), F(0), H, -H), (F(0), -H, F(0), H), (F(0), -H, H, F(0))   # signs that keep one supercharge
T1, T2 = (F(0), F(1, 3), F(1, 3), -F(2, 3)), (F(0), F(2, 3), F(2, 3), -F(4, 3))
HALVES = {"1": Z, "h1": G1, "h2": G2, "h3 = h1 h2": G3}
THIRD = {"1": Z, "g": T1, "g^2": T2}


def small(t):
    t = t % 1
    return min(t, 1 - t)


def parts(t):
    """(boson, partner) NS vacuum energy of ONE real direction of a plane turned by t"""
    t = small(t)
    return -F(1, 24) + t * (1 - t) / 4, -F(1, 48) + t * t / 4


def vacuum(g):
    return sum(2 * sum(parts(t)) for t in g)


def spinors():
    """the eight gravitino weights (even number of minus signs)"""
    return [s for s in product((H, -H), repeat=4) if sum(s) % 2 == 0]


def phase(g, r):
    return sum((a * b for a, b in zip(g, r, strict=True)), F(0)) % 1


def classes():
    for name, group in (("TWO HALF TURNS", HALVES), ("ONE THIRD", THIRD)):
        print(name)
        for k, g in group.items():
            print(f"  {k:11s} turns {[str(small(t)) for t in g[1:]]}  still planes {sum(small(t) == 0 for t in g)}"
                  f"  right NS vacuum {str(vacuum(g)):>5s}  modes (boson, partner) by plane {[(str(small(t) or F(1)), str(H - small(t))) for t in g]}")
        kept = [s for s in spinors() if all(phase(g, s) == 0 for g in group.values())]
        print("  supercharge weights kept:", len(kept), "of 8")
    for t in (F(0), H, F(1, 3), F(1, 6)):
        b, f = parts(t)
        print(f"  one direction turned {t}: boson {b}, partner {f}, together {b + f}")
    kept = [s for s in spinors() if phase(G1, s) == 0]
    print("  after h1 alone:", len(kept), "of 8")
    left_h = -1 + 4 * F(1, 16) + F(1, 4)
    left_t = -1 + 3 * F(1, 9) + F(1, 3)
    print(f"  left, geometric turn with standard embedding: half {left_h}, third {left_t}; phases only: multiples of 1/2 and of 1/3")


def average():
    for name, group in (("halves", HALVES), ("third", THIRD)):
        tr = [sum(2 * (1 if small(t) == 0 else (-1 if small(t) == H else -H)) for t in g) for g in group.values()]
        print(f"{name}: traces on the 8 directions {[str(x) for x in tr]}, average {F(sum(tr)) / len(tr)}")
    for k in range(4):
        print(f"  {k} commuting half turns, only the unturned class below zero: 8 / 2^{k} = {F(8, 2**k)}, D = {F(8, 2**k) + 2}")
    pay = {p: sum(sum(parts(g[p])) for g in HALVES.values()) for p in range(4)}
    print("  halves, one direction of each plane summed over the 4 elements:", {p: str(v) for p, v in pay.items()},
          "; total", sum(vacuum(g) for g in HALVES.values()))
    ways = [sum(parts(F(0))) + 3 * sum(parts(F(1, 3)))]
    print("  third, one turned direction over the 1 + 3 ways:", ways[0], "; one space direction:", 4 * sum(parts(F(0))))
    # orbits of commuting pairs under (g,h) -> (g,gh), (g,h) -> (h,g^-1), and signs
    els = list(HALVES)
    mul = {(a, b): next(k for k, v in HALVES.items() if [small(x + y) for x, y in zip(HALVES[a], HALVES[b], strict=True)]
                        == [small(x) for x in v]) for a in els for b in els}
    left, orbits = set(product(els, els)), []
    while left:
        todo, orb = [left.pop()], set()
        while todo:
            p = todo.pop()
            if p in orb:
                continue
            orb.add(p)
            todo += [(p[0], mul[p]), (p[1], p[0])]
        left -= orb
        orbits.append(len(orb))
    print("  ways to close, by orbit, two half turns:", sorted(orbits), "(the orbit of 6 has no unturned string in it: the ceiling argument does not apply to it)")


def hands():
    pairs = [(a, b) for a in HALVES for b in HALVES
             if not any(small(HALVES[a][p]) == 0 and small(HALVES[b][p]) == 0 for p in (1, 2, 3))]
    print("halves: pairs without common axis", len(pairs), "of 16, with g = 1 among them:", sum(a == "1" for a, _ in pairs))
    pairs = [(a, b) for a in THIRD for b in THIRD if (a, b) != ("1", "1")]
    print("third: pairs without common axis", len(pairs), "of 9, with g = 1 among them:", sum(a == "1" for a, _ in pairs))
    for name, _group, tw, probe in (("h1", HALVES, G1, G2), ("g", THIRD, T1, T1)):
        out = Counter()
        for r in product(range(-6, 7), repeat=4):
            for shift in (0, H):
                w = tuple(x + shift for x in r)
                if (sum(w) % 2 == 1) if shift == 0 else (sum(w) % 2 == 0):
                    p = tuple(a + b for a, b in zip(w, tw, strict=True))
                    osc = sum(small(t) * (1 - small(t)) / 2 for t in tw)
                    if sum(x * x for x in p) / 2 + osc == H:
                        out["boson" if shift == 0 else "fermion", str(p[0]), str(phase(probe, p))] += 1
        print(f"  massless right states of class {name}: (kind, spin, phase of the {'second half turn' if name == 'h1' else 'third'}) -> number")
        for k, v in sorted(out.items()):
            print("    ", k, v)
    print("  halves, scalars of the unturned class, phases (h1, h2) of +e_i and -e_i:",
          [(tuple(str(phase(g, tuple(F(s) if j == i else F(0) for j in range(4)))) for g in (G1, G2)))
           for i in (1, 2, 3) for s in (1, -1)])


def solve(basis, v):
    """integer coordinates of v in basis?"""
    c = np.linalg.solve(np.array(basis, float).T, np.array(v, float))
    return bool(np.all(np.abs(c - np.round(c)) < 1e-9))


def houses():
    """Right-only group: every element must act trivially on L*/L.  In unit coordinates D_n is even
    and A1 + A1 = D_2, A3 = D_3, so D_a + D_b + ... covers the cases; h changes signs."""
    print("exponent argument: (1-h1)x + (1-h2)x + (1-h3)x = 4x lies in L for x in L*, so the number of classes is a power of 2;")
    print("the third needs 3 (E6) or 27 (A2^3), core-second2 R12040: no common house")
    cases = {"D6": (6, [(0, 1), (2, 3), (4, 5)]), "D4 + D2": ((4, 2), [(0, 1), (2, 3), (4, 5)]),
             "D3 + D3": ((3, 3), [(0, 3), (1, 4), (2, 5)]), "D2 + D2 + D2": ((2, 2, 2), [(0, 1), (2, 3), (4, 5)]),
             "D2 + D2 + D2, crossed": ((2, 2, 2), [(0, 2), (1, 4), (3, 5)])}
    for name, (blocks, planes) in cases.items():
        blocks = (blocks,) if isinstance(blocks, int) else blocks
        basis, at = [], 0
        for n in blocks:
            for i in range(n - 1):
                basis.append([0] * (at + i) + [1, -1] + [0] * (6 - at - i - 2))
            basis.append([0] * (at + n - 2) + [1, 1] + [0] * (6 - at - n))
            at += n
        b = np.array(basis, float)
        dual = np.linalg.inv(b).T
        det = round(np.linalg.det(b @ b.T))
        ok, copies = True, []
        for still in planes:
            sign = np.array([1 if i in still else -1 for i in range(6)], float)
            ok &= all(solve(basis, d - sign * d) for d in dual)
            # moving sublattice: vectors of L with zero in the still plane; its number of classes
            move = [i for i in range(6) if i not in still]
            vec = [np.array(v)[move] for v in product((-2, -1, 0, 1, 2), repeat=6)
                   if v[still[0]] == v[still[1]] == 0 and sum(x * x for x in v) <= 4 and any(v) and solve(basis, v)]
            best = min(d for d in (round(abs(np.linalg.det(np.array(c)))) for c in combinations(vec, 4)) if d)
            assert isqrt(16 // best**2) ** 2 == 16 // best**2
            copies.append(isqrt(16 // best**2))
        print(f"  {name:22s} classes {det:3d}  right-only half turns fit: {ok}  copies per class {copies}")
    print("  the third: copies = sqrt(27 / classes): E6", isqrt(27 // 3), ", A2^3", isqrt(27 // 27))


def points():
    a1 = [(F(1, 4) * s) ** 2 * 2 for s in (1, -1)]      # p = +-1/(2 sqrt 2), two lightest left weights of each SU(2)
    print("SU(2)^6 point: left turn = left phase; lightest left weights per class 2^4 =", len(a1) ** 4, "energy", 4 * a1[0] / 2, "= 4/16")
    d4 = Counter()
    for p in product([F(k, 2) for k in range(-4, 5)], repeat=4):
        w = tuple(x - y for x, y in zip(p, (H, H, F(0), F(0)), strict=True))
        if all(x.denominator == 1 for x in w) and sum(x * x for x in p) == H:
            d4["scalar" if sum(w) % 2 == 0 else "vector"] += 1
    print("SO(12) point: lightest left weights with no momentum in the still plane", dict(d4), "x 2 right copies =", 2 * sum(d4.values()))
    print("third: SU(3)^3 point 3^3 x 1 = 27; E6 point 9 x 3 = 27")
    print("net families, standard embedding: halves 3 x 16 = 48 or 3 x 8 = 24; third 27 + 9 = 36; from 16 to 1: four halvings; from 27 to 1: three thirds")


def rank_pattern(cells):
    m = np.zeros((3, 3))
    for i, j in cells:
        m[i, j] = 1
    return np.round(np.linalg.svd(m)[1], 6).tolist()


def masses():
    charge = {"U1": (1, 0, 0), "U2": (0, 1, 0), "U3": (0, 0, 1), "h1": (0, H, H), "h2": (H, 0, H), "h3": (H, H, 0)}
    good = [c for c in combinations_with_replacement(charge, 3)
            if tuple(sum(F(charge[x][k]) for x in c) for k in range(3)) == (1, 1, 1)]
    print("halves: three-field terms allowed by the right side:", good)
    for higgs in charge:
        cells = [(i, j) for i in range(3) for j in range(3) if tuple(sorted((higgs, f"h{i + 1}", f"h{j + 1}"))) in {tuple(sorted(c)) for c in good}]
        print(f"  Q, u one per turned class, Higgs in {higgs}: entries {cells}, masses {rank_pattern(cells)}")
    eps = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], float)
    print("third on E6: masses", np.round(np.linalg.svd(eps)[1], 6).tolist(), "for every Higgs (R12042)")


def e8_roots():
    out = []
    for i, j in combinations(range(8), 2):
        for s, t in product((2, -2), repeat=2):
            v = [0] * 8
            v[i], v[j] = s, t
            out.append(v)
    out += [list(s) for s in product((1, -1), repeat=8) if np.prod(s) == 1]
    return np.array(out)                          # twice the root


def name_roots(roots, idx):
    """simply laced components by (rank, number of roots)"""
    r = roots[idx]
    adj = (r @ r.T) != 0
    left, comp = set(range(len(idx))), []
    while left:
        todo, c = [left.pop()], []
        while todo:
            a = todo.pop()
            c.append(a)
            new = [b for b in left if adj[a, b]]
            left.difference_update(new)
            todo += new
        n, k = len(c), np.linalg.matrix_rank(r[c])
        comp.append({(1, 2): "A1", (2, 6): "A2", (3, 12): "A3", (4, 24): "D4", (6, 72): "E6", (7, 126): "E7", (8, 240): "E8"}.get(
            (k, n), f"A{k}" if n == k * (k + 1) else f"D{k}" if n == 2 * k * (k - 1) else "?"))
    return " ".join(sorted(comp)) or "none"


def forces():
    roots = e8_roots()
    simple = [r for r in roots if tuple(r) > (0,) * 8]
    pos = {tuple(r) for r in simple}
    simple = np.array([r for r in simple if not any(tuple(r - s) in pos for s in simple)])
    assert len(simple) == 8
    half = {}
    for c in product((0, 1), repeat=8):
        w = np.array(c) @ simple                 # twice a lattice vector; the element is exp(2 pi i w / 4)
        half[c] = ((roots @ w) // 4) % 2 == 0    # alpha . lambda even <=> the root stays
    masks = [m for c, m in half.items() if any(c)]
    one = Counter(name_roots(roots, np.flatnonzero(m)) for m in masks)
    print("one half turn on E8:", dict(one))
    two, memo = Counter(), {}
    for a, b in combinations(range(255), 2):
        m = masks[a] & masks[b]
        k = m.tobytes()
        if k not in memo:
            memo[k] = name_roots(roots, np.flatnonzero(m))
        two[memo[k]] += 1
    print("two half turns on E8 (each subgroup counted three times):", dict(two))
    print("  colour SU(3) exactly in some case:", any("A2" in k.split() for k in two))
    pairs = {k: np.frombuffer(k, bool) for k in memo}
    three = set()
    for m in pairs.values():
        for n in masks:
            three.add((m & n).tobytes())
    names = Counter(name_roots(roots, np.flatnonzero(np.frombuffer(k, bool))) for k in three)
    print("three:", dict(names))
    print("  A2 present:", [k for k in names if "A2" in k.split()], " A2 and A1 together:", [k for k in names if {"A1", "A2"} <= set(k.split())])
    # by hand: roots that stay = root classes of E8/2E8 inside a subspace W of dimension 8 - k (k half turns), q = x.x/2 mod 2.
    # an A2 (a, b) is a whole component <=> q = 1 on every non-zero w of W orthogonal to it (else a + w is a root tied to b),
    # so W = A2 + U with dim U <= 2: A2 A2 (k = 4), A2 A1 (k = 5), A2 (k = 6)
    a, b = roots[0], next(v for v in roots if v @ roots[0] == -4)
    perp = [v for v in roots if v @ a == 0 and v @ b == 0]
    c = perp[0]
    d = next(v for v in perp if v @ c == -4)
    keys = {tuple(x.tolist()): i for i, x in enumerate(half_classes(roots, simple))}
    for label, gens in (("A2 + A2, k = 4", (a, b, c, d)), ("A2 + A1, k = 5", (a, b, c)), ("A2, k = 6", (a, b))):
        span = {keys[tuple(x.tolist())] for x in half_classes(np.array([sum(e * g for e, g in zip(es, gens, strict=True))
                for es in product((0, 1), repeat=len(gens))]), simple) if tuple(x.tolist()) in keys}
        reps = [half_classes(roots, simple)[i] for i in span]
        idx = [i for i, x in enumerate(half_classes(roots, simple)) if any((x == y).all() for y in reps)]
        print(f"  {label}: roots that stay", name_roots(roots, idx))


def half_classes(vectors, simple):
    """class mod 2 E8, read by the parities of the products with the simple roots (E8 is its own dual)"""
    return (vectors @ simple.T // 4) % 2


PARTS = (classes, average, hands, houses, points, masses, forces)
if __name__ == "__main__":
    for f in PARTS:
        if len(sys.argv) == 1 or f.__name__ in sys.argv[1:]:
            print(f"\n== {f.__name__} ==")
            f()
