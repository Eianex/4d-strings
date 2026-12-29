# ruff: noqa: E501, E741
r"""CORE-17: why a turn of thirds?  (report core-three.md, R11020 to R11039)

  steps    one count for the three steps: still directions = 24 x (negative vacuum energy summed over the ways to close the torus) / (number of ways); checked energy by energy
  bosons   24 bosons and one operation of order N whose turned sectors all start at zero: multiplicities, and an explicit element of three E8 for N = 2 x 3
  zero     which right turns have no turned sector below zero; the condition "vacuum zero" as a sum of angles
  classes  phase of the turn on forces / matter / antimatter, and which powers hold only one class
  join     the 2 joined to a turn of thirds without left turn: (1,1,1), (1,1,2), (1,2,2), (2,2,2) in sixths against the lattice
  six      still planes allowed for a right turn whose order is a multiple of six
  hyper    D = 6 with the prime 2 alone and with the prime 3 alone: full count of light fields, H - V = 244; with both primes: tachyons
  sign     exp(2 pi i Y) in both E8 with thirds on the right and the 2 only as the sign of the spinors: tachyon
Exact fractions except hyper and sign (stored engine, tolerance 1e-6).  No search.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_three.py steps | bosons | zero | classes | join | six | hyper | sign | all
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, lcm

H = F(1, 2)
SPIN = [(H, H), (H, F(0)), (F(0), H)]                                      # (space, time) = NS or R; the fourth, (R, R), has zero modes and vanishes
SMALL = lambda t: min(t % 1, -t % 1)                                       # noqa: E731


def boson(t):
    """vacuum energy of one real boson turned by t"""
    t = t % 1
    return -F(1, 24) + t * (1 - t) / 4


def fermion(t):
    """vacuum energy of one real fermion whose modes sit at t + whole numbers (t = 1/2: NS, t = 0: R)"""
    return -boson(t)


def plane(t, s):
    """two bosons and two fermions; s = 1/2 (NS) or 0 (R)"""
    return 2 * boson(t) + 2 * fermion(t + s)


def ways(n):
    """pairs (turn in space, turn in time) that generate the whole group of order n, up to a common sign"""
    out = set()
    for a, b in itertools.product(range(n), repeat=2):
        if gcd(a, b, n) == 1:
            out.add(min((a, b), (-a % n, -b % n)))
    return sorted(out)


# ---------------------------------------------------------------- 1. one count for the three steps
def steps():
    print("still directions n = 24 x E / T.  T = ways to close the torus, E = minus the sum of the vacuum energies over those ways")
    print("bosons only:")
    for name, cyc in (("step 1, nothing turned", {1: 24}), ("cycles 1 and 2, eight of each", {1: 8, 2: 8}), ("cycles 1, 2, 3, 6, two of each", {1: 2, 2: 2, 3: 2, 6: 2})):
        N = lcm(*cyc)
        ang = [F(j, d) for d, m in cyc.items() for _ in range(m) for j in range(d)]
        still = sum(x == 0 for x in ang)
        T = ways(N)
        E = -sum(sum(boson(a * x) for x in ang) for a, _ in T)
        print(f"   {name}: T = {len(T)}, E = {E}, n = {24 * E / len(T)}")
        assert 24 * E / len(T) == still
    print("superstring side, eight directions with their partners:")
    for N, turn in ((1, (0, 0, 0, 0)), (3, (0, 1, 1, 1)), (3, (0, 0, 1, 1)), (3, (0, 0, 0, 1)), (6, (0, 1, 1, 2)), (6, (0, 1, 2, 3)), (4, (0, 1, 1, 2)), (2, (0, 0, 1, 1))):
        kept, dead, by = 0, 0, Counter()
        for (a, b), (s, u) in itertools.product(ways(N), SPIN):
            if any((F(a * k, N) + s).denominator == 1 and (F(b * k, N) + u).denominator == 1 for k in turn):
                dead += 1                                                  # a turned plane with zero modes in both directions: the term is zero
                continue
            e = sum(plane(F(a * k, N), s) for k in turn)
            assert s or e == 0                                             # R: always zero
            kept += 1
            by["not turned" if a == 0 else f"power {min(a, N - a)}"] += e
        E = -sum(by.values())
        n = 2 * sum(k == 0 for k in turn)
        print(f"   turn {turn}/{N}: T = {len(ways(N))} x 3 - {dead} = {kept}, energies {dict((k, str(v)) for k, v in by.items())}, n = 24 x {E} / {kept} = {24 * E / kept}")
        assert 24 * E / kept == n
    print("ways for a prime p:", {p: len({min((a * k % p, b * k % p) for k in range(1, p)) for a, b in ways(p)}) for p in (2, 3, 5, 7)}, "(1 with only time turned + p with space turned)")


# ---------------------------------------------------------------- 2. 24 bosons, all turned sectors at zero
def mean(d):
    """mean vacuum energy of a boson over the primitive turns k/d"""
    v = [boson(F(k, d)) for k in range(d) if gcd(k, d) == 1]
    return sum(v) / len(v)


def solve(N, C=24):
    """m[d] = number of directions with a primitive turn of order d, for every d | N; every power g^k (k | N, k < N) has zero vacuum; total C."""
    D = [d for d in range(1, N + 1) if N % d == 0]
    A = [[mean(d // gcd(d, k)) for d in D] + [F(0)] for k in D if k < N] + [[F(1)] * len(D) + [F(C)]]
    n = len(D)
    for i in range(n):
        p = next((r for r in range(i, n) if A[r][i]), None)
        if p is None:
            return None
        A[i], A[p] = A[p], A[i]
        A[i] = [x / A[i][i] for x in A[i]]
        for r in range(n):
            if r != i:
                A[r] = [x - A[r][i] * y for x, y in zip(A[r], A[i], strict=True)]
    m = {d: A[i][n] for i, d in enumerate(D)}
    phi = {d: sum(gcd(k, d) == 1 for k in range(d)) for d in D}
    return m if all(x >= 0 and (x / phi[d]).denominator == 1 for d, x in m.items()) else None


def bosons():
    import numpy as np
    good = {}
    for N in range(1, 121):
        m = solve(N)
        if m and m[1] > 0:
            good[N] = {d: int(x) for d, x in m.items()}
    for N, m in good.items():
        print(f"   order {N}: directions by order of their turn {m}; still {m[1]}, D = {m[1] + 2}")
    assert good[2] == {1: 8, 2: 16} and good[3] == {1: 6, 3: 18} and good[6] == {1: 2, 2: 4, 3: 6, 6: 12}
    # explicit element for 2 x 3: the same turn of thirds in three E8, and a minus sign on two of them
    e = np.eye(8)
    S = np.array([(e[0] + e[7] - e[1:7].sum(0)) / 2, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(6)])
    R = [r for r in S]
    seen = {tuple(np.round(2 * r).astype(int)) for r in R}
    for r in R:
        for t in S:
            y = r - (r @ t) * t
            k = tuple(np.round(2 * y).astype(int))
            if k not in seen:
                seen.add(k)
                R.append(y)
    R = np.array(R)
    assert len(R) == 240
    h, left = np.eye(8), R
    for _ in range(3):                                                     # three mutually orthogonal A2: a third of a turn in each
        a = left[0]
        b = next(x for x in left if abs(a @ x + 1) < 1e-9)
        ra, rb = (np.eye(8) - np.outer(x, x) for x in (a, b))
        h = h @ ra @ rb
        left = left[(np.abs(left @ a) < 1e-9) & (np.abs(left @ b) < 1e-9)]
    M = np.linalg.solve(S @ S.T, S @ h.T @ S.T)                            # whole numbers = symmetry of the lattice
    assert np.abs(M - np.round(M)).max() < 1e-9 and np.abs(np.linalg.matrix_power(h, 3) - np.eye(8)).max() < 1e-9
    tr = lambda k: round(float(np.trace(np.linalg.matrix_power(h, k)) * (1 + 2 * (-1)**k)))      # noqa: E731   blocks: +, -, -
    t = [tr(k) for k in range(6)]
    mult = {d: round(sum(t[k] * np.cos(2 * np.pi * k * j / 6) for k in range(6) for j in range(6) if gcd(j, 6) == 6 // d) / 6) for d in (1, 2, 3, 6)}
    print("   three E8, thirds in each, minus sign on two of them:", mult)
    assert mult == good[6]


# ---------------------------------------------------------------- 3. vacuum zero
TURNS = [(1, 1, 1, 3), (1, 1, 2, 4), (1, 2, 3, 6), (1, 1, 2, 6), (1, 2, 3, 7), (1, 2, 3, 8), (1, 3, 4, 8), (1, 4, 5, 12), (1, 5, 6, 12)]


def zero():
    for m in range(1, 5):                                                  # m planes share one whole turn
        v = (4 - m) * plane(F(0), H) + m * plane(F(1, m), H)
        print(f"one whole turn shared by {m} equal planes, 1/{m} each: vacuum {v}, still directions {8 - 2 * m}, D = {10 - 2 * m}")
        assert m == 1 or v == 0
    for *t, N in TURNS:
        v = {k: sum((plane(F(k * x, N), H) for x in t), plane(F(0), H)) for k in range(1, N // 2 + 1)}
        for k in v:
            assert v[k] == -H + sum(SMALL(F(k * x, N)) for x in t) / 2
        print(f"   (0,{t[0]},{t[1]},{t[2]})/{N}: vacuum of the turned sectors", {k: str(x) for k, x in v.items()}, " none below zero:", min(v.values()) >= 0)
    print("   thirds only, by number of still planes:", {s: str(s * plane(F(0), H) + (4 - s) * plane(F(1, 3), H)) for s in range(5)})
    print("   two half turns (0,1,1,0)/2, (0,0,1,1)/2, (0,1,0,1)/2:", str(2 * plane(F(0), H) + 2 * plane(H, H)))


# ---------------------------------------------------------------- 4. the classes
def classes():
    print("plain states of the untwisted sector (fermions, charges +-1/2 in the three planes, q = their sum):  forces q = 3/2, matter q = -1/2, antimatter q = 1/2")
    fer = [r for r in itertools.product((-H, H), repeat=3)]
    name = {F(3, 2): "forces", F(-3, 2): "forces, other hand", -H: "matter", H: "antimatter"}
    T = TURNS + [(1, 0, 1, 2), (1, 1, 1, 2)]
    for *t, N in T:
        a, b, c = t
        s = (F(a, N), F(b, N), -F(c, N)) if a + b == c else tuple(F(x, N) for x in t)
        ph = {}
        for r in fer:
            q = sum(r)
            if q == F(-3, 2):
                continue
            ph.setdefault(name[q], []).append(str((sum(x * y for x, y in zip(r, s, strict=True)) - (sum(s) * H)) % 1))
        A, B = set(ph["matter"]), set(ph["antimatter"])
        only = {}
        for k in range(1, N):                                              # chiral (sum h = 1) and antichiral (sum h = -1) massless right states of power k
            sk = [k * x % 1 for x in s]
            e = -H + sum(x * (1 - x) for x in sk) / 2
            cls = set()
            for n in itertools.product((-2, -1, 0, 1), repeat=3):
                h = [x + y for x, y in zip(sk, n, strict=True)]
                if abs(sum(h)) == 1 and sum(x * x for x in h) / 2 + e == 0:
                    cls.add("matter" if sum(h) == 1 else "antimatter")
            only[k] = "+".join(sorted(cls)) or "-"
        print(f"   ({a},{b},{c})/{N}, sum {sum(s)}: phases {ph}; matter apart from antimatter {not A & B}, one phase per class {len(A) == len(B) == 1 and not A & B and '0' not in A | B}; massless scalars by power {only}")
    # half turn of the three planes, R9591: phase exp(i pi q)
    print("   half turn of the three planes: phase of q = 3/2, -1/2, 1/2, -3/2:", [str(q / 2 % 1) for q in (F(3, 2), -H, H, F(-3, 2))], "-> 3/2 with -1/2: forces and matter in ONE class (3 + 1 = 4)")
    import json
    from pathlib import Path
    M1 = json.loads((Path(__file__).resolve().parent.parent / "data" / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]
    print("   M1, common charge of its", len(M1), "stored left-handed fields (sum of the right charges, in sixths):", dict(Counter(int(sum(f["r"])) for f in M1)), "-> all matter")
    print("   turns of SU(3) that commute with every mixing of the three planes: diag(z, z, z) with z^3 = 1 -> 1, 1/3, 2/3 of a turn; its phase on q is q/3")
    for r in fer:
        assert sum(x * F(1, 3) for x in r) == sum(r) / 3


# ---------------------------------------------------------------- 5. the 2 joined to the 3
def det(t, N):
    """det(1 - g) of a turn; planes come in whole families of angles, so the product is a whole number"""
    import math
    d = 1.
    for x in t:
        d *= 4 * math.sin(math.pi * x / N)**2
    assert abs(d - round(d)) < 1e-9
    return round(d)


def join():
    print("R = lattice of the purely right momenta of the turned planes.  Without left turn |R*/R| divides det(1 - g), and det / |R*/R| is a square (number of vacua squared)")
    print("  even lattices with |R*/R| = 1 need rank 0 mod 8; |R*/R| = 3 needs rank 2 or 6 mod 8; 3 x 3 needs rank 0 or 4 mod 8; Z9 needs rank 0 mod 8 (Gauss sums, below)")
    gauss()
    for t in ((1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)):
        d = det(t, 6)
        opts = [x for x in range(1, d + 1) if d % x == 0 and isqrt(d // x)**2 == d // x]
        ok = [x for x in opts if x == 3 or x == 27]
        vac = -H + F(sum(t), 12)
        spin = 6 if sum(t) % 2 == 0 else 12
        spin = 3 if t == (2, 2, 2) else spin
        print(f"   (0,{t[0]},{t[1]},{t[2]})/6: det {d}, |R*/R| allowed by the square {opts}, by the rank {ok}; vacuum {vac}; order on spinors {spin} (Astra)")
        assert bool(ok) == (t in ((1, 1, 2), (2, 2, 2)))


def gauss():
    """signature mod 8 of an even lattice whose discriminant group is trivial, Z3, Z3 x Z3 or Z9: phase of the sum of exp(i pi x^2)"""
    import cmath
    forms = {"1": [[F(0)]], "Z3": [[F(2 * u * x * x, 3) for x in range(3)] for u in (1, 2)], "Z3 x Z3": [[F(2 * (u * x * x + w * y * y), 3) for x in range(3) for y in range(3)] for u, w in ((1, 1), (1, 2), (2, 2))],
             "Z9": [[F(2 * u * x * x, 9) for x in range(9)] for u in (1, 2, 4, 5, 7, 8)]}
    for k, L in forms.items():
        sig = set()
        for f in L:
            z = sum(cmath.exp(1j * cmath.pi * float(q)) for q in f)
            assert abs(abs(z)**2 - len(f)) < 1e-9
            sig.add(round(cmath.phase(z) * 4 / cmath.pi) % 8)
        print(f"     classes {k}: rank mod 8 in {sorted(sig)}")
        assert 6 in sig if k == "Z3" else 6 not in sig


WHY = {(6,): "; NO lattice: |R*/R| = 1 at rank 2", (6, 6): "; NO lattice: |R*/R| = 1 at rank 4", (12, 12): "; NO lattice: |R*/R| = 1 at rank 4", (3, 6): "; NO lattice: |R*/R| = 3 at rank 4",
       (3, 4): "; NO lattice: the quarter-turn plane splits off, |R*/R| = 1 or 2 at rank 2", (4, 6): "; NO lattice: the plane of 1/6 splits off, |R*/R| = 1 at rank 2"}


def six():
    """right turns without left turn, order a multiple of six on the right vectors, by number of turned planes"""
    fam = {1: [], 2: []}                                                   # angles in whole families: one plane 1/2, 1/3, 1/4, 1/6; two planes for phi(n) = 4
    fam[1] = [(F(1, n),) for n in (2, 3, 4, 6)]
    fam[2] = [tuple(F(k, n) for k in range(1, n // 2 + 1) if gcd(k, n) == 1) for n in (5, 8, 10, 12)]
    turns = {1: fam[1], 2: [a + b for a, b in itertools.combinations_with_replacement(fam[1], 2)] + fam[2]}
    for m in (1, 2):
        for t in turns[m]:
            n = lcm(*(x.denominator for x in t))
            if n % 6:
                continue
            susy = any(sum(s * x for s, x in zip(sg, t, strict=True)).denominator == 1 for sg in itertools.product((1, -1), repeat=m))
            d = det([x * 60 for x in t], 60)
            print(f"   D = {10 - 2 * m}, turned planes {tuple(map(str, t))}, order {n}: det(1 - g) = {d}, keeps supersymmetry {susy}" + WHY.get(tuple(x.denominator for x in t), "; lattice exists"))
            assert not (susy and d != 1) and (m == 2 or d == 1)
    print("   and if the other left directions are allowed to turn (no extra shift), exp(2 pi i Y) in both E8:")
    b = lambda t: t * (1 - t) / 2                                          # noqa: E731
    for m, right in ((1, (F(1, 6),)), (2, (F(1, 6), F(1, 6)))):
        ER = -H + sum(b(x) + x * x / 2 for x in right)                     # NS vacuum; the first fermion mode adds 1/2 - 1/6
        fits = []
        for t in [()] + [(x,) for x in (F(1, 2), F(1, 3), F(1, 4), F(1, 6))] + turns[2] * (m == 2):
            N = lcm(6, *(x.denominator for x in t))
            EL = -1 + F(5, 6) + sum(map(b, t))
            glue = any(x.denominator in (2, 3, 6, 12) for x in t)          # the sixth-order part can share classes only with orders 6 p^k or 6 / p^k (resultant with 1 - x + x^2 not 1)
            if any((N * (EL - ER - extra)).denominator == 1 for extra in (F(0), H - right[0])):
                fits.append((*map(str, t), "can share classes with the right" if glue else "cannot share classes: no lattice"))
        print(f"     D = {10 - 2 * m}, right turn {tuple(map(str, right))}: left turns that match the levels {fits}")
        assert not any(f[-1].startswith("can share") for f in fits)


# ---------------------------------------------------------------- 6. D = 6 with one prime
def light(name, N, v, s, x, top=2.):
    """D = 6 string, v in both E8, right turn = shift x of the root lattice `name` (rank 4) and s on the fermion pairs: tachyons, vector and scalar states of zero mass by sector."""
    import numpy as np
    import turn_theorem_spectrum as T
    e = np.eye(8)
    more = {"A2": np.array([e[0] - e[1], e[1] - e[2]]), "A2A2": np.array([e[0] - e[1], e[1] - e[2], e[3] - e[4], e[4] - e[5]]), "D4": np.array([e[0] - e[1], e[1] - e[2], e[2] - e[3], e[2] + e[3]]), "A2A1A1": np.array([e[0] - e[1], e[1] - e[2], e[3] - e[4], e[5] - e[6]])}
    old = T.simple
    T.simple = lambda n: more[n] if n in more else old(n)
    L = T.Lattice(name)
    T.simple = old
    x, s = x(L), np.array(s, float)
    V2 = 2 * v @ v - x @ x - s @ s
    level = abs(N * V2 / 2 - round(N * V2 / 2)) < 1e-6
    vec, sca, tach, neutral = Counter(), Counter(), Counter(), 0
    for a in range(N if level else 0):
        A = T.L8.near(a * v, 2.)
        nA, fA = (A * A).sum(1), A @ v
        for r in T.right_fermions(T.reduce4(a * s), True):
            r = r + 0.
            for c in L.classes:
                for k in L.near(c + a * x, 1.):
                    er = (k @ k + r @ r) / 2 - .5
                    if er > 1e-6:
                        continue
                    C = L.near(c, 2.)
                    tot = nA[:, None, None] + nA[None, :, None] + (C * C).sum(1)[None, None]
                    ph = fA[:, None, None] + fA[None, :, None] - k @ x - r @ s - a * V2 / 2
                    for n, mult in ((0, 1), (1, 20)):                      # left oscillators: 20 inner ones
                        hit = (np.abs(tot / 2 + n - 1 - er) < 1e-5) & (np.abs(ph - np.round(ph)) < 1e-5)
                        num = int(hit.sum()) * mult
                        if not num:
                            continue
                        if er < -1e-6:
                            tach[a, str(F(float(er)).limit_denominator(48))] += num
                        elif abs(r[:2]).max() > .6:
                            vec[a] += num
                        else:
                            sca[a] += num
                            neutral += num * (n == 1)
    return level, len(L.classes), tach, vec, sca, neutral


def hyper():
    import numpy as np
    import turn_theorem_spectrum as T
    w = T.L8.W[int(np.argmax((T.L8.W * T.L8.W).sum(1)))] / 6               # exp(2 pi i Y)
    print("one prime alone, supersymmetric turn:")
    for text, *arg in (("only the 3: exp(4 pi i Y) in both E8, right turn (0,0,1,1)/3 on A2 + A2", "A2A2", 3, 2 * w, [0, 0, 1 / 3, -1 / 3], lambda L: L.rho / 3),
                       ("only the 2: exp(6 pi i Y) in both E8, right turn (0,0,1,1)/2 on D4", "D4", 2, 3 * w, [0, 0, 1 / 2, -1 / 2], lambda L: L.W[1] / 2)):
        level, cl, tach, vec, sca, neutral = light(*arg)
        V, Hy = sum(vec.values()) // 4, sum(sca.values()) // 4
        print(f"   {text}: classes {cl}, tachyons {sum(tach.values())}, vector fields {V}, matter fields by sector {({a: m / 4 for a, m in sca.items()})}, H = {Hy}, H - V = {Hy - V} (anomaly-free with one tensor: 244); neutral {neutral // 4}")
        assert level and Hy - V == 244 and not tach
    print("both primes, exp(2 pi i Y) in both E8, the two turns of D = 6 that have a lattice (none keeps supersymmetry), with both signs of the spinors:")
    for text, name, N, s, x in (("(0,0,1/2,1/6) on D4", "D4", 6, [0, 0, 1 / 2, 1 / 6], lambda L: L.rho / 6), ("(0,0,1/2,1/3) on A2 + A1 + A1", "A2A1A1", 12, [0, 0, 1 / 2, 1 / 3], lambda L: L.S[2:].sum(0) / 4 + L.S[:2].sum(0) / 3)):
        for sg in (0, 1):
            level, cl, tach, vec, *_ = light(name, N, w, [sg, *s[1:]], x)
            print(f"   {text}, sign {sg}: level matching {level}, tachyons (sector, energy) {dict(tach)}, vector fields {sum(vec.values()) // 4}")
            assert level and tach
    print("order three on the right vectors and the 2 only as the sign of the spinors:")
    for text, name, s, x in (("D = 8, (0,0,0,1)/3 on A2", "A2", [1, 0, 0, 2 / 3], lambda L: L.rho / 3), ("D = 6, (0,0,1,1)/3 on A2 + A2", "A2A2", [1, 0, 1 / 3, -1 / 3], lambda L: L.rho / 3)):
        level, cl, tach, vec, *_ = light(name, 6, w, s, x)
        print(f"   {text}: level matching {level}, tachyons (sector, energy) {dict(tach)}")
        assert level and any(a == 3 for a, _ in tach)


# ---------------------------------------------------------------- 7. the 2 only as a sign
def sign():
    import numpy as np
    import turn_theorem_spectrum as T
    v = T.L8.W[int(np.argmax((T.L8.W * T.L8.W).sum(1)))] / 6
    for name, s, x in (("thirds, keeps supersymmetry", [0, 1 / 3, 1 / 3, -2 / 3], lambda L: L.W[3] / 3), ("thirds and the 2 only as the sign of the spinors", [1, 1 / 3, 1 / 3, -2 / 3], lambda L: L.W[3] / 3),
                       ("(1,1,2)/6, keeps supersymmetry", [0, 1 / 6, 1 / 6, -1 / 3], lambda L: L.rho / 6), ("(1,1,2)/6 with the extra sign", [1, 1 / 6, 1 / 6, -1 / 3], lambda L: L.rho / 6)):
        T.CASES[name] = ("E6", 6, s, x)
        S = T.String(name, np.array([v, v, np.zeros(8)]))
        assert S.level()
        tach, gauge, grav = Counter(), Counter(), 0
        for a in range(6):
            for p, _, r, b, e in S.sector(a):
                if e < -1e-6:
                    tach[a, round(float(e), 4)] += 1
                elif b and r[0] > .6 and p.any():
                    gauge[a] += 1
                    grav += 0
        print(f"   exp(2 pi i Y) in both E8, {name}: tachyons (sector, energy) {dict(tach)}; charged gauge bosons by sector {dict(gauge)}, total {sum(gauge.values())}")


if __name__ == "__main__":
    fs = {f.__name__: f for f in (steps, bosons, zero, classes, join, six, hyper, sign)}
    for f in fs.values() if sys.argv[1] == "all" else [fs[sys.argv[1]]]:
        print("==", f.__name__)
        f()
