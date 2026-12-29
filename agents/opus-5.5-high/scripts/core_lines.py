# ruff: noqa: E501, E731, E741
r"""CORE-33: are the parent forces of matter the ways to close that the law counts?  (report core-lines.md, R11340 to R11359)

Labels.  The left momenta of a string, modulo those of its own currents, form a finite group D; p^2 mod 2 is a quadratic form on it.  A parent is a line of D on which the form is zero (one line for each prime).

  same     exp(2 pi i Y) in both E8: for each of its 692 fields, which of the 4 order-3 lines and of the 2 order-2 lines hold it; the four parents of core-source among the eight
  torsor   order 3: the isometries of the 27 labels move the four lines in every way; those that fix one line and the pairing move the other three in a ring
  others   the same order-3 turn of the right side on E6 and on SU(3)^3: number of zero lines, how many of them are parents without turn, how many hold matter
  second   the second step: classes of D8 + D8 inside SO(16) x SO(16); the third point
  m30, m51 lines of Q, u, d, L, e and the Higgs, the first-order mass terms and the terms that no writing allows

Phases and norms are multiples of 1/72; tolerance 1e-5.  No search.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_lines.py same | ... | all
"""
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
whole = lambda x: np.abs(x - np.round(x)) < 1e-5
unit = lambda t, n: next(tuple(m * x % n for x in t) for m in range(1, n) if next(m * x % n for x in t if x % n) == 1)
NAMES = "ABCD"


# ---------------------------------------------------------------- lines of a string on the right E6
class Lines:
    """labels (a, c, b) in Z6 x Z3 x Z6 of left momenta: class of g, glue of E6, 6 p.V; p^2 mod 2 = 4 c^2 / 3 + a b / 3 - a^2 V^2"""

    def __init__(self, V2):
        self.V2 = V2
        self.Q = lambda t: (t[0] * t[2] / 3 - t[0]**2 * V2 + 4 * t[1]**2 / 3) % 2
        z = lambda x: min(x % 2, -x % 2) < 1e-6
        up = lambda t: (4 * t[0] % 6, t[1], 4 * t[2] % 6)
        self.three = sorted({unit(t, 3) for t in itertools.product(range(3), repeat=3) if any(t) and z(self.Q(up(t)))})
        self.two = [t for t in ((0, 0, 1), (1, 0, 0), (1, 0, 1)) if z(self.Q(tuple(3 * x for x in t)))]
        self.odd = [t for t in ((0, 0, 1), (1, 0, 0), (1, 0, 1)) if t not in self.two]

    def of(self, L):
        """(order-3 line or -1 for label zero, order-2 line or -1) of each label"""
        out = []
        for t in np.asarray(L).tolist():
            t3, t2 = tuple(x % 3 for x in t), tuple(x % 2 for x in (t[0], 0, t[2]))
            out.append((self.three.index(unit(t3, 3)) if any(t3) else -1, self.two.index(t2) if any(t2) else -1))
        return out


# ---------------------------------------------------------------- 1. the two fours
def same():
    from core_441 import string
    from core_441_writings import Frames, key
    from core_families_states import chirals
    from sixth_susy_engine import cubics
    S = string(None)
    ch, Z = chirals(S), Frames(S)
    G = Lines(S.V2)
    lab = [Z.L[Z.at[int(c[0]), key(c[1])]].tolist() for c in ch]
    on = G.of(lab)
    print("   fields", len(ch), "| zero lines of order 3:", G.three, "of order 2:", G.two, "| order-2 label left over (p^2 odd):", G.odd)
    print("   fields by (order-3 line, order-2 line), -1 = label zero:", dict(sorted(Counter(on).items())))
    hold = lambda i, x, y: on[i][0] in (-1, x) and on[i][1] in (-1, y)
    cu = np.array(cubics(ch), int)
    cur = {k: F["currents"] for k, F in enumerate(Z.F)}
    sets = {}
    for y, x in itertools.product(range(len(G.two)), range(len(G.three))):
        s = frozenset(i for i in range(len(ch)) if hold(i, x, y))
        sets[x, y] = s
        k = next(k for k, F in enumerate(Z.F) if {tuple(v % 3 for v in F["line"][1]), tuple(-v % 3 for v in F["line"][1])} & {G.three[x]} and tuple(int(v % 6 > 0) for v in F["line"][0]) == G.two[y])
        print(f"      parent (order-3 line {x}, order-2 line {y}): {cur[k]}; fields that are pieces of its force {len(s)}, by class of g {dict(sorted(Counter(min(int(ch[i][0]), 6 - int(ch[i][0])) for i in s).items()))}; first-order terms {sum(set(t) <= s for t in cu.tolist())}")
    big = {k: s for k, s in sets.items() if len(s) > 100}
    print("   parents with more than the shared fields:", list(big), "| together", len(frozenset().union(*big.values())), "| overlaps", {(a, b): len(big[a] & big[b]) for a, b in itertools.combinations(big, 2)})
    for a in big:
        rest = frozenset().union(*(s for b, s in sets.items() if b != a))
        print("      without", a, "the other seven hold", len(rest))


# ---------------------------------------------------------------- 2. order 3: symmetry of the labels
def torsor():
    # form of the 27 labels: x y + z^2 up to a sign: x = phase of g, y = class of g, z = glue of E6
    q = lambda t: (t[0] * t[1] + t[2]**2) % 3
    pts = list(itertools.product(range(3), repeat=3))
    lines = sorted({unit(t, 3) for t in pts if any(t) and q(t) == 0})
    iso = []
    b = lambda s, t: (q(tuple(x + y for x, y in zip(s, t, strict=True))) - q(s) - q(t)) % 3
    e = np.eye(3, dtype=int)
    for im in itertools.permutations([t for t in pts if any(t)], 3):
        if all(q(x) == q(tuple(y)) for x, y in zip(im, e, strict=True)) and all(b(im[i], im[j]) == b(tuple(e[i]), tuple(e[j])) for i, j in ((0, 1), (0, 2), (1, 2))):
            iso.append(np.array(im))
    act = {tuple(lines.index(unit(tuple(np.array(l) @ m % 3), 3)) for l in lines) for m in iso}
    i0 = lines.index((1, 0, 0))
    print("   zero lines:", lines, "| isometries", len(iso), "| different motions of the four lines", len(act), "| those that keep the line without turn:", sorted(a for a in act if a[i0] == i0))
    print("   lines with class of g zero:", [l for l in lines if l[1] == 0], "; with class of g one:", [l for l in lines if l[1]], "(their glue z runs over the three values)")
    for n in range(1, 8):
        print(f"   3-part of the labels of order 3^{n}:", {s: sum(1 for t in itertools.product(range(3), repeat=n) if any(t) and (sum(x * x for x in t[1:]) + s * t[0]**2) % 3 == 0) // 2 for s in (1, 2)}, "zero lines (two forms)")


# ---------------------------------------------------------------- 3. the same turn on other tori
A2S = np.array([[np.sqrt(2), 0], [-np.sqrt(.5), np.sqrt(1.5)]])
A2W = np.linalg.inv(A2S).T


def a2_star(x, cap):
    """[(vector, class)] of A2* + x with norm <= cap"""
    out = []
    for m, n in itertools.product(range(-6, 7), repeat=2):
        y = m * A2W[0] + n * A2W[1] + x
        if y @ y < cap + 1e-6:
            out.append((y, (m - n) % 3))
    return out


def triple(k, cap):
    """vectors of (A2*)^3 + k (rho, rho, rho) / 3 with norm <= cap, with class in Z3^3"""
    rho, out = A2W.sum(0), [(np.zeros(0), ())]
    one = a2_star(k * rho / 3, cap)
    for _ in range(3):
        out = [(np.r_[y, z], (*c, d)) for y, c in out for z, d in one if y @ y + z @ z < cap + 1e-6]
    return out


def others():
    v = np.array([0, 1, 1, -2]) / 3
    from core_check import E6C, E6V, E8N, E8V, turn_shift
    u6 = turn_shift((1, 1, 2), 3)[0][0][0]
    six = lambda k, cap: [(y, (int(c),)) for y, c in zip(E6V + k * u6, E6C, strict=True) if y @ y < cap + 1e-6]
    rho = np.concatenate([A2W.sum(0)] * 3) / 3
    zero = np.zeros(8)
    x1, x2 = np.array([1, 1, -2, 0, 0, 0, 0, 0]) / 3, np.array([1, 1, 1, 1, 1, 1, 0, 0]) / 3
    for name, vec, u, nz in (("E6", six, u6, 1), ("SU(3)^3", triple, rho, 3)):
        # right side: massless states by label (k, c, b), b = 3 (y.u + r.v + k G^2 / 2)
        for title, V in (("V = (1,1,-2,0^5; 0)/3", (x1, zero)), ("V = (1^6,0^2; 1^6,0^2)/3", (x2, x2))):
            G2 = sum(x @ x for x in V) - u @ u - v @ v
            assert whole(np.array(3 * G2 / 2)), (name, title, G2)
            R = defaultdict(lambda: [0, 0])
            for k in (-1, 0, 1):                                             # class 2 as -1: the stored lists of vectors are complete for these
                ys = vec(k, 1.)
                for boson in (True, False):
                    for r in itertools.product(range(-3, 4), repeat=4):
                        r = np.array(r, float) + (0 if boson else .5)
                        if round(r.sum()) % 2 != (1 if boson else 0):
                            continue
                        r = r + k * v
                        if r @ r > 1 + 1e-6:
                            continue
                        for y, c in ys:
                            if abs(y @ y + r @ r - 1) < 1e-5:
                                b = 3 * (y @ u + r @ v + k * G2 / 2)
                                assert whole(np.array(b)), b
                                R[(k % 3, *c, int(round(b)) % 3)][not boson] += 1
            # left side: every momentum with p^2 = 2 by label
            P = Counter()
            low = Counter()
            for k in (-1, 0, 1):
                A = [E8V + k * x for x in V]
                N = [(a * a).sum(1) for a in A]
                j = [np.flatnonzero(n < 2 + 1e-6) for n in N]
                f = [Counter(zip(np.round(36 * N[i][j[i]]).astype(int).tolist(), np.round(3 * A[i][j[i]] @ V[i], 4).tolist(), strict=True)) for i in (0, 1)]
                w = Counter((round(36 * y @ y), c) for y, c in (triple(0, 2.) if nz == 3 else six(0, 2.)))
                for ((n1, b1), m1), ((n2, b2), m2), ((n3, c), m3) in itertools.product(f[0].items(), f[1].items(), w.items()):
                    if n1 + n2 + n3 <= 72:
                        (P if n1 + n2 + n3 == 72 else low)[(k % 3, *c, int(round(b1 + b2)) % 3)] += m1 * m2 * m3
            assert (E8N <= 4).all()
            q = lambda t: ((2 * t[0] * t[-1] / 3 - t[0]**2 * sum(x @ x for x in V)) + sum(x * x for x in t[1:-1]) * (4 / 3 if nz == 1 else 2 / 3)) % 2  # noqa: B023
            zl = sorted({unit(t, 3) for t in itertools.product(range(3), repeat=nz + 2) if any(t) and min(q(t), 2 - q(t)) < 1e-5})
            pair = lambda t: tuple(-x % 3 for x in t)
            good = {t: (tuple(R[t]), tuple(R[pair(t)])) for t in zl}
            F = P[(0,) * (nz + 2)]
            matter = {t: P[t] for t in zl if sum(R[t]) and P[t]}
            print(f"   right {name}, {title}: labels 3^{nz + 2}, zero lines {len(zl)}; massless right states (bosons, fermions) at label 0 {tuple(R[(0,) * (nz + 2)])}, on the lines {dict(Counter(good.values()))}")
            print(f"      left charged currents of the string {F}; charges with p^2 = 2 on the lines {sum(P[t] for t in zl)} x 2; lines that hold matter {len(matter)}: {dict(sorted(Counter(matter.values()).items()))}; charged forces of the parents {dict(sorted(Counter(F + 2 * P[t] for t in zl).items()))}")
            fields = {t: (P[t] * R[pair(t)][1] + P[pair(t)] * R[t][1]) // 2 for t in zl}                 # field and antiparticle are one
            print("      massless charged fields, all lines:", sum(fields.values()), "; on the lines whose parent has no turn:", [fields[t] for t in zl if good[t] == ((3, 3), (3, 3))])
            print("      left levels below zero, by class of g:", dict(Counter(t[0] for t in low if t[0])))


# ---------------------------------------------------------------- 4. second step
def second():
    h = {"o": 0., "v": .5, "s": 1., "c": 1.}                                      # lowest left energy of the classes of SO(16) (level one)
    add = {("o", x): x for x in "ovsc"} | {(x, x): "o" for x in "vsc"} | {("v", "s"): "c", ("v", "c"): "s", ("s", "c"): "v"}
    plus = lambda x, y: add.get((x, y)) or add[y, x]
    H = {("o", "o"), ("s", "s")}                                                 # left classes that go with the forces: E8 x E8 and signs +
    own = {x: h[x[0]] + h[x[1]] for x in itertools.product("ovsc", repeat=2)}
    seen = set()
    for x in own:
        cos = frozenset((plus(x[0], y[0]), plus(x[1], y[1])) for y in H)
        if cos in seen:
            continue
        seen.add(cos)
        e = {own[z] % 1 for z in cos}
        print("   label", sorted("".join(z) for z in cos), "h mod 1", e, "| with label zero gives", {frozenset({("v", "v"), ("c", "c")}): "SO(32)", frozenset({("s", "o"), ("o", "s")}): "E8 x E8", frozenset({("v", "c"), ("c", "v")}): "an odd lattice: strings with half-integer spin before the sum over signs"}.get(cos, "itself"))


# ---------------------------------------------------------------- 5. M30 and M51
def table(kinds, on, sector, pair_of=None):
    for n, f in kinds.items():
        if len(f):
            print(f"      {n:4s}", {"order-3 line " + (NAMES[x] if x >= 0 else "0") + ", order-2 " + ("none" if y < 0 else str(y)): " ".join(f"{i}(T{sector[i]})" for i in f if on[i] == (x, y)) for x, y in sorted({on[i] for i in f})})


def terms(cubics, a, b, h, on, heavy=()):
    c = defaultdict(list)
    A, B, H = set(map(int, a)), set(map(int, b)), set(map(int, h))
    for t in cubics:
        for i, j, k in itertools.permutations(map(int, t)):
            if i in A and j in B and k in H:
                x = {on[m][0] for m in (i, j, k)} - {-1}
                assert len(x) < 2
                c[NAMES[x.pop()] if x else "0", tuple(on[m][1] for m in (i, j, k))].append((i, j, k))
    return dict(c)


def rows(a, b, h, on):
    """pairs (a, b) that some doublet h could join by the order-3 lines alone"""
    s = {on[i][0] for i in h}
    out = Counter()
    for i, j in itertools.product(a, b):
        x = {on[i][0], on[j][0]} - {-1}
        out["different lines: never" if len(x) == 2 else "one line, no doublet there" if x and not (x | {-1}) & s else "allowed"] += 1
    return dict(out)


def m30():
    from core_pairs import KINDS30, load30
    from m30_engine import RHO, S6, W6
    s, odd = load30()
    G = Lines(float(s.V @ s.V)) if hasattr(s, "V") else None
    G = G or Lines(float(s.s.V @ s.s.V))
    c = np.full(len(s.P), -1)
    for i, (q, k) in enumerate(zip(s.q, s.k, strict=True)):
        for j in range(3):
            if whole((q - k * RHO / 6 - W6[j]) @ np.linalg.inv(S6)).all():
                c[i] = j
    assert (c >= 0).all()
    L = np.c_[s.k, c, np.round(6 * s.P @ s.V).astype(int) % 6]
    assert whole(6 * s.P @ s.V).all() and all(min(G.Q(t), 2 - G.Q(t)) < 1e-5 for t in L.tolist())
    on = G.of(L)
    print("   M30: fields", len(on), "zero lines", G.three, G.two, "| fields by line", dict(sorted(Counter(x for x, _ in on).items())), "| by both", dict(sorted(Counter(on).items())))
    for t in s.triples:
        assert len({on[i][0] for i in t} - {-1}) < 2
    print("   first-order terms", len(s.triples), "by line", dict(Counter(max(on[i][0] for i in t) for t in s.triples)))
    from core_families import group
    P, K = [], []
    for k, j in itertools.product(range(6), range(3)):
        p = s.left(k, j, 2.0, exact=True)
        P.append(p)
        K += [(k, j, int(b)) for b in np.round(6 * p @ s.V).astype(int) % 6]
    P, at = np.vstack(P), G.of(K)
    for x, y in itertools.product(range(4), range(2)):
        r = np.unique(np.round(P[[i for i, (m, n) in enumerate(at) if m in (-1, x) and n in (-1, y)]], 9) + 0., axis=0)
        inside = [i for i, (m, n) in enumerate(on) if m in (-1, x) and n in (-1, y)]
        print(f"      parent (order-3 line {NAMES[x]}, order-2 line {y}): {group(r)}; fields that are pieces of its force {len(inside)}")
    F = {n: s.comp(*a) for n, a in KINDS30.items()}
    for tag, sel in (("families side (odd)", True), ("Higgs side (even)", False)):
        print("    ", tag)
        table({n: [int(i) for i in f if odd[i] == sel] for n, f in F.items()}, on, s.k)
    for w in "ude":
        r, q, h, t = s.yukawa(w)
        T = [(int(q[b]), int(r[a]), int(h[x])) for a, b, x in zip(*np.nonzero(t), strict=True)]
        P = [z for z in T if odd[z[0]] and odd[z[1]] and not odd[z[2]]]
        print(f"     first-order {w}: all {len(T)}, lines {dict(Counter(NAMES[max(on[i][0] for i in z)] for z in T))}; families x families x Higgs {[(z, NAMES[max(on[i][0] for i in z)]) for z in P]}")
        a, b, hh = ([int(i) for i in x if odd[i] == o] for x, o in ((q, True), (r, True), (h, False)))
        print("        family pairs by lines alone:", rows(a, b, hh, on))
    for v, j in json.loads((DATA / "m30_masses.json").read_text()).items():
        print(f"     {v}: neutral values on, by line {dict(sorted(Counter('0ABCD'[on[i][0] + 1] for i in j['on']).items()))}")


def m51():
    from core_441 import ROWS
    from core_level2_best import reading
    from core_level2_orders import load
    from core_level2_scan import components, components_L, tables
    from sixth_susy_engine import cubics
    S, ch, M = load(ROWS[271])
    from core_441_writings import Frames, key
    Z = Frames(S)
    G = Lines(S.V2)
    on = G.of([Z.L[Z.at[int(a), key(p)]] for a, p in zip(M.a, M.P, strict=True)])
    A, B, W, g, lab = reading(S, M)
    cu = cubics(ch)
    print("   M51: fields", len(on), "zero lines", G.three, G.two, "| fields by line", dict(sorted(Counter(x for x, _ in on).items())), "| terms by line", dict(Counter(max(on[i][0] for i in t) for t in cu)))
    for (x, y), F in zip(itertools.product(range(2), range(4)), Z.F, strict=True):
        print("      parent", x, y, F["turn"], F["line"], F["currents"])
    c = components(lab, g)
    c["Hd"] = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in components_L(g))]
    table({n: c[n] for n in ("Q", "Qb", "u", "ub", "d", "db", "L", "H", "e", "eb")}, on, M.a)
    t = tables(ch, cu)
    N = {i for i, z in enumerate(lab) if z == (0, 0, 0, 0)}
    print("      neutral fields by line", dict(sorted(Counter(on[i][0] for i in N).items())))
    for n, b, h in (("up", "u", "H"), ("down", "d", "Hd")):
        T = [(a, x, y) for a in c["Q"] for x in c[b] for y, _ in t.get((a, x), []) if y in c[h]]
        print(f"      first-order {n}:", [(z, "classes", [int(M.a[i]) for i in z], "lines", [on[i] for i in z]) for z in T], "| pairs Q", b, "by lines alone:", rows(c["Q"], c[b], c[h], on))
    for f in ("Q", "u", "d", "e"):
        print(f"      first-order mass of {f} with a mirror and a neutral value:", {i: {j: [x for x, _ in t.get((i, j), []) if x in N] for j in c[f + "b"] if any(x in N for x, _ in t.get((i, j), []))} for i in c[f]})


if __name__ == "__main__":
    ARGS = sys.argv[1:]
    sys.argv = sys.argv[:1]
    for f in ("same", "torsor", "others", "second", "m30", "m51") if ARGS in ([], ["all"]) else ARGS:
        print(f"== {f}", flush=True)
        globals()[f]()
