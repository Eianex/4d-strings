# ruff: noqa: E501, E741
r"""CORE-86: what colour and weak force at level two allow  (report core-levels.md, R12420 to R12439)

cost     : cost C / (k + g) of each colour and weak representation at levels 1 to 3
closed   : the closed list of light kinds of whole free charge at levels (2, 2, 10/3), next to (1, 1, 5/3); least k_Y of each kind at (2, 2)
sums     : the five anomaly sums on that list; smallest exceptions; what each observed fact removes
ky       : the same for every k_Y at levels (2, 2)
whole    : k_Y that lets every free charge be whole at every mass, equal levels k = 1 to 6
m1       : representations, levels, weights and net numbers of M1 = 551D40AD725A from its stored field list (CORE_DATA = folder with the file)
strength : one loop, string scale and mismatch with levels (1, 1, 5/3) and (2, 2, 10/3)
Conventions of core_family.py: left-handed Weyl fields, Q = Y + T3.  A kind is (c, w, Y): c = 1, 3, -6 (antisextet, the one with the triality of the triplet), 8; w = 1, 2, 3 faces of the weak force.
All in exact fractions except m1 (stored decimals) and strength.  Smallest sets: whole-number programme (HiGHS), then checked in exact fractions.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts [CORE_DATA=dir] python core_levels.py <command> ...   (a few seconds each)
"""
import itertools
import json
import os
import sys
from collections import Counter
from fractions import Fraction as Q
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from core_family import null

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
# colour: faces, triality, Casimir, index (triplet = 1), cubic index ; weak: Casimir, index (doublet = 1)
COL = {1: (1, 0, Q(0), 0, 0), 3: (3, 1, Q(4, 3), 1, 1), -6: (6, 1, Q(10, 3), 5, -7), 8: (8, 0, Q(3), 6, 0)}
WEAK = {1: (Q(0), 0), 2: (Q(3, 4), 1), 3: (Q(2), 4)}
TOP3, TOP2 = {1: 1, 3: 1, -6: 2, 8: 2}, {1: 0, 2: 1, 3: 2}                       # least level at which the representation exists
FAMILY = {(3, 2, Q(1, 6)): 1, (3, 1, Q(2, 3)): -1, (3, 1, Q(-1, 3)): -1, (1, 2, Q(1, 2)): -1, (1, 1, Q(1)): 1}
NAME = {(1, 1, Q(0)): "neutral", (1, 1, Q(1)): "e", (1, 2, Q(1, 2)): "anti-L or Higgs", (3, 1, Q(-1, 3)): "d", (3, 1, Q(2, 3)): "u", (3, 2, Q(1, 6)): "Q", (3, 2, Q(-5, 6)): "X", (8, 1, Q(0)): "octet", (1, 3, Q(0)): "weak triplet"}
EQ = ("colour^3", "colour^2 Y", "weak^2 Y", "gravity^2 Y", "Y^3")


def bare(c, w, k3=2, k2=2):
    return COL[c][2] / (k3 + 3) + WEAK[w][0] / (k2 + 2)


def weight(x, k3=2, k2=2, k=Q(10, 3)):
    return bare(*x[:2], k3, k2) + x[2] ** 2 / k


def kinds(k3=2, k2=2, k=Q(10, 3)):
    """whole free charge, weight <= 1, one of each particle and antiparticle"""
    out = []
    for c, w in itertools.product(COL, WEAK):
        if TOP3[c] > k3 or TOP2[w] > k2:
            continue
        for n in range(-12, 13):
            Y = Q(n) + (Q(2, 3) if COL[c][1] else 0) - Q(w - 1, 2)
            if (COL[c][1] or Y >= 0) and weight((c, w, Y), k3, k2, k) <= 1:
                out.append((c, w, Y))
    return out


def handed(L):
    return [x for x in L if COL[x[0]][1] or x[2]]


def dim(x):
    return COL[x[0]][0] * x[1]


def row(x):
    c, w, Y = x
    n, _, _, i3, a3 = COL[c]
    return (Q(a3 * w), i3 * w * Y, WEAK[w][1] * n * Y, n * w * Y, n * w * Y**3)


def photon(L):
    """no net number under colour and electromagnetism: nothing charged or coloured is forced to be massless"""
    out = {}
    for x in L:
        c, w, Y = x
        for t in range(w):
            q = Y + Q(w - 1, 2) - t
            s, a = (1, q) if COL[c][1] else ((q > 0) - (q < 0), abs(q))
            if s:
                r = out.setdefault((c, a), {})
                r[x] = r.get(x, 0) + s
    return list(out.values())


def facts(L):
    """equations of each observed fact, added one after the other"""
    q, l3 = (3, 2, Q(1, 6)), (1, 2, Q(1, 2))
    return (("five sums", []),
            ("+ nothing charged is massless", photon(L)),
            ("+ as many L as Q (three and three)", [{q: 1, l3: 1}]),
            ("+ no handed octet or sextet", [{x: 1} for x in L if x[0] in (-6, 8)]),
            ("+ no handed weak triplet", [{x: 1} for x in L if x[1] == 3]))


def solve(L, extra=()):
    T = [row(x) for x in L]
    return null([[t[e] for t in T] for e in range(5)] + [[r.get(x, 0) for x in L] for r in extra])


def show(s):
    return ", ".join(f"{n:+d} {NAME.get(x) or x[:2] + (str(x[2]),)}" for x, n in s.items() if n)


def smallest(L, extra=(), need=None):
    """fewest components (sum of |n| x faces) among solutions with a net number in one of 'need' (default: any kind that is not in a family)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    A = np.array([[float(36 * t) for t in r] for r in zip(*map(row, L), strict=True)] + [[float(r.get(x, 0)) for x in L] for r in extra])
    n, best = len(L), None
    for x in need or [x for x in L if x not in FAMILY]:
        lo = np.zeros(2 * n)
        lo[L.index(x)] = 1
        hi = np.full(2 * n, 60.)
        hi[n + L.index(x)] = 0
        z = milp([dim(y) for y in L] * 2, constraints=LinearConstraint(np.c_[A, -A], 0, 0), integrality=np.ones(2 * n), bounds=Bounds(lo, hi), options={"time_limit": 20})
        if z.x is None:
            continue
        assert z.status == 0, "not proved smallest"
        v = np.round(z.x[:n] - z.x[n:]).astype(int)
        s = {y: int(m) for y, m in zip(L, v, strict=True) if m}
        assert not any(sum(m * row(y)[e] for y, m in s.items()) for e in range(5)) and not any(sum(r.get(y, 0) * m for y, m in s.items()) for r in extra)
        c = sum(abs(m) * dim(y) for y, m in s.items())
        if best is None or c < best[0]:
            best = c, s
    return best


def cost():
    print("level | colour 3, 8, 6 | weak 2, 3")
    for k in (1, 2, 3):
        print("  ", k, "|", *(COL[c][2] / (k + 3) if TOP3[c] <= k else "-" for c in (3, 8, -6)), "|", *(WEAK[w][0] / (k + 2) if TOP2[w] <= k else "-" for w in (2, 3)))


def closed():
    one, two = kinds(1, 1, Q(5, 3)), kinds()
    print("levels (1, 1, 5/3):", len(one), "kinds ; (2, 2, 10/3):", len(two), "kinds,", len(handed(two)), "of them can be handed")
    print("   lost from level 1:", [x for x in one if x not in two])
    for x in sorted(two, key=lambda x: (x not in one, weight(x))):
        c, w, Y = x
        r = 1 - bare(c, w)
        print(f"   colour {abs(c)} weak {w} Y {Y!s:>5} | charges {', '.join(str(Y + Q(w - 1, 2) - t) for t in range(w)):>12} | cost {weight(x)!s:>8} = {float(weight(x)):.3f} | fits from k_Y {Y * Y / r!s:>7} | {'level 1 too' if x in one else 'NEW'} {NAME.get(x, '')}")


    print("does not fit at (2, 2, 10/3); least mass 2 sqrt(cost - 1) in units of M_s:")
    far = [x for c, w in itertools.product(COL, WEAK) for n in range(-3, 4) for x in [(c, w, Q(n) + (Q(2, 3) if COL[c][1] else 0) - Q(w - 1, 2))] if (COL[c][1] or x[2] >= 0) and weight(x) > 1]
    for x in sorted(far, key=weight)[:9]:
        print(f"   colour {abs(x[0])} weak {x[1]} Y {x[2]} | cost {weight(x)} | {2 * sqrt(weight(x) - 1):.2f}")


def sums():
    L = handed(kinds())
    ex = []
    for name, add in facts(L):
        ex += add
        B = solve(L, ex)
        s = smallest(L, ex)
        fam = len(B) == 1 and {x: n for x, n in zip(L, B[0], strict=True) if n} in (FAMILY, {x: -n for x, n in FAMILY.items()})
        print(f"{name}: {len(B)} independent sets", "= the family" if fam else "")
        if s:
            print(f"   smallest with something that is not in a family: {s[0]} components: {show(s[1])} ; weak doublets {sum(COL[x[0]][0] * abs(n) for x, n in s[1].items() if x[1] == 2)} (must be even) ; largest cost {max(weight(x) for x in s[1])}")
    P = photon(L)
    for name, need in (("without any new colour (octet, sextet)", None), ("with a sextet", [x for x in L if x[0] == -6]), ("with an octet", [x for x in L if x[0] == 8])):
        e = P + ([{x: 1} for x in L if x[0] in (-6, 8)] if need is None else [])
        s = smallest(L, e, need)
        print("smallest", name + ", nothing charged massless:", s and (s[0], show(s[1])))
    e = P + [{x: 1} for x in L if x[0] != 1 and x not in FAMILY]
    s = smallest(L, e)
    print("smallest without any new coloured kind, nothing charged massless:", s[0], show(s[1]), "| L minus Q", -s[1].get((1, 2, Q(1, 2)), 0) - s[1].get((3, 2, Q(1, 6)), 0))
    F = facts(L)
    print("which facts are enough: independent sets with (and without) 'nothing charged is massless'")
    for i in itertools.chain.from_iterable(itertools.combinations(range(2, 5), r) for r in range(4)):
        e = sum((F[j][1] for j in i), [])
        print("  ", [F[j][0][2:] for j in i], len(solve(L, P + e)), f"({len(solve(L, e))})")


def ky():
    ths = sorted({x[2] ** 2 / (1 - bare(*x[:2])) for c, w in itertools.product(COL, WEAK) if bare(c, w) < 1 for n in range(-4, 5) for x in [(c, w, Q(n) + (Q(2, 3) if COL[c][1] else 0) - Q(w - 1, 2))]})
    print("k_Y from | kinds that enter | handed kinds | independent sets: sums, + photon, + L = Q, + no new colour, + no weak triplet")
    old = []
    for k in (t for t in ths if 0 < t <= 6):
        L = handed(kinds(k=k))
        ex, n = [], []
        for _, add in facts(L):
            ex += add
            n.append(len(solve(L, ex)))
        print(f"  {k!s:>7} = {float(k):.3f} |", ", ".join(NAME.get(x) or f"({abs(x[0])},{x[1]},{x[2]})" for x in kinds(k=k) if x not in old), "|", len(L), "|", *n)
        old = kinds(k=k)


def whole():
    print("free charge whole at every mass: k_Y/2 + 2 k3/3 + k2/2 must be even; the value 2 is a force carrier of weight 1")
    for k in range(1, 7):
        v = [(4 * N - Q(4 * k, 3) - k, N) for N in range(1, 12)]
        print(f"   k3 = k2 = {k}: k_Y/k =", ", ".join(f"{y / k}{' (joins colour and weak: SU(5) at level 1)' if N == 1 else ''}" for y, N in v if y > 0 and y / k < 6))


def m1():
    d = json.load(open(DATA / "a2cubed_551D40AD725A_fields.json"))
    G = np.array(d["gram"], float)
    r, y = np.array(d["sm roots a, b, w"]) / 432, np.array(d["6Y functional (6 q gram y / 432)"])
    n = np.array([v @ G @ v for v in r])
    print("rank", d["rank"], "levels", [round(2 / float(a), 6) for a in n], "k_Y", round(float(2 * y @ G @ y), 6))
    c = Counter()
    for f in d["fields"]:
        q = np.array(f["charge"]) / 432
        a, b, w = np.round(r @ G @ q * 2 / n).astype(int)
        t = (-a, -b, w, Q(round(float(6 * q @ G @ y)), 6))                       # the stored colour is the opposite of ours: here Q is a triplet
        c[t] += 1
    # highest weights: peel off colour and weak representations
    MULT = {(1, 1): {(0, 0): 1}, (1, 0): {(1, 0): 1, (-1, 1): 1, (0, -1): 1}, (0, 1): {(0, 1): 1, (1, -1): 1, (-1, 0): 1}}
    MULT[2, 0] = {tuple(np.add(p, q)): 1 for p, q in itertools.combinations_with_replacement(MULT[1, 0], 2)}
    MULT[0, 2] = {tuple(np.add(p, q)): 1 for p, q in itertools.combinations_with_replacement(MULT[0, 1], 2)}
    MULT["8"] = dict(Counter(tuple(np.add(p, q)) for p in MULT[1, 0] for q in MULT[0, 1]))
    MULT["8"][0, 0] -= 1
    out = Counter()
    for hw, k in (((1, 1), 8), ((2, 0), 6), ((0, 2), -6), ((1, 0), 3), ((0, 1), -3), ((0, 0), 1)):
        m = MULT["8"] if k == 8 else MULT[1, 1] if k == 1 else MULT[hw]
        for w in (2, 1, 0):
            for Y in {t[3] for t in c}:
                z = c[(*hw, w, Y)]
                if z > 0:
                    out[k, w + 1, Y] += z
                    for p, e in m.items():
                        for j in range(w + 1):
                            c[(*map(int, p), w - 2 * j, Y)] -= z * e
    print("left over:", sum(abs(v) for v in c.values()), "| fields", len(d["fields"]), "| components", sum(v * abs(k[0]) * k[1] for k, v in out.items()))
    for (a, w, Y), v in sorted(out.items(), key=str):
        x = (a, w, Y) if a in COL else (-a, w, -Y)
        print(f"   colour {a} weak {w} Y {Y!s:>5}: {v:3d} copies ; cost {weight(x)!s}")
    net = {}
    for (a, w, Y), v in out.items():
        x, s = ((a, w, Y), 1) if a in COL and (a in (3, -6) or Y >= 0) else ((-a if a in (-3, 6) else a, w, -Y), -1)
        if COL[x[0]][1] or x[2]:
            net[x] = net.get(x, 0) + s * v
    print("net numbers:", show(net), "| sums", [str(sum(m * row(x)[e] for x, m in net.items())) for e in range(5)])


def strength():
    INV, SM, SU = (59.0, 29.6, 8.45), (41 / 10, -19 / 6, -7), (33 / 5, 1, -3)     # 1/alpha at M_Z as in core_family.py, 1/alpha_Y already divided by 5/3
    MZ = 91.19
    for name, ms in (("known particles only", None), ("superpartners at 1e3 GeV", 1e3), ("superpartners at 1e7 GeV", 1e7)):
        for k in (1, 2):
            M = 5e17
            for _ in range(60):
                s = ms or M
                x = [a - b / (2 * pi) * log(s / MZ) - e / (2 * pi) * log(M / s) for a, b, e in zip(INV, SM, SU, strict=True)]
                M = 5.27e17 * sqrt(4 * pi * k / x[1])                              # 1/alpha(force) = k / alpha(string)
            print(f"{name}, level {k}: string scale {M:.2g} GeV, 1/alpha {x[0]:.1f}, {x[1]:.1f}, {x[2]:.1f}, largest difference {max(x) - min(x):.1f}, 1/alpha of the string {x[1] / k:.1f}")


if __name__ == "__main__":
    for a in sys.argv[1:]:
        print("#", a)
        globals()[a]()
