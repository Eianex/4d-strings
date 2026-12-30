# ruff: noqa: E501, E741
r"""CORE-77: does the law give the content of a family?  (report core-family.md, R12240 to R12259)

steps     : list of whole free charge at levels (1, 1, 5/3); the five anomaly equations with free net numbers; the short road with observed facts only
drop      : one hypothesis less at a time, with a counterexample each
kY        : the same with k_Y free: where the list changes and where uniqueness stops
fractions : handed solutions with free charges in 1/2, 1/3, 1/4, 1/6; which ones can get a mass from the Higgs doublet
level2    : handed solutions with colour and weak force at level 2
couplings : the k_Y that the measured forces ask for, one loop
z         : what one massless Weyl field of charge q would add to the width of the Z
strings D : net numbers of M30, M43, M46, M47, M54, M56, M57, M58, M59 (D = scratch folder with the compiled sixth_lattices_scan.cpp as D/scan) -> data/core_family.json
Conventions: left-handed Weyl fields; Q = Y + T3; free charge = charge after binding the colour with quarks.  A kind is (c, w, Y) with c = 1 or 3 (triplet; an antitriplet is the antiparticle) and w = 1 or 2.
Net number n = left-handed fields of that kind minus left-handed fields with the opposite charges.  So u (3, 1, 2/3) has net number -N in N families, e (1, 1, 1) has +N, L (1, 2, 1/2) has -N.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts [CORE_DATA=dir] python core_family.py <command>
"""
import itertools
import json
import os
import sys
from collections import Counter
from fractions import Fraction as Q
from math import gcd, log, pi, sqrt
from pathlib import Path

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
HERE = Path(__file__).resolve().parent.parent / "data"
K53 = Q(5, 3)
FAMILY = {(3, 2, Q(1, 6)): 1, (3, 1, Q(2, 3)): -1, (3, 1, Q(-1, 3)): -1, (1, 2, Q(1, 2)): -1, (1, 1, Q(1)): 1}
NAME = {(1, 1, Q(0)): "neutral", (1, 1, Q(1)): "e", (1, 2, Q(1, 2)): "anti-L or Higgs", (3, 1, Q(-1, 3)): "d", (3, 1, Q(2, 3)): "u", (3, 2, Q(1, 6)): "Q", (3, 2, Q(-5, 6)): "X"}


def weight(c, w, Y, k=K53):
    return (Q(1, 3) if c == 3 else 0) + (Q(1, 4) if w == 2 else 0) + Y * Y / k


def kinds(k=K53, N=1, only=False):
    """kinds with weight <= 1 and free charge in 1/N (only: not whole); one of each particle and antiparticle"""
    out = []
    for c, w in itertools.product((1, 3), (1, 2)):
        for n in range(-12 * N, 12 * N + 1):                              # free charge n/N of the upper member, up to 12
            Y = Q(n, N) + (Q(2, 3) if c == 3 else 0) - Q(w - 1, 2)
            if weight(c, w, Y, k) <= 1 and (c == 3 or Y >= 0) and not (only and n % N == 0):
                out.append((c, w, Y))
    return out


EQ = ("colour^3", "colour^2 Y", "weak^2 Y", "gravity^2 Y", "Y^3")


def row(x):
    c, w, Y = x
    return (Q(w * (c == 3)), w * Y * (c == 3), c * Y * (w == 2), c * w * Y, c * w * Y**3)


def null(A):
    """basis of {x : A x = 0} over the fractions, in whole numbers"""
    A, n, piv = [list(map(Q, r)) for r in A], len(A[0]), []
    for j in range(n):
        i = next((i for i in range(len(piv), len(A)) if A[i][j]), None)
        if i is None:
            continue
        r = len(piv)
        A[r], A[i] = A[i], A[r]
        A[r] = [a / A[r][j] for a in A[r]]
        for i in range(len(A)):
            if i != r and A[i][j]:
                A[i] = [a - A[i][j] * b for a, b in zip(A[i], A[r], strict=True)]
        piv.append(j)
    out = []
    for j in (j for j in range(n) if j not in piv):
        x = [Q(0)] * n
        x[j] = Q(1)
        for r, p in enumerate(piv):
            x[p] = -A[r][j]
        m = 1
        for a in x:
            m = m * a.denominator // gcd(m, a.denominator)
        g = 0
        for a in x:
            g = gcd(g, int(a * m))
        out.append([int(a * m) // g for a in x])
    return out


def charged(L):
    """kinds that can have a net number: a weak doublet without colour and Y equals its own antiparticle, and so does the neutral"""
    return [x for x in L if x[0] == 3 or x[2]]


def solve(L, eqs=range(5), extra=()):
    L = charged(L)
    T = [row(x) for x in L]
    return L, null([[t[e] for t in T] for e in eqs] + [[r.get(x, 0) for x in L] for r in extra])


def check(s):
    """the five sums of a set {kind: net number}"""
    return [sum(n * row(x)[e] for x, n in s.items()) for e in range(5)]


def photon(L):
    """one equation per colour and electric charge: no net number under colour and electromagnetism, so nothing charged is forced to be massless"""
    out = {}
    for c, w, Y in charged(L):
        for q in ([Y + Q(1, 2), Y - Q(1, 2)] if w == 2 else [Y]):
            s, a = (1, q) if c == 3 else ((q > 0) - (q < 0), abs(q))
            if s:
                r = out.setdefault((c, a), {})
                r[c, w, Y] = r.get((c, w, Y), 0) + s
    return out


def show(L, v):
    return ", ".join(f"{n:+d} ({c},{w},{Y})" for (c, w, Y), n in zip(L, v, strict=True) if n)


def is_family(L, B):
    return len(B) == 1 and {x: n for x, n in zip(L, B[0], strict=True) if n} in (FAMILY, {x: -n for x, n in FAMILY.items()})


def steps():
    print("1. whole free charge, weight <= 1, k_Y = 5/3")
    for x in kinds():
        print("  ", x[0], x[1], x[2], "weight", weight(*x), NAME[x])
    L, B = solve(kinds())
    print("2. rows: colour^3, colour^2 Y, weak^2 Y, gravity^2 Y, Y^3")
    for x in L:
        print("  ", NAME[x], *row(x))
    print("3. solutions of the five equations:", len(B), "|", *(show(L, v) for v in B))
    assert is_family(L, B)
    print("4. fewer equations:")
    for r in (4, 3):
        for e in itertools.combinations(range(5), r):
            for nm, M in (("with X", kinds()), ("without X", kinds(Q(3, 2)))):
                L, B = solve(M, e)
                if is_family(L, B):
                    print("   enough", nm, [EQ[i] for i in e])
    P = photon(kinds())
    L, B = solve(kinds(), (), P.values())
    print("5. no massless charged field:", len(P), "equations leave", len(B), "sets:", "; ".join(show(L, v) for v in B))
    L, B = solve(kinds(), (2,), P.values())
    print("   plus weak^2 Y alone:", *(show(L, v) for v in B))
    assert is_family(L, B)


def drop():
    L = charged(kinds())
    print("a. Y anomalous (Green-Schwarz with one axion: colour^2 Y / k_3 = weak^2 Y / k_2 = 2 Y^3 / (3 k_Y) = gravity^2 Y / 12)")
    T = [row(x) for x in L]
    # index 1/2 for doublet and triplet, so tr T^2 Y / k is half of rows 1 and 2; Tr Y^3 / (3 k_Y); Tr Y / 24: all equal (tested on the anomalous charge of M43 in `strings`)
    f = [lambda t: t[1] / 2, lambda t: t[2] / 2, lambda t: t[4] / (3 * K53), lambda t: t[3] / 24]
    B = null([[t[0] for t in T]] + [[f[i](t) - f[i + 1](t) for t in T] for i in range(3)])
    print("   solutions", len(B), "|", " || ".join(show(L, v) for v in B))
    if len(B) > 1:
        for v in B:
            print("      sums", [str(z) for z in check(dict(zip(L, v, strict=True)))])
    print("b. no energy bound, whole charges: one quark multiplet with charges 5/3, 2/3 and seven lepton families")
    s = {(3, 2, Q(7, 6)): 1, (3, 1, Q(5, 3)): -1, (3, 1, Q(2, 3)): -1, (1, 2, Q(1, 2)): -7, (1, 1, Q(1)): 7}
    print("   sums", [str(z) for z in check(s)], "; weights at 5/3", [str(weight(*x)) for x in s])
    assert not any(check(s))
    for e in range(5):
        L, B = solve(kinds(), [i for i in range(5) if i != e])
        print("c. without", EQ[e], ":", len(B), "sets", "" if len(B) == 1 else "| " + " || ".join(show(L, v) for v in B))


def kY():
    print("k_Y from which each kind of whole free charge fits, weight <= 1:")
    T = []
    for c, w in itertools.product((1, 3), (1, 2)):
        for n in range(-6, 7):
            Y = Q(n) + (Q(2, 3) if c == 3 else 0) - Q(w - 1, 2)
            if c == 3 or Y > 0:
                T.append((Y * Y / (1 - weight(c, w, Q(0))), c, w, Y))
    for k, c, w, Y in sorted(T):
        if k <= 5:
            print("  ", k, (c, w, str(Y)), NAME.get((c, w, Y), ""))
    ks = sorted({k for k, *_ in T if k <= 5})
    print("from k_Y: kinds, sets of the five equations, unique family | sets when no charged field may stay massless")
    for k in ks:
        M = kinds(k)
        L, B = solve(M)
        L2, B2 = solve(M, range(5), photon(M).values())
        print("  ", k, len(L), len(B), is_family(L, B), "|", len(B2), is_family(L2, B2), "" if is_family(L2, B2) else "; ".join(show(L2, v) for v in B2))
    for k in (Q(1), Q(5, 4), Q(3, 2), K53, Q(7, 3), Q(8, 3) - Q(1, 10**6)):
        assert is_family(*solve(kinds(k)))
    assert not is_family(*solve(kinds(Q(8, 3)))) and not is_family(*solve(kinds(Q(99, 100))))


def higgs(k, N):
    """multiplets (c, y): doublet of hypercharge y and the two singlets that the Higgs doublet joins to it, all with weight <= 1 and free charge in 1/N; y > 0 for no colour"""
    out = []
    for c in (1, 3):
        S = kinds(k, N)
        has = lambda w, Y: (c, w, Y) in S or (c == 1 and (c, w, -Y) in S)   # noqa: B023, E731
        for _, _, Y in [x for x in S if x[0] == c and x[1] == 2]:
            if has(1, Y + Q(1, 2)) and has(1, Y - Q(1, 2)) and (c == 3 or Y):
                out.append((c, Y))
    return out


def multiplet(c, y, n=1):
    s = Counter()
    for (w, Y), m in {(2, y): n, (1, y + Q(1, 2)): -n, (1, y - Q(1, 2)): -n}.items():
        if c == 1 and Y < 0:
            Y, m = -Y, -m
        if c == 3 or Y:
            s[c, w, Y] += m
    return s


def fractions():
    for k in (K53, Q(3, 2), Q(7, 3), Q(3)):
        print("k_Y", k)
        for N in (1, 2, 3, 4, 6):
            M = kinds(k, N)
            L, B = solve(M)
            H = higgs(k, N)
            print(f"   free charge in 1/{N}: {len(L)} kinds, {len(B)} independent anomaly-free sets, {len(solve(M, range(5), photon(M).values())[1])} of them without massless charged fields; multiplets c x y:", [f"{c}x({y})" for c, y in H])
    print("examples (sums of the five equations, greatest weight at 5/3):")
    for nm, S in {"1/2: two quark families and one quark multiplet y = -1/3, no leptons": ((3, Q(1, 6), 2), (3, Q(-1, 3), 1)),
                  "1/3: one quark family and one multiplet y = -1/6, no leptons": ((3, Q(1, 6), 1), (3, Q(-1, 6), 1)),
                  "1/4: quark multiplet y = -1/12 and lepton multiplet y = 1/4": ((3, Q(-1, 12), 1), (1, Q(1, 4), 1)),
                  "1/6: one quark multiplet y = 0 alone": ((3, Q(0), 1),)}.items():
        s = Counter()
        for c, y, n in S:
            for x, m in multiplet(c, y, n).items():
                s[x] += m
        N = int(nm[2])
        assert not any(check(s)) and all(x in kinds(K53, N) for x in s)
        print("  ", nm, "|", dict(((str(x[0]), x[1], str(x[2])), m) for x, m in s.items()), [str(z) for z in check(s)], max(weight(*x) for x in s))
    print("halves: least k_Y of each multiplet:", {f"{c}x({y})": str(max(Q(3, 2) * (abs(y) + Q(1, 2))**2 if c == 3 else (abs(y) + Q(1, 2))**2, y * y / (Q(5, 12) if c == 3 else Q(3, 4)))) for c, y in ((3, Q(-1, 3)), (3, Q(2, 3)), (1, Q(1)))})


def level2():
    """levels (2, 2, 10/3): weights C / (k + g); whole free charge"""
    h3, h2, k = {"1": Q(0), "3": Q(4, 15), "8": Q(3, 5), "6b": Q(2, 3)}, {1: Q(0), 2: Q(3, 16), 3: Q(1, 2)}, Q(10, 3)
    dim, tri = {"1": 1, "3": 3, "8": 8, "6b": 6}, {"1": 0, "3": 1, "8": 0, "6b": 1}
    ind3, A3 = {"1": 0, "3": 1, "8": 6, "6b": 5}, {"1": 0, "3": 1, "8": 0, "6b": -7}
    ind2 = {1: 0, 2: 1, 3: 4}
    L = []
    for c, w, n in itertools.product(h3, h2, range(-9, 10)):
        Y = Q(n) + (Q(2, 3) if tri[c] else 0) - Q(w - 1, 2)
        if h3[c] + h2[w] + Y * Y / k <= 1 and (tri[c] or Y > 0):
            L.append((c, w, Y))
    A = [[A3[c] * w for c, w, Y in L], [ind3[c] * w * Y for c, w, Y in L], [ind2[w] * dim[c] * Y for c, w, Y in L], [dim[c] * w * Y for c, w, Y in L], [dim[c] * w * Y**3 for c, w, Y in L]]
    B = null(A)
    print(len(L), "kinds that can be handed:", ", ".join(f"({c},{w},{Y})" for c, w, Y in L), "| independent sets", len(B))
    s = {("3", 2, Q(1, 6)): 2, ("3", 1, Q(2, 3)): -2, ("3", 1, Q(-1, 3)): -2, ("6b", 2, Q(1, 6)): -1, ("6b", 1, Q(2, 3)): 1, ("6b", 1, Q(-1, 3)): 1}
    r = [sum(m * s.get(x, 0) for m, x in zip(a, L, strict=True)) for a in A]
    print("two quark families and one sextet multiplet of the opposite hand, no leptons: sums", [str(z) for z in r], "; weights of the sextets", [str(h3["6b"] + h2[w] + Y * Y / k) for c, w, Y in s if c == "6b"])
    assert not any(r) and set(s) <= set(L)


def couplings():
    INV, SM, SU = (59.0, 29.6, 8.45), (41 / 10, -19 / 6, -7), (33 / 5, 1, -3)
    for nm, ms in (("known particles", None), ("superpartners at 1e3 GeV", 1e3), ("at 1e7", 1e7), ("at 1e10", 1e10)):
        M = 3e17
        for _ in range(80):
            x = [a - b / (2 * pi) * log((ms or M) / 91.19) - (c / (2 * pi) * log(M / ms) if ms else 0) for a, b, c in zip(INV, SM, SU, strict=True)]
            M = 5.27e17 * sqrt(4 * pi / x[1])
        print(f"{nm}: string scale {M:.2g} GeV, k_Y / k_2 = {5 / 3 * x[0] / x[1]:.2f}, k_3 / k_2 = {x[2] / x[1]:.2f}")


def z():
    s2, G = .2315, 166.3 * 4                                             # MeV for (T3 - q s2)^2 = 1
    print("one massless Weyl field without colour and weak force adds to the Z width (MeV; LEP error 2.3):", {str(q): round(G * (float(q) * s2)**2, 1) for q in (Q(1, 6), Q(1, 4), Q(1, 3), Q(1, 2), Q(1))})
    print("a colour triplet:", {str(q): round(3 * G * (float(q) * s2)**2, 1) for q in (Q(1, 6), Q(1, 3), Q(2, 3), Q(5, 6))})


def tally(S):
    """from the components (colour a, colour b, weak, Y): fields of each kind and hand, taken from highest weights"""
    out = Counter()
    for a, b, w, Y in S:
        if min(a, b, w) >= 0:
            assert (a, b) in ((0, 0), (1, 0), (0, 1)) and w < 2, (a, b, w)
            out[("1" if a == b else "3" if a else "3b"), w + 1, Q(Y).limit_denominator(60)] += 1
    return out


def report(name, kY, S):
    T, net = tally(S), {}
    for (c, w, Y), n in T.items():
        x = (3, w, Y) if c != "1" else (1, w, abs(Y))
        if c == "3b":
            x = (3, w, -Y)
        if x[0] == 3 or Y:
            net[x] = net.get(x, 0) + (-n if c == "3b" or (c == "1" and Y < 0) else n)
    free = lambda x: (x[2] + Q(x[1] - 1, 2) - (Q(2, 3) if x[0] == 3 else 0)) % 1   # noqa: E731
    fr = sorted({free(x) for x in net if free(x)})
    left = {x: n for x, n in net.items() if n}
    fam = left.get((3, 2, Q(1, 6)), 0)
    r = {"k_Y": str(Q(kY).limit_denominator(60)), "components": len(S), "whole kinds, net": {f"{c},{w},{Y}": net[c, w, Y] for c, w, Y in sorted(net) if not free((c, w, Y))}, "fractional kinds": sum(1 for x in net if free(x)),
         "free charges": [str(q) for q in fr], "fractional, net not 0": {f"{c},{w},{Y}": n for (c, w, Y), n in left.items() if free((c, w, Y))}, "five sums": [str(z) for z in check(net)], "weak doublets": sum(n * (1 if c == "1" else 3) for (c, w, Y), n in T.items() if w == 2),
         "only whole families": bool(fam) and left == {x: n * fam for x, n in FAMILY.items()}, "outside the weight bound": sum(weight(*x, Q(kY).limit_denominator(60)) > 1 for x in net)}
    print(name, json.dumps(r), flush=True)
    return r


def strings(D):
    import numpy as np
    out, D = {}, Path(D)

    def comps(M):
        c, w = np.atleast_2d(np.array(M.c)), np.array(M.w).ravel()
        x = np.array(M.P) @ c.T
        assert c.shape[0] == 2 and abs(c[0] @ c[1] / (c[0] @ c[0]) + .5) < 1e-6, c @ c.T
        return [(*map(int, np.round(a)), round(float(p @ w)), round(float(p @ M.Y), 6)) for a, p in zip(x, M.P, strict=True)]
    import core_filter70 as F
    from core_forces import strings as stored
    for name, M, _ in stored():
        if name in ("M30", "M43", "M46", "M47", "M54"):
            out[name] = report(name, 2 * float(M.Y @ M.Y), comps(M))
        if name == "M43":                                                 # normalisation of the Green-Schwarz relation used in `drop`
            T = np.array(M.P).sum(0)
            x, q = np.array(M.P) @ T, np.array(M.P) @ np.atleast_2d(M.w)[0]
            print("   M43, anomalous charge q: tr q^3 / (3 k_q), tr q / 24, tr T^2 q (weak):", (x**3).sum() / (6 * T @ T), x.sum() / 24, (x * q**2 / 4).sum())
            assert abs((x**3).sum() / (6 * T @ T) - x.sum() / 24) < 1e-6 and abs((x * q**2 / 4).sum() - x.sum() / 24) < 1e-6
    M = F.get({"tag": "M56"})
    out["M56"] = report("M56", 2 * float(M.Y @ M.Y), comps(M))
    import core_hyper as H
    import core_triple as C
    s = C.load()[2]
    G = H.groups(s)
    fr = np.array([*G[1][1], G[4][1][0]])
    S = [(*map(int, np.round(fr @ p)), -round(float(p @ C.Y56), 6)) for *_, p, m in s["fer"] for _ in range(m)]
    # Y with the sign that makes Q a triplet for this order of the colour roots; the hand is the one of the three families
    out["M57"] = report("M57", 2 * float(C.Y56 @ C.Y56), S)
    all_ = json.load(open(DATA / "core_direct.json"))
    for name, t, small in (("M58", "A11 D7 E6-E6", [200, 41, 12, 19]), ("M59", "D6^4-D6", [16, 28, 40, 17])):
        json.dump({t: {"one": {"readings": [r for r in all_[t]["one"]["readings"] if r["small"] == small]}}}, open(D / "core_direct.json", "w"))
        F.HERE = D
        F.build(D)
        for r in json.load(open(D / "readings.json"))[:-1]:
            M = F.get(r)
            out[name] = report(name, 2 * float(M.Y @ M.Y), comps(M))
    json.dump({"what": "core-family: net numbers of the massless fermions, kinds c,w,Y with c = 1 or 3; a family has +1, -1, -1, -1, +1 for Q, u, d, L, e", "strings": out}, open(HERE / "core_family.json", "w"), indent=1)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
