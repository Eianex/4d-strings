# ruff: noqa: E501, E741, E731
r"""build-three: the same D = 4 string with and without the operation of order three  (report build-three.md, R17067 to R17086)

String: E8 x E8 x E6 on the left, G = (v, v, 0 | u, turn (1,1,2)/6), v = exp(2 pi i Y) in each E8.  WITH the 3: divide by G.  WITHOUT it: divide by 3G only.
One table T[class k][phase f][level][helicity] of all light-cone states of the parent and its six twisted classes gives every string by selecting cells:
  parent k = 0, all f   |  without the 3: k in {0,3}, f in {0,2,4}  |  with the 3: all k, f = 0  |  common part: k in {0,3}, f = 0

  spectra   the four strings, states by helicity at levels 0 ... 1/2 of alpha' M^2/4, collected in spin multiplets
  number    the dual number k mod 3: read from left charges alone, from the centre of SU(6) x SU(3) of each block; division by it gives back the string without the 3
  four      the same number as seen from the four parents
  joints    three-field terms by dual number; antisymmetric colour joints; amplitude of one joint against one force exchange
  particles the dual number on Q, u, d, L, e, Higgs in the stored reading; proton decay, neutrino mass, n - nbar
  collide   first resonance of two massless matter fields, with and without the 3
  weights   which charge can carry a spacetime index on each side (part 4)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_three.py all      (no search; about two minutes)
"""
import functools
import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import comb

import numpy as np
from core_check import E6BIG, S6, S8, V8, e6_star_shell
from core_source import (
    A1,
    A2,
    A5,
    EPS,
    ROOT,
    cubics,
    label,
    parents,
    reading,
    whole,
    writing,
)

W, F = writing((1, 1, 2))
TOP = 0.5                                                                  # highest level alpha' M^2 / 4


# ---------------------------------------------------------------- table of all states
@functools.lru_cache(None)
def e8_all(top=8):
    z = []
    for half in (0, 1):
        ax = np.arange(-2, 3) if not half else np.arange(-2.5, 3)
        def rec(i, x, n, ax=ax):
            if n > top + EPS:
                return
            if i == 8:
                if abs(sum(x) / 2 - round(sum(x) / 2)) < EPS:
                    z.append(x)
                return
            for a in ax:
                rec(i + 1, (*x, a), n + a * a)
        rec(0, (), 0.)
    z = np.array(z)
    c = Counter(np.round((z * z).sum(1)).astype(int).tolist())
    assert [c[i] for i in (0, 2, 4, 6, 8)] == [1, 240, 2160, 6720, 17520]
    return z


def near8(k, top):
    s = k * V8
    A = e8_all()
    for _ in range(6):
        s = s + A[((A + s)**2).sum(1).argmin()]
    y = A + s
    n = (y * y).sum(1)
    assert s @ s <= 1 + EPS and (np.sqrt(top) + np.sqrt(s @ s))**2 <= 8.01
    return y[n <= top + EPS], n[n <= top + EPS]


def osc(neutral, top, step=1):
    """bosonic oscillators: `neutral` directions plus one plane of helicity +-1: {(level, helicity): number}"""
    out = Counter({(0, 0): 1})
    for m in range(1, int(top + EPS) + 1):
        for h in [0] * neutral + [1, -1]:
            new = Counter()
            for (l, j), c in out.items():
                for t in range(int((top + EPS - l) // m) + 1):
                    new[l + t * m, j + t * h] += c
            out = new
    return out


@functools.lru_cache(None)
def table():
    """T[k, f][level (in 1/12), 2 helicity] = number of states; f = 6 (G.x - k G^2/2) mod 6"""
    T = defaultdict(Counter)
    rnd = lambda x: round(float(x) * 72) % 72
    big = 2 + 2 * TOP
    for k in range(6):
        a, n = near8(k, big)
        h = Counter(zip(np.round(n * 72).astype(int).tolist(), (np.round(a @ V8 * 72).astype(int) % 72).tolist(), strict=True))
        two = Counter()
        for (x, p), c in h.items():
            for (y, q), d in h.items():
                if x + y <= 72 * big + .1:
                    two[x + y, (p + q) % 72] += c * d
        z, zn, zc = e6_star_shell(np.zeros(8), big)
        hz = Counter(zip(np.round(zn * 72).astype(int).tolist(), zc.tolist(), strict=True))
        left = defaultdict(Counter)                                       # class -> (level*144, phase, helicity)
        OL = osc(22, 1 + TOP)
        for (x, p), c in two.items():
            for (y, cl), d in hz.items():
                for (l, j), o in OL.items():
                    e = x + y + 144 * l - 144
                    if e <= 144 * TOP + .1:
                        left[cl][e, p, j] += c * d * o
        y, yn, yc = e6_star_shell(k * W.u, 1 + 2 * TOP)
        right = defaultdict(Counter)
        OR = osc(6, TOP)
        for b in (1, 0):
            ax = [np.arange(-4, 5) + (0 if b else .5) + k * s for s in W.v]
            for r in itertools.product(*ax):
                r = np.array(r)
                rr = r @ r
                if rr > 1 + 2 * TOP + EPS or round((r - k * W.v).sum()) % 2 != b:
                    continue
                for i in np.flatnonzero(yn + rr <= 1 + 2 * TOP + EPS):
                    for (l, j), o in OR.items():
                        e = round(72 * (yn[i] + rr) + 144 * l - 72)
                        if e <= 144 * TOP + .1:
                            right[int(yc[i])][e, rnd(-(y[i] @ W.u) - r @ W.v - k * W.G2 / 2), round(2 * r[0]) + 2 * j] += o
        for cl in left:
            at = defaultdict(list)
            for (e, p, j), o in right[cl].items():
                at[e].append((p, j, o))
            for (e, p, j), c in left[cl].items():
                for q, i, o in at.get(e, ()):
                    f = (p + q) % 72
                    assert f % 12 == 0
                    T[k, f // 12][e // 12, 2 * j + i] += c * o
    return T


STR = {"without the 3": ((0, 3), (0, 2, 4)), "with the 3": (range(6), (0,)), "common part": ((0, 3), (0,)), "only without the 3": ((0, 3), (2, 4)), "only with the 3": ((1, 2, 4, 5), (0,))}


def pick(ks, fs):
    c = Counter()
    for k in ks:
        for f in fs:
            c.update(table()[k, f])
    return c


def spins(c):
    """massive helicity content -> {spin: number}"""
    c = +Counter(c)
    out = {}
    while c:
        j = max(c)
        m = c[j]
        out[j] = m
        for h in range(-j, j + 1, 2):
            c[h] -= m
            assert c[h] >= 0
        c = +c
    return out


def spectra():
    half = lambda j: str(Q(j, 2))
    for name, (ks, fs) in STR.items():
        c = pick(ks, fs)
        print("  ", name)
        for e in sorted({e for e, _ in c}):
            h = {j: n for (x, j), n in sorted(c.items(), reverse=True) if x == e and n}
            assert e >= 0
            b, f = (sum(n for j, n in h.items() if j % 2 == t) for t in (0, 1))
            if e == 0:
                print("      level 0: helicity", {half(j): n for j, n in h.items()}, "bosons - fermions", b - f)
            else:
                s = spins(h)
                print(f"      level {Q(e, 12)}: spin", {half(j): n for j, n in s.items()}, "states", b + f, "bosons - fermions", b - f)
    print("   states at levels 0, 1/6, 1/3, 1/2 by class k (rows) and phase f (columns), all helicities")
    for k in range(6):
        print("     k =", k, *[[sum(n for (x, _), n in table()[k, f].items() if x == e) for e in (0, 2, 4, 6)] for f in range(6)])
    # charged content of the first level of the string with the 3
    for k in (1, 2, 3):
        print("   class", k, "level 1/6 with the 3:", {half(j): n for (e, j), n in sorted(table()[k, 0].items()) if e == 2})


# ---------------------------------------------------------------- the dual number
def ality(p):
    """(SU(6) class, SU(3) class) mod 3 of each block"""
    out = []
    for b in (0, 1):
        for S in (A5, A2):
            n = len(S) + 1
            c = np.linalg.solve(S @ S.T, S @ p[8 * b:8 * b + 8])
            out.append(int(round(n * c[0])) % n % 3)
    return out


def dual_vector():
    r = next(r for r in ROOT if abs(r @ V8 - 1 / 6) < EPS)                    # r.(E8) whole, r.v = 1/6: r.p = k/6 modulo 1 on every state of class k
    return 2 * r                                                             # 2 r.p = k/3 modulo 1


def number():
    w = dual_vector()
    P = np.array([p for _, p, _, _ in F])
    k = np.array([a for a, *_ in F])
    for b in (0, 1):
        assert whole(P[:, 8 * b:8 * b + 8] @ w - k / 3).all()
    print("   k/3 = w.p modulo 1 for every state, w = twice a root of one E8 (either block): the dual number is a LEFT charge; exact, since w.(E8) is whole and w.v = 1/3")
    keep = ROOT[whole(ROOT @ V8)]
    print("   w on the kept roots of the block, modulo 1:", sorted({round(float(x) % 1, 6) % 1 for x in keep @ w}), "-> it commutes with all final forces: an element of the CENTRE")
    al = np.array([ality(p) for p in P])
    sol = [c for c in itertools.product(range(3), repeat=4) if ((al @ np.array(c) - k) % 3 == 0).all()]
    print("   k mod 3 as a combination of (SU(6) class, SU(3) class; the same in block 2) modulo 3:", sol)
    # left lattice N of the pure left operators: order of the three part
    print("   colour class alone, per value of k mod 3 (SU(3) of block 1):", {j: dict(Counter(al[k % 3 == j, 1].tolist())) for j in range(3)})
    # division by the number: the new vector and its place
    x = np.r_[w, np.zeros(28)]
    G = np.r_[W.V, W.u, W.v]
    print("   dividing by it adds the vector (w | 0): norm", w @ w, "; phase under G:", round(float(W.dot(x, G)) % 1, 6), "; under 3G:", round(float(W.dot(x, 3 * G)) % 1, 6), "-> it lies in the string without the 3, class 0; x3 lies in both:", W.has(3 * x))
    # check on the full table: grading states of the with-3 string and adding cells = without-3 string; gravitini
    a, b = pick((0, 3), (0,)), pick((0, 3), (0, 2, 4))
    print("   massless helicity 3/2 (gravitini): common", a[0, 3], ", without the 3", b[0, 3], ", with the 3", pick(range(6), (0,))[0, 3])
    # generators check: common lattice + (w|0) is the lattice of the string without the 3
    gen = W.generators()
    ks = [next(j for j in range(6) if whole(S8 @ (g[:8] - j * V8)).all()) for g in gen]
    assert all(whole(g[:8] @ w - j / 3) for g, j in zip(gen, ks, strict=True))
    print("   on a full set of generators of all states (any mass): w.p = k/3 holds for all", len(gen))


# ---------------------------------------------------------------- the four parents
def four():
    names = {}
    for s in parents():
        if len(s) > 100:
            c = sorted({F[i][0] for i in s})
            names["A" if c == [0] else "".join(map(str, c))] = s
    print("   parents by the classes of (1,1,2)/6 they hold:", {n: len(s) for n, s in names.items()})
    al = np.array([ality(p) for _, p, _, _ in F])
    # all grades mod 3 from the centre of the four factors SU(6), SU(3) x 2 that are trivial on glue: characters c with c.al; as functions on the fields
    fun = {}
    for c in itertools.product(range(3), repeat=4):
        g = tuple(((al @ np.array(c)) % 3).tolist())
        if any(g) and tuple((-np.array(g) % 3).tolist()) not in fun:
            fun.setdefault(g, c)
    print("   different non-trivial numbers modulo 3 on the 692 fields that come from the centre (up to sign):", len(fun))
    cu = cubics(F)
    for g, c in fun.items():
        zero = {i for i, x in enumerate(g) if x == 0}
        inside = [n for n, s in names.items() if s <= zero]
        print("      ", c, "fields with 0, 1, 2:", [g.count(j) for j in range(3)], "; parents inside 0:", inside, "; terms by numbers", dict(Counter("".join(map(str, sorted(g[i] for i in t))) for t in cu)))
    return cu


# ---------------------------------------------------------------- joints
def joints():
    cu = cubics(F)
    k = [f[0] for f in F]
    print("   terms by classes:", dict(Counter("".join(str(k[i]) for i in t) for t in cu)))
    print("   by dual number: ", dict(Counter("".join(map(str, sorted(k[i] % 3 for i in t))) for t in cu)), "; without the 3 only the terms with k in {0,3} are left (its own terms add f = 2, 4)")
    lab = defaultdict(Counter)
    for t in cu:
        lab["".join(str(k[i]) for i in t)][" x ".join(sorted(label(F[i][1]) for i in t))] += 1
    for c, x in lab.items():
        for n, m in x.items():
            print(f"      {c}: {n}  components {m}")
    n = Counter()
    for t in cu:
        for b in (0, 1):
            al = {ality(F[i][1])[2 * b + 1] for i in t}
            if len(al) == 1 and 0 not in al:
                n["".join(str(k[i]) for i in t), b + 1] += 1
    print("   terms with three equal colour classes (epsilon of colour, SU(3) of block b):", dict(n))
    bad = 0
    for t in cu:
        x = [np.r_[F[i][2], F[i][3]] for i in t]
        p = [F[i][1] for i in t]
        bad += any(abs(x[i] @ x[j]) > EPS or abs(p[i] @ p[j] + 1) > EPS for i, j in ((0, 1), (0, 2), (1, 2)))
    print("   left products -1 and right products 0 in every term; exceptions:", bad)
    # four fermions 1 2 1* 2* of a term, all in picture -1/2: exponents of z at z2 -> z1 (12) and z2 -> z1* (11*)
    x1x2, half = 0, .75
    r12 = -.25 - .5 + (x1x2 - .5 - .5 + half)
    r11 = -.25 + 0 - (1 - 1 + half)
    r12b = -.25 + 0 - (x1x2 - 1 + half)
    print("   amplitude psi1 psi2 psi1* psi2*: left exponents", (-1, -2, 1), "right exponents", (r12, r11, r12b), "sum left", -2, "sum right", r12 + r11 + r12b)
    from mpmath import gamma, mp
    mp.dps = 30
    A = lambda s, t: gamma(-s) * gamma(-1 - t) * gamma(1 + s + t) / (gamma(1 + s) * gamma(1 + t) * gamma(-1 - s - t))
    d = mp.mpf(10)**-12
    print("   A(s,t) = G(-s) G(-1-t) G(1-u) / [G(1+s) G(1+t) G(u-1)], s + t + u = 0; at small s, t:  A s t / u =", mp.nstr(A(d, 2 * d) * d * 2 * d / (-3 * d), 10), "-> A = u/(s t) = -1/s - 1/t: the exchange of field 3 (1/s) and of the force bosons (1/t) have equal strength; with T1.T2 = -1/2 this is |Y| = g")


# ---------------------------------------------------------------- particles
def particles():
    d, c = reading()
    _, t1, t2, b, Y = d
    P = np.array([p for _, p, _, _ in F])
    k = np.array([a for a, *_ in F])
    col, wk, y6 = np.round(np.stack([P @ t1, P @ t2], 1)).astype(int), np.round(P @ b).astype(int), np.round(6 * P @ Y).astype(int)
    c3 = {(0, 1): "3", (1, -1): "3", (-1, 0): "3", (1, 0): "3b", (-1, 1): "3b", (0, -1): "3b", (0, 0): "1"}
    kind = [(c3[tuple(x.tolist())], 2 if abs(w) else 1, int(y)) for x, w, y in zip(col, wk, y6, strict=True)]
    if sum(a == ("3", 2, 1) for a in kind) < sum(a == ("3b", 2, -1) for a in kind):
        bar = {"3": "3b", "3b": "3", "1": "1"}
        kind = [(bar[a], w, -y) for a, w, y in kind]
    name = {("3", 2, 1): "Q", ("3b", 1, -4): "u", ("3b", 1, 2): "d", ("1", 2, -3): "L/Hd", ("1", 1, 6): "e", ("1", 2, 3): "Hu", ("1", 1, 0): "N", ("3b", 2, -1): "Q*", ("3", 1, 4): "u*", ("3", 1, -2): "d*", ("1", 1, -6): "e*"}
    size = lambda r: (1 if r[0] == "1" else 3) * r[1]
    tab = defaultdict(Counter)
    for i, r in enumerate(kind):
        tab[name.get(r, str(r))][int(k[i]) % 3] += 1
    print("   k_Y =", round(2 * float(Y @ Y), 4), "; number of copies with dual number 0, 1, 2")
    val = {}
    for n, x in tab.items():
        s = next((size(r) for r, m in name.items() if m == n), 1)
        print(f"      {n:5s}", [round(x[j] / s, 3) for j in range(3)])
        val[n] = sorted(j for j in range(3) if x[j])
    al = np.array([ality(p) for p in P])
    two = np.stack([k % 3, (al[:, 1] + al[:, 2]) % 3], 1)                    # numbers of the two parents' lines: (1,2,0,0) ~ k and (0,1,1,0)
    net = defaultdict(Counter)
    conj = {"Q*": "Q", "u*": "u", "d*": "d", "e*": "e", "Hu": "L/Hd"}
    for i, r in enumerate(kind):
        n = name.get(r)
        z = tuple(int(x) for x in two[i])
        if n in conj:
            net[conj[n]][tuple(-x % 3 for x in z)] -= 1
        elif n not in (None, "N"):
            net[n][z] += 1
    for one in (True, False):
        print("   net copies (fields minus mirrors of opposite number) by", "the dual number" if one else "both numbers (line of A, B; line of C, D)")
        for n, x in net.items():
            y = Counter()
            for z, m in x.items():
                y[z[0] if one else z] += m / next(size(r) for r, q in name.items() if q == n)
            print(f"      {n:5s}", {z: round(m, 3) for z, m in sorted(y.items()) if abs(m) > EPS})
    for n, z in (("colour", t1), ("weak", b), ("Y", Y)):
        print("   norm^2 of", n, "in SU(6), SU(3), SU(2) of block 1, block 2 and in the E6 part:", [round(float(np.linalg.norm(np.linalg.pinv(S) @ S @ z[8 * j:8 * j + 8])**2), 3) for j in (0, 1) for S in (A5, A2, A1)], round(float(z[16:] @ z[16:]), 3))
    assert (((two[:, 0] + two[:, 1]) - (al[:, 2]))[[r in (("3", 2, 1), ("3b", 1, 2), ("3b", 1, -4), ("1", 1, 6), ("1", 2, -3)) for r in kind]] % 3 == 0).all()
    where = defaultdict(Counter)
    for i, r in enumerate(kind):
        if name.get(r) in ("Q", "u", "e", "d", "L/Hd", "Hu", "d*"):
            where[name[r], "".join(str(int(x)) for x in two[i])][f"class {k[i]} {label(P[i])}"] += 1 / size(r)
    print("   where each copy comes from (SU6,SU3,SU2; SU6,SU3,SU2): copies")
    for z, x in sorted(where.items()):
        print("     ", *z, dict(sorted((a, round(m, 3)) for a, m in x.items())))
    cu = defaultdict(Counter)
    for t in cubics(F):
        n = sorted(name.get(kind[i], "?") for i in t)
        if "?" not in n and "N" not in n:
            cu[" ".join(n)][" ".join(sorted("".join(str(int(x)) for x in two[i]) for i in t))] += 1
    print("   three-field terms among fields with known charges (each field: its two numbers): components")
    for n, x in sorted(cu.items()):
        print("     ", n, dict(x))
    print("   fields of each kind by both numbers (components / size):")
    for n in ("Q", "u", "d", "L/Hd", "e", "Hu", "d*", "N"):
        x = Counter("".join(str(int(v)) for v in two[i]) for i in range(len(kind)) if name.get(kind[i]) == n)
        print("     ", n, {z: m / next(size(r) for r, q in name.items() if q == n) for z, m in sorted(x.items())})
    ops = {"Q Q Q L": "Q Q Q L/Hd", "u u d e": "u u d e", "u d d (n)": "u d d", "Q d L": "Q d L/Hd", "L L e": "L/Hd L/Hd e", "L Hu L Hu (neutrino mass)": "L/Hd Hu L/Hd Hu", "u d d u d d (n - nbar)": "u d d u d d", "Q u Hu": "Q u Hu", "Q d Hd": "Q d L/Hd"}
    for o, f in ops.items():
        s = Counter(sum(z) % 3 for z in itertools.product(*(val[x] for x in f.split())))
        print(f"      {o:28s} sums of the dual number over the choices of copies: {dict(sorted(s.items()))} -> allowed by it: {s[0] > 0}")
    # is it one of B, L, Y ... ?
    for o, f in ops.items():
        m = len(f.split())
        print(f"      if every field in it carries 1: {o:28s} sum {m % 3} ->", "allowed" if m % 3 == 0 else "forbidden")
    print("   same Q, different number:", val["Q"], "-> it is not B, L, B - L nor colour class on known particles: it tells copies apart")
    # vector purely hidden with the same number: w + n, n in the lattice N of left operators, orthogonal to colour, weak and Y
    w = np.r_[dual_vector(), np.zeros(16)]
    w = w if whole(P @ w - k / 3).all() else -w
    near = np.vstack([np.c_[ROOT, 0 * ROOT], np.c_[0 * ROOT, ROOT], np.zeros((1, 16))])
    for sc in (1, 2, -1):
        N2 = [x for x in near]
        cand = [sc * np.r_[r, np.zeros(8)] for r in ROOT if whole(sc * (r @ V8) - 1 / 3)] + [sc * np.r_[np.zeros(8), r] for r in ROOT if whole(sc * (r @ V8) - 1 / 3)]
        T = np.array([t1[:16], t2[:16], b[:16], Y[:16]])
        hits = [x + y for x in cand for y in N2 if abs(T @ (x + y)).max() < EPS and whole((P[:, :16] @ (x + y)) - k / 3).all()]
        if hits:
            h = min(hits, key=lambda x: x @ x)
            print("   the same number as a charge orthogonal to colour, weak and Y: found, norm", round(float(h @ h), 4), "candidates", len(hits), "-> it can be read wholly in hidden charges")
            break
    else:
        print("   no hidden-only vector found among root + root")


# ---------------------------------------------------------------- first resonance of two matter fields
def fermions(ks, m):
    """charged massless matter fermions of one hand, (p, x): x = (y, h); classes ks, phase m (G.x - k G^2/2) whole; force multiplets left out"""
    out = []
    for k in ks:
        y, yn, yc = e6_star_shell(k * W.u, 1.)
        a, n = near8(k, 2.)
        z, zn, zc = e6_star_shell(np.zeros(8), 2.)
        for r in itertools.product(*[np.arange(-3, 3) + .5 + k * s for s in W.v]):
            r = np.array(r)
            if r[0] > 0 or r @ r > 1 + EPS or round((r - k * W.v).sum()) % 2:
                continue
            for j in np.flatnonzero(abs(yn + r @ r - 1) < EPS):
                for c, cn in zip(z[zc == yc[j]], zn[zc == yc[j]], strict=True):
                    s, t = np.nonzero(abs(n[:, None] + n[None] + cn - 2) < 1e-5)
                    q = a[s] @ V8 + a[t] @ V8 - y[j] @ W.u - r @ W.v - k * W.G2 / 2
                    for i in np.flatnonzero(whole(m * q)):
                        p = np.r_[a[s[i]], a[t[i]], c]
                        if k == 0 and whole(m * (p[:16] @ W.V[:16])):
                            continue
                        out.append((k, p, np.r_[y[j], (r - np.array([-.5, .5, .5, .5]))[1:]]))
    return out


def collide():
    names = {"without the 3": ((0, 3), 3), "with the 3": (range(6), 1)}
    for n, (ks, m) in names.items():
        G = fermions(ks, m)
        k = np.array([g[0] for g in G])
        P, X = np.array([g[1] for g in G]), np.array([g[2] for g in G])
        i, j = np.triu_indices(len(G))
        a, b = (P @ P.T)[i, j], (X @ X.T)[i, j]
        lev = {}
        for sg, t in ((1, "matter + matter"), (-1, "matter + antimatter")):
            left, right = 1 + sg * a, (b if sg == 1 else 1 - b)               # first pole allowed by each side (see the exponents in joints)
            assert whole(left - right).all()
            c = np.maximum(np.maximum(left, right), left - np.floor(left + EPS))
            lev[t] = (Counter(np.round(72 * c).astype(int).tolist()), Counter(np.round(72 * c)[(k[i] % 3 == 0) & (k[j] % 3 == 0)].astype(int).tolist()))
        print("  ", n, ": matter fields of one hand", len(G))
        for t, (c, o) in lev.items():
            print(f"      {t}: first level alpha' M^2/4 of the resonance, number of pairs", {str(Q(x, 72)): y for x, y in sorted(c.items())})
            print("          of these, pairs with number 0 and 0:", {str(Q(x, 72)): y for x, y in sorted(o.items())})


# ---------------------------------------------------------------- part 4
def weights():
    print("   charges that commute with all Virasoro constraints have weight 1.  Weight of the cheapest operator with a given spacetime index, and what is left for the interior:")
    rows = [("left (24 bosons)", "vector", "dX^mu", Q(1)), ("right, picture 0", "vector", "psi^mu", Q(1, 2)), ("right, picture -1/2 (ghost 3/8)", "spinor of D = 4", "S_a", Q(1, 4) + Q(3, 8))]
    for a, b, c, h in rows:
        print(f"      {a:32s} {b:16s} {c:7s} weight {str(h):4s} left for the interior {1 - h}")
    print("   spinor on the left side: none, its 24 bosons have no surface partner with a spacetime index")
    print("   products of n supercharges lower the helicity of the graviton by n/2: 3/2, 1, 1/2, 0; a spin-1/2 field needs n = 3, and N = 3 multiplets:")
    for N in (1, 2, 3):
        mult = lambda top, N=N: Counter({Q(top) - Q(i, 2): comb(N, i) for i in range(N + 1)})
        print("      N =", N, "graviton multiplet", {str(h): n for h, n in mult(2).items()}, "; matter multiplet from +1/2" if N < 3 else "; vector multiplet from +1", {str(h): n for h, n in mult(Q(1, 2) if N < 3 else 1).items()})
    print("   right side, weight 1 = ghosts e^{q phi} + spacetime index + interior; ghosts give at most 1/2 (q = -1):")
    for idx, h in (("psi^mu", Q(1, 2)), ("S_a", Q(1, 4))):
        for t, i in (("interior nothing", Q(0)), ("spectral flow by 1/2 (order two, 3/8)", Q(3, 8)), ("spectral flow by 1/3 (order three, 1/6)", Q(1, 6)), ("spectral flow by 1/6 (order six, 1/24)", Q(1, 24)), ("field of a turned plane psi^i (1/2)", Q(1, 2))):
            g = 1 - h - i
            d = 1 - 2 * g                                                  # q = -1 +- sqrt(d)
            r = {Q(0): "q = -1", Q(1, 4): "q = -1/2 or -3/2", Q(1): "q = 0 or -2"}.get(d, "no real q" if d < 0 else f"q = -1 +- sqrt({d}), not a picture")
            print(f"      {idx:7s} + {t:42s} ghosts must give {str(g):6s} {r}")
    # phases that commute with SO(n) on one real vector
    for n in (2, 3, 4):
        gens = []
        for i, j in itertools.combinations(range(n), 2):
            g = np.zeros((n, n))
            g[i, j], g[j, i] = 1, -1
            gens.append(g)
        A = np.vstack([np.kron(g, np.eye(n)) - np.kron(np.eye(n), g.T) for g in gens])
        print("      matrices that commute with the rotations of", n, "directions, one vector: dimension", n * n - np.linalg.matrix_rank(A), "; real of order three among them:", n == 2)


if __name__ == "__main__":
    assert E6BIG is not None and len(S6) == 6 and TOP == .5
    ARGS = sys.argv[1:]
    for name in ("spectra", "number", "four", "joints", "particles", "collide", "weights") if ARGS in ([], ["all"]) else ARGS:
        print(f"== {name}", flush=True)
        globals()[name]()
