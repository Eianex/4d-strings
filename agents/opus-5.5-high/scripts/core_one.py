# ruff: noqa: E501, E741, E731
r"""CORE-18: the ONE that gives 24, 8, 2  (report core-one.md, R11040 to R11059)

  growth   what "no turned sector below zero" means for the states: the surplus of one phase over the others among heavy states
  words    24 bosons, one operation with every turned sector at zero: orders allowed and the extra words that single out 2 x 3
  match    the same operation on both sides: same order, same still directions, no turned sector below zero -> D
  element  minus the turn of thirds on one E8, written as a shift: energies, forces left, comparison with exp(2 pi i Y)
  ten      step 2 on both sides in D = 10: light states
  four     step 3 on both sides in D = 4, torus of any size: light states, tachyons, anomalies
  point    the same string at the E6 point of the torus with the stored engine, and the variant with the right turn (1,1,2)/6
  charges  whole charges and families in these strings
Exact fractions in growth(energies), words, match; tolerance 1e-6 elsewhere.  No scan.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_one.py growth | words | match | element | ten | four | point | charges | all
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm, log, pi, sqrt

from core_three import boson, mean, solve

H = F(1, 2)
phi = lambda d: sum(gcd(k, d) == 1 for k in range(d))
small = lambda t: min(t % 1, -t % 1)


def psi(n):
    """ways to close the torus for a cyclic operation of order n: n times the product of (1 + 1/p)"""
    ps = [p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, p))]
    out = F(n)
    for p in ps:
        out *= 1 + F(1, p)
    return int(out)


# ---------------------------------------------------------------- 1. meaning
def growth():
    """Tr g over the oscillators of 24 bosons, p = 2 and 3, several numbers of still directions: exponent of the surplus against the exponent of the total."""
    top = 1600
    tau = cycle_series({1: 24}, top)
    for p, still in ((2, 0), (2, 8), (2, 16), (3, 0), (3, 6), (3, 12)):
        m = {1: still, p: 24 - still}
        E = sum(k * mean(d) for d, k in m.items())
        # each group of p - 1 directions with primitive turns of order p: product (1 - q^n)/(1 - q^(pn)) of modes
        k = (24 - still) // (p - 1)
        s = cycle_series({1: still - k, p: k}, top)
        rate = [log(abs(s[n])) / (4 * pi * sqrt(n)) if s[n] else 0. for n in (top // 4, top)]
        full = log(tau[top]) / (4 * pi * sqrt(top))
        want = max(F(1, p), F(0)) if E >= 0 else None
        pred = max(1 / p, sqrt(-E) if E < 0 else 0)
        print(f"   order {p}, still {still}: energy of the turned sector {E}; exponent of the surplus at level {top}: {rate[1]:.3f} (of 4 pi sqrt(level)); total {full:.3f}; expected at infinity {pred:.3f}" + ("  = the least possible, 1/p" if want else ""))


def cycle_series(m, top):
    """coefficients of the product over n and d of (1 - q^(d n))^(-m[d])"""
    s = [0] * (top + 1)
    # logarithmic derivative: k s_k = sum_j c_j s_{k-j}, c_j = sum_d m_d d sigma(j/d)
    sig = [0] * (top + 1)
    for d in range(1, top + 1):
        for x in range(d, top + 1, d):
            sig[x] += d
    c = [0] + [sum(k * d * sig[j // d] for d, k in m.items() if j % d == 0) for j in range(1, top + 1)]
    s[0] = 1
    for k in range(1, top + 1):
        t = sum(c[j] * s[k - j] for j in range(1, k + 1))
        assert t % k == 0
        s[k] = t // k
    return s


# ---------------------------------------------------------------- 2. which words single out 2 x 3
MARKS = {1: "E8", 2: "E7 x SU(2) or SO(16)", 3: "E6 x SU(3) or SU(9)", 4: "SO(10) x SU(4) or SU(8) x SU(2)", 5: "SU(5) x SU(5)", 6: "SU(6) x SU(3) x SU(2)"}


def words():
    good = {}
    for N in range(1, 200):
        if psi(N) > 24:
            continue
        m = solve(N)
        ok = bool(m) and m[1] > 0
        if ok:
            good[N] = {d: int(x) for d, x in m.items()}
            assert good[N][1] == F(24, psi(N))
        print(f"   order {N}: ways {psi(N)}, 24 / ways = {F(24, psi(N))}: " + (f"possible, directions by order of turn {good[N]}" if ok else "not possible with whole turns"))
    parts = {d: x * mean(d) for d, x in good[6].items()}
    print("   order 6, energy by group:", {f"{x} turned by order {d}": f"{x} x {mean(d)} = {parts[d]}" for d, x in good[6].items()}, "sum", sum(parts.values()))
    assert [abs(x) for x in parts.values()] == [F(1, 12)] * 4 and sum(parts.values()) == 0
    sq = lambda n: all(n % (p * p) for p in range(2, n + 1))
    print("   all:", sorted(good), "; each prime once:", [n for n in good if sq(n)], "; an even number still:", [n for n in good if good[n][1] % 2 == 0])
    print("   leave 2:", [n for n in good if good[n][1] == 2], "; fewest still:", min(good, key=lambda n: good[n][1]))
    print("   orders of an E8 element that leaves only non-abelian forces (marks of the diagram):", MARKS)


# ---------------------------------------------------------------- 3. the same operation on both sides
def lattice_turns(planes):
    """angles (0 < t <= 1/2) of all turns without still direction of a lattice of rank 2 * planes, as whole families of angles"""
    rank = 2 * planes
    D = [d for d in range(2, 91) if phi(d) <= rank]
    out = []

    def rec(i, left, cur):
        if left == 0:
            ang = sorted(F(k, d) for d in cur for k in range(d) if gcd(k, d) == 1)
            half = ang.count(H)
            if half % 2 == 0:                                              # orientation kept
                out.append(tuple([a for a in ang if a < H] + [H] * (half // 2)))
            return
        for j in range(i, len(D)):
            if phi(D[j]) <= left:
                rec(j, left - phi(D[j]), [*cur, D[j]])
    rec(0, rank, [])
    return sorted(set(out))


def nsvac(t):
    return -H + sum(small(x) for x in t) / 2


def match():
    pairs()
    print("--- which half of the condition does the work: D allowed when it is asked of")
    for name, r0, l0 in (("both sides", True, True), ("the right side only", True, False), ("the left side only", False, True), ("neither", False, False)):
        got = {}
        for still, t, _, o in right_sides(r0):
            for N in o:
                for s, e in left(N, still, floor=l0):
                    got.setdefault(still + 2, set()).add((N, "(" + ",".join(map(str, t)) + ")", tuple(s.items()), tuple(e.values())))
        print(f"   {name}:", {D: f"{len(x)} combinations, orders {sorted({y[0] for y in x})}" for D, x in sorted(got.items(), reverse=True)})
        if r0 and l0:
            assert set(got) == {10, 4} and all(len(x) == 1 for x in got.values())
    print("--- elementary 2-groups (sign and half turns): at most 8 still per element; needed and possible directions that move")
    for r in (2, 3):
        print(f"   {r} commuting operations of order 2: D = 6 needs 20, at most {F(4 * (2**r - 1), 2**(r - 1) - 1)}; D = 4 needs 22, at most {F(6 * (2**r - 1), 2**(r - 1) - 1)}")


def right_sides(floor=True):
    rights = []
    for m in range(4):
        for t in lattice_turns(m) if m else [()]:
            n = lcm(1, *(x.denominator for x in t))
            if floor and any(nsvac([k * x for x in t]) < 0 for k in range(1, n)):
                continue
            orders = set()                                                 # order on the spinors, for every choice of signs of the angles and of the extra sign (-1)^F
            for sg in itertools.product((1, -1), repeat=m):
                for extra in (0, 1):
                    orders.add(n if (n * (sum(a * b for a, b in zip(sg, t, strict=True)) + extra)) % 2 == 0 else 2 * n)
            rights.append((8 - 2 * m, t, n, sorted(orders)))
    return rights


def pairs():
    print("right side: superstring; turned planes 0 to 3; every power that turns something has its lowest energy (before projections) >= 0")
    rights = right_sides()
    for still, t, n, o in rights:
        print(f"   still {still}, D = {still + 2}: turn {tuple(map(str, t))}, order on vectors {n}, total order {o}, lowest energies", {k: str(nsvac([k * x for x in t])) for k in range(1, n // 2 + 1)})
    print("left side: 24 bosons, an operation of the same total order N, the same number of still directions, energies >= 0 and in steps of 1 / (order of the power)")
    for still, t, _, o in rights:
        for N in o:
            sols = left(N, still)
            print(f"   D = {still + 2}, right {tuple(map(str, t))}, N = {N}: " + ("; ".join(f"left {s}, energies {e}" for s, e in sols) or "no left side"))
    print("   both sides bosonic, no operation: 24 and 24, D = 26")


def left(N, still, C=24, floor=True):
    D = [d for d in range(2, N + 1) if N % d == 0]
    out = []
    if N == 1:
        return [({1: 24}, {})] if still == C else []

    def rec(i, left_, m):
        if i == len(D):
            if left_ or lcm(1, *(d for d, x in m.items() if x)) != N:
                return
            en = {}
            for k in range(1, N // 2 + 1):
                e = sum(x * mean(d // gcd(d, k)) for d, x in m.items() if x)
                if (floor and e < 0) or (e * (N // gcd(N, k))).denominator != 1:
                    return
                en[k] = str(e)
            out.append(({d: x for d, x in m.items() if x}, en))
            return
        for x in range(0, left_ + 1, phi(D[i])):
            rec(i + 1, left_ - x, {**m, D[i]: x})
    rec(0, C - still, {1: still})
    return out


# ---------------------------------------------------------------- 4. the element on one E8
def shifts():
    """X = minus the turn of thirds (energies 1/3, 1/3, 1/2) and Y = exp(2 pi i Y) (energies 5/12, 1/3, 1/4), as shifts of E8 found among the Kac labels of order six"""
    import numpy as np
    import turn_theorem_spectrum as T
    out = {}
    for y in T.kac(T.L8, 6):
        e = tuple(F(float(min((z * z).sum() for z in [T.L8.reduce(k * y)]) / 2)).limit_denominator(72) for k in (1, 2, 3))
        out.setdefault(e, []).append(T.L8.reduce(y))
    X, Y = out[F(1, 3), F(1, 3), H], out[F(5, 12), F(1, 3), F(1, 4)]
    assert len(X) == len(Y) == 1
    return np.array(X[0]), np.array(Y[0])


def factors_of(R):
    from origin22_half import factors
    return "+".join(sorted(f for f, _ in factors(R)))


def element():
    import numpy as np
    import turn_theorem_spectrum as T
    b = lambda ang: sum(boson(x) for x in ang) + F(len(ang), 24)
    th = [F(0)] * 2 + [F(1, 3)] * 3 + [F(2, 3)] * 3
    mi = [(x + H) % 1 for x in th]
    print("   turn of thirds on eight directions, minus sign: energy above the vacuum by power", [str(b([k * x % 1 for x in mi])) for k in (1, 2, 3)], "; without the sign", [str(b([k * x % 1 for x in th])) for k in (1, 2, 3)])
    assert [b([k * x % 1 for x in mi]) for k in (1, 2, 3)] == [F(1, 3), F(1, 3), H]
    for name, v in zip(("X = minus the turn of thirds", "Y = exp(2 pi i Y)"), shifts(), strict=True):
        R = T.L8.R
        for k in (3, 2, 1):
            z = R @ v * k
            r = R[np.abs(z - np.round(z)) < 1e-6]
            print(f"   {name}, power {k}: roots left {len(r)}, dimension {len(r) + 8}, forces {factors_of(np.c_[r, np.zeros((len(r), 16))])} (rank 8)")
    X, _ = shifts()
    # independent check of the dimension: characters of the turn on the 248, lift +1 on still roots
    dims = [248, 1, 5, -8, 5, 1]                                           # traces of the powers 0..5, from the angles: see report
    assert sum(dims) // 6 == 42 == int((np.abs(T.L8.R @ X - np.round(T.L8.R @ X)) < 1e-6).sum()) + 8


# ---------------------------------------------------------------- 5. light states of the string whose two sides carry the same steps
def left_vectors(v, k, norm):
    """pairs (P1, P2) in (E8 + k v1) x (E8 + k v2) of this norm; true shift, so that phases can be read"""
    import numpy as np
    import turn_theorem_spectrum as T
    A, B = T.L8.near(k * v[0], norm), T.L8.near(k * v[1], norm)
    na, nb = (A * A).sum(1), (B * B).sum(1)
    i, j = np.nonzero(np.abs(na[:, None] + nb - norm) < 1e-6)
    return np.c_[A[i], B[j]]


def right_states(k, tw):
    """r in (SO(8) vectors or spinors) + k tw with r^2 / 2 <= 1/2 - delta; bosons and fermions"""
    import numpy as np
    out = []
    for bos in (True, False):
        c = np.array([1., 0, 0, 0]) if bos else np.full(4, .5)
        L = np.array([x for x in itertools.product(range(-7, 8), repeat=4) if sum(x) % 2 == 0], float) + c + k * tw
        n = (L * L).sum(1)
        out += [(bos, r) for r in L[n <= 1 + 1e-6]]
    return out


def light(v, tw, planes):
    """Order six (or two): gauge shift v in both E8, right twist tw (first entry: the space plane), the torus planes turned alike on both sides by the thirds of tw.
    Sector k: P in Gamma16 + k v, r in weights + k tw.  E_L = P^2/2 + oscillators - 1 + d, E_R = r^2/2 - 1/2 + d, d = zero-point of the turned planes.  Generic size of the torus: no inner momentum."""
    import numpy as np
    N = 6 if planes else 2
    v = np.asarray(v)
    ang = np.array([1 / 3] * planes)
    V2 = (v * v).sum() - tw @ tw
    assert abs(N * V2 / 2 - round(N * V2 / 2)) < 1e-6, "level matching"
    tach, light_ = [], []
    for k in range(N):
        t = (k * ang) % 1
        d = float((t * (1 - t)).sum() / 2)
        fixed = 27 if planes and k % 3 else 1
        still = 2 if planes else 8
        for bos, r in right_states(k, tw):
            er = float(r @ r / 2 - .5 + d)
            if er > 1e-6:
                continue
            osc = [(0., 0., "", 1)]
            if k % 3 == 0 or not planes:
                osc.append((1., 0., "space", still))
                if planes:
                    osc += [(1., 1 / 3, "z", 3), (1., -1 / 3, "zbar", 3)]
            else:
                th = float(t[0])
                a, b = (th, 1 - th)                                        # modes of z and zbar
                osc += [(a, None, "z", 3), (b, None, "zbar", 3), (2 * a, None, "zz", 6), (2 * b, None, "zbarzbar", 6), (a + b, None, "zzbar", 9)]
            for e, ph, what, mult in osc:
                norm = 2 * (er + 1 - d - e)
                if norm < -1e-6:
                    continue
                P = left_vectors(v, k, max(norm, 0.))
                if k == 0 and abs(norm) < 1e-6:
                    P = np.zeros((1, 16))
                if not len(P):
                    continue
                if ph is None:                                             # sign fixed by sector 1: there g = exp(2 pi i (L0 - L0bar)), so level-matched states always survive
                    ph = {"z": 1, "zbar": -1, "zz": 2, "zbarzbar": -2, "zzbar": 0}[what] / 3
                    ph = ph * SIGN
                z = P @ v.ravel() - r @ tw - k * V2 / 2 + ph
                keep = np.abs(z - np.round(z)) < 1e-6
                for p in P[keep]:
                    (tach if er < -1e-6 else light_).append((k, bos, r, p, what, mult * fixed, er))
                if k in (1, N - 1) and planes:
                    assert keep.all(), "sector 1: a level-matched state was projected out"
    # Cartan bosons of Gamma16
    for bos, r in right_states(0, tw):
        z = r @ tw
        if abs(z - round(z)) < 1e-6 and abs(r @ r - 1) < 1e-6:
            light_.append((0, bos, r, np.zeros(16), "cartan", 16, 0.))
    return tach, light_


SIGN = 1


def summary(name, tach, L):
    import numpy as np
    print(f"   {name}: tachyons {len(tach)}")
    roots = np.array([p for k, b, r, p, w, m, _ in L if b and abs(r[0] - 1) < 1e-6 and p.any()])
    R = np.c_[roots, np.zeros((len(roots), 8))]
    grav = sum(m for k, b, r, p, w, m, _ in L if not p.any() and w == "space")
    print(f"     charged gauge bosons {len(roots)}, forces {factors_of(R)}; states with a left space oscillator {grav}, of them fermions (gravitini) {sum(m for k, b, r, p, w, m, _ in L if w == 'space' and not b)}")
    boss = sum(m for k, b, *_, m, _ in L if b)
    ferm = sum(m for k, b, *_, m, _ in L if not b)
    print(f"     light bosonic states {boss}, fermionic {ferm}, difference {boss - ferm}")
    return R


def ten():
    import numpy as np
    tw = np.array([1., 0, 0, 0])
    X, _ = shifts()
    tach, L = light(np.array([3 * X, 3 * X]), tw, 0)
    summary("minus sign on both E8 with the sign of the fermions", tach, L)
    by = Counter()
    for k, b, r, p, _w, m, _ in L:
        if not b and p.any():
            by[k, "spinor" if round(2 * r.sum()) % 4 == 0 else "conjugate spinor"] += m
    print("     charged fermions, states x 8 polarisations by sector and chirality:", dict(by))
    assert not tach and by[0, "spinor"] == 8 * 256 and sum(by.values()) == 16 * 256


def reps(ferm, R):
    """(sector, highest weight in Dynkin labels by factor) -> (left-handed copies, right-handed copies)"""
    import numpy as np
    S = simple_roots(R[:, :16])
    comps, left_ = [], list(range(len(S)))
    while left_:
        c = [left_.pop(0)]
        for i in c:
            for j in list(left_):
                if abs(S[i] @ S[j]) > .5:
                    c.append(j)
                    left_.remove(j)
        comps.append(chain(S, c))
    comps.sort(key=lambda c: (np.abs(S[c[0]][8:]).max() > .1, -len(c)))
    cnt = Counter()
    for k, r, p, m in ferm:
        lab = np.round(S @ p).astype(int)
        if (lab >= 0).all():
            q = p - S.T @ np.linalg.solve(S @ S.T, S @ p)
            cnt[k, tuple("".join(map(str, lab[c])) for c in comps), tuple(np.round(q, 6) + 0.)] += m if r[0] > 0 else -m
    return comps, S, cnt


def chain(S, c):
    ends = [i for i in c if sum(abs(S[i] @ S[j]) > .5 for j in c if j != i) <= 1]
    out = [ends[0]]
    while len(out) < len(c):
        out.append(next(j for j in c if j not in out and abs(S[j] @ S[out[-1]]) > .5))
    return out


def simple_roots(R):
    import numpy as np
    h = R @ np.random.default_rng(7).normal(size=R.shape[1])
    P = R[h > 0]
    K = {tuple(np.round(x, 5) + 0.) for x in P}
    return np.array([a for a in P if not any(tuple(np.round(a - b, 5) + 0.) in K for b in P)])


def anomalies(ferm):
    """largest failure of sum n (p.t)^3 = (T.t) t^2 / 4 x const, T = sum n p, over random t"""
    import numpy as np
    n = np.array([m if r[0] > 0 else -m for k, r, p, m in ferm], float)
    P = np.array([p for k, r, p, m in ferm])
    T, worst, ratio = n @ P, 0., []
    for t in np.random.default_rng(1).normal(size=(6, 16)):
        c, l = n @ (P @ t)**3, (T @ t) * (t @ t)
        ratio.append((c, l))
    if np.abs(T).max() < 1e-6:
        return T, max(abs(c) for c, _ in ratio)
    k = ratio[0][0] / ratio[0][1]
    worst = max(abs(c - k * l) for c, l in ratio)
    return T, (worst, k)


def four():
    import numpy as np
    X, Y = shifts()
    tw = np.array([1., 1 / 3, 1 / 3, -2 / 3])
    for name, v in (("X in both E8", np.array([X, X])), ("control, exp(2 pi i Y) in both E8", np.array([Y, Y]))):
        try:
            tach, L = light(v, tw, 3)
        except AssertionError as err:
            print(f"   {name}: {err}")
            continue
        R = summary(name + ", thirds on both sides, sign of the fermions", tach, L)
        if tach:
            print("     tachyons by sector and energy:", dict(Counter((k, round(e, 4)) for k, *_, e in tach)))
            continue
        ferm = [(k, r, p, m) for k, b, r, p, w, m, _ in L if not b and p.any()]
        comps, S, cnt = reps(ferm, R)
        print("     order of the factors:", ["A" + str(len(c)) for c in comps])
        for (k, lab, q), m in sorted(cnt.items(), key=str):
            if m:
                print(f"       sector {k}: {lab}, abelian charge^2 {np.dot(q, q):.3f}, net copies {m}")
        net = Counter()
        for (_, lab, _), m in cnt.items():
            net[lab] += m
        print("     net by representation:", {k: m for k, m in net.items() if m})
        print("     anomalies (sum of charges, failure and constant):", np.round(anomalies(ferm)[0], 4).tolist(), anomalies(ferm)[1])
        print("     scalars by sector:", dict(Counter({k: sum(m for a, b, r, p, w, m, _ in L if a == k and b and abs(r[0]) < .5) for k in range(6)})))


def point():
    import numpy as np
    import turn_theorem_spectrum as T
    X, _ = shifts()
    for name, s, x in (("thirds on both sides with the sign", [1, 1 / 3, 1 / 3, -2 / 3], lambda L: L.W[3] / 3), ("right (1,1,2)/6, supersymmetric", [0, 1 / 6, 1 / 6, -1 / 3], lambda L: L.rho / 6), ("right (1,1,2)/6 with the other sign", [1, 1 / 6, 1 / 6, -1 / 3], lambda L: L.rho / 6)):
        T.CASES[name] = ("E6", 6, s, x)
        w = T.LX["E6"].W[3] / 3
        S = T.String(name, np.array([X, X, w]))
        print(f"   {name}: level matching {S.level()}")
        if not S.level():
            continue
        sp = S.spectrum()
        if sp is None:
            print("     tachyons:", dict(Counter((a, round(float(e), 4)) for a in range(6) for *_, e in S.sector(a) if e < -1e-6)))
            continue
        from origin22_half import anomaly, factors, net
        R = np.unique(np.round(np.array(sp["vec"]), 6), axis=0)
        n = net(sp["fermions"])
        print(f"     no tachyon; forces {'+'.join(sorted(f for f, _ in factors(R)))}, rank 22; neutral states {sp['neutral']}; scalars by sector {sp['scalars']}; Weyl fermions {len(sp['fermions'])}; net copies of the charges {sorted(Counter(n.values()).items())}; anomaly {anomaly(sp['fermions'])[0]:.1e}")


# ---------------------------------------------------------------- 6. colour, weak force and whole charges
def charges():
    """Whole charges: W = Y + colour weight + weak weight must lie in the left lattice with W.V whole (core-families).  Y^2 = W^2 - 7/6, k_Y = 2 Y^2: W^2 = 2 gives 5/3, W^2 = 4 gives 17/3.
    All W with W^2 = 2 or 4, all places for colour and weak force up to the symmetries of the forces."""
    import numpy as np
    import turn_theorem_spectrum as T
    from origin22_half import components, net
    X, Yy = shifts()
    E6 = T.LX["E6"]
    z8, z6 = np.zeros((1, 8)), np.zeros((1, 8))
    n8, n6 = (T.L8.X**2).sum(1), (E6.X**2).sum(1)
    A, B = ({n: L[np.abs(m - n) < 1e-6] for n in (2, 4)} for L, m in ((T.L8.X, n8), (E6.X, n6)))
    A[0], B[0] = z8, z6
    parts = {n: [(a, b, c) for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4) if a + b + c == n] for n in (2, 4)}
    w = E6.W[3] / 3
    for name, s, x in (("thirds on both sides with the sign", [1, 1 / 3, 1 / 3, -2 / 3], lambda L: L.W[3] / 3), ("right (1,1,2)/6, supersymmetric", [0, 1 / 6, 1 / 6, -1 / 3], lambda L: L.rho / 6)):
        T.CASES[name] = ("E6", 6, s, x)
        V = np.array([X, X, w])
        sp = T.String(name, V).spectrum()
        R = np.unique(np.round(np.array(sp["vec"]), 6), axis=0)
        n = net(sp["fermions"])
        P, m = np.array(list(n.keys())), np.array(list(n.values()))
        if len(P) and np.abs(P).max() > 3:
            P = P / 1e4
        S = [np.array(c) for c in components(R)]
        place = lambda v: "".join("abc"[i] for i in range(3) if np.abs(v[8 * i:8 * i + 8]).max() > .1)
        S.sort(key=lambda c: (-len(c), place(c[0])))
        print(f"   {name}: factors", [f"A{len(c)}({place(c[0])})" for c in S])
        W = {}
        for q, ps in parts.items():
            L = []
            for a, b, c in ps:
                i, j, k = np.meshgrid(range(len(A[a])), range(len(A[b])), range(len(B[c])), indexing="ij")
                u = np.c_[A[a][i.ravel()], A[b][j.ravel()], B[c][k.ravel()]]
                z = u @ V.ravel()
                L.append(u[np.abs(z - np.round(z)) < 1e-6])
            W[q] = np.concatenate(L)
        print("     operators W with whole products:", {q: len(u) for q, u in W.items()})
        for ic, C in enumerate(S):
            if len(C) < 2 or (len(C) == 2 and any(len(D) == 2 for D in S[:ic])) or (len(C) == 5 and ic):
                continue
            ch = chain(C, list(range(len(C))))
            c1, c2 = C[ch[0]], C[ch[1]]
            orth = R[(np.abs(R @ c1) < 1e-6) & (np.abs(R @ c2) < 1e-6)]
            lam = (2 * c1 + c2) / 3
            for kw, D in enumerate(S):
                pool = [r for r in orth if np.abs(np.linalg.lstsq(D.T, r, rcond=None)[0] @ D - r).max() < 1e-6]
                if not pool:
                    continue
                t = pool[0]
                for q, U in W.items():
                    ok = (np.abs(U @ c1 - 1) < 1e-6) & (np.abs(U @ c2) < 1e-6) & (np.abs(U @ t - 1) < 1e-6)
                    res = Counter()
                    best = None
                    for u in U[ok]:
                        y = u - lam - t / 2
                        tab = Counter()
                        col, wk = np.round(P @ np.array([c1, c2]).T).astype(int), np.round(P @ t).astype(int)
                        hi = (col >= 0).all(1) & (wk >= 0)
                        for (g1, g2), g3, z, k in zip(col[hi], wk[hi], np.round(P[hi] @ y, 4), m[hi], strict=True):
                            tab[g1, g2, g3, z + 0.] += k
                        # a field and its antifield are the same thing counted twice
                        nett = Counter()
                        for (g1, g2, g3, z), k in tab.items():
                            nett[g1, g2, g3, z] += k
                            nett[g2, g1, g3, -z + 0.] -= k
                        nett = {a: k for a, k in nett.items() if k > 0}
                        half = lambda a, nett=nett: nett.get(a, 0) - nett.get((a[1], a[0], a[2], -a[3] + 0.), 0)
                        SM = [(0, 1, 1, .1667), (1, 0, 0, -.6667), (1, 0, 0, .3333), (0, 0, 1, -.5), (0, 0, 0, 1.)]     # with this W the quark doublet sits in the class called (0, 1)
                        got = [half(a) for a in SM]
                        anti = [half((a[1], a[0], a[2], -a[3])) for a in SM]
                        known = set(SM) | {(a[1], a[0], a[2], -a[3]) for a in SM} | {(0, 0, 0, 0.)}
                        extra = sum(k for a, k in nett.items() if a not in known)
                        full = got if sum(got) >= sum(anti) else anti
                        clean = extra == 0 and len(set(full)) == 1
                        res[tuple(map(int, full)) if clean else "unknown net fields"] += 1
                        if clean and full[0]:
                            best = u
                    if ok.any():
                        print(f"     colour in A{len(C)}({place(C[0])}), weak in A{len(D)}({place(D[0])}) no. {kw}, W^2 = {q}, k_Y = {F(2 * q) - F(7, 3)}: " + ", ".join(f"{a}: {b}" for a, b in res.most_common(6)))
                    if best is not None:
                        print("        example 6W =", np.round(6 * best, 3).tolist())


if __name__ == "__main__":
    fs = {f.__name__: f for f in (growth, words, match, element, ten, four, point, charges)}
    for f in fs.values() if sys.argv[1] == "all" else [fs[sys.argv[1]]]:
        print("==", f.__name__)
        f()
