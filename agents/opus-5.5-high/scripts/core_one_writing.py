# ruff: noqa: E501, E741, E731
r"""CORE-18, second part: is "only the unturned sector is below zero, total 1" a statement about the string or about the writing?  (report core-one.md, section 9, R11053 to R11056)

  three    the three writings of the same string (core-check, R11003): lowest right energies by power, before and after the choice of spinor class; the count of ways
  other    the string "sign and thirds" (R11049): other right turns of the E6 lattice, same left element in both E8, that give the same light states
  forces   the version without directions: number of forces V of a complete left side, V' of its quotient, F of the part left by g:  V + V' = 24 + (1 + p) F
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_one_writing.py three | other | forces | all
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as F

import numpy as np
import turn_theorem_spectrum as T
from core_one import nsvac, shifts
from core_three import SPIN, H, plane, ways

E6, L8 = T.LX["E6"], T.L8
fr = lambda x, d=72: F(float(x)).limit_denominator(d)
norm2 = lambda x: float(x @ x)


def elliptic():
    """right turns of the E6 lattice without still direction, one per class of the Weyl group: angles, order, shift x with the same action (x^2 = sum of t(1 - t))"""
    out = {}
    for t, N in (((1, 1, 1), 3), ((1, 1, 2), 6), ((1, 2, 3), 6), ((1, 2, 4), 9), ((1, 4, 5), 12)):
        want = sum(F(a, N) * (1 - F(a, N)) for a in t)
        # number of fixed currents of every power, from the angles (roots) : identify the shift by its traces on the 78
        good = []
        for y in T.kac(E6, N):
            y = E6.reduce(y)
            if fr(norm2(y)) == want:
                good.append(y)
        # the class acts without still direction: trace on the Cartan part 6 -> 2 sum cos, no root is kept by g itself, so trace(g on 78) = 2 sum cos
        tr = 2 * sum(np.cos(2 * np.pi * a / N) for a in t)
        good = [y for y in good if abs(6 + np.cos(2 * np.pi * E6.R @ y).sum() - tr) < 1e-6]
        assert good, t
        out[t, N] = good
    return out


def three():
    for t, N in (((1, 1, 2), 6), ((1, 2, 3), 6), ((1, 4, 5), 12), ((1, 1, 1), 3)):
        x = elliptic()[t, N][0]
        a = [F(k, N) for k in t]
        sg = next(s for s in itertools.product((1, -1), repeat=3) if sum(p * q for p, q in zip(s, t, strict=True)) == 0) if t != (1, 1, 1) else (1, 1, 1)
        s = np.array([0 if t != (1, 1, 1) else 1, *(float(p * q) for p, q in zip(sg, a, strict=True))])                    # supersymmetric sign choice
        raw, cls = {}, {}
        for k in range(1, N // 2 + 1):
            raw[k] = str(nsvac([k * y for y in a]))
            best = 9.
            q = T.reduce4(k * s)
            R = np.array(list(itertools.product(range(-3, 4), repeat=4)), float)
            R = R[R.sum(1) % 2 == 1] + q                                    # vector class: the one present in the string
            r2 = (R * R).sum(1).min()
            for w in E6.classes:
                best = min(best, (min((z @ z for z in E6.near(w + k * x, 2.)), default=9.) + r2) / 2 - .5)
            cls[k] = str(fr(best))
        kept, E = 0, F(0)
        for (c, d), (u, v) in itertools.product(ways(N), SPIN):
            tt = (0, *t)
            if any((F(c * k, N) + u).denominator == 1 and (F(d * k, N) + v).denominator == 1 for k in tt):
                continue
            kept += 1
            E -= sum(plane(F(c * k, N), u) for k in tt)
        print(f"   (0,{t[0]},{t[1]},{t[2]})/{N}: free fields, by power {raw}; in the class of states the string has {cls}; negative total {E}, ways {kept}, still 24 x {E}/{kept} = {24 * E / kept}")
        assert 24 * E / kept == 2


def signature(S):
    sp = S.spectrum()
    if sp is None:
        return None
    from origin22_half import factors, net
    R = np.unique(np.round(np.array(sp["vec"]), 6), axis=0)
    return ("+".join(sorted(f for f, _ in factors(R))), len(sp["fermions"]), sum(sp["scalars"].values()), tuple(sorted(Counter(net(sp["fermions"]).values()).items())), tuple(sorted(sp["neutral"].items())))


def other():
    X, _ = shifts()
    T.CASES["ref"] = ("E6", 6, [1, 1 / 3, 1 / 3, -2 / 3], lambda L: L.W[3] / 3)
    ref = signature(T.String("ref", np.array([X, X, E6.W[3] / 3])))
    print("   sign and thirds:", ref)
    left, seen = {}, Counter()
    for (t, N), xs in elliptic().items():
        M = N if N % 2 == 0 else 2 * N
        if M % 6:
            continue
        left.setdefault(M, T.kac(E6, M))
        for y, extra, sg in itertools.product(xs, (0, 1), (1, -1)):
            name = f"{t}/{N},{extra},{sg}"
            T.CASES[name] = ("E6", M, [extra, t[0] / N, t[1] / N, sg * t[2] / N], lambda L, y=y: y)
            for z in left[M]:
                S = T.String(name, np.array([X, X, z]))
                if not S.level():
                    continue
                g = signature(S)
                seen[f"{t}/{N}", "tachyon" if g is None else "same light states" if g == ref else "another string"] += 1
                if g == ref and not (t == (1, 1, 1)):
                    print(f"     same light states with the right turn {t}/{N}, extra sign {extra}, sign of the last angle {sg}, left E6 part of length^2 {fr(norm2(E6.reduce(z)))}; free right energies by power", {k: str(nsvac([F(k * a, N) for a in t])) for k in range(1, N // 2 + 1)})
    for k, n in sorted(seen.items()):
        print("    ", *k, n)


def forces():
    """complete left side E8 + E8 + E8, inner element g = shift v (one block may carry nothing).  All counts by listing vectors."""
    X, Y = shifts()
    Z = np.zeros(8)
    th = next(L8.reduce(y) for y in T.kac(L8, 3) if fr(norm2(L8.reduce(y))) == F(2, 3))                                 # turn of thirds (0,1,1,1)/3
    c = {2: {1: 3, 2: -1}, 3: {1: 4, 3: -1}, 6: {1: 12, 2: -4, 3: -3, 6: 1}}
    cases = [("step 2: sign on two blocks", 2, (Z, 3 * X, 3 * X)), ("thirds in the three blocks", 3, (th, th, th)), ("step 3: thirds in three, sign on two", 6, (th, X, X)),
             ("exp(6 pi i Y) in two blocks", 2, (Z, 3 * Y, 3 * Y)), ("exp(2 pi i Y) in two blocks", 6, (Z, Y, Y))]
    for name, N, v in cases:
        v = np.array(v)
        V2 = float((v * v).sum())
        assert abs(N * V2 / 2 - round(N * V2 / 2)) < 1e-6
        fix = lambda m, v=v: 24 + sum(int((np.abs(L8.R @ b * m - np.round(L8.R @ b * m)) < 1e-6).sum()) for b in v)
        total, low, energy = 24, Counter(), {}
        for k in range(N):
            B = [L8.near(k * b, 2.) for b in v]
            n = [(b * b).sum(1) for b in B]
            f = [b @ w for b, w in zip(B, v, strict=True)]
            s = n[0][:, None, None] + n[1][None, :, None] + n[2][None, None, :]
            ph = f[0][:, None, None] + f[1][None, :, None] + f[2][None, None, :] - k * V2 / 2
            total += int(((np.abs(s - 2) < 1e-6) & (np.abs(ph - np.round(ph)) < 1e-6)).sum())
            energy[k] = str(fr(s.min() / 2 - 1))
            if k:
                for e, m in Counter(np.round(s[s < 2 - 1e-6] / 2 - 1, 6)).items():
                    low[k, str(fr(e))] += m
        rhs = 24 + sum(x * fix(m) for m, x in c[N].items())
        print(f"   {name}: lowest left energy by power {energy}; forces V = {fix(N)}, V' = {total}, left by powers {({m: fix(m) for m in c[N]})}; 24 + " + " + ".join(f"({x}) x {fix(m)}" for m, x in c[N].items()) + f" = {rhs}; difference {rhs - total}; states of turned sectors below zero {dict(low)}")
        assert (rhs == total) == (not low)


if __name__ == "__main__":
    fs = {f.__name__: f for f in (three, other, forces)}
    for f in fs.values() if sys.argv[1] == "all" else [fs[sys.argv[1]]]:
        print("==", f.__name__)
        f()
