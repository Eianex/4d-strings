# ruff: noqa: E501, E731, E741, N803, N806
r"""build-ninecoef: the rule behind the couplings of n untwisted fields and three fields of class t in M65 (report build-ninecoef.md)

With the three t at oo, 1, 0 the right movers of every untwisted field give the same form, conj(dw), dw = [z (1 - z)]^(-2/3) dz, which maps the sphere to a third of the hexagonal torus.
The left movers give prod dw_a times L, a rational function with simple poles at most at z_a = z_b.  The measure is symmetric, so only the symmetrised L counts; it has no poles, so it is a constant:
    nu = R (A / 2 pi)^n  <L>,   <L> = (1/n!) sum over orders of L at ANY points,   A = pi (Gamma(1/3)/Gamma(2/3))^3 ;  A/(2 pi sqrt 3) = Lambda.
rule  : the 648 couplings U U U t t t of the table of build_sixcoef without any integral
nine  : products U^6 t^3 by the rule; one of them also by the direct integral
flat  : all orders at once along one direction: 1, 1/6, 1/180, ... from hypergeometric functions
sizes : the values of the untwisted fields in the stored vacua in units of M_P
"""
import collections
import itertools
import json
import math
import pathlib
import sys
import time
from fractions import Fraction

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.append(str(HERE))
import build_sixcoef as S  # noqa: E402

C = collections.Counter
AREA = math.pi * (math.gamma(1 / 3) / math.gamma(2 / 3))**3
LAM = AREA / 2 / math.pi / 3**.5


def value(W, us, ts, tries=2):
    """(symmetrised L at two random sets of points, R * 3^(n/2)): the coupling is Lambda^n times the product"""
    n, rng = len(us), np.random.default_rng(7)
    o = (ts[0], ts[1], *us, ts[2])
    acc = W.pieces(o)
    if not acc:
        return [0.] * tries, 0.
    key = next(iter(acc))
    left = {(i, j): a for (i, j, _), a, _ in key}
    assert all({(i, j): a for (i, j, _), a, _ in k} == left for k in acc)                          # the left movers are common to all terms
    res = []
    for _ in range(tries):
        z = rng.normal(size=n) + 1j * rng.normal(size=n)
        z = z * .8 + .5
        p = [1., *z, 0.]
        # the exponents at 1 and 0 are -2/3 + integer: take out dw
        e = {k: round(a + (2 / 3 if k[0] == 0 or k[1] == n + 1 else 0)) if k != (0, n + 1) else 0 for k, a in left.items()}
        assert all(abs(a + (2 / 3 if k[0] == 0 or k[1] == n + 1 else 0) - e[k]) < 1e-6 for k, a in left.items() if k != (0, n + 1))
        assert all(x >= -1 for k, x in e.items() if k[0] > 0 and k[1] <= n) and all(x >= 0 for k, x in e.items() if (k[0] == 0) != (k[1] == n + 1))
        tot = 0
        for q in itertools.permutations(range(n)):
            pp = [p[0], *(p[1 + i] for i in q), p[-1]]
            t = 1
            for (i, j), x in e.items():
                if x:
                    t *= (pp[i] - pp[j])**x
            tot += t
        res.append(tot / math.factorial(n))
    # right movers: all terms together are a constant times prod conj(dw)
    R = []
    for _ in range(2):
        z = rng.normal(size=n) + 1j * rng.normal(size=n)
        p = [1., *z, 0.]
        t = 0
        for k, w in acc.items():
            x = complex(w)
            for (i, j, _), _a, b in k:
                if (i, j) != (0, n + 1):
                    c = -2 / 3 if i == 0 or j == n + 1 else 0
                    d = b - c
                    assert abs(d - round(d)) < 1e-6
                    x *= (p[i] - p[j])**round(d)
            t += x
        R.append(t)
    assert abs(R[0] - R[1]) < 1e-9 * max(1, abs(R[0])), R
    return res, R[0] * 3**(n / 2)


def rule():
    v, _, K, W = S.m65()
    d = json.loads((HERE.parent / "data" / "build_sixcoef.json").read_text())
    ex = {tuple(x[:6]): x[6] for x in d["six"]}
    M6 = [tuple(m) for m in K.M.Q.U.monomials(v, v.even, 6, 2e8)[6].tolist()]
    c, sg, spread = C(), {}, 0.
    for m in M6:
        us, ts = [i for i in m if K.kind(v, i) == "U"], [i for i in m if K.kind(v, i) == "t"]
        if len(us) != 3 or len(ts) != 3:
            continue
        L, R = value(W, us, ts)
        spread = max(spread, abs(L[0] - L[1]))
        k = (L[0] * R).real * 6
        assert abs(k - round(k)) < 1e-6 and abs((L[0] * R).imag) < 1e-6
        c[abs(round(k)), abs(ex.get(m, 0)), round(abs(R), 3)] += 1
        sg[m] = round(k)
    print("U U U t t t: (size by the rule, size in the table, R): number", dict(sorted(c.items())))
    print("   all equal in size", all(a == b for a, b, _ in c), "| symmetrised function at two sets of points, largest difference", f"{spread:.0e}")
    A_, B_ = {t: x > 0 for t, x in sg.items() if x}, {t: ex[t] > 0 for t in sg if sg[t]}
    print("   the same signs up to names", K.renaming({t: A_[t] for t in A_}, B_, v.n))


def flat(most="8"):
    """exact series along one direction of one plane: W_ttt = F(1/3,1/3;2/3;x), u ~ x^(1/3) F(2/3,2/3;4/3;x) / F(1/3,1/3;2/3;x)"""
    N = int(most)

    def hyp(a, b, c):
        t, o = Fraction(1), []
        for n in range(N + 1):
            o.append(t)
            t *= (a + n) * (b + n) / ((c + n) * (1 + n))
        return o
    mul = lambda p, q: [sum(p[i] * q[n - i] for i in range(n + 1)) for n in range(N + 1)]

    def inv(p):
        o = [1 / p[0]]
        for n in range(1, N + 1):
            o.append(-sum(p[i] * o[n - i] for i in range(1, n + 1)) / p[0])
        return o
    a, b = Fraction(1, 3), Fraction(2, 3)
    F0, F1 = hyp(a, a, b), hyp(b, b, Fraction(4, 3))
    r = mul(F1, inv(F0))
    s = mul(r, mul(r, r))                                                       # S = x s(x), S = (Lambda y / sqrt 3)^3
    # invert S = x s(x) and put it in F0
    co = [Fraction(0)] * (N + 1)
    powS = [None] * (N + 1)
    q = [Fraction(0), *s[:N]]
    powS[0] = [Fraction(1)] + [Fraction(0)] * N
    for k in range(1, N + 1):
        powS[k] = mul(powS[k - 1], q)
    rest = F0[:]
    for k in range(N + 1):
        co[k] = rest[k] / powS[k][k]
        rest = [u - co[k] * w for u, w in zip(rest, powS[k], strict=True)]
    print("W along one direction, in powers of S = (Lambda y / sqrt 3)^3:", [str(z) for z in co])
    print("   times (3k)!: ", [str(z * math.factorial(3 * k)) for k, z in enumerate(co)])
    print("   u = field / M_P, y = 2 u; S / u^3 =", round((2 * LAM / 3**.5)**3, 4), "| from the edge u = 1 at x = 1:", round((math.gamma(4 / 3) * math.gamma(1 / 3)**2 / math.gamma(2 / 3)**3)**3, 4))
    c = [float(z) * (2 * LAM / 3**.5)**(3 * k) for k, z in enumerate(co)]
    print("   in powers of u^3:", np.round(c, 4).tolist(), "| ratios to the one before", np.round([c[k + 1] / c[k] for k in range(N)], 3).tolist())
    for u in (.2, .3, .4, .5, .56, .7, .9):
        print("   u", u, "orders", [f"{c[k] * u**(3 * k):.1e}" for k in range(5)], "sum", round(sum(c[k] * u**(3 * k) for k in range(N + 1)), 4))
    for x in (14.5, 20.):
        g = math.sqrt(8 * math.pi / x)
        print("   1/alpha", x, ": M_P is", round(2 / (5.27 / 12.175 * g), 2), "units of build-m65two; half of the order before at u =", round((.5 / c[1])**(1 / 3), 3), "is", round((.5 / c[1])**(1 / 3) * 2 * 12.175 / 5.27 / g, 2))


def nine():
    """U^6 t^3: along three U of one plane whose charges add to zero (against 1/180), a sample of all, and one by the direct integral over six points"""
    v, _, K, W = S.m65()
    U = [i for i in v.even if K.kind(v, i) == "U"]
    T3 = [t for t in K.cubics(v, v.even) if all(K.kind(v, i) == "t" for i in t)]
    pl = {i: int(np.argmax(W.h[i])) for i in U}
    tri = [t for t in itertools.combinations(U, 3) if np.abs(v.X[list(t)].sum(0)).max() < 1e-6]
    print("untwisted neutral even fields", len(U), "by plane", dict(C(pl.values())), "| triples with no charge", len(tri), dict(C(len({pl[i] for i in t}) for t in tri)), "different planes | products t t t", len(T3))
    c = C()
    for u in tri:
        for t in T3:
            L, R = value(W, list(u), list(t))
            c["six", len({pl[i] for i in u}), round((L[0] * R).real * 6)] += 1
    print("   closed triple times t t t, six fields (planes, size x 6):", dict(sorted(c.items())))
    c, t1 = C(), time.time()
    for u in tri:
        for t in T3[::5]:
            if time.time() - t1 < 45:
                L, R = value(W, [*u, *u], list(t), 1)
                L6, R6 = value(W, list(u), list(t), 1)
                s3 = sum(W.pieces(t).values()).real                                  # the sign of t t t alone
                c[len({pl[i] for i in u}), round((L6[0] * R6).real * 6 * s3), round(float((L[0] * R).real * 720 / 8 * s3), 4)] += 1
    print("   the same triple twice, relative to t t t: (planes, six fields x 6, nine fields x 6!, with 1/2! for each repeated field):", dict(sorted(c.items())))


def sample(most="60"):
    v, _, K, W = S.m65()
    pl = {i: int(np.argmax(W.h[i])) for i in v.even}
    M6 = [tuple(m) for m in K.M.Q.U.monomials(v, v.even, 6, 2e8)[6].tolist()]
    base = [m for m in M6 if sum(K.kind(v, i) == "U" for i in m) == 3 and sum(K.kind(v, i) == "t" for i in m) == 3]
    U = [i for i in v.even if K.kind(v, i) == "U"]
    uuu = [t for t in itertools.combinations(U, 3) if np.abs(v.X[list(t)].sum(0)).max() < 1e-6 and v.m.right(t) | (np.ptp(np.argmax(W.h[list(t)], 1)) == 0)]
    rng, seen, c, t1 = np.random.default_rng(1), set(), C(), time.time()
    worst, out, no = 0, 0, set()
    while len(seen) < int(most) and time.time() - t1 < 80:
        m = tuple(sorted((*base[rng.integers(len(base))], *uuu[rng.integers(len(uuu))])))
        if m in seen or len(set(m)) < 9:
            continue
        if not v.m.right(m):                                                    # the planes: 0, 0, 0 or 1, 1, 1 modulo three
            out += m not in no
            no.add(m)
            continue
        seen.add(m)
        us = [i for i in m if K.kind(v, i) == "U"]
        L, R = value(W, us, [i for i in m if K.kind(v, i) == "t"])
        worst = max(worst, abs(L[0] - L[1]))
        k = (L[0] * R).real * 720
        c[tuple(sorted(C(pl[i] for i in us).values())), round(abs(k), 3)] += 1
    print("nine different fields, U^6 t^3:", len(seen), "products allowed by the planes (", out, "not) | symmetrised function at two sets of points, largest difference", f"{worst:.0e}")
    print("   (fields per plane, |coupling| x 6! / Lambda^6): number", dict(sorted(c.items())))
    z = C()
    for (_, k), n in c.items():
        z[k] += n
    print("   in all", dict(sorted(z.items())), "| Lambda^6 / 720 =", round(LAM**6 / 720, 4))


def sizes():
    """norm of the untwisted values as a 3 x 22 matrix, in units of M_P; the domain ends at 1"""
    v, E, K, W = S.m65()
    P = json.loads(K.M.STORE.read_text())
    U = [i for i in E if K.kind(v, i) == "U"]
    A = []
    for k, q in P.items():
        if k.startswith("18 ") and len(k.split()) == 3:
            z = dict(zip(E, np.array(q["re"]) + 1j * np.array(q["im"]), strict=True))
            G = np.zeros((3, 3), complex)
            for a in U:
                for b in U:
                    if np.abs(v.X[a] - v.X[b]).max() < 1e-6:
                        G[int(np.argmax(W.h[a])), int(np.argmax(W.h[b]))] += z[a] * np.conj(z[b])
            A.append((np.sqrt(np.linalg.eigvalsh(G)[-1]), max(abs(z[a]) for a in U), np.sqrt(sum(abs(x)**2 for x in z.values())), k))
    n = np.array([x[:3] for x in A])
    print("stored vacua of set 18:", len(A), "| untwisted fields on", len(U))
    for x in (14.5, 20.):
        f = 5.27 / 12.175 * math.sqrt(8 * math.pi / x) / 2
        for s in (1., 1.5):
            print("   1/alpha", x, "values times", s, "| largest untwisted norm over M_P: least median most", np.round(np.quantile(n[:, 0] * f * s, [0, .5, 1]), 2).tolist(), "| over .56:", int((n[:, 0] * f * s > .56).sum()), "over 1:", int((n[:, 0] * f * s > 1).sum()), "| all fields together, median", round(float(np.median(n[:, 2]) * f * s), 2))


def direct(samples="8000000", which="3"):
    """nine different fields: the integral over six points against the rule"""
    v, _, K, W = S.m65()
    M6 = [tuple(m) for m in K.M.Q.U.monomials(v, v.even, 6, 2e8)[6].tolist()]
    base = [m for m in M6 if sum(K.kind(v, i) == "U" for i in m) == 3 and sum(K.kind(v, i) == "t" for i in m) == 3]
    U = [i for i in v.even if K.kind(v, i) == "U"]
    uuu = [t for t in itertools.combinations(U, 3) if np.abs(v.X[list(t)].sum(0)).max() < 1e-6 and v.m.right(t) | (np.ptp(np.argmax(W.h[list(t)], 1)) == 0)]
    rng, rng2, done = np.random.default_rng(1), np.random.default_rng(2), 0
    s = S.H.Sampler(1, (0, 1), False, rng)
    (z,), d = s.draw(int(samples))
    w = np.abs(z * (1 - z))**(-4 / 3) / d
    print("points spread evenly over the third of the torus; its area", round(float(w.mean()), 3), "+-", round(float(w.std() / len(w)**.5), 3), "against", round(AREA, 3))
    pool = z[rng.random(len(w)) < w / w.max()]
    for _ in range(400):
        m = tuple(sorted((*base[rng.integers(len(base))], *uuu[rng.integers(len(uuu))])))
        if len(set(m)) < 9:
            continue
        us, ts = [i for i in m if K.kind(v, i) == "U"], [i for i in m if K.kind(v, i) == "t"]
        L, R = value(W, us, ts, 1)
        k = (L[0] * R).real * 720
        if abs(k) < 5:
            continue
        acc = W.pieces((ts[0], ts[1], *us, ts[2]))
        left = {(i, j): x for (i, j, _), x, _ in next(iter(acc))}
        f = []
        for _ in range(40):                                                     # the same points dealt again to the six places
            z = rng2.permutation(pool)[:6 * (len(pool) // 6)].reshape(6, -1)
            p = [np.ones(z.shape[1]), *z, np.zeros(z.shape[1])]
            g = np.full(z.shape[1], R, complex)
            for (i, j), x in left.items():
                if (i, j) != (0, 7):
                    g *= (p[i] - p[j])**round(x + (2 / 3 if i == 0 or j == 7 else 0))
            f.append(g.mean() * LAM**6)
        f = np.array(f)
        print("   fields", m, "size x 6!", round(float(k), 3), "| rule", round(float(k) * LAM**6 / 720, 3), "| average over the six points, orders not exchanged", f"{f.real.mean():+.3f} {f.imag.mean():+.3f}i +- {f.real.std() / 39**.5:.3f}", flush=True)
        done += 1
        if done == int(which):
            break


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print("   seconds", round(time.time() - t0))
