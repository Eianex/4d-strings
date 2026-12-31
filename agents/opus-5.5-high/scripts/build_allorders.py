# ruff: noqa: E501, E731, E741, N803, N806
r"""build-allorders: W of M65 to every order in the unturned fields U (report build-allorders.md)

A coupling t t t U^n is Lambda^n x (left integer / n!) x r(N1) r(N2) r(N3), N_i fields of plane i.  Both numbers are the same kind of object: couplings of an SU(3) at level one.
pieces : the SU(3) couplings order by order; r(N); the closed forms (hypergeometric, sigma functions)
table  : every product t t t U^6 of the even neutral fields of set 18 (parts, about one minute each);  store : data/build_allorders.json
gauge  : gauge identities of t t t U^6
Only `Couplings` is needed to use the result: numpy and the two data files.
"""
import collections
import itertools
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "data"
C = collections.Counter
LAM = math.gamma(1 / 3)**3 / (2 * 3**.5 * math.gamma(2 / 3)**3)
# r(N) with the N fields of one plane: three t of different corners (N = 0, 3, 6...) or of one corner (N = 1, 4, 7...)


class Couplings:
    """W / g of set 18 for values z = {field: complex} in the unit of build_m65two (5.27e17 GeV g); x = 1/alpha.
    three- and six-field products from build_sixcoef.json, t t t U^6 from build_allorders.json.  Next order: t t t U^9 and t^6 U1 U2 U3."""

    def __init__(s, x):
        a, b = (json.loads((DATA / f"build_{n}.json").read_text()) for n in ("sixcoef", "allorders"))
        s.y = .433 * math.sqrt(8 * math.pi / x)                                 # value in string units g sqrt(alpha') v
        s.info, s.T = b, []
        for rows, k in ((a["three"], 1.), (a["six"], (s.y * LAM)**3 / 6), (b["nine"], (s.y * LAM)**6 / 720)):
            f = np.array([r[:-1] for r in rows])
            m = np.array([math.prod(math.factorial(c) for c in C(r[:-1]).values()) for r in rows])
            s.T.append((f, k * np.array([r[-1] for r in rows]) / m))

    def W(s, z, order=9):
        v = np.zeros(486, complex)
        v[list(z)] = list(z.values())
        return sum((c * v[f].prod(1)).sum() for f, c in s.T if f.shape[1] <= order)

    def dW(s, z, order=9):
        v, o = np.zeros(486, complex), np.zeros(486, complex)
        v[list(z)] = list(z.values())
        for f, c in s.T:
            if f.shape[1] <= order:
                for j in range(f.shape[1]):
                    np.add.at(o, f[:, j], c * v[np.delete(f, j, 1)].prod(1))
        return o

    def u(s, z):
        """3 x (charges) matrix of the unturned values in units of M_P; its largest singular value must stay below one"""
        o = np.zeros((3, 1 + max(r[2] for r in s.info["unturned"])), complex)
        for i, p, l in s.info["unturned"]:
            o[p, l] = z.get(i, 0) * s.y / 2
        return o

    def K(s, z):
        """Kahler potential of the unturned values / M_P^2, exact on flat directions"""
        u = s.u(z)
        return -math.log(np.linalg.det(np.eye(3) - u @ u.conj().T).real)


# ---- one SU(3) at level one: momenta k_a = corner a / sqrt 3 (square 2/9), unturned roots -3 k_a, states k_a or -2 k_a
KA = np.array([[2**.5 * math.cos(x), 2**.5 * math.sin(x)] for x in 2 * np.pi * np.arange(3) / 3]) / 3


def words(c):
    if not sum(c):
        yield ()
    for a in range(len(c)):
        if c[a]:
            for r in words([x - (i == a) for i, x in enumerate(c)]):
                yield (a, *r)


def su3(st, m, seed=3):
    """coefficient of u1^m1 u2^m2 u3^m3 / Lambda^n between the states st = ((corner, 1 or -2), ...)"""
    n = sum(m)
    if not n:
        return 1.
    P, R = np.array([s * KA[a] for a, s in st]), -3 * KA
    rng = np.random.default_rng(seed)
    z, w = rng.normal(size=n) + 1j * rng.normal(size=n), np.array(list(words(m)))
    e1, e0, G = (np.round(q).astype(int) for q in (R @ P[1] + 2 / 3, R @ P[2] + 2 / 3, R @ R.T))
    t = np.ones(len(w), complex)
    for i in range(n):
        t *= (1 - z[i])**e1[w[:, i]] * z[i]**e0[w[:, i]]
        for j in range(i + 1, n):
            t *= (z[i] - z[j])**G[w[:, i], w[:, j]].astype(float) * np.where(w[:, i] > w[:, j], -1, 1)
    return t.sum().real / math.factorial(n)


def ground(N, same):
    """r(N) = N! times the coefficient at equal values"""
    k, q = divmod(N, 3)
    return round(su3([(0, 1)] * 3 if same else [(0, 1), (1, 1), (2, 1)], (k + q, k, k)) * math.factorial(N)) if q == int(same) else 0


def pieces():
    r0, r1 = [ground(3 * k, False) for k in range(4)], [ground(3 * k + 1, True) for k in range(4)]
    print("r(N), three corners: N = 0, 3, 6, 9:", r0, "| one corner: N = 1, 4, 7, 10:", r1)
    print("one block and one plane, coefficient of S^k = r(3k)^2 / (3k)!:", [f"{r0[k]**2}/{math.factorial(3 * k)}" for k in range(4)], "| the hypergeometric function of build-ninecoef: 1, 1/6, 1/180, 1/5670")
    # sigma functions with g2 = 0, g3 = -1/27:  phi1 = y prod over the zeros, by power series of the logarithm
    N = 16
    g3 = -1 / 27
    # wp = 1/y^2 + sum c_k y^(2k-2), c2 = 0, c3 = g3/28
    c = [0.] * 14
    c[3] = g3 / 28
    for k in range(4, 14):
        c[k] = 3 / ((2 * k + 1) * (k - 3)) * sum(c[m] * c[k - m] for m in range(2, k - 1))

    def taylor(p, dp, n):                                                      # wp around a point: wp'' = 6 wp^2
        a = [p, dp]
        for k in range(n):
            a.append(6 * sum(a[i] * a[k - i] for i in range(k + 1)) / ((k + 1) * (k + 2)))
        return a

    def expo(L):                                                               # exp of a series without constant
        e = [1. + 0j]
        for n in range(1, len(L)):
            e.append(sum(k * L[k] * e[n - k] for k in range(1, n + 1)) / n)
        return e
    lnsig = [0j] * (N + 1)                                                     # ln(sigma(y)/y): second derivative -(wp - 1/y^2)
    for k in range(3, 9):
        if 2 * k <= N:
            lnsig[2 * k] -= c[k] / ((2 * k - 1) * 2 * k)

    def around(p, dp):
        a, L = taylor(p, dp, N), [0j] * (N + 1)
        for k in range(N - 1):
            L[k + 2] = -a[k] / ((k + 1) * (k + 2))
        return L
    d = (-g3 + 0j)**.5                                                         # the points where wp = 0
    f1 = expo([a + b + e for a, b, e in zip(lnsig, around(0, d), around(0, -d), strict=True)])
    p0, w = (1 / 54)**(1 / 3), np.exp(2j * np.pi / 3)
    f0 = expo([sum(q) for q in zip(*(around(p0 * w**k, 1 / 3) for k in range(3)), strict=True)])
    print("the same r(N) from sigma functions of the hexagonal torus with g3 = -1/27: ", [round(float((f0[3 * k] * math.factorial(3 * k)).real), 6) for k in range(6)], [round(float((f1[3 * k] * math.factorial(3 * k + 1)).real), 6) for k in range(5)])
    print("   terms that must vanish, largest", f"{max(abs(f[n]) for f in (f0, f1) for n in range(N) if n % 3):.0e}")
    # excited states
    nm = lambda st: " ".join(f"{'k' if s == 1 else '-2k'}{a + 1}" for a, s in st)
    for st in (((0, 1), (1, 1), (2, 1)), ((0, 1), (0, 1), (0, 1)), ((0, 1), (0, 1), (0, -2)), ((0, 1), (1, 1), (2, -2)), ((0, 1), (1, -2), (2, -2)), ((0, -2), (1, -2), (2, -2))):
        n, o = np.array([sum(s for a, s in st if a == b) for b in range(3)]), []
        for m in itertools.product(range(4), repeat=3):
            if sum(m) <= 9 and np.ptp(n - 3 * np.array(m)) == 0:
                x = su3(st, m)
                assert abs(x - su3(st, m, 8)) < 1e-6
                o.append(f"u^{m}: {'0' if abs(x) < 1e-9 else f'1/{round(1 / x, 2)}'}")
        print("  ", nm(st), "|", "; ".join(o))


# ---- the products of M65
def setup():
    sys.path.append(str(HERE))
    import build_ninecoef as N
    v, E, K, W = N.S.m65()
    U, T = ([i for i in v.even if K.kind(v, i) == k] for k in "Ut")
    return N, v, E, K, W, U, T


def products(v, K, U, n):
    """t t t U^n allowed by charges and planes, U repeated or not"""
    T = [i for i in v.even if K.kind(v, i) == "t"]
    by = collections.defaultdict(list)
    for t in itertools.combinations_with_replacement(T, 3):
        by[tuple(np.round(v.X[list(t)].sum(0) * 720).astype(int))].append(t)
    I = np.array(list(itertools.combinations_with_replacement(U, n)))
    Q = np.round(-v.X[I].sum(1) * 720).astype(int)
    return [(*t, *map(int, u)) for u, q in zip(I, map(tuple, Q.tolist()), strict=True) for t in by.get(q, ()) if v.m.right([*t, *u.tolist()])]


def table(part="0", of="6", out="."):
    N, v, _, K, W, U, _ = setup()
    L = products(v, K, U, 6)
    pl, rows, bad = {i: int(np.argmax(W.h[i])) for i in U}, [], 0
    for m in L[int(part)::int(of)]:
        n = np.bincount([pl[i] for i in m[3:]], minlength=3)
        if n.max() == 4:                                                       # r(4) = 0
            k = 0
            if len(rows) % 40 == 0:
                l, R = N.value(W, m[3:], m[:3], 1)
                bad += abs(l[0] * R) > 1e-7
        else:
            l, R = N.value(W, m[3:], m[:3], 1)
            k = (l[0] * R).real * 720
            assert abs(k - round(k)) < 1e-6
            bad += R != 0 and abs(abs(R) - abs(math.prod(ground(int(x), False) for x in n))) > 1e-6
        rows.append([*m, round(k)])
    (pathlib.Path(out) / f"nine_{part}.json").write_text(json.dumps(rows))
    print("part", part, "of", of, ":", len(rows), "of", len(L), "products; right number different from r(N1) r(N2) r(N3):", bad, "| sizes", dict(sorted(C(abs(r[-1]) for r in rows).items())))


def store(of="3", out="."):
    """join the parts, bring the signs to the names of build_sixcoef.json, gauge identities, compare with the sample of build-ninecoef"""
    N, v, _, K, W, U, _ = setup()
    S = N.S
    amp = {}
    for p in range(int(of)):
        for r in json.loads((pathlib.Path(out) / f"nine_{p}.json").read_text()):
            amp[tuple(sorted(r[:-1]))] = r[-1]
    L6 = {tuple(sorted(m)): round((lambda q: q[0][0] * q[1])(N.value(W, m[3:], m[:3], 1)).real * 6) for m in products(v, K, U, 3)}
    # the forces: how they act on the fields, and the names of the other table (from build_sixcoef.write)
    g, act = v.g, {}
    for i, r in enumerate(v.f.roots):
        act[i] = {a: (q[0], W.eps(W.cr[i], W.cb[a]), q[1]) for a in range(v.n) if (q := g.up(a, r))}
    ev = set(v.even)
    # value() leaves out the sign of the three t alone being absorbed or not: test the identities as they stand
    for nm, w in (("t t t U^3", L6), ("t t t U^6", amp)):
        w = {t: z for t, z in w.items() if z}
        tot = S.variation(w, act, ev)
        key = next(t for t, z in w.items() if len(set(t)) == len(t))
        print(nm, "products", len(w), "| gauge identities", len(tot), "failures", sum(x != 0 for x in tot.values()), "| control, one sign changed:", sum(x != 0 for x in S.variation({**w, key: -w[key]}, act, ev).values()), "failures")
    ex = json.loads((DATA / "build_sixcoef.json").read_text())
    d6 = {tuple(sorted(r[:-1])): r[-1] for r in ex["six"]}
    d3 = {tuple(sorted(r[:-1])): r[-1] for r in ex["three"]}
    print("sizes of t t t U^3 equal to the table:", all(abs(z) == abs(d6.get(t, 0)) for t, z in L6.items()), len(L6))
    # one sign per field and one per order: s(t) d6 = eps6 L6, s d3 = eps3 (sign of the three waves)
    rows = []
    def row(m, a, b, o):
        x = 1 << (v.n + o)
        for i in m:
            x ^= 1 << i
        rows.append((x, a * b < 0))
    for m, z in L6.items():
        if z:
            row(m, z, d6[m], 0)
    for m, z in d3.items():
        if set(m) <= ev and all(K.kind(v, i) in "Ut" for i in m):
            row(m, round(W.pieces(m)[(((0, 1, "-"), *S.W_key(W, m)),)].real), z, 1)
    piv = {}
    for x, y in rows:
        while x:
            h = x.bit_length()
            if h not in piv:
                piv[h] = x, y
                break
            x, y = x ^ piv[h][0], y ^ piv[h][1]
        else:
            assert not y, "signs do not match"
    sol = 0
    for h in sorted(piv):
        x, y = piv[h]
        if (bin(x & sol & ~(1 << (h - 1))).count("1") + y) % 2:
            sol |= 1 << (h - 1)
    s6, s3 = (sol >> (v.n + o) & 1 for o in (0, 1))
    print("names matched on", len(rows), "products of three and six fields, unknowns", len(piv), "| overall signs of the two orders", s3, s6)
    # W3 -> e3 W3, W6 -> e6 W6 in the other names; W9 follows with e9 = e3 (the sign of the common factor of n unturned fields is a power of one number)
    out9 = [[*m, z * (-1)**(sum(sol >> i & 1 for i in m) + s3)] for m, z in sorted(amp.items()) if z]
    ell, un = {}, []
    for i in U:
        k = tuple(np.round(v.X[i], 4) + 0.)
        un.append([i, int(np.argmax(W.h[i])), ell.setdefault(k, len(ell))])
    (DATA / "build_allorders.json").write_text(json.dumps(dict(what="products t t t U^6 of set 18: coefficient Lambda^6/720 times the integer over the factorials of repeated fields; signs in the names of build_sixcoef.json; use with build_allorders.Couplings", unturned=un, nine=out9)))
    print("written", len(out9), "products; the other", len(amp) - len(out9), "vanish; sizes", dict(sorted(C(abs(z) for z in amp.values()).items())))


def closed(S, steps=30):
    """(a, b, x): the two independent t t t couplings of one block in one plane to all orders, a = 1 + S/6 + S^2/180 + ..., b = S^(1/3) (1 + 0 S + S^2/140 + ...); S = 17.19 u^3 may be complex, |u| < 1"""
    import mpmath as mp
    a = lambda x: mp.hyp2f1(mp.mpf(1) / 3, mp.mpf(1) / 3, mp.mpf(2) / 3, x)
    q = lambda x: mp.hyp2f1(mp.mpf(2) / 3, mp.mpf(2) / 3, mp.mpf(4) / 3, x) / a(x)
    w, p = mp.mpc(0), mp.mpc(0)                                                # x = 1 - exp(-w): the edge x = 1 goes to infinity
    X = lambda w: 1 - mp.exp(-w)
    for k in range(1, steps + 1):                                              # follow S from zero
        T = mp.mpc(S) * k / steps
        g = 2 * w - p if k > 2 else T * .9
        p, w = w, mp.findroot(lambda y, T=T: X(y) * q(X(y))**3 - T, (g, g * (1 + mp.mpc(0, .001))), tol=1e-18)
    x = X(w)
    r = mp.mpc(S)**(mp.mpf(1) / 3) / q(x)                                       # x^(1/3) on the right branch
    return complex(a(x)), complex(r * a(x)), complex(x)


def use():
    """checks of Couplings: against the closed function on one triple, derivative, the size of the last order in the stored vacua, K, a phase"""
    w, info = Couplings(14.5), None
    a = json.loads((DATA / "build_sixcoef.json").read_text())
    info = {i: (p, l) for i, p, l in w.info["unturned"]}
    # a triple of one plane whose square multiplies a t t t with 4/720
    three = {tuple(sorted(r[:-1])): r[-1] for r in a["three"]}
    r = next(r for r in w.info["nine"] if abs(r[-1]) == 32 and len(set(r[:6])) == 3 and tuple(r[6:9]) in three and len({info[i][0] for i in r[:6]}) == 1)
    us, ts = sorted(set(r[:6])), r[6:9]
    s6 = next(q[-1] for q in a["six"] if sorted(q[:-1]) == sorted([*us, *ts]))
    sg = s6 * three[tuple(ts)]
    print("closed triple", us, "with", ts, "| largest norm u, W/ttt with six, nine fields, all orders, K")
    for u in (.2, .31, .47, .56, .7, .85):
        val = 2 * u / 3**.5 / w.y
        z = {**{i: val for i in us}, **{i: 1. for i in ts}}
        z[us[0]] *= sg
        z0 = {i: z[i] for i in us}
        t3 = three[tuple(ts)]
        o3 = [(w.W(z, k) - w.W(z0, k)) / t3 for k in (6, 9)]
        print("   u", round(float(np.linalg.svd(w.u(z))[1][0]), 3), "x three-field", np.round([o.real for o in o3], 4).tolist(), "closed", round(closed((2 * LAM * u / 3**.5)**3)[0].real, 4), "K", round(w.K(z), 4), "against -ln(1 - u^2)", round(-math.log(1 - u * u), 4), "leading u^2", round(u * u, 4))
    rng = np.random.default_rng(4)
    ids = sorted({i for f, _ in w.T for i in f.ravel()} & ({i for i in info} | {i for r in w.info["nine"] for i in r[6:9]}))
    z = {i: complex(*rng.normal(size=2)) * .3 for i in ids}
    d, h = w.dW(z), 1e-5
    print("derivative against differences, largest error", f"{max(abs((w.W({**z, i: z[i] + h}) - w.W({**z, i: z[i] - h})) / 2 / h - d[i]) for i in ids[:12]):.0e}")
    print("one block, one plane: |u|, phase of S, |b/a|, phase of x = (b/a)^3 (no change of names removes it)")
    for u in (.31, .47):
        for deg in (0, 45, 90, 180):
            a_, b_, x = closed((2 * LAM * u / 3**.5)**3 * np.exp(1j * np.radians(deg)))
            print("  ", u, deg, round(abs(b_ / a_), 3), round(float(np.degrees(np.angle((b_ / a_)**3))), 1), "check x", f"{abs((b_ / a_)**3 - x):.0e}", "|a|", round(abs(a_), 3))


def six_t(which="0", samples="600000"):
    """t^6 with three unturned fields: one plane (zero), one of each plane (not zero), and their weight in the stored vacua"""
    N, v, E, K, W, U, T = setup()
    S, f, pl = N.S, np.argmax(v.m.D, 2)[:, 0], {i: int(np.argmax(W.h[i])) for i in U}
    print("corners of the t in the three planes: only", sorted({tuple(np.argmax(v.m.D[i], 1).tolist()) for i in T}))
    by = [collections.defaultdict(list) for _ in range(3)]
    I = np.array(list(itertools.combinations(T, 6)))
    n = np.stack([(f[I] == k).sum(1) for k in range(3)], 1) % 3
    for r in (0, 1):
        J = I[(n == r).all(1)]
        for t, q in zip(J.tolist(), np.round(v.X[J].sum(1) * 720).astype(int).tolist(), strict=True):
            by[r][tuple(q)].append(tuple(t))
    ch = lambda u: tuple(np.round(-v.X[list(u)].sum(0) * 720).astype(int).tolist())
    planes = [[i for i in U if pl[i] == p] for p in range(3)]
    one = [(*t, *u) for p in planes for u in itertools.combinations(p, 3) for t in by[1].get(ch(u), ())]
    mix = [(*t, *u) for u in itertools.product(*planes) for t in by[0].get(ch(u), ())]
    rng = np.random.default_rng(int(which))
    o = lambda m: (lambda ts: (ts[0], ts[1], *ts[3:], *m[6:], ts[2]))([m[i] for i in rng.permutation(6)])
    print("all different fields, U of one plane:", len(one), "| of 80 at random, right movers not zero:", sum(bool(W.pieces(o(one[i]))) for i in rng.permutation(len(one))[:80]), "|| one U of each plane:", len(mix), "| not zero", sum(bool(W.pieces(o(mix[i]))) for i in rng.permutation(len(mix))[:80]), "of 80")
    done, big = 0, []
    while done < 4:
        q = o(mix[rng.integers(len(mix))])
        a = W.pieces(q)
        m = S.H.margin(a, 6, False)
        if m > .6:
            x, e = S.integral(a, 6, int(samples), 1, 12)
            big.append(abs(x.real))
            done += 1
            print("   ", tuple(sorted(q)), "nu", f"{x.real:+.2f} {x.imag:+.2f}i +- {e:.2f}", flush=True)
    P, w = json.loads(K.M.STORE.read_text()), Couplings(14.5)
    M, c = np.array(mix), 4. * w.y**6
    for s in (1., 1.5):
        R = []
        for k, q in P.items():
            if k.startswith("18 ") and len(k.split()) == 3:
                z = dict(zip(E, s * (np.array(q["re"]) + 1j * np.array(q["im"])), strict=True))
                d = [np.linalg.norm(w.dW(z, o_)) for o_ in (3,)]
                d3, d6, d9 = w.dW(z, 3), w.dW(z, 6), w.dW(z, 9)
                x = np.zeros(v.n)
                x[list(z)] = np.abs(list(z.values()))
                g = np.zeros(v.n)                                              # random signs: squares add
                for j in range(9):
                    np.add.at(g, M[:, j], x[np.delete(M, j, 1)].prod(1)**2)
                R.append((d[0], np.linalg.norm(d6 - d3), np.linalg.norm(d9 - d6), c * math.sqrt(g.sum())))
        R = np.array(R)
        print("stored vacua", len(R), "values times", s, "| push of three, six, t t t U^6, six t with U U U (size 4, random signs), median:", np.round(np.median(R, 0), 5).tolist(), "| last two over six, median and largest", np.round([np.median(R[:, 2] / R[:, 1]), (R[:, 2] / R[:, 1]).max(), np.median(R[:, 3] / R[:, 1]), (R[:, 3] / R[:, 1]).max()], 3).tolist())


def main():
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print("   seconds", round(time.time() - t0))


if __name__ == "__main__":
    main()
