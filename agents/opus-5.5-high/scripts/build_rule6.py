# ruff: noqa: E501, E731, E741, N803, N806
r"""build-rule6: couplings of three turned fields and n unturned ones when the right side turns (1, 1, -2)/6 (report build-rule6.md)

Classes with three turned fields: 2 2 2 (thirds in every plane) and 1 2 3 (a sixth, a third, a half; plane 3 has no form).  In both every U gives the same form dw on a triangle of angles pi alpha:
    nu = (A / 2 pi)^n  <L> R,   A = pi prod Gamma(alpha) / Gamma(1 - alpha),   <L> = average of the left function over the orders of the U,  R = right constant.
Free: a string given by plain waves (left momenta, right momenta, turn momenta) and its picture change, as in m30_quartic.Quartic.
half   : two fields of the half with any unturned ones
terms, family, octets, size : the mass products of M56 in its stored sets (terms and octets need CORE_DATA)
cache  : M56 and M30 to local files (needs CORE_DATA for M56)
checks : N = 3.161 and 3.983, four fields of M30 against closed formulas, charm, strange, muon with six fields
right  : the right constants for n = 0 to 6
"""
import collections
import itertools
import math
import pathlib
import pickle
import sys
import time

import numpy as np

C = collections.Counter
G = math.gamma
area = lambda al: math.pi * math.prod(G(a) / G(1 - a) for a in al)
A222, A123 = area((1 / 3,) * 3), area((1 / 6, 1 / 3, 1 / 2))


class String:
    def __init__(s, q, K, name):
        s.name, s.K = name, np.array(K)
        s.NP, s.d, s.B, s.pinv = q.np, q.d, q.B, q.pinv
        s.fp, s.fm, s.b1 = q.fp, q.fm, q.b1
        s.pc = [(a, r, v, complex(q.C[a, r])) for a, r, v in q.pc if abs(q.C[a, r]) > 1e-12]
        s.co = lambda x: (np.atleast_2d(x) @ s.pinv).round().astype(np.int64)
        s.pack()

    def pack(s):
        s.cfp, s.cfm, s.cb, s.cpc = s.co(s.fp), s.co(s.fm), s.co(s.b1), s.co(np.array([v for _, _, v, _ in s.pc]))
        s.H, s.P = np.round(s.b1[:, s.NP + 8:s.NP + 11] * 6).astype(int), s.b1[:, :s.NP]
        s.plane = np.where(s.K == 0, s.H.argmax(1), -1)
        s.names = {}

    def __getstate__(s):
        return {k: v for k, v in vars(s).items() if k not in ("co", "names")}

    def __setstate__(s, d):
        vars(s).update(d)
        s.co, s.names = (lambda x: (np.atleast_2d(x) @ s.pinv).round().astype(np.int64)), {}

    def eps(s, a, b):
        return 1 - 2 * int(a @ s.B @ b % 2)

    def zero(s, i):
        """picture 0 of a boson: [(plane, vector, coordinates, weight)]"""
        if i not in s.names:
            s.names[i] = out = []
            for (a, _, v, c), k in zip(s.pc, s.cpc, strict=True):
                e = -float((v * s.d) @ s.b1[i])
                if e < 1e-6:
                    assert abs(e) < 1e-6
                    out.append((a, s.b1[i] + v, s.cb[i] + k, c * s.eps(k, s.cb[i])))
        return s.names[i]

    def pieces(s, f, left_too=True):
        """fields f = (oo, 1, 0, bosons...): (left exponents, {right exponents: weight}); pairs in the order 1, 0, bosons"""
        a, b, c, *u = f
        if left_too and np.abs(s.P[list(f)].sum(0)).max() > 1e-6:
            return None, {}
        ends, need = s.fp[a] + s.fm[b] + s.b1[c], np.round(s.H[list(f)].sum(0) / 6 - 1).astype(int)
        if (need < 0).any():
            return None, {}
        # sums over the bosons in two halves that must match; only the right movers can fail to close
        off = 0 if left_too else s.NP
        L, acc = [s.zero(i) for i in u], collections.defaultdict(complex)
        V0, K0 = [s.fp[a], s.fm[b], s.b1[c]], [s.cfp[a], s.cfm[b], s.cb[c]]
        name = s.eps(s.cfp[a] - s.cb[a], s.cb[a]) * s.eps(s.cfm[b] - s.cb[b], s.cb[b])
        half = len(u) // 2
        by = collections.defaultdict(list)
        for t in itertools.product(*L[half:]):
            x = sum((y[1] for y in t), np.zeros(len(ends)))
            by[tuple(np.round(x[off:-1] * 72).astype(int).tolist())].append(t)
        for t in itertools.product(*L[:half]):
            x = -(ends + sum((y[1] for y in t), np.zeros(len(ends))))
            for t2 in by.get(tuple(np.round(x[off:-1] * 72).astype(int).tolist()), ()):
                V, K = [*V0, *(y[1] for y in (*t, *t2))], [*K0, *(y[2] for y in (*t, *t2))]
                w, tot = name * math.prod(y[3] for y in (*t, *t2)), K[0]
                for k in K[1:]:
                    w, tot = w * s.eps(tot, k), tot + k
                acc[tuple(-round(6 * float((V[i][s.NP:] * s.d[s.NP:]) @ V[j][s.NP:])) for i, j in itertools.combinations(range(1, len(V)), 2))] += w
        left = [float(s.P[f[i]] @ s.P[f[j]]) for i, j in itertools.combinations(range(1, len(f)), 2)]
        # the order of the fields in the product is (oo, 1, 0, u...), the distances are (1 - 0), (1 - u), (0 - u), (u - u')
        return left, {k: w for k, w in acc.items() if abs(w) > 1e-10}


def triangle(s, f):
    k = tuple(sorted(s.K[list(f[:3])].tolist()))
    return {(2, 2, 2): A222, (1, 2, 3): A123}.get(k)


def rule(s, f, tries=2, left_too=True):
    """f = (three turned fields, n unturned ones): dict(nu, left averages, right constant, poles); nu is the coefficient of W in units g^(n+1) alpha'^(n/2)"""
    A, n = triangle(s, f), len(f) - 3
    assert A and (s.K[list(f[3:])] == 0).all()
    left, acc = s.pieces(f, left_too)
    if not acc:
        return dict(nu=0., L=[0.], R=0., low=0)
    prs = list(itertools.combinations(range(1, n + 3), 2))
    al = {1: s.K[f[1]] / 6, 2: s.K[f[2]] / 6}                                    # points 1 and 0; every U seen by planes with these angles
    c = lambda i, j: 0. if j <= 2 else (al[i] - 1 if i <= 2 else 0.)
    ex = {}
    for (i, j), a in zip(prs, left, strict=True):
        if j > 2 and left_too:
            ex[i, j] = round(a - c(i, j))
            assert abs(a - c(i, j) - ex[i, j]) < 1e-6
    low = min([e for (i, j), e in ex.items() if i <= 2], default=0)
    # behaviour at infinity: the point of the first field
    for j in range(3, n + 3):
        low = min(low, -sum(e for p, e in ex.items() if j in p))
    rng, Ls, Rs = np.random.default_rng(5), [], []
    for _ in range(tries):
        z = rng.normal(size=n) + 1j * rng.normal(size=n)
        t = 0
        for p in itertools.permutations(range(n)):
            x, y = 1., [None, 1., 0., *z[list(p)]]
            for (i, j), e in ex.items():
                if e:
                    x = x * (y[i] - y[j])**e
            t += x
        Ls.append(t / math.factorial(n))
    for _ in range(2):
        z, t = rng.normal(size=n) + 1j * rng.normal(size=n), 0
        y = [None, 1., 0., *z]
        for k, w in acc.items():
            x = w
            for (i, j), b in zip(prs, k, strict=True):
                if j > 2:
                    e = b / 6 - c(i, j)
                    assert abs(e - round(e)) < 1e-6
                    x *= (y[i] - y[j])**round(e)
            t += x
        Rs.append(t)
    return dict(nu=(A / 2 / math.pi)**n * Ls[0] * Rs[0], L=Ls, R=Rs[0], spread=max(abs(Ls[0] - Ls[-1]), abs(Rs[0] - Rs[1])), low=low)


def right(which="m56", most="6", folder="."):
    """right constants: for every triple of right states and every number of U in the planes, |R| 6^(n/2), and the root of the sum of the squares over the states of the same sectors"""
    s, most = pickle.load(open(pathlib.Path(folder) / f"{which}.pkl", "rb")), int(most)
    st = {k: {} for k in (1, 2, 3)}
    for i in np.flatnonzero(s.K > 0):
        st[s.K[i]].setdefault(tuple(np.round(s.b1[i, s.NP:s.NP + 8] * 720).astype(int).tolist()), int(i))
    U = [int(np.flatnonzero(s.plane == p)[0]) for p in range(3)]
    print(s.name, "right states of the sectors", {k: len(v) for k, v in st.items()})
    for ks in ((1, 2, 3), (2, 2, 2)):
        for n in range(most + 1):
            for N in itertools.product(range(n + 1), repeat=3):
                if sum(N) != n or N[0] < N[1] or (ks == (1, 2, 3) and N[2] and n > 2):
                    continue
                v = []
                for t in itertools.product(*[st[k].values() for k in ks]):
                    r = rule(s, (*t, *[U[p] for p in range(3) for _ in range(N[p])]), 1, False)
                    v.append(abs(r["R"]) * 6**(n / 2))
                v = np.array(v)
                if v.max() > 1e-7:
                    print("  ", ks, "U in the planes", N, "| closing triples", int((v > 1e-7).sum()), "of", len(v), "| sizes", dict(sorted(C(np.round(v[v > 1e-7], 3).tolist()).items())) if len(set(np.round(v, 3))) < 7 else f"{v[v > 1e-7].min():.3f} to {v.max():.3f}", "| sum of squares", round(float((v**2).sum()), 4), flush=True)
                elif n < 3:
                    print("  ", ks, "U in the planes", N, "zero")


# ---- more than three turned fields: the right side as a sum of products, zero or not; integrals only for what survives
def spread(s, f, pts=3):
    """largest |sum of the terms| over the largest term, at random points: 0 means that the right side vanishes"""
    left, acc = s.pieces(f)
    if not acc:
        return 0., acc, left
    n, rng, o = len(f) - 3, np.random.default_rng(3), 0.
    prs, first = list(itertools.combinations(range(1, n + 3), 2)), next(iter(acc))
    for _ in range(pts):
        y = [None, 1., 0., *(rng.normal(size=n) + 1j * rng.normal(size=n))]
        t = [w * math.prod((y[i] - y[j])**round((a - b) / 6) for (i, j), a, b in zip(prs, k, first, strict=True) if a != b) for k, w in acc.items()]
        o = max(o, abs(sum(t)) / max(abs(x) for x in t))
    return (0. if o < 1e-7 else o), acc, left


def as_integral(left, acc, n):
    """the format of build_sixcoef.integral: positions oo, 1, z..., 0"""
    prs, at, out = list(itertools.combinations(range(1, n + 3), 2)), {1: 0, 2: n + 1, **{j: j - 2 for j in range(3, n + 3)}}, collections.defaultdict(complex)
    for k, w in acc.items():
        x = []
        for (i, j), a, b in zip(prs, left, k, strict=True):
            u, v, b = at[i], at[j], b / 6
            if u > v:
                u, v, w = v, u, w * (-1)**round(a - b)
            x.append(((u, v, "-"), a, b))
        out[tuple(sorted(x))] += w
    return dict(out)


def coefficient(s, f, samples=200000, tries=40, seed=1):
    """(|nu|, error, how) of any product; nu in units of g^(n+1) alpha'^(n/2) without the 1/m! of repeated fields"""
    T = [i for i in f if s.K[i]]
    U = [i for i in f if not s.K[i]]
    if len(T) == 3 and triangle(s, T):
        r = rule(s, (*T, *U))
        return abs(r["nu"]), 0., "rule"
    if len(T) < 3 and len(f) > 3:
        return 0., 0., "no form"
    import build_sixcoef as S
    rng, best = np.random.default_rng(seed), None
    for m in range(tries):
        g = [f[i] for i in rng.permutation(len(f))]
        z, acc, left = spread(s, g)
        if not z:
            return 0., 0., "right side zero"
        I = as_integral(left, acc, len(f) - 3)
        q = S.H.margin(I, len(f) - 3, False)
        if best is None or q > best[0]:
            best = q, I
        if q > .3 or (m > 12 and best[0] > .1):
            break
    if best[0] <= .02:
        return math.nan, 0., f"no convergent order in {m + 1}"
    v, e = S.integral(best[1], len(f) - 3, samples, seed, 10)
    return abs(v), e, f"integral, margin {best[0]:.2f}"


def family(first="0", of="1", folder="."):
    """the products with up to four values that give mass to u, d, e in the stored sets of M56"""
    import json
    here = pathlib.Path(folder)
    s, L, out, t0 = pickle.load(open(here / "m56.pkl", "rb")), json.loads((here / "terms.json").read_text()), {}, time.time()
    todo = sorted({tuple(t) for x in L for v in x["terms"].values() for t in v}, key=lambda t: (len(t), t))
    for t in todo[int(first)::int(of)]:
        if time.time() - t0 > 95:
            print("stopped, left", len(todo[int(first)::int(of)]) - len(out))
            break
        v, e, how = coefficient(s, t, 100000 if len(t) < 7 else 200000)
        out[" ".join(map(str, t))] = [v, e, how]
    (here / f"family_{first}.json").write_text(json.dumps(out))
    c = C((len(t.split()), tuple(sorted(x for x in s.K[[int(i) for i in t.split()]].tolist() if x)), h.split(",")[0].split(" in")[0], "zero" if v < 1e-9 else "not") for t, (v, _, h) in out.items())
    for k, n in sorted(c.items()):
        print("  ", k, n)


def checks(folder="."):
    """numbers known before, from the rule alone"""
    load = lambda n: pickle.load(open(pathlib.Path(folder) / f"{n}.pkl", "rb"))
    s = load("m56")
    print("2 x size of one field more: thirds", round(2 * A222 / 2 / math.pi / 6**.5, 3), "(known 3.161) | sixth, third, half", round(2 * A123 / 2 / math.pi / 6**.5, 3), "(known 3.983)")
    for n, t in {"top": (221, 132, 268, 60), "bottom": (223, 240, 268, 18), "tau": (233, 234, 268, 18), "charm": (270, 140, 268, 60, 2, 26), "strange": (269, 243, 268, 18, 2, 26), "muon": (275, 244, 268, 18, 2, 26)}.items():
        r = rule(s, t)
        print("  ", n, "planes of the unturned", s.plane[list(t[3:])].tolist(), "nu", round(abs(r["nu"]), 5))
    print("   known: 1.58057 (three), 0, 3.9486, 3.9486")
    s, by, rng, got, low = load("m30"), collections.defaultdict(list), np.random.default_rng(0), collections.defaultdict(C), C()
    for i, p in enumerate(np.round(s.P * 720).astype(int).tolist()):
        by[tuple(p)].append(i)
    U, T, t0 = np.flatnonzero(s.K == 0), np.flatnonzero(s.K > 0), time.time()
    while time.time() - t0 < 25:
        u, a, b = int(rng.choice(U)), *map(int, rng.choice(T, 2))
        for d in by.get(tuple(np.round(-s.P[[u, a, b]].sum(0) * 720).astype(int).tolist()), ()):
            if triangle(s, (a, b, d)) and sorted(np.round(s.H[[a, b, d, u]].sum(0) / 6 - 1, 3).tolist()) == [0, 0, 1]:
                r = rule(s, (a, b, d, u))
                got[tuple(sorted(s.K[[a, b, d]].tolist())), int(s.plane[u])][round(abs(r["nu"]), 4)] += 1
                low[r["low"]] += 1
    al = set().union(*got.values())
    print("M30, four fields at random", sum(low.values()), "| the eight known sizes found:", [x for x in (.2559, 1.9749, .5328, 1.4881) if any(abs(x - y) < 2e-4 for y in al)], "| least exponent beyond the form, 0 = no extra pole:", dict(low), "| sixth, third, half with U of plane 3:", dict(got[(1, 2, 3), 2]))


def half(which="m56", most="5", folder="."):
    s = pickle.load(open(pathlib.Path(folder) / f"{which}.pkl", "rb"))
    st = {tuple(np.round(s.b1[i, s.NP:s.NP + 8] * 720).astype(int).tolist()): int(i) for i in np.flatnonzero(s.K == 3)}
    U, c = [int(np.flatnonzero(s.plane == p)[0]) for p in range(3)], C()
    for n in range(1, int(most) + 1):
        for N in itertools.product(range(n + 1), repeat=3):
            if sum(N) == n:
                for a, b, h in itertools.product(st.values(), st.values(), range(3)):
                    if N[h]:
                        r = [U[p] for p in range(3) for _ in range(N[p])]
                        r.remove(U[h])
                        s2, acc = [a, b, U[h], *r], {}
                        left, acc = s.pieces(s2, False)
                        if acc:
                            m, prs = len(r), list(itertools.combinations(range(1, len(r) + 3), 2))
                            z = np.random.default_rng(1)
                            y, k0 = [None, 1., 0., *(z.normal(size=m) + 1j * z.normal(size=m))], next(iter(acc))
                            t = [w * math.prod((y[i] - y[j])**round((p - q) / 6) for (i, j), p, q in zip(prs, k, k0, strict=True)) for k, w in acc.items()]
                            c[N] += abs(sum(t)) > 1e-8 * max(abs(x) for x in t)
    print("two halves and up to", most, "unturned fields: planes with a right side that is not zero", {k: v for k, v in c.items() if v})


def terms(folder="."):
    """products with up to four stored values, by charges"""
    import json

    import core_ratio56 as Q
    C_, _, S, _, _, _ = Q.setup()
    a, par, out = C_.M.at, {tuple(z): x for x, z in C_.parities()}, []
    for n, x in enumerate(S):
        o = par[tuple(x["z"])]
        W, res = C_.terms(o, sorted(map(int, x["X"])), 4), {}
        for nm, (A, B, H) in dict(u=("Q+", "u", "Hu-"), d=("Q-", "d", "L+"), e=("L-", "e", "L+")).items():
            res[nm] = [(i, j, h, *map(int, m)) for h in map(int, a[H]) if not o[h] for i in map(int, a[A]) if o[i] for j in map(int, a[B]) if o[j] for ms in W.coupled((i, j, h), top=4).values() for m in ms]
        out.append(dict(n=n, on=sorted(map(int, x["X"])), terms=res))
    (pathlib.Path(folder) / "terms.json").write_text(json.dumps(out))


def octets(folder="."):
    """shortest mass products of the three octets of SO(8) in the stored sets, by charges, up to 14 values; does the right side vanish?"""
    import json

    import core_ratio56 as Q
    here = pathlib.Path(folder)
    if not (here / "octets.json").exists():
        C_, _, S, _, _, _ = Q.setup()
        M, D4 = C_.M, C_.M.al[C_.d4][1]
        O, w, out = [list(range(29, 37)), list(range(142, 157, 2)), list(range(143, 158, 2))], C_.M.P @ np.linalg.pinv(D4) @ D4, []
        assert all(np.abs(D4 @ M.P[i]).max() > .1 for q in O for i in q)
        for n, x in enumerate(S):
            on = sorted(map(int, x["X"]))
            nm = {C_.c(i): i for i in on}
            for a, b in itertools.combinations_with_replacement(range(3), 2):
                i, lo = O[a][0], 0
                j = next(j for j in O[b] if np.abs(w[i] + w[j]).max() < 1e-6)
                while lo < 15 and (m := Q.following(C_, on, (i, j), lo, 14)) is not None:
                    v = [nm[k] for k, c in m.items() for _ in range(c)]
                    out.append((n, a, b, i, j, v))
                    lo = len(v) + 1
        (here / "octets.json").write_text(json.dumps(out))
    s, t0, g = pickle.load(open(here / "m56.pkl", "rb")), time.time(), (4 * math.pi / 24)**.5
    for n, a, b, i, j, v in sorted(json.loads((here / "octets.json").read_text()), key=lambda x: (len(x[5]), x[0])):
        f = sorted([i, j, *v], key=lambda x: -len(s.zero(x)))
        moves = math.prod(len(s.zero(x)) for x in f[3:])
        z = "not tried" if moves > 3e7 or time.time() - t0 > 60 else round(spread(s, f, 1)[0], 3)
        X = {int(k): x for k, x in s.sets[n]["X"].items()}
        size = 1.94e17 * g * g * (g / 2 / math.pi)**(len(v) - 1) * math.prod(X[k]**.5 for k in v)
        print("  set", n, "octets", (a, b), "values", len(v), v, "| right side", z, "| mass with nu = 1", f"{size:.1e} GeV", flush=True)


def size(n="5", samples="1200000", seed="11", folder="."):
    """the common product of eight values: two arrangements"""
    import json

    import build_sixcoef as S
    here = pathlib.Path(folder)
    s = pickle.load(open(here / "m56.pkl", "rb"))
    _, _, _, i, j, v = next(x for x in json.loads((here / "octets.json").read_text()) if x[0] == int(n) and len(x[5]) == 8)
    f, rng, best, t0 = [i, j, *v], np.random.default_rng(int(seed)), None, time.time()
    while time.time() - t0 < 25:
        g = [f[k] for k in rng.permutation(len(f))]
        if (s.K[g[:3]] == 0).any():
            left, acc = s.pieces(g)
            I = as_integral(left, acc, len(f) - 3)
            m = S.H.margin(I, len(f) - 3, False)
            if best is None or (m, -len(I)) > best[:2]:
                best = m, -len(I), g, I
    x, e = S.integral(best[3], len(f) - 3, int(samples), int(seed), 24)
    print("set", n, "fields", best[2], "margin", round(best[0], 3), "terms", -best[1], "| nu", f"{abs(x):.1f} +- {e:.1f}", "| 2^7 =", 128)


def cache(which="m56", out="."):
    if which == "m56":
        import core_ratio56 as Q
        C_, T, S, on, o, _ = Q.setup()
        s = String(T.q, C_.M.K, "M56")
        s.c, s.sets, s.free, s.at, s.gauge = {i: C_.c(i) for i in range(len(s.P))}, S, C_.free, {k: np.array(v) for k, v in C_.M.at.items()}, C_.M.g
        s.odd = {tuple(z): x for x, z in C_.parities()}
    else:
        from m30_quartic import Quartic
        from m30_values import Values
        v = Values()
        s = String(Quartic(v), v.k, "M30")
        s.gauge = v.gauge
    pickle.dump(s, open(pathlib.Path(out) / f"{which}.pkl", "wb"))
    print(s.name, len(s.P), "fields by sector", dict(sorted(C(s.K.tolist()).items())), "| unturned by plane", dict(C(s.plane[s.K == 0].tolist())))


def main():
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print("   seconds", round(time.time() - t0))


if __name__ == "__main__":
    main()
