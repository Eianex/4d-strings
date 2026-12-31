# ruff: noqa: E501, E741
"""build-tower: which steps of the mass ladder vanish, and the general term for repeated values.

Right turn (1/6, 1/6, 1/3) at the E6 point.  The right state of a field is one of a short list:
  U1 U2 U3      sector 0, H along plane 1, 2, 3
  Aj            sector 1, class j of E6*/E6
  Bj            sector 2, single;   Dj   sector 2, pair of copies (joined by a root of degree 0)
  C+ C-         sector 3
"""

import itertools
import sys
import time
from collections import Counter, defaultdict

import build_ladder as bl
import m30_engine as eng
import numpy as np
from scipy.special import gamma, rgamma

S6, W6, RHO = eng.e6_right()
ZERO = [r for r in eng.short(S6, np.zeros(6), 2.01) if r @ r > 1 and abs(r @ RHO / 6 - round(r @ RHO / 6)) < 1e-6]


def cplus():
    """The two right states of sector 3; C+ is the one of the three-field term A0 B0 C+."""
    q3 = [q for q in eng.right(3, 0, .5 + 1e-7) if abs(q @ q - .5) < 1e-6]
    q1 = [q for q in eng.right(1, 0, .5 + 1e-7) if abs(q @ q - .5) < 1e-6]
    q2 = [q for q in eng.right(2, 0, 2 / 3 + 1e-7) if abs(q @ q - 2 / 3) < 1e-6]
    good = [q for q in q3 if any(np.abs(q + a + b).max() < 1e-6 for a in q1 for b in q2)]
    assert len(q3) == 2 and len(good) == 1 and len(q1) == 1
    return good[0]


def types(s):
    """Name of the right state of every field."""
    plus, seen = cplus(), defaultdict(set)
    for i in range(len(s.P)):
        seen[int(s.k[i])].add(bl.key(s.q[i]))
    inv, memo = np.linalg.inv(S6), {}
    for i in range(len(s.P)):
        k, q, h = int(s.k[i]), s.q[i], s.H[i]
        t = k, bl.key(q), bl.key(h)
        if t in memo:
            continue
        if k == 0:
            memo[t] = f"U{1 + int(np.argmax(h))}"
        elif k == 3:
            memo[t] = "C+" if np.abs(q - plus).max() < 1e-6 else "C-"
        else:
            x = q - k * RHO / 6
            j = next(n for n in range(3) if np.abs((x - W6[n]) @ inv - np.round((x - W6[n]) @ inv)).max() < 1e-5)
            pair = any(bl.key(q + r) in seen[k] for r in ZERO)
            memo[t] = ("A" if k == 1 else "D" if pair else "B") + str(j)
    return [memo[int(s.k[i]), bl.key(s.q[i]), bl.key(s.H[i])] for i in range(len(s.P))]


def rule(ts, G=None):
    """'' if the term may exist, otherwise the first reason why it is zero.

    ts: right states of its fields; G: their left products P_i.P_j (optional, only for the last reason)."""
    c = Counter(t[0] for t in ts)
    n = Counter(ts)
    if sum(int(t[1]) for t in ts if t[0] in "ABD") % 3:
        return "class"
    d = c["D"] + n["U1"] + n["U2"]
    if d % 2:
        return "odd number of doublets"
    if d == 0 and n["C+"] % 3 != 1:
        return "no doublet, C+ not 1 mod 3"
    if d == 2 and n["C+"] % 3:
        return "two doublets, C+ not 0 mod 3"
    if d == 2 and 2 in (n["U1"], n["U2"]):
        return "two doublets of the same plane"
    if G is not None:
        for a, b in itertools.combinations(range(len(ts)), 2):
            if ts[a] == ts[b] and ts[a][0] in "ABC" and round(G[a, b]) % 2 and all(abs(G[a, x] - G[b, x]) < 1e-6 for x in range(len(ts)) if x not in (a, b)):
                return "two equal fields, odd product"
    return ""


def group():
    """The symmetry behind the rule: elements of the Weyl group of E6 that commute with the turn."""
    c = eng.short(S6, np.zeros(6), 2.01)
    R = c[(c * c).sum(1) > 1]
    refl = [np.eye(6) - np.outer(r, r) for r in S6]
    w = np.eye(6)
    for m in refl:
        w = w @ m
    w = w @ w                                                            # square of a Coxeter element: angles 1/6, 1/6, 1/3
    # centraliser: images of the simple roots, by a search that keeps x w^n . y w^n for all n (short: 6 steps)
    P = [np.linalg.matrix_power(w, n) for n in range(6)]
    sim = S6
    gram = [[sim[i] @ P[n] @ sim[j] for n in range(6)] for i in range(6) for j in range(6)]
    gram = np.array(gram).reshape(6, 6, 6)
    out = []

    def go(im):
        k = len(im)
        if k == 6:
            g = np.linalg.solve(sim, np.array(im))
            if np.abs(g @ w - w @ g).max() < 1e-6:
                out.append(g)
            return
        for r in R:
            if all(np.abs([r @ P[n] @ im[j] - gram[k, j, n] for n in range(6)]).max() < 1e-6 and np.abs([im[j] @ P[n] @ r - gram[j, k, n] for n in range(6)]).max() < 1e-6 for j in range(k)) and np.abs([r @ P[n] @ r - gram[k, k, n] for n in range(6)]).max() < 1e-6:
                go([*im, r])
    go([])
    val, vec = np.linalg.eig(w.T)
    e = np.exp(2j * np.pi / 6)
    V = vec[:, np.abs(val - e) < 1e-6]
    V, _ = np.linalg.qr(V)
    u = vec[:, np.abs(val - e.conjugate() ** 2) < 1e-6]
    u, _ = np.linalg.qr(u)
    M = [(V.conj().T @ g.T @ V, (u.conj().T @ g.T @ u)[0, 0]) for g in out]
    ph = lambda z: round(float(np.angle(z) / 2 / np.pi) % 1, 4) % 1        # noqa: E731
    print("elements that commute with the turn:", len(out), "; plane 3 phases", dict(Counter(ph(z) for _, z in M)), "; determinant on planes 1, 2", dict(Counter(ph(np.linalg.det(m)) for m, _ in M)))
    print("  (determinant, phase of plane 3):", dict(Counter((ph(np.linalg.det(m)), ph(z)) for m, z in M)))
    one = [m for m, _ in M if abs(np.linalg.det(m) - 1) < 1e-6]
    od = Counter(next(n for n in range(1, 13) if np.abs(np.linalg.matrix_power(m, n) - np.eye(2)).max() < 1e-6) for m in one)
    print("  part with determinant 1:", len(one), "elements, orders", dict(sorted(od.items())), "(binary tetrahedral group: 1, 1, 8, 6, 8 of orders 1, 2, 3, 4, 6)")
    print("  sum of |trace|^2 / order:", round(sum(abs(np.trace(m)) ** 2 for m, _ in M) / len(M), 6), "(one: planes 1 and 2 cannot be separated)")


def test(names="S1,S2,S4", kinds="ude"):
    """Rule against the exact numbers, every quark and lepton term of four and five fields; copies of one field are joined."""
    tot = Counter()
    for nm in names.split(","):
        s = bl.load(nm)
        F, ty = bl.Five(s, 0).prepare(), types(s)
        G = s.P @ s.P.T
        cl = [(bl.key(s.P[i]), bl.key(s.H[i]), ty[i]) for i in range(len(s.P))]
        assert all(rule([ty[i] for i in t]) == "" for t in s.triples)
        for w in kinds:
            r, c, h, _ = s.yukawa(w)
            sets = bl.find(s, r, c, h, bl.neutrals(s))
            val, _ = bl.values(F, sets)
            for n in (4, 5):
                C, why, wrong, best = Counter(), Counter(), Counter(), defaultdict(float)
                for f in sets[n]:
                    k = tuple(cl[i] for i in f)
                    best[k] = max(best[k], abs(val[n].get(f, 0)))
                for f in sets[n]:
                    x, y = rule([ty[i] for i in f], G[np.ix_(f, f)]), best[tuple(cl[i] for i in f)] > 1e-5
                    C["allowed" if not x else "zero by rule", "not zero" if y else "zero"] += 1
                    if x:
                        why[x] += 1
                    if (not x) != y:
                        wrong[" ".join(ty[i] for i in f)] += 1
                tot.update({(n, *k): v for k, v in C.items()})
                print(nm, w, n, "fields:", {" / ".join(k): v for k, v in C.items()}, "| reasons", dict(why), "| rule wrong:", dict(wrong))
    print("total", dict(tot))


def sets(s, ty, pools, w=None, most=200000):
    """Terms with one field from each pool (len 3 to 6): P closes, H - 1 is a sum of planes, the rule allows them."""
    w = np.random.default_rng(5).normal(size=s.P.shape[1]) if w is None else w
    h = s.P @ w
    n = len(pools)
    A = np.array(list(itertools.product(*pools[: n - n // 2])))
    B = np.array(list(itertools.product(*pools[n - n // 2:])))
    ha, hb = h[A].sum(1), h[B].sum(1)
    o = np.argsort(hb)
    lo, hi = np.searchsorted(hb[o], -ha - 1e-7), np.searchsorted(hb[o], -ha + 1e-7)
    out = {}
    for x in np.flatnonzero(hi > lo):
        for y in o[lo[x]:hi[x]]:
            f = (*A[x].tolist(), *B[y].tolist())
            d = s.H[list(f)].sum(0) - 1
            if d.min() > -1e-6 and abs(d.sum() - n + 3) < 1e-6 and np.abs(d - d.round()).max() < 1e-5 and np.abs(s.P[list(f)].sum(0)).max() < 1e-6:
                out.setdefault(tuple(sorted(f)), f)
                if len(out) >= most:
                    return list(out.values())
    return list(out.values())


def terms(F, f):
    """[(coefficient, l, r)] for n fields: f[0], f[1] fermions, f[2] in picture -1, the others in picture 0."""
    s, NP, n = F.s, F.np, len(f)
    tot = -s.q[list(f)].sum(0)
    dh = np.round(s.H[list(f)].sum(0) - 1).astype(int)
    base = [F.fp[f[0]], F.fm[f[1]], F.b1[f[2]]]
    out = []

    def go(m, vs, c, q, h):
        if m == n:
            if np.abs(q).max() < 1e-6 and not h.any():
                V = base + vs
                C = [F.co(x)[0] for x in V]
                acc = C[0]
                for x in C[1:]:
                    c = c * F.eps(acc, x)
                    acc = acc + x
                V = np.array(V)
                out.append((c, V[:, :NP] @ V[:, :NP].T, -(V[:, NP:] * F.d[NP:]) @ V[:, NP:].T))
            return
        for a, r, v, k in F.v0[f[m]]:
            if h[a] > 0:
                x = q - F.R[r]
                if x @ x < 2 * (n - m - 1) ** 2 + 1e-6:
                    e = h.copy()
                    e[a] -= 1
                    go(m + 1, [*vs, v], c * k, x, e)
    go(3, [], 1.0, tot, dh)
    return out


def right_function(T, z):
    """Sum of coefficient times product of (z_i - z_j)^r at real points z1 > z2 > ... (T from terms)."""
    n = len(z)
    v = 0
    for c, _, r in T:
        v += c * np.prod([(z[i] - z[j]) ** r[i, j] for i in range(n) for j in range(i + 1, n)])
    return v


def factor(name="S1", nu=2):
    """Terms with nu untwisted fields in picture zero and three twisted ones: does the right side split into one factor per untwisted field?"""
    s = bl.load(name)
    F, ty = bl.Five(s, 0).prepare(), types(s)
    U = [i for i in range(len(ty)) if ty[i][0] == "U"]
    rng = np.random.default_rng(0)
    nu, res, seen = int(nu), {}, Counter()
    for tw in ("222", "123"):
        pools = [[i for i in range(len(ty)) if s.k[i] == int(k)] for k in tw]
        # one component of every left orbit is enough: thin the pools
        u = U if nu < 3 else rng.permutation(U)[:45].tolist()
        S = sets(s, ty, [*pools[:2], u, pools[2], *[u] * (nu - 1)] if nu > 1 else [*pools, u], most=30000)
        S = [tuple(sorted(f, key=lambda i: ty[i][0] == "U")) for f in S]
        S = [f for f in S if not rule([ty[i] for i in f])]
        print(name, "sectors", tw, "with", nu, "untwisted: terms the rule allows", len(S))
        rng.shuffle(S)
        for f in S[:150]:
            f = tuple(int(i) for i in f)
            G = s.P @ s.P.T
            key = " ".join(ty[i] for i in f), tuple(round(float(G[a, b])) for a, b in itertools.combinations(f[3:], 2))
            if seen[key] >= 1:
                continue
            T = terms(F, f)
            if not T:
                continue
            seen[key] += 1
            r0 = T[0][2]
            q = []
            for _ in range(4):
                z = np.sort(rng.uniform(0, 3, 3 + nu))[::-1]
                w = right_function(T, z)
                # expected: three-point function times one factor per untwisted field, exponents minus the angle of each twist
                g = np.prod([(z[i] - z[j]) ** r0[i, j] for i in range(3) for j in range(i + 1, 3)])
                for m in range(3, 3 + nu):
                    a = int(np.argmax(s.H[f[m]]))
                    ang = [omega(int(s.k[f[i]]), a) for i in range(3)]
                    g *= np.prod([(z[i] - z[m]) ** x for i, x in enumerate(ang)])
                q.append(w / g)
            res[key] = q
            print("   ", key, "terms", len(T), "constant", np.round(abs(q[0]), 6), "spread", f"{np.ptp(np.abs(q)) / max(np.abs(q).max(), 1e-12):.1e}")


def omega(k, a):
    """Exponent of dZ_a at a twisted field of sector k."""
    return {1: (-5 / 6, -5 / 6, -1 / 3), 2: (-2 / 3, -2 / 3, -2 / 3), 3: (-1 / 2, -1 / 2, 0)}[k][a]


def six(name="S1", each=60):
    """The rule at six fields: forbidden terms must have a right-moving function that is zero at random points, allowed ones not."""
    s = bl.load(name)
    F, ty, by = bl.Five(s, 0).prepare(), types(s), bl.by_sector(s)
    rng, tot = np.random.default_rng(1), Counter()
    for sec in ("001122", "011112", "022233", "012333", "222222", "112233", "111333", "003333"):
        S = sets(s, ty, [rng.permutation(by[int(x)])[:36].tolist() for x in sec], most=1500)
        S = [f for f in S if len(set(f)) == 6]
        C = Counter()
        for want in (True, False):
            P = [f for f in S if bool(rule([ty[i] for i in f])) == want]
            for n in rng.permutation(len(P))[: int(each)]:
                f = P[n]
                T = terms(F, f)
                z = np.sort(rng.uniform(0, 3, 6))[::-1]
                one = max([abs(right_function([t], z)) for t in T], default=0)
                C["forbidden" if want else "allowed", "zero" if one < 1e-12 or abs(right_function(T, z)) < 1e-9 * one else "not zero"] += 1
        tot += C
        print(name, "sectors", sec, {" / ".join(k): v for k, v in C.items()}, flush=True)
    print("total", dict(tot))


def use(name="S2"):
    """Light up quarks of S2 with two, three and four values: terms allowed by charges, and those left by the rule of zeros."""
    s = bl.load(name)
    F, ty = bl.Five(s, 0).prepare(), types(s)
    S = bl.neutrals(s)
    r, q, h, t = s.yukawa("u")
    low = [i for i in r if i not in {r[a] for a in np.nonzero(t)[0]}]
    v, _ = bl.values(F, {4: bl.find(s, low, q, h, S)[4], 5: []})
    K = [i for i in S if i not in {f[3] for f in v[4]}]                  # neutral fields that give them nothing with one value
    w = np.random.default_rng(0).normal(size=s.P.shape[1])
    G = s.P @ s.P.T
    pw = s.P @ w
    print(name, "light rows", {i: ty[i] for i in low}, "neutral fields used", len(K))
    two = np.array(list(itertools.combinations_with_replacement(K, 2)))
    o = np.argsort(pw[two].sum(1))
    two = two[o]
    srt = pw[two].sum(1)
    rng = np.random.default_rng(0)
    for n in (2, 3, 4):
        cnt, left, why, keep = Counter(), Counter(), Counter(), []
        A = np.zeros((1, 0), int) if n == 2 else np.array(K)[:, None] if n == 3 else two
        x = pw[A].sum(1)
        for f in itertools.product(low, q, h):
            need = -pw[list(f)].sum() - x
            lo, hi = np.searchsorted(srt, need - 1e-7), np.searchsorted(srt, need + 1e-7)
            seen = set()
            for a in np.flatnonzero(hi > lo):
                for b in range(lo[a], hi[a]):
                    g = (*f, *sorted([*A[a].tolist(), *two[b].tolist()]))
                    if g in seen:
                        continue
                    seen.add(g)
                    g = list(g)
                    d = s.H[g].sum(0) - 1
                    if d.min() < -1e-6 or np.abs(d - d.round()).max() > 1e-5 or np.abs(s.P[g].sum(0)).max() > 1e-6:
                        continue
                    cnt[f[0]] += 1
                    z = rule([ty[i] for i in g], G[np.ix_(g, g)])
                    if z:
                        why[z] += 1
                    else:
                        left[f[0]] += 1
                        keep.append(g)
        print(n, "values: by charges", dict(cnt), "left by the rule", dict(left), dict(why))
        if keep:
            print("   repeated value in", sum(len(set(g[3:])) < n for g in keep), "kinds", Counter("".join(sorted(str(int(s.k[i])) for i in g)) for g in keep).most_common(4), "e.g.", keep[0], [ty[i] for i in keep[0]])
        if n == 3 and keep:
            t0, got = time.time(), defaultdict(Counter)
            rng.shuffle(keep)
            for g in keep:
                if time.time() - t0 > 25:
                    break
                got[g[0]][nonzero(F, g)] += 1
            print("   right-moving function not zero (sample):", {a: dict(b) for a, b in got.items()})


def margin(L):
    """Smallest convergence exponent when any group of points meets (L = l + r)."""
    n = len(L)
    return min(sum(L[a, b] for a, b in itertools.combinations(c, 2)) + 2 * (m - 1) for m in range(2, n - 1) for c in itertools.combinations(range(n), m))


def upsize(name="S2", secs=70, seed=0):
    """N of terms with three values for a light up quark, by Monte Carlo; only terms without D pairs (no choice of copy)."""
    s = bl.load(name)
    F, ty = bl.Five(s, 0).prepare(), types(s)
    S = bl.neutrals(s)
    r, q, h, t = s.yukawa("u")
    low = [i for i in r if i not in {r[a] for a in np.nonzero(t)[0]}]
    rng, t0, seen = np.random.default_rng(int(seed)), time.time(), Counter()
    K = [i for i in S if ty[i][0] != "D"]
    q, h = [i for i in q if ty[i][0] != "D"], [i for i in h if ty[i][0] != "D"]
    for f in rng.permutation(sets(s, ty, [low, q, h, K, K, K], most=20000)):
        f = [int(i) for i in f]
        if time.time() - t0 > float(secs):
            break
        if len(set(f)) < 6 or rule([ty[i] for i in f], (s.P @ s.P.T)[np.ix_(f, f)]):
            continue
        key = " ".join(sorted(ty[i] for i in f)), tuple(sorted(round(float(s.P[a] @ s.P[b]), 3) for a, b in itertools.combinations(f, 2)))
        if seen[key]:
            continue
        seen[key] = 1
        best = None
        for pm in itertools.permutations(range(6)):
            if pm[0] > pm[1] or pm[3] > pm[4] or pm[4] > pm[5]:
                continue
            T = [t for t in terms(F, [f[a] for a in pm]) if abs(t[0]) > 1e-9]
            if T:
                x = min(margin(t[1] + t[2]) for t in T)
                if best is None or (x > best[0] + 1e-6 or (x > best[0] - 1e-6 and len(T) < len(best[1]))):
                    best = x, T, [f[a] for a in pm]
        if best is None or best[0] < .3 or not nonzero(F, f):
            continue
        v, e = plane_mc(best[1], 200000, 10, seed=1)
        print(best[2], key[0], f"margin {best[0]:.2f}, {len(best[1])} terms, N3 = {abs(v) / np.pi**3:.2f} +- {e / np.pi**3:.2f}", flush=True)


def nonzero(F, g):
    """Is the right-moving function of a term with n fields different from zero? (some order of the fields may leave no term in the sum: try several)"""
    z = np.array([3.1, 2.3, 1.7, .9, .4, 0][: len(g)])
    n = len(g)
    for pm in itertools.permutations(range(n)):
        if pm[0] > pm[1] or any(pm[i] > pm[i + 1] for i in range(3, n - 1)):
            continue
        T = [t for t in terms(F, [g[a] for a in pm]) if abs(t[0]) > 1e-9]
        if T:
            x = right_function(T, z)
            return abs(x) > 1e-6 * sum(abs(right_function([t], z)) for t in T)
    return False


def star(l, r):
    """Plane integral of prod (z_i-z_j)^l (conj)^r, i < j, three points fixed, by stars alone: a point joined to three others is integrated
    exactly (star-triangle).  Returns None if some step has no such point, else the integral divided by pi^(number of integrals)."""
    n = len(l)
    if n == 3:
        return 1.0
    for v in range(n):
        near = [j for j in range(n) if j != v and (abs(l[v, j]) > 1e-9 or abs(r[v, j]) > 1e-9)]
        if len(near) > 3:
            continue
        near = (near + [j for j in range(n) if j != v and j not in near])[:3]
        near.sort()
        a, b = [l[v, j] for j in near], [r[v, j] for j in near]
        c = 1.0
        for j, x, y in zip(near, a, b, strict=True):
            if (abs(x - round(x)) < 1e-9 and x < -.5) or (abs(y - round(y)) < 1e-9 and y < -.5):
                return None                                              # a massless exchange: not a contact number
            c *= gamma(1 + x) * rgamma(-y) * (-1) ** (round(x - y) * (j < v))
        L, R = l.copy(), r.copy()
        for k in range(3):
            i, j = [near[m] for m in range(3) if m != k]
            for M, e in ((L, a[k]), (R, b[k])):
                M[i, j] += -1 - e
                M[j, i] = M[i, j]
            if k == 1:                                                   # (w3 - w1) runs against the order
                c *= (-1) ** round(a[k] - b[k])
        keep = [i for i in range(n) if i != v]
        x = star(L[np.ix_(keep, keep)], R[np.ix_(keep, keep)])
        if x is not None:
            return c * x
    return None


def exact(name="S1", secs=45):
    """Six fields of sector 2: the terms solved by stars, as singular values over the pairs of copies, in units of N1^3."""
    s = bl.load(name)
    F, ty = bl.Five(s, 0).prepare(), types(s)
    lam, G, t0, rng = 3 * gamma(1 / 3) ** 6 / (8 * 2**.5 * np.pi**3), s.P @ s.P.T, time.time(), np.random.default_rng(3)
    part = defaultdict(list)
    for i in range(len(ty)):
        part[bl.key(s.P[i]), int(s.k[i]), ty[i][0] == "D"].append(i)
    by = bl.by_sector(s)
    S = [f for f in sets(s, ty, [rng.permutation(by[2])[:70].tolist() for _ in range(6)], most=6000) if len(set(f)) == 6 and not rule([ty[i] for i in f])]
    rng.shuffle(S)
    res, seen = Counter(), Counter()
    for f in S:
        f = [int(i) for i in f]
        key = "".join(sorted(ty[i][0] for i in f)), tuple(sorted(round(float(G[a, b]) * 3) for a, b in itertools.combinations(f, 2)))
        if seen[key] > 1 or time.time() - t0 > float(secs):
            continue
        seen[key] += 1
        for pm in itertools.permutations(range(6)):
            if pm[0] > pm[1] or pm[3] > pm[4] or pm[4] > pm[5]:
                continue
            g = [f[a] for a in pm]
            slot = [part[bl.key(s.P[i]), 2, True] if ty[i][0] == "D" else [i] for i in g]
            A = []
            for x in itertools.product(*slot):
                T = [(c, star(l, r)) for c, l, r in terms(F, list(x)) if abs(c) > 1e-9]
                if any(v is None for _, v in T):
                    break
                A.append(sum((c * v for c, v in T), 0j))
            else:
                if max(map(abs, A)) < 1e-9 and pm != (4, 5, 3, 0, 1, 2):
                    continue
                A = np.array(A).reshape([len(x) for x in slot])
                d = A.shape.index(2)
                sv = np.linalg.svd(np.moveaxis(A, d, 0).reshape(2, -1), compute_uv=False)
                res[key[0], tuple(np.round(sv / lam**3, 8).tolist())] += 1
                break
    print(name, "N3/N1^3 (singular values):", dict(res), "2 sqrt 3 =", 2 * 3**.5, "N1^3 =", lam**3)


def lab(name="lab", secs=50):
    """The rule on another string with the same right side: random five-field terms of every sector choice."""
    s = bl.load(name)
    F, ty = bl.Five(s, 0).prepare(), types(s)
    by, rng, t0, C, G = bl.by_sector(s), np.random.default_rng(2), time.time(), Counter(), s.P @ s.P.T
    secl = [x for x in itertools.combinations_with_replacement(range(4), 5) if sum(x) % 6 == 0 and any(x)]
    for x in secl:
        for f in rng.permutation(sets(s, ty, [rng.permutation(by[k])[:40].tolist() for k in x], most=4000))[:40]:
            if time.time() - t0 > float(secs):
                break
            f = [int(i) for i in f]
            C["zero by rule" if rule([ty[i] for i in f], G[np.ix_(f, f)]) else "allowed", "not zero" if nonzero(F, f) else "zero"] += 1
    print(name, "five fields, right-moving function:", dict(C))


def plane_mc(T, n=400000, batches=10, seed=0):
    """Direct Monte Carlo of the plane integral of a sum of terms; points 0, 1, 2 are fixed at 0, 1, infinity.  Returns value and error."""
    m = T[0][1].shape[0]
    rng = np.random.default_rng(seed)
    b = 1 / 6

    def dens(u2):                                                        # 1/|u|^(2-2b) near the anchor, 1/|u|^(2+2b) far away
        return b / np.pi / (u2 ** (1 - b) * (1 + u2**b) ** 2)
    res = []
    np.seterr(all="ignore")
    for _ in range(int(batches)):
        z = [np.zeros(n, complex), np.ones(n, complex), None]
        p = np.ones(n)
        for _ in range(3, m):
            old = [x for x in z if x is not None]
            a = np.choose(rng.integers(len(old), size=n), old)
            t = rng.uniform(size=n)
            z.append(a + (t / (1 - t)) ** (1 / 2 / b) * np.exp(2j * np.pi * rng.uniform(size=n)))
            p *= sum(dens(np.abs(z[-1] - x) ** 2) for x in old) / len(old)
        lg, ar = {}, {}
        for i, j in itertools.combinations([x for x in range(m) if x != 2], 2):
            u = z[i] - z[j]
            lg[i, j], ar[i, j] = np.log(np.abs(u)), np.angle(u)
        v = np.zeros(n, complex)
        for c, l, r in T:
            v += c * np.exp(sum((l[k] + r[k]) * lg[k] + 1j * np.round(l[k] - r[k]) * ar[k] for k in lg))
        w = v / p
        res.append(np.where(np.isfinite(w), w, 0).mean())              # points closer than the rounding (a few in 1e5) are left out
    res = np.array(res)
    return res.mean(), np.abs(res - res.mean()).std() / len(res) ** .5 * 1.5


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
