# ruff: noqa: B023, E501, E741
"""build-pureworld: low-energy world of the 27 strings with a pure hidden SO(10)  (report build-pureworld.md)

list OUT A B     : A, B = output of build_pure.py six (branch build-pure).  Every reading of the hypercharge: k_Y, matter by species, up quarks with a first-order mass and the sectors of the product, pairs H_u, H_d of opposite charges and where they live
m72 ROWS         : the two strings of build-pure8 with a pure SO(8) (ROWS = data/build_pure8.txt of that branch), same questions, and what share of the light Higgs the measured top asks
world            : for each k_Y the scale m of the brake, then the Higgs mass (measured top; ratio of values 1 and others), then the top deduced from y = g and the Higgs mass that follows
forces OUT       : for each reading: can the vector pairs of the string, with masses between m and the string, join the three forces with m = brake(alpha of the string)?  linear programme at each alpha
fine OUT, higher OUT : the readings with k_Y below 2.6: range of m where the forces join; top with neutral fields, first-order masses of the pairs
ratio [M72]      : ratio of the two Higgs values when their masses are equal at the string
One loop above m, two loops below it; every superpartner at m.
"""
import collections
import json
import math
import pickle
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog

PI2, MZ, KY = 2 * math.pi, 91.19, (49 / 24, 13 / 6, 8 / 3, 3, 73 / 24, 19 / 6, 11 / 3)
FAM = {("Q", 1.): 3, ("3b", -4.): 3, ("3b", 2.): 3, ("2", -3.): 4, ("1", 6.): 3, ("2", 3.): 1}   # three families and one Higgs pair
CONJ = {"Q": "~Q", "~Q": "Q", "3": "3b", "3b": "3", "2": "2", "1": "1"}
SIZE = {"Q": (6, 3, 2), "3": (3, 0, 1), "2": (2, 1, 0), "1": (1, 0, 0)}                           # components, doublets, triplets


def rows(*paths):
    from nosusy_e6_scan import fractional
    from sixth_susy_scan import numbers
    from sixth_susy_yukawa import Model, masses
    for f in paths:
        for V, _, fam, _, o in pickle.load(open(f, "rb")):
            for r in o["sm"] if fam else []:
                for z in r.get("sol", []):
                    if z["free"]:
                        continue
                    M = Model("e6", V, r["c"], r["w"], z["Y"])
                    n = numbers(M.P, M.c, M.w, M.Y)
                    up = masses(M)["up"]
                    sect = lambda i: f"T{M.K[i]}" if M.K[i] else f"U{1 + int(np.argmax(M.h[i]))}"      # noqa: E731
                    a, b = M.at["Hu-"], M.at["L+"]
                    at = collections.defaultdict(list)
                    for j in b:
                        at[tuple((np.round(-M.P[j] * 72) + 0.).tolist())].append(j)
                    pair = collections.Counter()
                    for i in a:
                        s = {sect(j) for j in at[tuple((np.round(M.P[i] * 72) + 0.).tolist())]}
                        pair.update(sect(i) + "-" + q for q in s)
                    yield {"V": [int(x) for x in V], "kY": z["kY"], "loose": int(fractional(M.P, M.c, M.w, M.Y).sum()), "species": sorted([k, q, c] for (k, q), c in n.items()),
                           "up": up[:2], "by": up[4], "c": r["c"], "w": r["w"], "Y": list(map(float, z["Y"])), "Hu in": dict(collections.Counter(sect(i) for i in a)), "opposite pairs": dict(pair)}


def lst(out, *paths):
    R = sorted(rows(*paths), key=lambda r: (r["kY"], r["V"]))
    json.dump(R, open(out, "w"))
    print(len(R), "readings of", len({tuple(r["V"]) for r in R}), "strings; k_Y of all:", sorted(collections.Counter(r["kY"] for r in R).items()))
    for r in R:
        if r["kY"] < 3.7:
            print(*r["V"], " k_Y", r["kY"], " loose", r["loose"], " up quarks", r["up"], r["by"], " Hu in", r["Hu in"], " opposite Hu, Hd", r["opposite pairs"])


# ---------------------------------------------------------------- scale, Higgs and top
def sm(m, mt=172.60, mh=125.13, a3=.1180):
    """g1 (norm 5/3), g2, g3, y_t, lambda of the Standard Model at m"""
    from high_scale_higgs import standard
    return standard(mt, mh, a3)(math.log(m))


def inv(m):
    """1/alpha of hypercharge, weak, colour at m"""
    z = sm(m)
    return np.array([4 * math.pi / (.6 * z[0]**2), 4 * math.pi / z[1]**2, 4 * math.pi / z[2]**2])


BS = np.array([-11., -1., 3.])                       # slopes of 1/alpha * 2 pi with superpartners


SIZE_OF_FORCE = [8]                                  # C of the pure hidden force: 8 for SO(10), 6 for SO(8)


def brake(y, f=1.):
    return f * 1.1e18 * math.sqrt(y) * math.exp(-PI2 * y / SIZE_OF_FORCE[0])


def string(y):
    return 5.27e17 * math.sqrt(4 * math.pi / y)


def least(k, f=1.):
    """1/alpha at the string when only hypercharge is asked, minimal matter; scale m"""
    y = brentq(lambda y: (inv(brake(y, f))[0] + BS[0] * math.log(string(y) / brake(y, f)) / PI2) / k - y, 8, 38)
    return y, brake(y, f)


def higgs(m, tanb=1., mt=172.60, a3=.1180, x=0.):
    from high_scale_higgs import boundary
    f = lambda h: (lambda z: z[4] - boundary(z, tanb, x))(sm(m, mt, h, a3))     # noqa: E731
    return brentq(f, 80, 220, xtol=1e-3)


def top_down(m, y, start, near):
    """y_top at m when it is start at the string and the forces meet there at 1/alpha = y; near: the extra pairs weigh all near the string (True) or all m (False)"""
    M, lo = string(y), inv(m)
    hi = np.array([least_k * y for least_k in (K[0], 1, 1)])
    T = math.log(M / m)
    mid = lo + BS * T / PI2

    def rhs(t, w):
        u = (t - math.log(m)) / T
        a = mid + (lo - mid) * (1 - u) if near else lo + (hi - lo) * u
        g = 4 * math.pi / a
        return [w[0] / (16 * math.pi**2) * (6 * w[0]**2 - 16 / 3 * g[2] - 3 * g[1] - 13 / 9 * g[0])]
    return float(solve_ivp(rhs, (math.log(M), math.log(m)), [start], rtol=1e-8).y[0, -1])


K = [49 / 24]


def world():
    for k in KY:
        K[0] = k
        y, m = least(k)
        a, b = least(k, .2)[1], least(k, 5.)[1]
        T = math.log(string(y) / m)
        miss = (inv(m) + BS * T / PI2) / np.array([k, 1, 1])
        print(f"k_Y {k:.3f}  1/alpha {y:.1f}  m {m:.1e} ({a:.0e} to {b:.0e})")
        print("   Higgs mass, equal values, measured top:", f"{higgs(m):.1f} ({higgs(a):.1f} to {higgs(b):.1f}); top +-0.27: {higgs(m, mt=172.87) - higgs(m):+.2f}; colour +-0.0009: {higgs(m, a3=.1189) - higgs(m):+.2f}; stop mixing up to largest: {higgs(m, x=6.) - higgs(m):+.1f}")
        print("   ratio of values 1.2, 1.5, 2, 3, 10:", *(f"{higgs(m, t):.1f}" for t in (1.2, 1.5, 2, 3, 10)))
        print("   1/alpha at the string (hypercharge / k_Y, weak, colour), minimal matter:", miss.round(1), " missing: weak", round(miss[1] - y, 1), "colour", round(miss[2] - y, 1), " as a slope at m:", (PI2 * (miss[1:] - y) / T).round(1))
        for nm, c in (("g", 1.), ("sqrt2 g", math.sqrt(2))):
            for near in (True, False):
                s = c * math.sqrt(4 * math.pi / y)
                w = top_down(m, y, s, near) / math.sqrt(2)
                try:
                    mt = brentq(lambda q, w=w: sm(m, q, 125.13)[3] - w, 100, 230)
                    h = higgs(m, mt=mt)
                    print(f"   top = {nm:7s} at the string, extras near {'the string' if near else 'm':10s}: light top coupling at m {w:.3f} (measured {sm(m)[3]:.3f}) -> top {mt:.1f}, Higgs {h:.1f}")
                except ValueError as e:
                    print(f"   top = {nm} near {near}: light coupling at m {w:.3f} (measured {sm(m)[3]:.3f}); no solution: {e}")


# ---------------------------------------------------------------- the three forces with the matter of the string
def pairs(r):
    """vector pairs beyond three families and one Higgs pair: {(species, |6Y|...): number}, and what is left alone"""
    n = collections.Counter({(k, q): c for k, q, c in r["species"]})
    for k, c in FAM.items():
        n[k] -= c
    out, alone, seen = {}, {}, set()
    for (s, q) in list(n):
        if (s, q) in seen:
            continue
        c = (CONJ[s], -q + 0.)
        seen |= {(s, q), c}
        a, b = n[s, q], n[c]
        if c == (s, q):
            out[s, q] = a / 2
            continue
        if a != b:
            alone[s, q] = a - b
        name = (s, q) if s in SIZE and (s not in "21" or q > 0) else c
        out[name] = min(a, b)
    return {k: v for k, v in out.items() if v}, alone


def slope(k):
    """what one pair adds to (b_Y, b_2, b_3)"""
    n, d, t = SIZE[k[0]]
    return np.array([2 * n * (k[1] / 6)**2, d, t])


def join(P, k, y, f=1., keep=()):
    """least largest miss of the three 1/alpha at the string; X = sum of log(M / mass) of each species"""
    m, M = brake(y, f), string(y)
    T = math.log(M / m)
    if T <= 0 or m < 1e3:
        return None
    lo = inv(m) + BS * T / PI2
    names = [p for p in P if p not in keep]
    S = np.array([slope(p) for p in names]).reshape(-1, 3)
    n = len(names)
    w = 1 / np.array([k, 1, 1])
    A = np.vstack([np.c_[-(S * w).T / PI2, -np.ones(3)], np.c_[(S * w).T / PI2, -np.ones(3)]])
    b = np.r_[y - lo * w, lo * w - y]
    q = linprog(np.r_[np.zeros(n), 1], A_ub=A, b_ub=b, bounds=[(0, P[p] * T) for p in names] + [(0, None)], method="highs")
    return q.fun, dict(zip(names, (q.x[:-1] / T).round(2).tolist(), strict=True)), m


def forces(path):
    from high_scale_higgs import boundary  # noqa: F401
    R = json.load(open(path))
    ys = np.arange(12, 38.1, .25)
    for r in R:
        if r["kY"] > 3.7:
            continue
        P, alone = pairs(r)
        whole = {p for p in P if p in {("Q", 1.), ("3", -2.), ("3", 4.), ("2", 3.), ("1", 6.)}}
        res = [(y, join(P, r["kY"], y)) for y in ys]
        ok = [(y, q) for y, q in res if q and q[0] < .5]
        best = min((q[0], y, q[2]) for y, q in res if q)
        w = min((q[0], y, q[2]) for y in ys if (q := join({p: P[p] for p in whole}, r["kY"], y)))
        print(*r["V"], f" k_Y {r['kY']:.3f}  up {r['up']}  pairs", " ".join(f"{a}({q:g}/6):{c:g}" for (a, q), c in sorted(P.items())), " alone", alone)
        print(f"     whole charges only: miss {w[0]:.1f} at m {w[2]:.0e};  all: miss {best[0]:.2f} at m {best[2]:.0e};", f"joined within 0.5 for m {ok[-1][1][2]:.0e} to {ok[0][1][2]:.0e} GeV" if ok else "never joined within 0.5")
        if ok:
            y, q = ok[-1]
            print("     lowest m: pairs needed at mass m (or more, heavier):", {f"{a}({z:g}/6)": v for (a, z), v in q[1].items() if v}, " 1/alpha", y)


def fine(path):
    """the readings that join with k_Y below 2.6: lowest and highest m, for the brake as it is and times 1/5 and 5; what limits; Higgs mass there"""
    R = json.load(open(path))
    for r in R:
        if r["kY"] < 2.6:
            P, _ = pairs(r)
            print(*r["V"], f" k_Y {r['kY']:.3f}")
            for f in (1., .2, 5.):
                for lim in (.5, .05):
                    ok = [(y, q) for y in np.arange(12, 30, .1) if (q := join(P, r["kY"], y, f)) and q[0] < lim]
                    if ok:
                        y, q = ok[-1]
                        print(f"   brake x {f:g}, miss below {lim}: m {q[2]:.1e} to {ok[0][1][2]:.0e} GeV; at the lowest 1/alpha {y:.1f}, Higgs for equal values {higgs(q[2]):.1f}, pairs at m", {f"{a}({z:g}/6)": v for (a, z), v in q[1].items() if v})
                    else:
                        print(f"   brake x {f:g}, miss below {lim}: never")
            q = {p: c for p, c in P.items() if abs(slope(p)[1:]).sum()}
            print("   coloured or weak pairs", len(q), "kinds,", sum(q.values()), "pairs")
            for p in q:
                w = min((z[0], z[2]) for y in np.arange(15, 30, .25) if (z := join({k: c for k, c in P.items() if k != p}, r["kY"], y)))
                print(f"      without {p[0]}({p[1]:g}/6): least miss {w[0]:.2f} at m {w[1]:.0e}")


def higher(path):
    """top beyond first order in the readings with k_Y below 2.6: Q u H_u with n neutral fields; exact charges, then the right-moving rule; first-order masses of the extra pairs"""
    from nosusy_z3_class import algebra
    from sixth_susy_engine import chirals, gauge, left  # noqa: F401
    from sixth_susy_yukawa import Model, pick, ranks
    for r in json.load(open(path)):
        if r["kY"] > 2.6:
            continue
        M = None
        for i, (a, _) in enumerate(algebra(gauge(left("E6E6E6A2A2"), r["V"]))):
            for j, (b, _) in enumerate(algebra(gauge(left("E6E6E6A2A2"), r["V"]))):
                if a == "A2" and b == "A1" and r["c"] == i and r["w"] == j:
                    M = Model("e6", r["V"], i, j, r["Y"])
        A, B, H, N = (M.at[x] for x in ("Q+", "u", "Hu-", "N"))
        print(*r["V"], f" k_Y {r['kY']:.3f}  Q {len(A)} u {len(B)} Hu {len(H)} neutral {len(N)}")
        key = lambda x: (np.round(x * 72) + 0.).astype(int)                          # noqa: E731
        base = [(a, b, h) for a in A for b in B for h in H]
        PN = key(M.P[N])
        one = collections.defaultdict(list)
        for i, x in enumerate(PN):
            one[tuple(x.tolist())].append(i)
        two = collections.defaultdict(list)
        for i in range(len(N)):
            for j in range(i, len(N)):
                two[tuple((PN[i] + PN[j]).tolist())].append((i, j))
        for n in (1, 2, 3, 4):
            left0, right, seen, rule, size = 0, 0, collections.defaultdict(set), collections.Counter(), collections.defaultdict(lambda: collections.defaultdict(list))
            for a, b, h in base:
                want = -key(M.P[a] + M.P[b] + M.P[h])
                if n == 1:
                    hit = [(i,) for i in one[tuple(want.tolist())]] if tuple(want.tolist()) in one else []
                elif n == 2:
                    hit = two.get(tuple(want.tolist()), [])
                elif n == 3:
                    hit = {tuple(sorted((*p, i))) for i in range(len(N)) for p in two.get(tuple((want - PN[i]).tolist()), [])}
                else:
                    hit = {tuple(sorted((*p, *q))) for k, q2 in two.items() for p in two.get(tuple((want - np.array(k)).tolist()), []) for q in q2} if len(two) < 5000 else []
                left0 += len(hit)
                for t in hit:
                    f = [a, b, h, *(N[i] for i in t)]
                    s, z = int(M.K[f].sum()), M.h[f].sum(0) - 1
                    kk = M.k[f].sum(0)
                    ok = s % 6 == 0 and abs(z - np.round(z)).max() < 1e-4 and abs(np.round(z)).sum() <= n and (int(abs(np.round(z)).sum()) - n) % 2 == 0 and kk @ kk < 2 * n * n + 1e-4
                    if n == 1:
                        ok = ok and abs(kk @ kk - 2) < 1e-4
                    if ok:
                        right += 1
                        seen["".join(sorted("U" if M.K[x] == 0 else str(M.K[x]) for x in f[:3])) + "+" + "".join(sorted("U" if M.K[x] == 0 else str(M.K[x]) for x in f[3:]))].add((a, b))
                    if ok and n == 1:
                        U = [x for x in f[:3] if M.K[x] == 0]
                        tw = tuple(sorted(int(M.K[x]) for x in f if M.K[x]))
                        pl = 1 + int(np.argmax(M.h[U[0]])) if len(U) == 1 else 0
                        nu = {(1, 2, 3): 4.878 if pl < 3 else 0., (2, 2, 2): 3.872}.get(tw, float("nan")) / math.sqrt(6)
                        rule[tw, "unturned field is", next(nm for nm, x in zip(("Q", "u", "Hu"), (a, b, h), strict=True) if M.K[x] == 0), "plane", pl, "number", round(nu, 3)] += 1
                        size[int(h)][int(t[0])].append((int(np.flatnonzero(A == a)[0]), int(np.flatnonzero(B == b)[0]), nu))
            print(f"   with {n} neutral: allowed by the charges {left0}, also by the right-moving rule {right}", {k: len(v) for k, v in seen.items()}, flush=True)
            if n == 1 and right:
                for k, c in rule.items():
                    print("     ", c, "products", *k)
                rng = np.random.default_rng(1)
                for h, q in size.items():
                    def mat(v, q=q):
                        m = np.zeros((len(A), len(B)))
                        for x, y in zip(q, v, strict=True):
                            for i, j, nu in q[x]:
                                m[i, j] += y * nu
                        return m
                    r_ = np.linalg.matrix_rank(mat(rng.normal(size=len(q))), tol=1e-7)
                    print(f"      Higgs {h} (sector T{M.K[h]}): {len(q)} neutral fields, up quarks with mass {r_}, neutral fields per pair (Q, u)", sorted(collections.Counter((i, j) for x in q.values() for i, j, _ in x).values()))
                k = r["kY"]
                for y in (22.0, 23.1) if k < 2.1 else (21.5, 22.0):
                    K[0], m = k, brake(y)
                    g = math.sqrt(4 * math.pi / y)
                    need = [brentq(lambda c, z=z: top_down(m, y, c * g, z) - math.sqrt(2) * sm(m)[3], .2, 3) for z in (True, False)]
                    print(f"      m {m:.1e}: measured top with equal Higgs values asks y_top / g at the string {need[0]:.2f} (pairs near the string) to {need[1]:.2f} (pairs at m)")
            if right:
                break
        P, _ = pairs(r)
        for nm, p, q in (("3(1/6)", ((1, 0), 0, 1), ((-1, 0), 0, -1)), ("2(0/6)", ((0, 0), 1, 0), ((0, 0), -1, 0)), ("3(-2/6)", ((1, 0), 0, -2), ((-1, 0), 0, 2)), ("Q(1/6)", ((1, 0), 1, 1), ((-1, 0), -1, -1)), ("2(3/6)", ((0, 0), -1, 3), ((0, 0), 1, -3))):
            a, b = pick(M.P, M.c, M.w, M.Y, p), pick(M.P, M.c, M.w, M.Y, q)
            if len(a) and len(b):
                k = ranks(M.cubic(a, b, N), len(a), len(b), len(N))[0]
                print(f"   first-order masses of {nm}: rank {k} of {min(len(a), len(b))}")
                name = next(x for x in P if x[0] == nm[0] and x[1] in (q[2], p[2]))
                P[name] -= k / 2 if nm == "2(0/6)" else k
        P = {x: c for x, c in P.items() if c > 0}
        w = min((z[0], y, z[2], tuple((k, v) for k, v in z[1].items() if v)) for y in np.arange(12, 30, .1) if (z := join(P, r["kY"], y)))
        ok = [z[2] for y in np.arange(12, 30, .1) if (z := join(P, r["kY"], y)) and z[0] < .5]
        print("   pairs without a first-order mass:", {f"{x}({y:g}/6)": c for (x, y), c in P.items() if x != "1"}, f" least miss {w[0]:.2f} at m {w[2]:.0e}", w[3], f" within 0.5: m {ok[-1]:.0e} to {ok[0]:.0e}" if ok else " never within 0.5")


def m72(path):
    import sixth_lattices_tests as T
    from sixth_susy_scan import numbers
    SIZE_OF_FORCE[0] = 6
    for name, V, k, keep in (("M72", (17, 0, 78, 54, 95, 1), 13 / 6, (1, 4, 0)), ("M73", (17, 0, 65, 98, 41, 1), 5 / 3, None)):
        for q in T.read(path):
            if q["V"] != V or abs(q["kY"] - k) > 1e-3 or not q["up"] or keep and (q["xu"], q["xd"], q["xe"]) != keep:
                continue
            M = T.model("d4", q)
            n = numbers(M.P, M.c, M.w, M.Y)
            P, alone = pairs({"species": [[a, b, c] for (a, b), c in n.items()]})
            sect = lambda i: f"T{M.K[i]}" if M.K[i] else f"U{1 + int(np.argmax(M.h[i]))}"      # noqa: E731
            U, L_ = M.at["Hu-"], M.at["L+"]
            print(f"{name} {V} k_Y {k:.3f}  coloured and weak pairs", {f"{a}({b:g}/6)": c for (a, b), c in P.items() if a != "1"}, "alone", alone, " neutral", len(M.at["N"]))
            print("   sectors of H_u", collections.Counter(map(sect, U)), " of L and H_d", collections.Counter(map(sect, L_)), " opposite pairs", sum(bool(np.abs(M.P[i] + M.P[j]).max() < 1e-6) for i in U for j in L_))
            print("   first-order tops (Q, u, H_u):", [(f"Q{i}:{sect(M.at['Q+'][i])}", f"u{j}:{sect(M.at['u'][j])}", f"H{h}:{sect(U[h])}") for i, j, h in M.cubic(M.at["Q+"], M.at["u"], U)])
            y, m = least(k)
            print(f"   hypercharge alone: m {m:.1e} ({least(k, .2)[1]:.0e} to {least(k, 5.)[1]:.0e}), 1/alpha {y:.1f}, Higgs for equal values {higgs(m):.1f}")
            for f in (.2, 1., 5.):
                r = [(z[0], y, z[2], z[1]) for y in np.arange(10, 30, .05) if (z := join(P, k, y, f))]
                b, ok = min(r, key=lambda z: (round(z[0], 2), z[2])), [z for z in r if z[0] < .5]
                span = f"below 0.5 for m {ok[-1][2]:.1e} to {ok[0][2]:.1e}" if ok else "never below 0.5"
                e = ok[-1] if ok else b
                y, m = e[1:3]
                print(f"   brake x {f:g}: least miss {b[0]:.2f} at m {b[2]:.1e}, 1/alpha {b[1]:.1f}; {span}; pairs at m", {f"{a}({z:g}/6)": v for (a, z), v in e[3].items() if v and a != "1"})
                print(f"      at m {m:.1e}: Higgs, ratio of values 1, 1.1, 1.2, 1.3, 1.5, 2, 5:", *(f"{higgs(m, t):.1f}" for t in (1, 1.1, 1.2, 1.3, 1.5, 2, 5)), f"; top +-0.27: {higgs(m, mt=172.87) - higgs(m):+.2f}, colour +-0.0009: {higgs(m, a3=.1189) - higgs(m):+.2f}, largest stop mixing {higgs(m, x=6.) - higgs(m):+.1f}")
                K[0] = k
                g = math.sqrt(4 * math.pi / y)
                for near in (True, False):
                    w = top_down(m, y, g, near)
                    out = []
                    for t in (1., 1.2, 1.5, 2., 5.):
                        z = w * t / math.sqrt(1 + t * t)
                        try:
                            mt = brentq(lambda q: sm(m, q)[3] - z, 100, 230)
                            out.append(f"{t:g}: {mt:.0f}, {higgs(m, t, mt=mt):.0f}")
                        except ValueError:
                            out.append(f"{t:g}: none")
                    s = [brentq(lambda c: top_down(m, y, c * g, near) * t / math.sqrt(1 + t * t) - sm(m)[3], .05, 5) for t in (1., 1.2)]
                    print(f"      top = g = {g:.2f}, pairs near {'string' if near else 'm'}: y_top at m {w:.3f}; ratio: top, Higgs:", "; ".join(out), f"; share of the two Higgs of the top inside the light one, ratio 1 and 1.2: {s[0]:.2f}, {s[1]:.2f}")


def ratio(which=""):
    """one loop: m_u^2 falls by the top; equal masses m0 at the string for the scalars; gauginos r m0; A = 0"""
    k = K[0]
    y, m = least(k)
    if which:                                       # M72: C = 6, k_Y = 13/6, 1/alpha 18.7
        SIZE_OF_FORCE[0], k, y = 6, 13 / 6, 18.7
        m = brake(y)
    M, lo = string(y), inv(m)
    T = math.log(M / m)
    print(f"m {m:.1e}; ratio of values that gives 125.13:", *(f"stop mixing {x:g}: {brentq(lambda t: higgs(m, t, x=x) - 125.13, 1, 5):.2f}" if higgs(m, 1., x=x) < 125.13 else f"stop mixing {x:g}: none" for x in (0., 6.)))
    yt = sm(m)[3] * math.sqrt(2)
    for near in (True, False):
        up = lo + BS * T / PI2 if near else np.array([k * y, y, y])
        for r in (0., 1.):
            def rhs(t, w, up=up, r=r):
                u = (t - math.log(m)) / T
                a = lo + (up - lo) * u
                g = 4 * math.pi / a
                Y, mu, mq, ms, A = w
                G = r * up / a
                X = 2 * Y * Y * (mu + mq + ms + A * A)
                L = 1 / (16 * math.pi**2)
                return [Y * L * (6 * Y * Y - 16 / 3 * g[2] - 3 * g[1] - 13 / 9 * g[0]), L * (3 * X - 6 * g[1] * G[1]**2 - 2 * g[0] * G[0]**2),
                        L * (X - 32 / 3 * g[2] * G[2]**2 - 6 * g[1] * G[1]**2 - 2 / 9 * g[0] * G[0]**2), L * (2 * X - 32 / 3 * g[2] * G[2]**2 - 32 / 9 * g[0] * G[0]**2),
                        L * (12 * Y * Y * A + 32 / 3 * g[2] * G[2] + 6 * g[1] * G[1] + 26 / 9 * g[0] * G[0])]
            s = brentq(lambda q, rhs=rhs: solve_ivp(rhs, (math.log(M), math.log(m)), [q, 1, 1, 1, 0], rtol=1e-8).y[0, -1] - yt, .05, 3)
            e = solve_ivp(rhs, (math.log(M), math.log(m)), [s, 1, 1, 1, 0], rtol=1e-8).y[:, -1]
            md = 1 + (_gaug(lo, up, T, r) if r else 0)
            out = []
            for mu2 in (0., 1., 4.):
                d, u = md + mu2, e[1] + mu2
                out.append(f"{math.sqrt(d / u):.2f} -> Higgs {higgs(m, math.sqrt(d / u)):.1f}" if u > 0 and d >= u else "none")
            print(f"measured top, extras near {'string' if near else 'm'}, gaugino/scalar {r:g}: y_top at the string / g = {s / math.sqrt(4 * math.pi / y):.2f}; m_u^2 {e[1]:.2f}, m_d^2 {md:.2f}; ratio of values for higgsino^2 0, 1, 4:", "; ".join(out))


def _gaug(lo, up, T, r):
    """growth of m_d^2 by the gauginos (no bottom, no tau)"""
    n, L, s = 2000, 1 / (16 * math.pi**2), 0.
    for i in range(n):
        a = lo + (up - lo) * (i + .5) / n
        g, G = 4 * math.pi / a, r * up / a
        s += L * (6 * g[1] * G[1]**2 + 2 * g[0] * G[0]**2) * T / n
    return s


if __name__ == "__main__":
    print("==", sys.argv[1], flush=True)
    dict(list=lst, world=world, forces=forces, ratio=ratio, fine=fine, higher=higher, m72=m72)[sys.argv[1]](*sys.argv[2:])
