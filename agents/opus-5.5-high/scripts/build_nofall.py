# ruff: noqa: E501, E731, E741
"""build-nofall: strings without superpartners and without massless scalars in the sector of the division (report build-nofall.md).  Run from the root; needs local/nolock/good*.pkl

right            : massless right-moving states of the division by turned sector
count CLOCK      : the clean strings of build-nolock: massless scalars of the division in each (goes on where it stopped)
who ONLY CLOCK   : lock, right-handed force, blind half charges and the charges of those scalars
flipped PATH     : the same count for the flipped strings of build-onesix (needs build_onesix.py on the path)
mirror KINDS SEEDS WALL LAM TRIES EIGHT : fall of 9:0 with its two SU(2) exchanged
bound K:NUM ...  : pairs that fall alone and least sum of K phi^2 over D = F = 0 directions, closed integer programme
ours K:NUM ...   : families, pairs, forces with free masses, signs of the scalars
bound and ours need build_choose.py (branch build-nosusytop, 853d67b8) on the path
"""
import collections
import pickle
import sys
import time

import numpy as np
from build_nolock import RT, D, Gate, Mother, NoSusy, Place, whole

C = collections.Counter


def right():
    for (a, c), R in sorted(RT[0].items()):
        print("turned sector", a, "division" if c else "ordinary", dict(C(x[0] for x in R)), "classes", dict(C((x[0], x[1]) for x in R)))


def division(s, kinds=("s",)):
    """number of real massless states of the division sector by kind and turned sector; same projection as NoSusy.spectrum"""
    out = C()
    for (a, c), R in RT[0].items():
        if not c:
            continue
        aa = a if a < 4 else a - 6
        for b in (0, 1):
            memo = {}
            for (kind, cl, g, h), m in C((x[0], x[1], round(x[2], 6), round(x[3], 6)) for x in R).items():
                if kind not in kinds:
                    continue
                if cl not in memo:
                    memo[cl] = s.join(aa, b, 1, cl, 2., False)[1]
                q = memo[cl]
                if len(q):
                    out[kind, a] += m * int(whole(s.phases(aa, b, 1, q, g, h)).all(1).sum())
    return +out


def count(clock="100"):
    t0, keep = time.time(), "local/quiet_count.pkl"
    try:
        res = pickle.load(open(keep, "rb"))
    except FileNotFoundError:
        res = {}
    total = 0
    for k in range(20):
        try:
            G = pickle.load(open(D + f"good{k}.pkl", "rb"))
        except FileNotFoundError:
            continue
        total += len(G)
        M = None
        for num, (_row, d, e, _three, lk) in enumerate(G):
            if (k, num) in res or time.time() - t0 > float(clock):
                continue
            M = M or Mother(k)
            res[k, num] = bool(lk), division(NoSusy(M, d, *e))
    pickle.dump(res, open(keep, "wb"))
    print("strings", total, "done", len(res), round(time.time() - t0), "s")
    print("scalars of the division, all:", sorted(C(sum(v.values()) for _, v in res.values()).items()))
    print("with the lock:", sorted(C(sum(v.values()) for lk, v in res.values() if lk).items()))
    print("none:", [(k, lk) for k, (lk, v) in res.items() if not v][:40])
    print("turned sectors that bring them", C(a for _, v in res.values() for _, a in v))


def flipped(path="local/nolock/flip_9.pkl"):
    """the 13 flipped SU(5) x SU(8) strings of build-onesix (script of that branch): scalars of the division and whom they touch"""
    from build_onesix import bare, five, once
    M, n = bare(9), 0
    for a, (d, e, sel) in pickle.load(open(path, "rb")).items():
        if set(a[1]) != {3} or not a[2]:
            continue
        s = once(NoSusy(M, d, e))
        p = Place(s, sel)
        div = s.out["s"][2][:, 2] == 1
        b = five(s, p, p.b)
        print("S", n, a[0], "scalars", len(div), "of the division", dict(division(s)), sum(division(s).values()) == div.sum(), {"x".join(q): int(div[v].sum()) for q, v in sorted(b.items()) if div[v].any()})
        n += 1


def who(only="", clock="100"):
    """strings with the lock and the right-handed force: names of the scalars of the division under SU(4) x SU(2)L x SU(2)R x hidden; classes: weak = touches SU(2)L, colour = touches SU(4)"""
    from build_sister import conditions, lock, readings
    t0, keep = time.time(), "local/quiet_who.pkl"
    try:
        res = pickle.load(open(keep, "rb"))
    except FileNotFoundError:
        res = {}
    want = {int(x) for x in only.split(",") if x}
    for k in range(20):
        if want and k not in want:
            continue
        try:
            G = pickle.load(open(D + f"good{k}.pkl", "rb"))
        except FileNotFoundError:
            continue
        M = None
        for num, (_row, d, e, three, lk) in enumerate(G):
            if not lk or (k, num) in res or time.time() - t0 > float(clock):
                continue
            M = M or Mother(k)
            s = NoSusy(M, d, *e).spectrum()
            R, out = readings(s), []
            for w, v in enumerate(three):
                if "A7@2" not in lock(s, R[v][2]):
                    continue
                p = Place(s, R[v])
                try:
                    g = Gate(p, 2).order()
                except StopIteration:
                    continue
                val = conditions(g, p.tops())[0]
                div = s.out["s"][2][:, 2] == 1
                assert len(div) == len(p.b)
                up = (p.b @ g.all.T > -1e-6).all(1)
                nm = C((bool(div[i]), g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist()))) for i in np.flatnonzero(up))
                out.append((w, val["eights blind"], val["S6"], val["tops"], nm, int(div.sum())))
            res[k, num] = out
    pickle.dump(res, open(keep, "wb"))
    n, left = C(), 0
    for k in range(20):
        for num, x in enumerate(pickle.load(open(D + f"good{k}.pkl", "rb")) if k in range(20) else ()):
            left += bool(x[4]) and (k, num) not in res
    print("done", len(res), "left", left, round(time.time() - t0), "s")
    seen = {}
    for (k, num), out in res.items():
        n["lock"] += 1
        if not out:
            continue
        n["right-handed force"] += 1
        best = []
        for w, blind, s6, _t, nm, tot in out:
            dv = {q: c for (z, q), c in nm.items() if z}
            first = lambda q: q.split(";")[0].strip("(")
            col = any(first(q).split(",")[0] != "1" for q in dv)
            weak = any(first(q).split(",")[1] != "1" for q in dv)
            best.append((blind, not weak, not col, w, tot, s6, dv))
        n["blind"] += any(x[0] for x in best)
        for q, f in (("no weak scalar of the division", lambda x: x[1]), ("no coloured scalar of the division", lambda x: x[2]), ("neither", lambda x: x[1] and x[2]), ("blind and no weak", lambda x: x[0] and x[1]), ("blind and neither", lambda x: x[0] and x[1] and x[2])):
            n[q] += any(f(x) for x in best)
        x = max(best, key=lambda x: (x[0], x[1] + x[2]))
        seen.setdefault((k, str(x[:3]), x[4], str(sorted(x[6].items()))), []).append(num)
    for q, v in n.items():
        print("   ", v, q)
    for (k, fl, tot, dv), nums in sorted(seen.items()):
        print(k, nums[:6], len(nums), "(blind, no weak, no colour)", fl, "scalars", tot, dv)


def masses(O, f, c, free):
    """mass^2 / g^2 (tree + one loop) of the fields outside FREE around (f, c): lowest eigenvalues by kind, from differences of the gradient (real and imaginary parts)"""
    names = np.array([O.V.name(i) for i in range(O.n)]).astype(str)
    rest = np.setdiff1d(np.arange(O.n), free)
    k, h = len(rest), 1e-4
    M = np.zeros((2 * k, 2 * k))
    for a, i in enumerate(rest):
        for b, z in enumerate((1, 1j)):
            x = f.copy()
            x[i] += h * z
            y = f.copy()
            y[i] -= h * z
            g = (O.value(x, c)[1] - O.value(y, c)[1])[rest] / (2 * h)
            M[:, a + b * k] = np.r_[g.real, g.imag]
    out = {}
    for m in sorted(set(names[rest])):
        s = np.flatnonzero(np.tile(names[rest], 2) == m)
        out[m] = np.linalg.eigvalsh((M + M.T)[np.ix_(s, s)] / 2).round(3)[:8].tolist()
    w, v = np.linalg.eigh((M + M.T) / 2)
    return out, w[:12].round(3).tolist(), [C(np.tile(names[rest], 2)[np.argsort(-np.abs(v[:, j]))[:6]]) for j in range(3)]


def mirror(kinds="neutral,(4,2,1),(4b,2,1)", seeds="0", wall="0.3", lam="1", tries="200", eight="1"):
    """9:0 read with the two SU(2) exchanged: free = the neutral fields, the partners of the right-handed neutrinos (old (4,2,1)) and the scalars of the division; then the masses of all the rest"""
    import re

    from build_own import Own, report
    want = re.findall(r"neutral|\([^)]*\)", kinds)
    for sd in map(int, seeds.split(",")):
        t0 = time.time()
        O = Own(seed=sd, lam=float(lam))
        O.eight = eight == "1"
        V, rng = O.V, np.random.default_rng(sd + 31)
        names = np.array([V.name(i) for i in range(O.n)]).astype(str)
        if sd == int(seeds.split(",")[0]):
            print("kinds", dict(C(names)))
        ok = np.zeros(O.n, bool)
        for w in want:
            ok |= V.neutral if w == "neutral" else np.array([x.startswith(w[:-1]) for x in names])
        free = np.flatnonzero(ok)
        f, c = np.zeros(O.n, complex), .1 * (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) * O.eight
        f[free] = .1 * (rng.normal(size=len(free)) + 1j * rng.normal(size=len(free)))
        f, c, v, n = O.settle(free, f, c, wall=float(wall), tries=int(tries))
        report(O, f, c, f"draw {sd}, free {len(free)}: V / g^2 = {v:.4f}, steps {n}, {time.time() - t0:.0f} s")
        on = [i for i in free if abs(f[i])**2 > 1e-3 and not V.neutral[i]]
        q4 = {tuple(np.round(V.g.C @ V.p.b[V.F[i]]).astype(int).tolist()) for i in on}
        print("    weights of SU(4) that are on", q4)
        m = masses(O, f, c, free)
        print("    lowest masses^2 of the rest", m[0], "| together", m[1], m[2], f"{time.time() - t0:.0f} s", flush=True)
        pickle.dump((f, c, v), open(f"local/quiet_mirror_{sd}_{len(free)}_{eight}.pkl", "wb"))


def bound(*names):
    """for every multiplet of the division, least sum K u over the neutral fields with D = 0 and sum u = 1: strict lower limit without F, and closed search (mixed integer program) with no two fields of one product of three; cancellations between products are not covered.  Needs build_choose.py (branch build-nosusytop)"""
    from build_choose import Rule, place, quartic
    from scipy.optimize import Bounds, LinearConstraint, linprog, milp
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        t0 = time.time()
        s, pl = place(*nm.split(":"))
        Q = Rule(s)
        comp = connected_components(Q.root)[1]
        ch = np.round(2 * Q.p @ pl.S.T).astype(int)
        r8 = next(r for x, r, w in s.G if x == "A7" and w == 2)
        N = np.flatnonzero((ch == 0).all(1) & (np.abs(Q.p @ r8.T).max(1) < 1e-6) & (Q.hand == 6))
        low, k0, ex, closed, alone = [], [], C(), [], 0
        n = len(N)
        I, J = np.nonzero(np.triu(Q.N[np.ix_(N, N)] > 0, 1))
        ban = np.zeros((len(I), 2 * n))
        ban[np.arange(len(I)), n + I] = ban[np.arange(len(I)), n + J] = 1
        cons = [LinearConstraint(np.hstack([np.vstack([Q.p[N].T, np.ones(n)]), np.zeros((34, n))]), np.r_[np.zeros(33), 1] - 1e-9, np.r_[np.zeros(33), 1] + 1e-9), LinearConstraint(np.hstack([np.eye(n), -np.eye(n)]), -np.inf, 0), LinearConstraint(ban, -np.inf, 1)]
        for c in sorted({comp[i] for i in np.flatnonzero(Q.hand == 0)}):
            v = np.flatnonzero(comp == c)
            if comp[Q.conj[v[0]]] < c:
                continue
            K = Q.contact(v[0], N)
            alone += sum(int((Q.contact(i, N) < -(2 * max(quartic(Q, v), 0))**.5 - 1e-6).sum()) for i in (v if len(v) <= 2 else v[[0, -1]]))
            E = K - Q.p[N] @ Q.p[v[0]] / 2
            ex.update(E.round(3).tolist())
            r = linprog(K, A_eq=np.vstack([Q.p[N].T, np.ones(len(N))]), b_eq=np.r_[np.zeros(33), 1], method="highs")
            low.append(round(float(r.fun), 4) + 0.)
            if r.fun < -1e-6:
                z = milp(np.r_[K, np.zeros(n)], constraints=cons, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, 1), options=dict(time_limit=20))
                closed.append((z.status, None if z.x is None else round(float(z.fun), 4) + 0., round(float(z.mip_dual_bound), 4) + 0. if z.mip_dual_bound is not None else None))
            k0.append(round(float(K.min()), 3))
        print(nm, "neutral", len(N), "multiplets", len(low), "| pairs that fall alone", alone, "| lower limits of sum K u:", sorted(C(low).items()), "| with F (0 = closed, value, limit):", sorted(C(closed).items(), key=str), "| least K", sorted(C(k0).items()), "| K - p.p/2, values", sorted(ex.items()), round(time.time() - t0), "s", flush=True)


def miss(n, mr=None):
    """one loop, k_Y = 5/3: least largest difference in 1 / alpha at 3e17 GeV with every pair of free mass between 1 TeV and there.  n: (colour dimension, weak dimension, 6 |Y|) -> number of pairs.  Breaking of SU(4) x SU(2)_R at the string scale"""
    from scipy.optimize import linprog
    T = {1: 0, 3: .5, 6: 2.5, 8: 3}
    sp = [(k, v) for k, v in sorted(n.items()) if v and k != (1, 1, 0)]
    b = np.array([[4 / 3 * (y / 6)**2 * c * w * .6, 4 / 3 * c * {1: 0, 2: .5, 3: 2}[w], 4 / 3 * T[c] * w] for (c, w, y), _ in sp]).T
    top = 5.27e17 * .6
    up = np.array([.6 * 127.95 * (1 - .2312), 127.95 * .2312, 1 / .118]) - np.array([41 / 10, -19 / 6, -7]) * np.log(top / 91.19) / 2 / np.pi
    lg = np.log(top / 1e3) / 2 / np.pi
    k = len(sp)
    A = np.vstack([np.c_[-b, -np.ones(3), -np.ones(3)], np.c_[b, np.ones(3), -np.ones(3)]])
    r = linprog(np.r_[np.zeros(k + 1), 1.], A_ub=A, b_ub=np.r_[-up, up], bounds=[(0, v * lg) for _, v in sp] + [(4, None), (0, None)], method="highs")
    return round(float(r.fun), 3), round(float(r.x[k]), 1), {q: round(float(x / lg), 2) for (q, _), x in zip(sp, r.x, strict=False) if x > 1e-6}


def ours(*names):
    """content under our forces, the pairs, the miss with free masses (all pairs; without the pairs that carry SU(8)), breakers and lowest scalars by the sign rule of build_choose"""
    from build_choose import Rule, place
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        s, pl = place(*nm.split(":"))
        g = Gate(pl, 2).order()
        H = g.H
        a, b, x, c = pl.S
        col = (2 * a + b) / 3, (a + 2 * b) / 3
        y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2

        def see(P, a=a, b=b, c=c, y=y, H=H):
            l = np.round(P @ np.array([a, b, c]).T).astype(int)
            up = (l >= 0).all(1)
            d = {(0, 0): 1, (1, 0): 3, (0, 1): -3, (1, 1): 8, (2, 0): 6, (0, 2): -6}
            return [(d[tuple(v[:2].tolist())], int(v[2]) + 1, round(6 * float(q @ y)) + 0, bool(np.abs(H @ q).max() > 1e-6)) for v, q in zip(l[up], P[up], strict=True)]
        n = C(see(pl.f))
        pairs, blind = C(), C()
        for (d, w, q, e), v in n.items():
            k = (-d if abs(d) in (3, 6) else d, w, -q, e)
            m = min(v, n[k]) / (1 if k != (d, w, q, e) else 2)
            if k > (d, w, q, e) or k == (d, w, q, e):
                pairs[abs(d), w, abs(q)] += m
                blind[abs(d), w, abs(q)] += 0 if e else m
        left = {k: v - n.get((-k[0] if abs(k[0]) in (3, 6) else k[0], k[1], -k[2], k[3]), 0) for k, v in n.items()}
        print(nm, "k_Y", round(2 * float(y @ y), 4), "| net fermions (colour, weak, 6Y, with SU(8))", {k: v for k, v in sorted(left.items()) if v > 0}, "| pairs", dict(pairs), "| of them without SU(8)", {k: v for k, v in blind.items() if v})
        print("    miss, 1 / alpha, pairs at work: all", miss(pairs), "| without SU(8)", miss(blind))
        Q = Rule(s)
        comp = connected_components(Q.root)[1]
        rows = []
        for q in sorted({comp[i] for i in range(len(Q.p)) if Q.hand[i] in (0, 6)}):
            v = np.flatnonzero(comp == q)
            if Q.hand[v[0]] == 0 and comp[Q.conj[v[0]]] < q:
                continue
            hi = v[(Q.p[v] @ g.all.T > -1e-6).all(1)][0]
            name = g.name(tuple(np.round(g.all @ Q.p[hi]).astype(int).tolist()))
            rows.append((round(float(Q.mass(v[0])[0]), 4), name, "ordinary" if Q.hand[v[0]] else "division", round(float(Q.p[hi] @ Q.p[Q.hand == 6].sum(0)), 1)))
        for z in sorted(rows):
            if z[1] != "(1,1,1;1)":
                print("     ", z)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
