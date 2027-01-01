# ruff: noqa: E501, E731, E741
"""build-quiet: strings without superpartners and without massless scalars in the sector of the division (report build-quiet.md).  Run from the root; needs local/nolock/good*.pkl

right            : massless right-moving states of the division by turned sector
count CLOCK      : the clean strings of build-nolock: massless scalars of the division in each (goes on where it stopped)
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


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
