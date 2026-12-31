#!/usr/bin/env python3
# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
"""build-m72vac, part B: can ONE size x of the values make the loose charges heavy and leave light what the forces need?  (report build-m72vac.md)

PURE (environment): folder with build_pureworld.py, build_pure53.py, build_line3.py and the lists all.txt, pure8.txt, pure53.txt (branches build-pureworld, build-pure, build-excess).
A pair whose mass takes n fields weighs M x^n.  Pairs with electric charge and neither colour nor weak force: n = the least number of fields.  Coloured or weak pairs: mass free between m and M x^n.
lists         : rows of build-pure8 and build-pure53 with exactly one up mass at first order for any one Higgs
rows          : for them, the table of n (charges, with every neutral field of D = 0 on) and the least miss of the three forces for each x
nine V1 V2 .. : the same with n = 1 for every loose pair (a bound that favours them) for the strings of build-nine31 (V = its pickles of `exam`)
m71 [PLACE]   : M71, or other places of build-nine31, with the true n
strict PLACE  : one place with nothing free: every pair at its least n, the forbidden ones at the superpartner scale, hidden matter inside the brake
hand          : largest number of loose pairs that can pass, by x
"""
import collections
import math
import os
import pathlib
import pickle
import sys
import time

import numpy as np

PURE = os.environ.get("PURE", ".")
sys.path[:0] = [str(pathlib.Path(__file__).resolve().parent), PURE]
C = collections.Counter
XS = (.01, .03, .06, .1, .2, .3, .5, .7)
SIZE = {"Q": (6, 3, 2), "3": (3, 0, 1), "2": (2, 1, 0), "1": (1, 0, 0)}


def slope(k):
    n, d, t = SIZE[k[0]]; return np.array([2 * n * (k[1] / 6)**2, d, t])


def bound(kY, cox, loose, other, x, scale=None, nu=1., wait=99):
    """loose, other: {(species, 6Y): Counter(n: pairs)}.  Least over 1/alpha of the string of the largest miss of the three forces; m = the brake of the pure force times 1/5, 1 or 5 (scale None) or free (scale "free"); wait: no light pair waits for more fields than this"""
    import build_pureworld as B
    from scipy.optimize import linprog
    L, w, best = max(-math.log(nu * x), 0.), 1 / np.array([kY, 1, 1]), (99,)
    B.SIZE_OF_FORCE[0] = cox
    O = [(s, n, c) for s, z in other.items() for n, c in z.items()]; S = np.array([slope(s) * c for s, n, c in O]).reshape(-1, 3)
    grid = [(y, None) for y in np.arange(9, 27, 1.)]
    for step in (0, 1):
        if step: grid = [(y, best[2] if scale == "free" else None) for y in best[1] + np.arange(-.9, 1., .15)] if len(best) > 1 else []        # coarse, then fine around the best
        for y, only in grid:
            for m in ([only] if only else [B.brake(y, f) for f in (.2, 1., 5.)] if scale is None else [B.brake(y, 1.)] if scale == "one" else 10.**np.arange(5, 14, 1.)):
                    T = math.log(B.string(y) / m)
                    if T < 1 or m < 1e3: continue
                    lo = INV(m) + B.BS * T / B.PI2 - sum(slope(s) * c * min(T, n * L) for s, z in loose.items() for n, c in z.items()) / B.PI2
                    A = np.vstack([np.c_[-(S * w).T / B.PI2, -np.ones(3)], np.c_[(S * w).T / B.PI2, -np.ones(3)]])
                    h = linprog(np.r_[np.zeros(len(O)), 1], A_ub=A, b_ub=np.r_[y - lo * w, lo * w - y], bounds=[(min(T, n * L), min(T, max(n, wait) * L)) for _, n, _ in O] + [(0, None)], method="highs")
                    if h.fun is not None and h.fun < best[0] - 1e-6: best = (h.fun, y, m, {(*s, n): round(v / L, 1) if L else 0 for (s, n, _), v in zip(O, h.x, strict=False) if v > min(T, n * L) + .5})
    return best


_inv = {}


def INV(m):
    import build_pureworld as B
    k = round(math.log(m), 1)
    if k not in _inv: _inv[k] = B.inv(math.exp(k))
    return _inv[k]


def tell(name, kY, cox, loose, other, scale=None, xs=XS):
    r = {x: bound(kY, cox, loose, other, x, scale) for x in xs}; six = {x: bound(kY, cox, loose, other, x, scale, wait=6) for x in xs}
    f = lambda z: {f"{a}({y:g}/6)": dict(sorted(v.items())) for (a, y), v in z.items()}
    print(name, "| loose, {n: pairs}", f(loose), "| coloured or weak", f(other))
    print("    least miss by x:", {x: round(float(v[0]), 2) for x, v in r.items()}, "| light pairs that wait for six fields at most:", {x: round(float(v[0]), 2) for x, v in six.items()}, "| scale of the best, GeV:", {x: f"{v[2]:.0e}" for x, v in six.items() if len(v) > 1}, flush=True)
    return r, six


def table(P, lab, mods, a, N, most=3):
    """pairs by kind and least number of fields (charges, sectors, H momentum): kinds a = {(species, 6Y): (I, J)}; what waits more than MOST counts as MOST + 1; a pair that no fields can pay at all stays out"""
    from build_m72vac import Products
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching as match
    T = Products(dict(Q=np.round(P * 72).astype(np.int32), K=lab[0], h=lab[1], mods=mods), N, most=most); out = {}
    for k, (I, J) in a.items():
        n = np.array([[T.least(int(i), int(j)) for j in J] for i in I]).reshape(len(I), len(J)); got, r = 0, C()
        for q in range(1, most + 1):
            z = int((match(csr_matrix(n <= q), "column") >= 0).sum()); r[q] += z - got; got = z
        r[most + 1] += min(len(I), len(J)) - got
        if k == ("2", 0.): r = C({q: v / 2 for q, v in r.items()})
        if k == ("2", 3.): q = max(q for q, v in r.items() if v); r[q] -= 1                                        # one Higgs pair stays light
        out[k] = C({q: v for q, v in r.items() if v})
    return {k: v for k, v in out.items() if k[0] == "1" and v}, {k: v for k, v in out.items() if k[0] != "1" and v}


def rows(which="", secs="55", first="0"):
    import build_pure53
    import sixth_lattices_tests as T
    from build_m72vac import alive
    build_pure53.install(); t0, seen = time.time(), {}
    for nm, tag, path, lo, hi in (("pure8 2.7", "d4", "pure8.txt", 2, 187), ("pure8 3.7", "d4", "pure8.txt", 187, 240), ("pure8 a5", "a5", "pure8.txt", 240, 247), ("pure8 a4", "a4", "pure8.txt", 247, 252), ("pure53", "x", "pure53.txt", 0, 741)):
        lines = open(pathlib.Path(PURE) / path).read().splitlines()[lo:hi]; tmp = pathlib.Path(os.environ["WORK"]) / "rows.txt"
        tmp.write_text("\n".join(lines)); R = T.read(tmp); one = [r for r in R if r["up1"] == 1]
        print("##", nm, "readings", len(R), "up masses with one Higgs", dict(C(r["up1"] for r in R)), flush=True)
        if which != "" and which != nm: continue
        for r in one:
            key = nm.split()[0], round(r["kY"], 3), tuple(r[k] for k in ("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "down", "lep", "frac", "loose"))
            if key in seen: seen[key] += 1; continue
            seen[key] = 1
            if len(seen) <= int(first): continue
            if time.time() - t0 > float(secs): print("clock at", len(seen) - 1); return
            M = T.model(tag, r); P = M.P; c, w, y = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int), np.round(6 * P @ M.Y, 2) + 0.
            a = kinds(c, w, y); N = alive(dict(P=P), M.at["N"]) if len(M.at["N"]) else []
            l, o = table(P, (M.K, np.round(M.h * 6).astype(int)), (6,), a, N)
            print(len(seen) - 1, end=" "); tell(f"{nm} {r['V']} k_Y {r['kY']:.3f} neutral {len(N)} of {len(M.at['N'])}", r["kY"], 6, l, o)


def kinds(c, w, y):
    a = {}
    for sp, z, zb, s in (("1", (0, 0), (0, 0), 0), ("3", (1, 0), (-1, 0), 0), ("2", (0, 0), (0, 0), 1), ("Q", (1, 0), (-1, 0), 1)):
        I, J = np.flatnonzero((c == z).all(1) & (w == s)), np.flatnonzero((c == zb).all(1) & (w == -s))
        for v in sorted(set(y[I]) | set(-y[J])):
            if sp in "12" and (v < 0 or v == 0 and sp == "1"): continue
            A, B = I[abs(y[I] - v) < .02], J[abs(y[J] + v) < .02]
            if len(A) and len(B): a[sp, float(v)] = A, B
    return a


COX = {"SO(8)": 6, "SU(6)": 6, "SU(5)": 5}


def nine(*paths):
    """bound with n = 1 for every loose pair, coloured and weak pairs free from n = 1"""
    best = []
    for p in paths:
        for r in pickle.load(open(p, "rb")):
            tops = max(r["tops"], default=0); lo, ot = {}, {}
            for (a, _, w, y), n in r["kinds"].items():
                sp = "Q" if a and w else "3" if a else "2" if w else "1"; k = (sp, abs(float(y)))
                if k == ("2", 0.): n = n / 2
                if k == ("2", 3.): n -= 1
                if n: (lo if sp == "1" else ot).setdefault(k, C())[1] += n
            best.append((r, tops, lo, ot, sum(slope(k)[0] * v[1] for k, v in lo.items())))
    one = [b for b in best if b[1] == 1]; print("strings and places", len(best), "with one up mass for one Higgs", len(one), "| loose weight sum 2 Y^2 of those:", dict(sorted(C(round(b[4], 1) for b in one).items())), "| of all:", dict(sorted(C(round(b[4], 1) for b in best).items())))
    seen = {}
    for r, _, lo, ot, _ in one: seen.setdefault((r["force"][0], tuple(sorted((k, v[1]) for k, v in lo.items())), tuple(sorted((k, v[1]) for k, v in ot.items()))), []).append(r["o"])
    print("different contents", len(seen))
    for (f, lo, ot), o in sorted(seen.items(), key=lambda t: sum(slope(k)[0] * n for k, n in t[0][1])):
        tell(f"{f} {len(o)} places, first {o[0]}", 5 / 3, COX[f], {k: C({1: n}) for k, n in lo}, {k: C({1: n}) for k, n in ot}, "free", (.03, .06, .1, .2, .3, .5))
    pickle.dump(best, open(pathlib.Path(os.environ["WORK"]) / "nine.pkl", "wb"))


def m71(*o):
    """PLACE = i,j,m,e,q ; several allowed"""
    for q in o or ("36,56,51,2,1",): _m71(tuple(map(int, q.split(","))))


def _m71(o):
    import build_line3 as B
    x = B.look(o, B.classes())[1]; X, lab, sm = x["X"], x["lab"], x["sm"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1; y = np.round(s * 6 * X @ sm[3], 2) + 0.; c = np.round(s * X @ sm[:2].T).astype(int); w = np.round(s * X @ sm[2]).astype(int)
    N = np.flatnonzero(x["N"]); N = N[B.flat(X[N], X.sum(0))]
    l, ot = table(X, (np.array([z[:2] for z in lab]), np.round(np.array([z[2] for z in lab]) * 6).astype(int)), (6, 3), kinds(c, w, y), N)
    for scale in ("free", None): tell(f"{x['force']} place {o} scale {scale or 'of the brake'}", 5 / 3, COX[x["force"][0]], l, ot, scale)


def place(o):
    """one place of build-nine31: charges, neutral fields on at D = 0, the U(1) that they leave whole and what every field feels of them, kinds of pairs"""
    import build_line3 as B
    o = tuple(map(int, o.split(","))); x = B.look(o, B.classes())[1]; X, lab, sm = x["X"], x["lab"], x["sm"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1; y = np.round(s * 6 * X @ sm[3], 2) + 0.; c = np.round(s * X @ sm[:2].T).astype(int); w = np.round(s * X @ sm[2]).astype(int)
    A = np.flatnonzero(x["N"]); N = A[B.flat(X[A], X.sum(0))]; hid = next(r for r in B.blocks(x["g"]) if abs(r @ x["root"].T).max() > .5)
    f = np.linalg.svd(np.vstack([x["g"], X]), full_matrices=False); f = f[2][f[1] > 1e-6]; R = np.vstack([sm, hid, X[N]]) @ f.T
    U = np.linalg.svd(R)[2][np.linalg.matrix_rank(R, tol=1e-6):] @ f
    return dict(o=o, X=X, lab=(np.array([z[:2] for z in lab]), np.round(np.array([z[2] for z in lab]) * 6).astype(int)), y=y, c=c, w=w, N=N, A=A, hid=hid, U=U, G=U @ X.T, force=x["force"], g=x["g"], t=X.sum(0), sm=sm, k=[z[3] for z in lab])


def strict(o="69,31,24,2,3", most="4"):
    """nothing free: every pair at M x^n with its least n; pairs that the U(1) left whole forbid, at the scale m of the superpartners; hidden matter with its own n inside the brake"""
    import build_pureworld as B
    from build_m72vac import Products
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching as match
    q, most = place(o), int(most); X, G = q["X"], q["G"]; T = Products(dict(Q=np.round(X * 72).astype(np.int32), K=q["lab"][0], h=q["lab"][1], mods=(6, 3)), q["N"], most=most)
    fam, tab = {}, {}
    print("place", q["o"], "neutral", len(q["A"]), "on", len(q["N"]), "U(1) left whole besides ours", len(G), "their trace", np.round(q["U"] @ q["t"], 4).tolist())

    def ladder(I, J):
        ok = np.array([[abs(G[:, i] + G[:, j]).max() < 1e-5 for j in J] for i in I]) if len(G) else np.ones((len(I), len(J)), bool)
        n = np.array([[T.least(int(i), int(j)) if ok[a, b] else 99 for b, j in enumerate(J)] for a, i in enumerate(I)]); r, got = C(), 0
        for k in [*range(1, most + 1), 98]:
            m = ok if k == 98 else n <= k; z = int((match(csr_matrix(m), "column") >= 0).sum()); r[most + 1 if k == 98 else k] += z - got; got = z
        return r, min(len(I), len(J)) - got
    for k, (I, J) in kinds(q["c"], q["w"], q["y"]).items():
        r, never = ladder(I, J); f = .5 if k == ("2", 0.) else 1.; tab[k] = C({n: v * f for n, v in r.items() if v}); fam[k] = never * f
    # one Higgs pair stays light for good: a protected one, or the one that waits longest
    if fam.get(("2", 3.), 0) > 0: fam["2", 3.] -= 1
    else: tab["2", 3.][max(tab["2", 3.])] -= 1; print("   the light Higgs pair is not protected: kept by hand")
    h = X @ q["hid"].T; from_ = np.flatnonzero((abs(h) > .1).any(1)); pos = h @ np.random.default_rng(0).normal(size=h.shape[1]); hp = C()
    # hidden matter: one state of each multiplet = the one with the largest pos; its partner has the smallest among the conjugates
    key = lambda i: tuple(np.round(X[i] - np.linalg.pinv(q["hid"]) @ (q["hid"] @ X[i]), 4)) + (tuple(q["lab"][0][i]), tuple(q["lab"][1][i]))
    mult = collections.defaultdict(list)
    for i in from_: mult[key(i)].append(int(i))
    dims = C(len(v) for v in mult.values()); tops = [max(v, key=lambda i: pos[i]) for v in mult.values()]; lows = [min(v, key=lambda i: pos[i]) for v in mult.values()]
    ok = {(a, b): abs(h[a] + h[b]).max() < 1e-4 for a in tops for b in lows}; n = np.array([[T.least(a, b) if ok[a, b] else 99 for b in lows] for a in tops]); left = set(range(len(tops)))
    for k in range(1, most + 1):
        while True:
            z = [(a, b) for a in left for b in left if a < b and n[a, b] <= k]
            if not z: break
            a, b = z[0]; hp[k] += 1; left -= {a, b}
    print("   hidden matter: multiplets by size", dict(dims), "; pairs by least number of fields", dict(hp), "alone", len(left))
    print("   pairs {n fields: number}:", {f"{a}({b:g}/6)": dict(v) for (a, b), v in tab.items()}, "| forbidden by the U(1):", {f"{a}({b:g}/6)": v for (a, b), v in fam.items() if v})
    C5 = COX[q["force"][0]]; w = 1 / np.array([5 / 3, 1, 1])
    for x in (.02, .03, .05, .07, .1, .13, .16, .2, .25, .3, .4, .5):
        L, best = -math.log(x), []
        for y in np.arange(9, 27, .05):
            for f in (.2, 1., 5.):
                m = B.brake(y, f) if not B.SIZE_OF_FORCE.__setitem__(0, C5) else 0; m *= x**(sum(k * v for k, v in hp.items()) * (q["force"][1] / max(sum(hp.values()), 1) / C5)); T_ = math.log(B.string(y) / m)
                if m < 1e3: continue
                lo = INV(m) + B.BS * T_ / B.PI2 - sum(slope(s) * v * min(T_, k * L) for s, z in tab.items() for k, v in z.items()) / B.PI2 - sum(slope(s) * v * T_ for s, v in fam.items()) / B.PI2
                best.append((float(abs(lo * w - y).max()), f, float(y), float(m), np.round(lo * w - y, 2).tolist()))
        print(f"   x {x:g}: least miss", {f: (round(min(b)[0], 2), f"1/alpha {min(b)[2]:.1f}", f"m {min(b)[3]:.0e}", "Y, weak, colour", min(b)[4]) for f in (.2, 1., 5.) for b in [[z for z in best if z[1] == f]] if b}, flush=True)
    keepx = pathlib.Path(os.environ["WORK"]) / "place.pkl"; pickle.dump(q, open(keepx, "wb"))


def hand():
    """N pairs of charge 1/2 with one field each, nothing coloured or weak fixed (as many as wanted): largest N with a miss under 0.5"""
    free = {("3", 2.): C({1: 8}), ("2", 0.): C({1: 8}), ("3", 1.): C({1: 8}), ("2", 3.): C({1: 8})}
    for kY in (5 / 3, 13 / 6):
        for x in (.03, .06, .1, .3): print("k_Y", round(kY, 2), "x", x, {N: round(float(bound(kY, 6, {("1", 3.): C({1: N})} if N else {}, free, x, "one")[0]), 2) for N in (0, 5, 10, 15, 20, 30, 43)}, flush=True)


if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])
