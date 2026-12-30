# ruff: noqa: E501, E741
r"""core-e6asks: does an observed fact select the right lattice E6, and what does the rule of three do in M60?  (report core-e6asks.md, R13820 to R13839)

nets FILE...   : net numbers of complete families in outputs of `core_four_more.py shift A222-3 2 I FILE` (or E6-3), colour and weak force in different simple forces -> summary
one FILE       : strings with a net number that is no multiple of three: copies by sector, charges of every massless state, anomalies, D = 0 with only our forces charged
hand           : the rule of order 3 of the third turn on E6: phases of the three copies, by solving every coupling
rule N         : string N of the 14 (CORE_TMP/strings.pkl, made by `core_third.py build`; M60 = 2): every element of order 3 that respects our forces: light Higgs pairs and generic ranks by charge classes
vacua N [SEC]  : for the good elements of `rule`: can the fields without charge be on with D = 0, and which forces are left
points         : the terms of W of M60 with three and four fields under the rule, and the stored points A, B, Azc
five           : table of the stored strings with the third alone on E6
"""
import collections
import itertools
import json
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
TMP = Path(os.environ.get("CORE_TMP", "/tmp"))


def flat(N, t):
    """D = 0 along the commuting charges, checked: x >= 0 with sum x_i N_i = - t.  Mask of the fields that can be on, or None.  A `yes` is a solution whose error is measured, a `no` is a direction y with y.N_i <= 0 for every field and y.(-t) > 0"""
    from scipy.optimize import linprog, nnls
    x, rest = nnls(N.T, -t, maxiter=50000)
    if rest > 1e-6:
        y = -t - N.T @ x
        if (N @ y).max() < 1e-4 * rest and y @ -t > 0:
            return None
        r = linprog(np.zeros(N.shape[1]), A_ub=np.vstack([N, t]), b_ub=np.r_[np.zeros(len(N)), -1], bounds=[(-1e4, 1e4)] * N.shape[1], method="highs-ds")      # nnls stopped early: ask for y directly
        assert r.status in (0, 2), r.message
        if r.status == 0:
            assert (N @ r.x).max() < 1e-6
            return None
    n = len(N)
    _, sv, vt = np.linalg.svd(N, full_matrices=False)
    B = vt[sv > 1e-9]
    big = 100 * max(1, x.max())
    r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n), A_eq=np.c_[(N @ B.T).T, np.zeros((len(B), n))], b_eq=-B @ t, bounds=[(0, big)] * n + [(0, .01)] * n, method="highs-ds")
    assert r.status == 0 and np.abs(N.T @ r.x[:n] + t).max() < 1e-5, r.message
    return r.x[:n] > 1e-4


# ---------------------------------------------------------------- part 1: A2 + A2 + A2
def nets(*files):
    for f in files:
        d, c = json.load(open(f)), collections.Counter()
        for r in d["rows"]:
            for x in {k[0] for k in r["k173"] if not k[3]}:
                c[x] += 1
        print(d["case"], "base", d["base"][:2], "strings", d["tried"], "different contents", len(d["rows"]), "| largest anomaly", f"{max(r['anomaly'] for r in d['rows']):.0e}")
        print("   net families, colour and weak force in different simple forces, whole free charge, k_Y = 17/3: {families: contents}", dict(sorted(c.items())))


def one(path, num=""):
    import core_four as cf
    import core_short as cs
    from core_check import components
    from core_four_more import Two, dflat
    d = json.load(open(path))
    case = cf.Case(d["case"])
    V = (cs.element(d["base"][0])[0], cs.element(d["base"][1])[0], np.round(np.array(d["base"][2]) * 12) / 12)
    for i, r in enumerate(d["rows"]):
        want = {k[0] for k in r["k173"] if not k[3] and k[0] % 3}
        if not want or (num and int(num) != i):
            continue
        T, cache = Two(case, V, tuple(np.round(np.array(x) * 4) / 4 for x in r["h"]), d["m"], r["t"]), {}
        assert T.ok()
        roots, chir = T.spectrum(cache, True)
        P, n2 = np.array(list(chir)), np.array(list(chir.values()))
        isroot = {tuple(np.round(x, 5) + 0.) for x in roots}
        keep = np.array([tuple(np.round(p, 5) + 0.) not in isroot for p in P])
        P, n2 = P[keep], n2[keep]
        net, tr = n2[:, 0] - n2[:, 1], (P * n2[:, :1]).sum(0)
        an = cs.check(case.S, collections.Counter({tuple(p): int(x) for p, x in zip(P, net, strict=True) if x}))
        print(i, " x ".join(components(roots)), "| left-handed fields", int(n2[:, 0].sum()), "cubic check", f"{an:.0e}", flush=True)
        L4, N0, best = T.pure4(cache), net != 0, {}
        for a, b, c, f3, f2, same in cf.pairs(roots):
            W = L4[(abs(L4 @ a - 1) < 1e-6) & (abs(L4 @ b) < 1e-6) & (abs(L4 @ c - 1) < 1e-6)]
            if same or not len(W):
                continue
            fam, g = cf.read(P[N0], net[N0], W, a, b, c)
            for w, f in zip(W[g], fam[g], strict=True):
                if abs(f) not in want or best.get((abs(int(f)), f3, f2), [(False,)])[0][0]:       # one reading with only our forces is enough
                    continue
                Y = w - (2 * a + b) / 3 - c / 2
                fr = np.array([a, b, c, Y])
                assert abs(P @ w - np.round(P @ w)).max() < 1e-5            # charge + triality of colour whole: every state without colour has whole charge
                F = P[n2[:, 0] > 0]
                F = F[(abs(F @ fr.T) < 1e-6).all(1)]
                res = (False, 0, "", 0)
                for ex in (None, tr) if abs(tr).max() > 1e-4 else (None,):
                    on = dflat(F, ex) if len(F) else np.zeros(0, bool)
                    U = F[on] if len(F) else F
                    if len(U):                                             # dflat checked with a second solver: every field of U on at once
                        from scipy.optimize import nnls
                        v = np.zeros(F.shape[1]) if ex is None else ex
                        y = U.sum(0) * 1e-2
                        fit = min(nnls(U.T, -g0 * v - y, maxiter=50000)[1] for g0 in ((0,) if ex is None else (1, 10, 100, 1000)))
                        assert fit < 1e-6, ("D", fit)
                    left = roots[(abs(roots @ U.T) < 1e-6).all(1)] if len(U) else roots
                    mine = left[(abs(left @ fr.T) > 1e-6).any(1)]
                    rk = np.linalg.matrix_rank(U) if len(U) else 0
                    res = max(res, (len(mine) == 8, int(rk), " x ".join(components(left)) if len(left) else "", int(on.sum())))
                key = (abs(int(f)), f3, f2)
                if key not in best or res > best[key][0]:
                    q = collections.Counter()
                    for p in P[(np.round(P @ np.array([a, b, c]).T) == ([0, 1, 1])).all(1) & (np.round(6 * P @ Y) == 1)]:
                        q.update(T.at[tuple(np.round(p, 7) + 0.)])
                    dom = (np.round(P @ np.array([a, b, c]).T) >= 0).all(1)
                    con = collections.Counter()
                    for p, z in zip(P[dom], n2[dom, 0], strict=True):
                        con[tuple(int(round(t)) for t in (p @ a, p @ b, p @ c, 6 * (p @ Y)))] += int(z)
                    best[key] = (res, {k: x for k, x in sorted(q.items()) if x}, dict(sorted(con.items())), 2 * Y @ Y)
        for k, (res, q, con, ky) in sorted(best.items()):
            print("   families", k[0], "colour in", k[1], "weak in", k[2], f"k_Y {ky:.3f}", "| net Q by power of the turn", q, "| D = 0 with only our forces charged:", res[0], "rank of the charges on", res[1], "of 18, forces left", res[2])
            if res[0] and k[0] < 3:
                print("      left-handed multiplets (colour labels, weak label, 6 Y): number", con)


# ---------------------------------------------------------------- part 2: the rule of three on E6
def hand():
    """phases of order 3 of the copies: planes u_i, points t^k_a of the three classes, W with charge w; couplings U1 U2 U3, T^k_0 T^k_1 T^k_2, U_i T^0_a T^1_(a+i) T^2_(a+2i)"""
    pat = collections.defaultdict(set)
    for t in itertools.product(range(3), repeat=9):
        s = {sum(t[3 * k:3 * k + 3]) % 3 for k in range(3)}
        if len(s) > 1:
            continue
        w = s.pop()
        u = [{(w - t[a] - t[3 + (a + i) % 3] - t[6 + (a + 2 * i) % 3]) % 3 for a in range(3)} for i in range(3)]
        if any(len(x) > 1 for x in u):
            continue
        u = [x.pop() for x in u]
        if sum(u) % 3 == w:
            pat[w].add((tuple(sorted((x - u[0]) % 3 for x in u)), *(tuple(sorted((x - t[3 * k]) % 3 for x in t[3 * k:3 * k + 3])) for k in range(3))))
    for w, p in sorted(pat.items()):
        kinds = {tuple(collections.Counter(q).values() for q in x).__len__() for x in p}
        copies = {tuple(sorted(collections.Counter(q).values())) for x in p for q in x}
        print("charge of W", w, ": repeated charges inside a triple of copies", sorted(copies), "| solutions up to a common phase", len(p), kinds)
    print("so with W charged every triple is one copy of charge x and two of charge x - w, and its three charges add to w (mod 3)")


def f3rows(A):
    """row echelon basis over the field of three elements"""
    A, k, piv = np.array(A) % 3, 0, []
    for c in range(A.shape[1]):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        A[k] = A[k] * A[k, c] % 3
        m = np.arange(len(A)) != k
        A[m] = (A[m] - A[m][:, c:c + 1] * A[k]) % 3
        piv.append(c)
        k += 1
    return A[:k], piv


class Table(np.ndarray):
    """charges of the fields; `roots`: of the hidden vectors"""


def setup(n):
    import core_third as T
    from asym_planes_scan import basis
    s = pickle.load(open(TMP / "strings.pkl", "rb"))[n]
    r = s["reads"][0]
    P, cl = s["P"], s["cl"]
    B = basis(np.vstack([P, s["roots"]]))
    inv = np.linalg.pinv(B)
    co, rt = [np.round(x @ inv).astype(int) for x in (P, s["roots"])]
    assert np.abs(co @ B - P).max() < 1e-6
    our = np.vstack([r["c"], r["w"]])
    ours = np.array([np.linalg.norm(np.linalg.pinv(our) @ (our @ x) - x) < 1e-6 for x in s["roots"]])
    k = B.shape[0]
    # unknowns: gauge element t (k numbers), phases a0, a1, a2 of the three classes; planes get 1 - a0 - a1 - a2
    F = np.c_[co, [[int(c == j) - int(c < 0) for j in range(3)] for c in cl]] % 3
    # keep only the elements that leave our roots alone
    A, piv = f3rows(np.c_[rt[ours], np.zeros((ours.sum(), 3), int)])
    free = [c for c in range(k + 3) if c not in piv]
    G = np.zeros((len(free), k + 3), int)
    for j, c in enumerate(free):
        G[j, c] = 1
        for i, p in enumerate(piv):
            G[j, p] = -A[i, c] % 3
    X = (G @ F.T % 3).view(Table)                                         # charge x of a field = combination of the rows of X + offset (planes 1)
    X.roots = G[:, :k] @ rt[~ours].T % 3
    return s, r, T.at(s, r), X, (cl < 0).astype(int)


def match(A, B, w=1):
    """largest number of pairs with charges a + b = w"""
    A, B = collections.Counter(A), collections.Counter(B)
    return sum(min(A[x], B[(w - x) % 3]) for x in range(3))


def rank(M):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    return int((maximum_bipartite_matching(csr_matrix(M), perm_type="column") >= 0).sum())


def look(x, m):
    """x: charge of the class-level fields by kind.  Best reading: (light Higgs pairs by the rule, ranks up, down, lepton, extra d pairs heavy)"""
    tr = lambda v: [z for q in v for z in (q, q - 1, q - 1)]                # noqa: E731
    Q, u, d, e, L, H, dd = [[z % 3 for z in tr(x[k])] for k in ("Q", "u", "d", "e", "L", "Hu", "~d")]
    ee = [z % 3 for z in tr(x["~e"])]
    mu, out = match(H, L), []
    light = len(H) - mu
    if not light:
        return []
    for hu in sorted(set(H)):
        rest = list(H)
        rest.remove(hu)
        if match(rest, L) != min(mu, len(rest)):
            continue
        for hd in sorted(set(L)):
            if (hu + hd) % 3 == 1:
                continue
            L2 = list(L)
            L2.remove(hd)
            if match(rest, L2) != mu:
                continue
            up = match(Q, u, (1 - hu) % 3)
            dn = np.array([[(a + b + (hd if i < len(Q) else 0)) % 3 == 1 for b in d] for i, a in enumerate(Q + dd)], int)
            le = np.array([[(a + b + (hd if j >= len(rest) else 0)) % 3 == 1 for j, b in enumerate(rest + e)] for a in L2 + ee], int)
            le[len(L2):, :len(rest)] = 0
            if ee:                                                          # anti-e couples to e without Higgs
                le[len(L2):, len(rest):] = [[(a + b) % 3 == 1 for b in e] for a in ee]
            down, lep = rank(dn) - match(dd, d), rank(le) - mu - (match(ee, e) if ee else 0)
            out.append((light, up, down, lep, match(dd, d), hu, hd))
    return out


def rule(n=2, show=True):
    n = int(n)
    s, r, a, X, off = setup(n)
    KEY = ("Q", "u", "d", "e", "L", "Hu", "~d", "~e")
    ix = np.concatenate([a[k] for k in KEY])
    R, _ = f3rows(np.c_[X[:, ix], np.eye(len(X), dtype=int)])
    m = len(ix)
    I = R[(R[:, :m] % 3).any(1)]
    print("string", n, s["lattice"], s["v"], {k: len(a[k]) for k in KEY}, "| elements of order 3 with W charged: 3^", len(f3rows(X)[0]), "; different on our matter: 3^", len(I), flush=True)
    good, seen, tab = {}, {}, collections.Counter()
    for t in itertools.product(range(3), repeat=len(I)):
        x = (np.array(t, int) @ I[:, :m] + off[ix]) % 3 if len(I) else off[ix] % 3
        q, z = {}, 0
        for k in KEY:
            q[k] = x[z:z + len(a[k])]
            z += len(a[k])
        key = tuple(tuple(sorted(map(int, q[k]))) for k in KEY)
        if key not in seen:
            seen[key] = look(q, m)
        for o in {y[:5] for y in seen[key]} or {(0,)}:
            tab[o] += 1
            good.setdefault(o, []).append((np.array(t, int) @ I % 3)[m:])
    print("   classes of charges", len(seen), "| least number of light Higgs pairs", min(o[0] for o in tab))
    for o, c in sorted(tab.items(), key=lambda z: (z[0][0], [-y for y in z[0][1:4]]))[:12]:
        print("   light pairs, ranks (up, down, leptons), extra d pairs heavy of", 3 * len(a["~d"]), ":", o, "elements", c)
    return s, r, a, X, off, good


def exotic(s, r, x):
    """pairs with our charges that the rule leaves without mass, Higgs, d and e kinds apart: {(colour, weak, 6Y): copies left}"""
    import core_second2 as S2
    y = S2.table(s["P"], r["c"], r["w"], r["Y"])
    out = {}
    for k in sorted({tuple(z) for z in y if z[0] >= 0 and z[1] >= 0 and z[2] >= 0 and z[0] + z[1] < 2}):
        o = (k[1], k[0], k[2], -k[3] + 0.)
        if k < o or (k[:3] == (0, 0, 0) and k[3] == 0) or (k[2] == 1 and abs(k[3]) == 3) or k in ((1, 0, 1, 1), (0, 1, 1, -1)):
            continue
        A, B = [collections.Counter(int(z) % 3 for i in np.flatnonzero((np.abs(y - np.array(q)) < .01).all(1)) for z in (x[i], x[i] - 1, x[i] - 1)) for q in (k, o)]
        if k == o:                                                          # real kind: doublets pair antisymmetrically, singlets symmetrically
            n = abs(A[0] - A[1]) + (A[2] % 2 if k[2] else 0)
        else:
            m, net = sum(min(A[c], B[(1 - c) % 3]) for c in range(3)), abs(sum(A.values()) - sum(B.values()))
            n = max(sum(A.values()), sum(B.values())) - m - net
        if n:
            out[tuple(int(z) for z in k)] = n
    return out


def vacua(n=2, limit=60, kinds=3):
    """every element of the best patterns of `rule`: directions n0 - (generators that the rule leaves) against equations n1; then D = 0, forces left, exotic pairs, proton"""
    s, r, a, X, off, good = rule(n)
    XR = X.roots
    t0, P = time.time(), s["P"]
    m, N = X.shape[1], a["N"]
    KEY = ("Q", "u", "d", "e", "L", "Hu", "~d", "~e")
    ix = np.concatenate([a[k] for k in KEY])
    R, _ = f3rows(np.c_[X[:, ix], np.eye(len(X), dtype=int)])
    fib = R[~(R[:, :len(ix)] % 3).any(1)][:, len(ix):]
    fib = f3rows(np.c_[fib @ X % 3, fib])[0]
    fib = fib[(fib[:, :m]).any(1)][:, m:]
    sm = np.vstack([r["c"], r["w"], r["Y"]])
    full = 22 - len(sm)
    al = np.array(list(itertools.product(range(3), repeat=len(fib))), np.int8)
    FN, FR = [(al @ (fib @ Z % 3).astype(np.int8) % 3).astype(np.int8) for Z in (X[:, N], XR)]
    print("elements that act only on the other fields: 3^", len(fib), "; hidden roots", XR.shape[1], flush=True)
    for o in sorted([z for z in good if z[0] == 1], key=lambda z: [-y for y in z[1:]])[:int(kinds)]:
        tl, S, cand = time.time(), collections.Counter(), []
        for g in good[o]:
            if time.time() - tl > limit / int(kinds):
                S["cut by time"] = 1
                break
            x0, r0 = ((g @ X + off) % 3)[N].astype(np.int8), (g @ XR % 3).astype(np.int8)
            x = (FN + x0) % 3
            c0, c1 = (x == 0).sum(1), (x == 1).sum(1)
            c2 = len(N) - c0 - c1
            n0, n1 = c0 + 2 * c1, c1 + 2 * c2                                  # copies: charge x once, x - 1 twice
            gen = full + ((FR + r0) % 3 == 0).sum(1)
            S["elements"] += len(x)
            d = n0 - gen - n1
            S["most room"] = max(S["most room"], int(d.max()) + 100)
            for i in np.flatnonzero(d >= 0):
                cand.append((int(d[i]), int(n0[i]), int(n1[i]), int(gen[i]), (g + al[i].astype(int) @ fib) % 3))
        S["most room"] -= 100
        S["directions at least as many as equations"] = len(cand)
        cand.sort(key=lambda z: -z[0])
        seen, shown = collections.Counter(), 0
        for d, n0, n1, gen, g in cand[:3000]:
            if time.time() - tl > 2 * limit / int(kinds):
                S["cut in D"] = 1
                break
            x = (g @ X + off) % 3
            on = N[x[N] != 2]
            if np.linalg.matrix_rank(P[on], tol=1e-6) < full:
                seen["too few charges"] += 1
                continue
            z = flat(P[on], 3 * P.sum(0))
            if z is None or np.linalg.matrix_rank(P[on[z]], tol=1e-6) < full:
                seen["no D = 0" if z is None else "D = 0, a force left"] += 1
                continue
            seen["D = 0 and only our abelian charges"] += 1
            e = exotic(s, r, x)
            seen["and no exotic pair without mass"] += not e
            key = (d, str(e))
            if shown < 6 and (not e or shown < 2):
                shown += 1
                lab = {k: sorted(int(q) for q in x[a[k]]) for k in KEY}
                op = proton(x, a, o)
                print("     directions", n0 - gen, "equations", n1, "fields on", n0, "| exotic pairs without mass", e, "| charge of the single copy", lab, "| proton", op, flush=True)
            del key
        print(o, dict(S), dict(seen), f"{time.time() - tl:.0f} s", flush=True)
    print(round(time.time() - t0), "s")


def proton(x, a, o):
    """are the operators u d d and Q d L (and L L e) allowed by the rule for the light fields?  charges of the light d and L are what the heavy pairs leave"""
    tr = lambda k: collections.Counter(int(z) % 3 for i in a[k] for z in (x[i], x[i] - 1, x[i] - 1))              # noqa: E731
    Q, u, d, dd, L, H, e = [tr(k) for k in ("Q", "u", "d", "~d", "L", "Hu", "e")]
    ld = {c for c in range(3) if d[c] > dd[(1 - c) % 3]}
    lL = {c for c in range(3) if L[c] > H[(1 - c) % 3]}
    yes = lambda *k: any(sum(z) % 3 == 1 for z in itertools.product(*k))      # noqa: E731
    return {"light d": sorted(ld), "light L or Hd": sorted(lL), "Hu": o[5] if len(o) > 5 else None, "udd": yes(set(u), ld, ld), "QdL": yes(set(Q), ld, lL), "LLe": yes(lL, lL, set(e))}


def points():
    """the rule with explicit copies against every term of W of M60 to four fields, and whether the stored points respect some rule with W charged"""
    import core_third as T
    T.TMP = TMP
    s, r, a, X, off = setup(2)
    N = T.Neutral()
    ph = lambda c, k: -k * k % 3 if c < 0 else 2 * k * k % 3                 # noqa: E731
    bad = 0
    for t, _ in T.tensors(N):
        j, c = [N.w[f][1] for f, _ in t], sum(ph(N.cl[f], k) for f, k in t)
        z = (X[:, j].sum(1) % 3, (off[j].sum() + c) % 3)
        bad += bool(np.any(z[0])) or z[1] != 1
    print("terms of W with three and four fields:", len(N.val), "; not of charge 1 under every rule:", bad)
    d = json.loads(__import__("subprocess").run(["git", "show", "HEAD:agents/opus-5.5-high/data/core_charm60.json"], capture_output=True, text=True, check=True, cwd=Path(__file__).parent).stdout)
    name = {v: k for k, v in T.NAMES.items()}
    for n, q in d["points"].items():
        on = [(N.find(name[m], c), k, v) for m, c, k, v in q["values [multiplet, component, copy, value]"]]
        for cut in (0, .1):
            f = [(i, k) for i, k, v in on if abs(v) > cut]
            # unknowns: element of X, slopes b0, b1 (b2 = - b0 - b1): point a of class g gets b_g a, plane i gets -(b1 + 2 b2) i
            sl = lambda c, k: [(2 * k, k), (k, 0), (0, k), (-k, -k)][int(c) + 1]                       # noqa: E731
            A = np.array([[*X[:, N.w[i][1]], *sl(N.cl[i], k), (off[N.w[i][1]] + ph(N.cl[i], k))] for i, k in f]) % 3
            e, piv = f3rows(A)
            print("   point", n, "values above", cut, ":", len(f), "| a rule of order 3 with W charged survives:", A.shape[1] - 1 not in piv, flush=True)


def five():
    """the stored strings with the third alone on E6, three families and k_Y = 5/3: what the rule always leaves without mass, half charges, forces"""
    import core_honest as H
    from asym_planes_confined import confining
    for n, s in enumerate(pickle.load(open(TMP / "strings.pkl", "rb"))):
        seen = set()
        for r in s["reads"]:
            z, st = r["study"], s["cl"]
            key = str((sorted(z["pairs"]), z["Q from"], z["up terms"]))
            if key in seen:
                continue
            seen.add(key)
            P = s["P"]
            pl = P[(st < 0) | (st == 9)]
            T = P[(st >= 0) & (st != 9)]
            al = s["al"]
            hid = [v for i, (_, v) in enumerate(al) if i not in r["place"]]
            w = r["Y"] + (r["c"][0] + 2 * r["c"][1]) / 3 + r["w"] / 2
            g, f = confining((np.vstack([s["roots"], pl]), np.r_[np.zeros(len(s["roots"]), int), np.ones(len(pl), int)], T), r["c"], r["w"], w)
            q = P @ w
            half = int((np.abs(q - np.round(q)) > 1e-3).sum()) * 3
            sm = np.vstack([r["c"], r["w"], r["Y"]])
            N = P[(np.abs(P @ sm.T) < 1e-4).all(1)]
            on = flat(N, 3 * P.sum(0))
            allh = np.vstack([sm, *hid])
            dz = "none" if on is None else f"yes, other charges left {22 - np.linalg.matrix_rank(np.vstack([N[on], allh]), tol=1e-6)}"
            conf = []
            for h in g:
                S = N[(np.abs(N @ np.vstack([f[i][1] for i in h]).T) < 1e-6).all(1)] if h else N
                on = flat(S, 3 * P.sum(0)) if len(S) else None
                own = np.vstack([sm, *[f[i][1] for i in h]])
                left = None if on is None else 22 - np.linalg.matrix_rank(np.vstack([S[on], own]), tol=1e-6)       # abelian forces left besides ours and the confining ones
                conf.append(("+".join(f[i][0] for i in h) or "none needed", on is not None, None if left is None else int(left)))
            L = []
            for k, y, m, _ in z["pairs"]:
                c, d = {"(3,1)": (3, 1), "(1,2)": (1, 2), "(1,1)": (1, 1), "(3,2)": (3, 2)}[k]
                L.append((f"{k}_{y:g}/6", m, H.push((c, d, y))))
            mis = min(H.one_mass(L, (5 / 3, 1, 1), 1e8, M)[0] for M in np.logspace(8, 17.5, 39))
            sp = H.spread(L, (5 / 3, 1, 1), 1e8)
            tri = {k: m + (k == "(1,2)_3/6") for k, m, _ in L}                 # Higgs pair back
            forced = [k for k, m in tri.items() if k != "(1,2)_0/6" and k not in ("(1,2)_3/6", "(3,1)_2/6") and round(m) % 9]
            print(n, s["lattice"], s["v"], "| Q from", z["Q from"], "| cubic up", z["up terms"] or "none", "| D = 0", dz, "(stored:", "yes)" if z["D = 0"] else "no)",
                  "| fields with half charge", half, "; confining factors (name, D = 0 without breaking them, other charges left)", conf or "none", "| pairs", {k: m for k, m, _ in L}, "| one mass: miss", round(mis, 1), "; least spread for 0.5:", sp and f"{sp[0]:.0f}",
                  "| kinds always left without mass by a rule with W charged", forced, "; one u", flush=True)


if __name__ == "__main__":
    globals()[ARGS[0]](*[int(x) if x.isdigit() and ARGS[0] in ("rule", "vacua") else x for x in ARGS[1:]])
