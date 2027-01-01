# ruff: noqa: E501, E702, E731, E741, B023
"""build-step4: pairs of charge rules of order three in 9:0 (D20=9 in the environment), one broken by S^4 (A) and one that S^4 respects (B)

needs build_nine.py, build_loop20_forces.py and what they need; local/nine, local/loop20
rules        : the charges modulo 3 of every state left by the forces we keep; to local/nine/step4_rules.pkl
pairs        : the conditions in order on all the pairs, by charges of the left side only (necessary); survivors to local/nine/step4_pairs.pkl
states       : D = 0 with S on, breakers, no force left over
balance      : can S be on with D = 0, for every pair with a top alone
balanced K N : the same without asking anything of the families, and the powers of S^4 of the three up quarks
full         : the same with the charges of the right side
forces       : how far the three forces are from meeting in those sets
two          : a rule of order two in place of A
chance SEED  : the same count with the charges of the fermions shuffled
"""
import itertools
import pickle
import sys
from collections import Counter
from time import time

import build_nine as N
import build_nu20 as U
import numpy as np

p, g = N.p, N.g
KIN = N.SETS
AR = g.all[4]
DIR = "local/nine/step4_" + ("" if N.Z.K0 == 9 else f"{N.Z.K0}_")


def rules():
    import build_loop20_forces as L
    from sixth_susy_parity import coordinates
    A = np.vstack([p.f, p.b]); E_, f = coordinates(A, g.all); K = L.kernel(f(g.all), len(E_), 3)
    Q = f(A) @ K.T % 3; qs = (f(p.b[N.Js]) @ K.T).sum(0) % 3
    al, _ = p.neutral(); z = np.abs(p.b[al] @ g.all.T).max(1) > 1e-6
    print("independent charges", len(K), "rules", (3**len(K) - 1) // 2, "charge of S^4", qs, "neutral scalars", (~z).sum(), "breakers", al[z])
    pickle.dump((Q[:len(p.f)], Q[len(p.f):], qs, al[~z], al[z]), open(DIR + "rules.pkl", "wb"))


def parts(qf):
    """fermions by kind: F, its mirror, F^c, its mirror, S6 (as d), its mirror, neutral ones; mirror charges with the sign changed"""
    fc = lambda I, c: I[(np.abs(p.f[I] @ AR) > .5) == c]
    d = [fc(KIN["d"][k], False) for k in (0, 1)]
    return dict(F=(qf[KIN["Q"][0]], -qf[KIN["Q"][1]] % 3), C=(qf[KIN["u"][0]], -qf[KIN["u"][1]] % 3), S6=(qf[d[0]], -qf[d[1]] % 3), n=(qf[N.FREE],) * 2)


def net(x, y):
    """charges left over, with their number"""
    a, b = np.bincount(x.astype(int), minlength=9), np.bincount(y.astype(int), minlength=9)
    return a - b


def good_B(z, c, h, br):
    """the rule that S^4 respects: three F and three F^c with opposite charges, a Higgs without charge, a breaker with charge on, three neutrals left over for it; returns the number of S6 left over, or the first condition that fails"""
    F, C = net(z["F"][0] @ c % 3, z["F"][1] @ c % 3), net(z["C"][0] @ c % 3, z["C"][1] @ c % 3)
    F, C = np.maximum(F, 0)[:3], np.maximum(C, 0)[:3]
    if not (h @ c % 3 == 0).any() or not all(min(F[x], C[-x % 3]) == F[x] for x in range(3)) or F.sum() != 3:
        return "1 nine masses"
    x = np.bincount((z["n"][0] @ c % 3).astype(int), minlength=3); q = br @ c % 3
    if not any(t and x[-t % 3] - x[t] >= 3 for t in q):
        return "2 three light neutrinos"
    y = net(z["S6"][0] @ c % 3, z["S6"][1] @ c % 3)
    return int(np.abs(y[1:3]).max())


def pairs(seed="", clock="100", show=True):
    Qf, Qb, qs, on0, ch = pickle.load(open(DIR + "rules.pkl", "rb"))
    r, t0 = len(qs), time()
    T = np.array([(i, j, h) for i, j, h in U.TERMS])
    if seed:                                                               # the charges of the families are dealt again inside each kind
        rg = np.random.default_rng(int(seed)); Qf = Qf.copy()
        for q in "Qu":
            I = np.concatenate(KIN[q]); Qf[I] = Qf[rg.permutation(I)]
    z = parts(Qf)
    co = np.array(list(itertools.product(range(3), repeat=r)), np.int64)
    B = co[(co @ qs % 3 == 0) & co.any(1)]; B = B[B[np.arange(len(B)), np.argmax(B != 0, 1)] == 1]
    A = co[co @ qs % 3 == 1]
    h = Qb[sorted({int(x) for x in T[:, 2]})]
    n, out, tot = Counter(), [], Counter()
    for c in B:
        w = good_B(z, c, h, Qb[ch])
        n["B rules"] += 1
        if isinstance(w, str):
            n["B stops at " + w] += 1
            continue
        n["B passes, S6 left over", w] += 1
        piv = int(np.argmax(c != 0)); a = A[A[:, piv] == 0]
        # joint charge 3 (A) + (B) for all the A at once
        J = lambda X: 3 * (X @ a.T % 3) + (X @ c % 3)[:, None]
        cnt = lambda x, y: np.array([(x == k).sum(0) - (y == k).sum(0) for k in range(9)])
        nF, nC = cnt(J(z["F"][0]), J(z["F"][1])), cnt(J(z["C"][0]), J(z["C"][1]))
        tot["pairs"] += len(a)
        F3, C3, H = J(Qf[T[:, 0]]), J(Qf[T[:, 1]]), J(Qb[T[:, 2]])
        zero = ((F3 // 3 + C3 // 3 + H // 3) % 3 == 0) & ((F3 % 3 + C3 % 3 + H % 3) % 3 == 0)
        m = np.arange(len(a))
        one = zero & (nF[F3, m] == 1) & (nC[C3, m] == 1)
        tot["3 a top without S^4, alone in its class"] += int(one.any(0).sum())
        light3 = (np.maximum(nF, 0).sum(0) == 3) & (np.maximum(nC, 0).sum(0) == 3)
        tot["4 three light families at S^0"] += int((one.any(0) & light3).sum())
        # powers of S^4 of the other two: F_i F^c_j H = + n S^4 at tree level (build_nu20.Rules: H carries the sign of the conjugate), so n = q_A(F_i) - q_A(F3)
        for t, j in zip(*np.nonzero(one & light3), strict=True):
            fa, ca = F3[t, j] // 3, C3[t, j] // 3
            xf = [(k // 3 - fa) % 3 for k in range(9) for _ in range(max(nF[k, j], 0)) if k != F3[t, j]]
            xc = [(k // 3 - ca) % 3 for k in range(9) for _ in range(max(nC[k, j], 0)) if k != C3[t, j]]
            out.append((c, a[j], tuple(int(x) for x in T[t]), tuple(sorted(int(x) for x in xf)), tuple(sorted(int(x) for x in xc)), w))
        if time() - t0 > float(clock):
            print("stopped"); break
    if show:
        print("rules B", dict(n)); print("pairs", dict(tot))
        print("different pairs by powers of S^4 of the two other F and F^c:", Counter(x[2:] for x in {(tuple(o[0].tolist()), tuple(o[1].tolist()), o[3], o[4]) for o in out}).most_common(40), round(time() - t0), "s")
        if not seed:
            pickle.dump(out, open(DIR + "pairs.pkl", "wb"))
    return tot, out


def chance(seed):
    pairs(seed)


def vacuum(on, ch):
    """fields of ON that can be on with D = 0 together with S (its four entries alike), and the breakers that find a mirror; None if nothing"""
    from scipy.optimize import linprog
    def support(V, must=()):
        m = len(V)
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([V.T, np.zeros((V.shape[1], m))]), b_eq=np.zeros(V.shape[1]), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
        return r.x[m:] > .5 if r.x is not None else np.zeros(m, bool)
    S4 = p.b[N.Js].sum(0)[None]
    V = np.vstack([p.b[on], S4]) @ COL
    w = support(V)
    if not w[-1]:
        return None
    on = on[w[:-1]]
    V = np.vstack([p.b[on], S4, p.b[ch]]) @ COL
    return on, ch[support(V)[-len(ch):]]


COL = np.linalg.qr(np.vstack([p.b[N.Z.find(p.b, (0, 1))], p.b[p.neutral()[0]], p.b[N.Js].sum(0)[None]]).T)[0]
BASE = np.vstack([p.S, g.H])


def states(clock="100"):
    """balanced pairs with one up quark of size 1: all the fields that can be on with D = 0 and S, breakers with their mirror, no force left over, the ups again; to local/nine/step4_sets.pkl"""
    _, _, _, _, ch = pickle.load(open(DIR + "rules.pkl", "rb"))
    n, t0, keep, seen = Counter(), time(), {}, {}
    for k in range(3):
        for on, c, a, h, lv, w in pickle.load(open(DIR + f"bal_{k}.pkl", "rb")):
            n["with Higgs"] += 1
            if lv[0] or not lv[1] or lv[2] == 99:
                continue
            n["1 one heavy up, none forbidden"] += 1
            key = tuple(on.tolist())
            if key not in seen:
                if time() - t0 > float(clock):
                    n["CLOCK"] += 1; continue
                v = vacuum(on, ch); seen[key] = None
                if v is not None and len(v[1]):
                    X = np.vstack([BASE, p.b[v[0]], p.b[v[1]], p.b[N.Js].sum(0)[None]])
                    rk, ro = np.linalg.matrix_rank(X, tol=1e-6), int((np.abs(N.s.roots @ np.vstack([p.b[v[0]], p.b[v[1]]]).T).max(1) < 1e-6).sum())
                    seen[key] = v, int(rk), ro
            v = seen[key]
            if v is None:
                n["no breaker with a mirror"] += 1; continue
            n["2 breakers with mirror"] += 1; n["rank", v[1], "roots", v[2]] += 1
            if v[1] == 22 and v[2] == 64:
                n["3 only our forces"] += 1
                keep.setdefault((tuple(v[0][0].tolist()), tuple(v[0][1].tolist())), []).append((h, lv, w, c, a))
    print(dict(n), round(time() - t0), "s | different sets", len(keep), Counter(len(k[0]) for k in keep).most_common(10), Counter(x[1:3] for v in keep.values() for x in v).most_common(12))
    pickle.dump(keep, open(DIR + "sets.pkl", "wb"))


def full():
    """the sets of states with all the charges, those of the right side included: nine masses and three light neutrinos when S^4 counts as neutral; powers of S^4 of the three ups; S6 and doublets left over; to local/nine/step4_full.pkl"""
    sets, n, out, t0, one = pickle.load(open(DIR + "sets.pkl", "rb")), Counter(), [], time(), N.Charges
    rg, E = np.random.default_rng(3), .01
    for (on, br) in sets:
        n["sets"] += 1
        c0 = one(np.array(on))
        if c0.key(N.S4)[0] == 0:
            n["S^4 neutral"] += 1; continue
        N.Charges = lambda on_, extra=(): one(on_, [N.S4])
        J, r, dd = N.joint((on, br)), N.strict((on, br)), N.down((on, br))
        N.Charges = one
        hs = [h for h in J if J[h][1] == (3, 3, 3)]
        n["nine masses with S^4, full charges"] += bool(hs)
        H3 = [h for h in hs if r.get(h) and sum(x for x, _ in r[h]) >= 3 and all(x <= y for x, y in r[h])]
        n["three light neutrinos too"] += bool(H3)
        pw = [c0.key(k * N.S4 @ N.PG)[0] for k in range(6)]
        def size(X):
            k = c0.key(X @ N.PG); m = np.zeros(len(X))
            for q in (2, 1, 0):
                m[k == pw[q]] = E**q
            return m
        def grid(I, K_, h=None):
            i, j = np.repeat(I, len(K_)), np.tile(K_, len(I))
            return (size(N.FJ[i] + N.FJ[j] + (0 if h is None else N.BJ[h])) * rg.uniform(.5, 1.5, len(i))).reshape(len(I), len(K_))
        ker = lambda m: np.linalg.svd(m.T)[2][np.linalg.matrix_rank(m, tol=1e-9):].T if m.size and m.any() else np.eye(len(m))
        kq, ku = ker(grid(*KIN["Q"])), ker(grid(*KIN["u"]))
        for h in H3 or hs:
            s_ = np.linalg.svd(kq.T @ grid(KIN["Q"][0], KIN["u"][0], h) @ ku)[1][:3]
            lv = tuple(round(float(x) / 2, 1) for x in -np.log10(np.maximum(s_, 1e-99)))
            n["with neutrinos" if H3 else "without", tuple(int(round(x)) for x in lv)] += 1
            out.append((on, br, int(h), lv, bool(H3), dd))
    print({k: v for k, v in n.items() if not isinstance(k, tuple)}, round(time() - t0), "s"); [print("  ", k, v) for k, v in n.most_common() if isinstance(k, tuple)]
    pickle.dump(out, open(DIR + "full.pkl", "wb"))


def forces(most="100", clock="100"):
    """how far the three forces are from meeting in the sets of full (nine masses with S^4), all the fields at 0.45 and S = 0.35 (0.1 second); S8=2 in the environment"""
    import build_n30 as M
    rows, t0, seen = [], time(), {}
    for on, br, h, lv, nu, _dd in pickle.load(open(DIR + "full.pkl", "rb")):
        seen.setdefault((on, br), []).append((h, lv, nu))
    for (on, br), v in sorted(seen.items(), key=lambda y: (not y[1][0][2], len(y[0][0])))[:int(most)]:
        if time() - t0 > float(clock):
            print("stopped at", len(rows)); break
        M.Values.size = {i: .45 for i in on}
        pickle.dump((on, br, (1, 0)), open(DIR + "tmp.pkl", "wb"))
        P = U.Point(DIR + "tmp.pkl"); f = [P.forces(M.E1, s_) for s_ in (.35, .1)]
        rows.append((min(float(x[0]) for x in f), len(on), any(x[1][0] < .4 and x[1][1] >= .6 for x in v), v[0][2], on, br))
    rows.sort(key=lambda r: r[0]); a = [round(r[0], 2) for r in rows]
    print("sets", len(rows), "least miss", a[:12], "median", a[len(a) // 2], "| with one heavy up", [round(r[0], 2) for r in rows if r[2] and r[3]][:12], round(time() - t0), "s")
    pickle.dump(rows, open(DIR + "forces.pkl", "wb"))


def two():
    """the same with a rule A of order two, which gives S^4 the charge 1 of 2: sizes 1 and S^4 only"""
    import build_loop20_forces as L
    from scipy.optimize import nnls
    from sixth_susy_parity import coordinates
    X = np.vstack([p.f, p.b]); E_, f = coordinates(X, g.all); K = L.kernel(f(g.all), len(E_), 2)
    Q = f(X) @ K.T % 2; q2f, q2b = Q[:len(p.f)], Q[len(p.f):]; s2 = (f(p.b[N.Js]) @ K.T).sum(0) % 2
    Qf, Qb, qs, on0, ch = pickle.load(open(DIR + "rules.pkl", "rb"))
    S4, V, q0, n, hs, rg = p.b[N.Js].sum(0), p.b[on0], Qb[on0], Counter(), sorted({int(h) for *_, h in U.TERMS}), np.random.default_rng(3)
    A = np.array(list(itertools.product(range(2), repeat=len(K))), np.int64); A = A[A @ s2 % 2 == 1]
    print("independent charges of order two", len(K), "S^4", s2, "rules A", len(A))
    if not len(A):
        return
    co = np.array(list(itertools.product(range(3), repeat=len(qs))), np.int64)
    B = co[(co @ qs % 3 == 0) & co.any(1)]; B = B[B[np.arange(len(B)), np.argmax(B != 0, 1)] == 1]
    w0, seen, out = parts(Qf), {}, []
    Z = q2b[on0] @ A.T % 2 == 0
    for c in B:
        w = good_B(w0, c, Qb[hs], Qb[ch])
        if isinstance(w, str):
            continue
        i = q0 @ c % 3 == 0; n["B"] += 1
        for k in range(len(A)):
            j = i & Z[:, k]; key = j.tobytes(); n["pairs"] += 1
            if key not in seen:
                seen[key] = j.sum() > 1 and nnls(V[j].T, -S4)[1] < 1e-6
            if seen[key]:
                n["S balanced"] += 1; n["S balanced, S6 left", w] += 1; best = None
                for h in hs:
                    if Qb[h] @ c % 3 == 0:
                        def grid(I, J, sg, h_=None):
                            M = np.zeros((len(I), len(J)))
                            for a, x in enumerate(I):
                                for b, y in enumerate(J):
                                    u = Qf[x] + Qf[y] + (0 if h_ is None else Qb[h_]); v_ = q2f[x] + q2f[y] + (0 if h_ is None else q2b[h_])
                                    M[a, b] = (u @ c % 3 == 0) * .01**int(v_ @ A[k] % 2) * rg.uniform(.5, 1.5)
                            return M
                        ker = lambda m: np.linalg.svd(m.T)[2][np.linalg.matrix_rank(m, tol=1e-9):].T if m.any() else np.eye(len(m))
                        kq, ku = ker(grid(*KIN["Q"], 0)), ker(grid(*KIN["u"], 0))
                        s_ = np.linalg.svd(kq.T @ grid(KIN["Q"][0], KIN["u"][0], 1, h) @ ku)[1][:3]
                        lv = tuple(int(round(float(x) / 2)) for x in -np.log10(np.maximum(s_, 1e-99)))
                        n["powers", w, lv] += 1; best = (h, lv)
                out.append((on0[j], c, A[k], best, w))
    for k, v in sorted(n.items(), key=str):
        print("  ", k, v)
    pickle.dump(out, open(DIR + "two.pkl", "wb"))


def balance(clock="100"):
    """every pair that leaves a top alone, whatever the powers of S^4 of the other two families: can the fields neutral under both rules balance the D terms of S? how many heavy up quarks without S^4; to local/nine/step4_balance.pkl"""
    from scipy.optimize import nnls
    out = pickle.load(open(DIR + "pairs.pkl", "rb"))
    Qf, Qb, _qs, on0, ch = pickle.load(open(DIR + "rules.pkl", "rb"))
    S4, V, q0, t0, n, good, seen = p.b[N.Js].sum(0), p.b[on0], Qb[on0], time(), Counter(), [], {}
    z, B = parts(Qf), {}
    done = set()
    for k, (c, a, t, x, y, w) in enumerate(out):
        if (c.tobytes(), a.tobytes(), x, y) in done:
            continue
        done.add((c.tobytes(), a.tobytes(), x, y))
        if time() - t0 > float(clock):
            print("stopped at", k, "of", len(out)); break
        n["pairs"] += 1; n["pairs", x, y] += 1
        if c.tobytes() not in B:
            i = q0 @ c % 3 == 0; B[c.tobytes()] = nnls(V[i].T, -S4)[1] < 1e-6 if i.any() else False
        if not B[c.tobytes()]:
            continue
        i = (q0 @ c % 3 == 0) & (q0 @ a % 3 == 0); key = i.tobytes()
        if key not in seen:
            seen[key] = i.any() and nnls(V[i].T, -S4)[1] < 1e-6
        if seen[key]:
            J = lambda X, sg=1: 3 * (X @ a % 3) + X @ c % 3
            nF, nC = net(J(z["F"][0]), J(z["F"][1])), net(J(z["C"][0]), J(z["C"][1]))
            q = Qb[t[2]]                                                   # the Higgs of the top
            M = np.array([[int((u // 3 + v // 3 + q @ a) % 3 == 0 and (u % 3 + v % 3 + q @ c) % 3 == 0) for v in range(9) for _ in range(max(nC[v], 0))] for u in range(9) for _ in range(max(nF[u], 0))])
            heavy = int(np.linalg.matrix_rank(M * np.random.default_rng(1).uniform(.5, 1.5, M.shape)))
            n["S balanced"] += 1; n["S balanced", x, y, "heavy ups at S^0", heavy] += 1
            good.append((on0[i], c, a, t, x, y, w, heavy))
    print({k: v for k, v in n.items() if not isinstance(k, tuple)}, round(time() - t0), "s", "B rules", len(B), "with S balanced", sum(B.values()))
    for k, v in sorted((k, v) for k, v in n.items() if isinstance(k, tuple) and k[0] != "pairs"):
        print("  ", k[1:], v, "of", n["pairs", k[1], k[2]])
    pickle.dump(good, open(DIR + "balance.pkl", "wb"))


def levels(z, c, a, q):
    """up quarks with the Higgs of charge q: generic rank of the 3 x 3 mass matrix with products without S^4, and the sizes of the three masses with E = S^4 = 0.01 (F with its mirror first: masses M, M E, M E^2)"""
    rg, E = np.random.default_rng(3), .01
    ok = lambda u, v, w: (u @ c + v @ c + w @ c) % 3 == 0
    size = lambda u, v, w: E**int((u @ a + v @ a + w @ a) % 3) if ok(u, v, w) else 0.        # n = q_A(total), S^4 has charge 1
    K = []
    for x, y in (z["F"], z["C"]):
        m = np.array([[size(u, -v, 0 * u) for v in y] for u in x]).reshape(len(x), len(y)) * rg.uniform(.5, 1.5, (len(x), len(y)))
        K.append((np.linalg.svd(m.T)[2][np.linalg.matrix_rank(m, tol=1e-9):].T if m.any() else np.eye(len(x)), x))
    Y = np.array([[size(u, v, q) for v in K[1][1]] for u in K[0][1]]) * rg.uniform(.5, 1.5, (len(K[0][1]), len(K[1][1])))
    return tuple(int(round(x)) if x < 99 else 99 for x in -np.log10(np.maximum(np.linalg.svd(K[0][0].T @ Y @ K[1][0])[1][:3], 1e-99)) / 2)


def balanced(part="0", of="1", clock="100"):
    """all the pairs (rule B that passes, any rule A) where the D terms of S balance with fields neutral under both: powers of S^4 of the three up quarks with each Higgs of the top that B leaves neutral; to local/nine/step4_bal_PART.pkl"""
    from scipy.optimize import nnls
    Qf, Qb, qs, on0, ch = pickle.load(open(DIR + "rules.pkl", "rb"))
    S4, V, q0, t0, n, good, seen = p.b[N.Js].sum(0), p.b[on0], Qb[on0], time(), Counter(), [], {}
    z = parts_signed(Qf)
    w0 = parts(Qf)
    hs = sorted({int(h) for *_, h in U.TERMS})
    co = np.array(list(itertools.product(range(3), repeat=len(qs))), np.int64)
    B = co[(co @ qs % 3 == 0) & co.any(1)]; B = B[B[np.arange(len(B)), np.argmax(B != 0, 1)] == 1]
    A = co[co @ qs % 3 == 1]
    B = [(c, w) for c in B if not isinstance(w := good_B(w0, c, Qb[hs], Qb[ch]), str)]
    for c, w in B[int(part)::int(of)]:
        if time() - t0 > float(clock):
            print("stopped"); break
        i = q0 @ c % 3 == 0; n["B"] += 1
        if not i.any() or nnls(V[i].T, -S4)[1] > 1e-6:
            continue
        n["B with S balanced"] += 1
        idx = np.flatnonzero(i); a = A[A[:, int(np.argmax(c != 0))] == 0]
        Zr = q0[idx] @ a.T % 3 == 0
        for k in range(len(a)):
            on = idx[Zr[:, k]]; key = on.tobytes(); n["pairs"] += 1
            if key not in seen:
                seen[key] = len(on) > 1 and nnls(V[on].T, -S4)[1] < 1e-6
            if seen[key]:
                n["pairs with S balanced"] += 1
                done = set()
                for h in hs:
                    q = Qb[h]; j = int(q @ a[k] % 3)
                    if q @ c % 3 == 0 and j not in done:
                        done.add(j); lv = levels(z, c, a[k], q); n["powers", lv] += 1
                        good.append((on0[on], c, a[k], h, lv, w))
    print({k: v for k, v in n.items() if not isinstance(k, tuple)}, round(time() - t0), "s"); print("   powers of S^4 of top, charm, up (99 never):", Counter({k[1]: v for k, v in n.items() if isinstance(k, tuple)}).most_common(30))
    pickle.dump(good, open(DIR + f"bal_{part}.pkl", "wb"))


def parts_signed(Qf):
    """charges of F and F^c and of their mirrors, without changing the sign"""
    return dict(F=(Qf[KIN["Q"][0]], -Qf[KIN["Q"][1]] % 3), C=(Qf[KIN["u"][0]], -Qf[KIN["u"][1]] % 3))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
