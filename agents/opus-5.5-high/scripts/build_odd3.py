# ruff: noqa: B007, E501, E731, E741, N803, N806, UP031
r"""build-odd3: three light odd triplets and nothing else (report build-odd3.md)

A finite rule of order N is a character of the charges of the visible fields (with the sector) that leaves colour and the weak force alone.  Every neutral field with a value must be neutral under it.
finite LIST q reading N : every rule of order N, light pairs counted from below (build_odd3.cpp).
refine LIST q reading N STORE : D = 0 for the sets that finite() keeps.
ask LIST q reading ASKS secs first each : complete tree over sets of values, all conditions at once (build_odd3_tree.cpp); ASKS in problem().
best LIST q reading first : the sets found, with true orders and miss.   charged / anomaly LIST q reading : W under exact rules; the premise of the sum rules.
The two programs, compiled, are looked for in the folder $S.
"""
import collections
import itertools
import subprocess
import sys
from pathlib import Path

import build_eight as E
import build_noexo_string as NX
import numpy as np

C = collections.Counter
HERE = Path(__file__).parent
KIND = ["Q", "~Q", "u", "~u", "e", "~e", "d", "~d", "L", "~L"]


def model(path, q, reading):
    _, r, V, W = next(w for i, w in enumerate(NX.rows(path)) if i == int(q))
    s, R = E.load(path, *r)
    return r, s, E.Model(s, R[int(reading)])


def smith(A):
    """whole matrices U, D with A V = (echelon) D: returns V (columns) and the diagonal, so that x with A x = 0 mod N is V y with d_i y_i = 0 mod N"""
    A = np.array(A, object)
    m, n = A.shape
    V = np.array(np.eye(n, dtype=int), object)
    d, r = [], 0
    while r < min(m, n) and A[r:, r:].any():
        w = [(abs(A[i, j]), i, j) for i in range(r, m) for j in range(r, n) if A[i, j]]
        _, i, j = min(w)
        A[[r, i]] = A[[i, r]]
        A[:, [r, j]] = A[:, [j, r]]
        V[:, [r, j]] = V[:, [j, r]]
        for i in range(r + 1, m):
            A[i] = A[i] - (A[i, r] // A[r, r]) * A[r]
        for j in range(r + 1, n):
            k = A[r, j] // A[r, r]
            A[:, j] = A[:, j] - k * A[:, r]
            V[:, j] = V[:, j] - k * V[:, r]
        if not A[r + 1:, r].any() and not A[r, r + 1:].any():
            d.append(abs(int(A[r, r])))
            r += 1
    return V, d


def characters(M, N):
    """generators of all rules of order N (rows: value of each field, -1 for fields that feel SU(8)), and their orders"""
    s = M.s
    vis = np.flatnonzero((np.abs(s.p @ M.G8.T) < 1e-6).all(1))
    b = E.basis(M.pp[vis])
    c = np.c_[E.coords(b, M.pp[vis]), s.a[vis]].astype(object)
    rel = np.c_[E.coords(b, np.round(M.S[[0, 1, 3]] * 72).astype(int)), np.zeros((3, 1), int)].astype(object)
    rel = np.r_[rel, [[0] * len(b) + [6]]]
    V, d = smith(rel)
    d = d + [0] * (len(V) - len(d))
    out, orders = [], []
    for i, k in enumerate(d):
        g = int(np.gcd(k, N))                                                # y_i in (N / g) Z
        if g > 1:
            col = V[:, i] * (N // g)
            z = np.full(len(s.p), -1)
            z[vis] = np.array([int(x) % N for x in c @ col])
            if z[vis].any():
                out.append(z)
                orders.append(g)
    return np.array(out), orders


def breakers(M):
    """neutral fields that feel SU(4) x SU(2)_R (or its like): those charged under a root of the visible group outside colour, weak and hypercharge"""
    s, y = M.s, E.null_y(M.S)
    g = np.vstack([w for n, w, l in s.G if l == 1 and np.abs(w @ y).max() > 1e-6])
    return set(M.at["N"][(np.abs(s.p[M.at["N"]] @ g.T) > 1e-6).any(1)].tolist())


def finite(path, q, reading, N, loose=""):
    r, s, M = model(path, q, reading)
    N = int(N)
    G, o = characters(M, N)
    br = breakers(M)
    f = [(k, i) for k, z in enumerate(KIND) for i in M.at[z]] + [(10 + (int(i) in br), int(i)) for i in M.at["N"]]
    text = f"{N} {len(G)}\n{' '.join(map(str, o))}\n{len(f)}\n{' '.join(str(k) for k, _ in f)}\n" + "\n".join(" ".join(str(g[i]) for _, i in f) for g in G)
    par = E.rules(M)[2]
    text += f"\n{len(par)}\n" + "\n".join(" ".join(str(int(w[0][i])) for _, i in f) for w in par) + "\n"
    print("string", q, r, "reading", reading, "order", N, "generators", len(G), o, flush=True)
    out = subprocess.run([str(EXE), *([loose] if loose else [])], input=text, capture_output=True, text=True, check=True).stdout.splitlines()
    rows = [list(map(int, l.split()[1:])) for l in out if l.startswith("rule ")]
    print("\n".join(l for l in out if not l.startswith("rule ")), flush=True)
    return M, G, o, rows


def refine(path, q, reading, N, store, secs="100", show="6"):
    """the different sets of values kept by finite(): D = 0, forces left, masses, hidden terms, miss.  STORE keeps the list of finite() so that it runs only once"""
    import time

    import build_colour as BC
    if not Path(store).exists():
        M, G, o, rows = finite(path, q, reading, N)
        Path(store).write_text("\n".join(" ".join(map(str, w)) for w in rows))
    else:
        M = model(path, q, reading)[2]
        G, o = characters(M, int(N))
    rows = [list(map(int, l.split())) for l in Path(store).read_text().splitlines()]
    t0, N, s = time.time(), int(N), M.s
    half, par, NN = len(G) // 2, E.rules(M)[2], M.at["N"]
    weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
    tally, got, seen = C(), [], set()

    def value(i, j):
        z = np.zeros(len(s.p), int)
        for a, b, n in ((0, half, i), (half, len(G), j)):
            for g in range(a, b):
                z += n % o[g] * G[g]
                n //= o[g]
        return z % N
    for i, j, p, *kind in rows:
        z, odd = value(i, j), par[p][0]
        on = NN[(z[NN] == 0) & ~odd[NN]]
        v = M.flat(on)
        if not len(v):
            tally["no D = 0"] += 1
            continue
        left, broken, _ = BC.visible(M, v)
        tally["D = 0, roots beyond ours %d" % (left - 8)] += 1
        key = tuple(v), odd[np.r_[M.at["d"], M.at["~d"], M.at["L"], M.at["~L"]]].tobytes()
        if left > 8 or key in seen:
            continue
        seen.add(key)
        got.append((v, odd, z, dict(broken), kind))
    print(dict(tally), "different", len(got), flush=True)
    out = []
    for v, odd, z, broken, kind in got:
        if time.time() - t0 > float(secs):
            print("clock after", len(out))
            break
        T = BC.Terms(M, v, 4)
        tab, _ = BC.table(M, T, v, odd, broken)
        lam, pf = E.braking(M, T)[1]
        out.append((BC.miss(tab, broken, weak, E.loop_size(M, v), min(lam, 9) + min(pf, 5), None), len(v), kind, {"".join(k) if k == "Higgs" else k[0] + " " + k[1]: w for k, w in tab.items()}, (lam, pf), E.light_top(M, T, odd)))
    for w in sorted(out, key=lambda w: w[0][0])[: int(show)]:
        print("  ", w, flush=True)
    return M, got


def eights(M):
    """charges, away from SU(8), of the 28 and of the four antieights"""
    s, hw = M.s, M.G8
    out = np.eye(33) - np.linalg.pinv(hw) @ hw
    ones = [i for i in range(len(s.p)) if s.b[i] == 0 and (np.abs(s.p[i] @ hw.T) > 1e-6).any()]
    k = lambda I: np.array(sorted({(int(s.a[i]), *np.round(72 * s.p[i] @ out).astype(int).tolist()) for i in I}))[:, 1:] / 72
    return k(ones), k(np.flatnonzero(s.b == 1))


def problem(M, odd, asks, top=None, pairing=None):
    """one parity as text for build_odd3_tree.cpp.  asks, letters: T = exactly three odd triplet pairs light; D = even triplets heavy; H = one even pair of doublets light at least; L = the others heavy; l = odd doublets heavy;
    q = pairs Q, u, e heavy but for the eaten ones; t = a term Q u H_u for an even H_u; f = top at first order: for each such term (top = its three fields) the three fields must be able to be light, that is, the heavy pairs are made without them; 8 = 28.8bar.8bar for two pairs of eights; 4 = 28^4"""
    s, NN = M.s, M.at["N"]
    on = NN[~odd[NN]]
    full = np.c_[M.pp, s.a]
    kinds = np.unique(full[on], axis=0)
    kinds = kinds[kinds.any(1)]
    br = breakers(M)
    hot = {tuple(full[i]) for i in on if int(i) in br}
    E_, idx = [], {}

    def ent(v):
        v = tuple(int(x) for x in v)
        if v not in idx:
            idx[v] = len(E_)
            E_.append(v)
        return idx[v]
    o = lambda k, p: [i for i in M.at[k] if odd[i] == p]
    ban = sorted({ent(full[i] + full[j]) for i in o("d", 1) for j in o("~d", 1)}) if "T" in asks and len(o("~d", 1)) == 3 else []
    W = []

    def pairs(k, p, need, name):
        X, Y = o(k, p), o("~" + k, p)
        if need(len(X)) > 0 and top:                                         # the heavy pairs must leave the fields of the top term out
            full_n = min(len(X), len(Y))
            X, Y = [i for i in X if i not in top], [j for j in Y if j not in top]
            if X and Y and need(full_n):
                W.append((name, len(X), len(Y), need(full_n), [ent(full[i] + full[j]) for i in X for j in Y]))
            return
        if X and Y and need(min(len(X), len(Y))):
            W.append((name, len(X), len(Y), need(min(len(X), len(Y))), [ent(full[i] + full[j]) for i in X for j in Y]))
    if "T" in asks and len(o("~d", 1)) > 3:                                  # exactly three light among more
        pairs("d", 1, lambda n: 2 - n, "three_light")
        pairs("d", 1, lambda n: n - 3, "other_odd_triplets_heavy")
    if "D" in asks:
        pairs("d", 0, lambda n: n, "even_triplets_heavy")
    if "L" in asks:
        pairs("L", 0, lambda n: n - 1, "other_even_doublets_heavy")
    if "H" in asks:
        pairs("L", 0, lambda n: -n, "Higgs")
    if "l" in asks:
        pairs("L", 1, lambda n: n, "odd_doublets_heavy")
    if "q" in asks:
        for k in "Que":
            pairs(k, 0, lambda n, k=k: n - (k != "Q"), "even_%s_heavy" % k)
            pairs(k, 1, lambda n: n, "odd_%s_heavy" % k)
    any_ = []
    if "t" in asks:
        any_.append(("top", [[ent(full[i] + full[j] + full[h])] for h in o("~L", 0) for i in o("Q", 1) for j in o("u", 1)]))
    hw = M.G8
    out = np.eye(33) - np.linalg.pinv(hw) @ hw
    A = {tuple(np.round(8 * s.p[i] @ hw.T).astype(int)): i for i in range(len(s.p)) if s.b[i] == 0 and (np.abs(s.p[i] @ hw.T) > 1e-6).any()}
    F = {}
    for i in np.flatnonzero(s.b == 1):
        F.setdefault((int(s.a[i]), *np.round(72 * s.p[i] @ out).astype(int).tolist()), {})[tuple(np.round(8 * s.p[i] @ hw.T).astype(int))] = i
    F = [F[k] for k in sorted(F)]
    if "8" in asks:
        w0, a0 = next(iter(A.items()))
        t = {}
        for x, y in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            i, j = next((F[x][u], F[y][v]) for u in F[x] for v in F[y] if not (np.array(w0) + u + v).any())
            t[x, y] = ent(full[a0] + full[i] + full[j])
        any_.append(("28.8.8", [[t[0, 1], t[2, 3]], [t[0, 2], t[1, 3]], [t[0, 3], t[1, 2]]][slice(None) if pairing is None else slice(pairing, pairing + 1)]))
    if "4" in asks:
        ws = list(A)
        q = next((ws[0], x, y, z) for x in ws for y in ws for z in [tuple(-(np.array(ws[0]) + x + y))] if z in A and len({ws[0], x, y, z}) == 4)
        any_.append(("28^4", [[ent(sum(full[A[w]] for w in q))]]))
    X = np.array(E_, np.int64)
    must = [np.sum([X[e] for e in v[0]], 0) for _, v in any_ if len(v) == 1] + [X[e] for _, v in any_ if len(v) == 1 for e in v[0]]
    must += [np.sum([X[e[i * ny + i]] for i in range(nx)], 0) for _, nx, ny, n, e in W if nx == ny == n]
    b = E.basis(np.r_[kinds[:, :33], X[:, :33]])
    zk, ze = E.coords(b, kinds[:, :33]), E.coords(b, X[:, :33])
    U = np.linalg.svd(np.r_[kinds[:, :33] / 72, X[:, :33].astype(float) / 72, M.t[None]], full_matrices=False)
    U = U[2][U[1] > 1e-7]
    fl = lambda v: " ".join("%.12g" % x for x in v @ U.T)
    wh = lambda v: " ".join(map(str, v))
    txt = ["%d %d %d %d" % (len(kinds), len(U), len(b) + 1, len(X))]
    txt += [fl(k[:33] / 72) + " " + wh(z) + " %d %d" % (k[33], tuple(k) in hot) for k, z in zip(kinds, zk, strict=True)]
    txt += [fl(-k[:33].astype(float) / 72) + " " + wh(-z) + " %d" % -k[33] for k, z in zip(X, ze, strict=True)]
    txt += [fl(-M.t), str(len(must))] + [fl(-k[:33].astype(float) / 72) + " " + wh(-E.coords(b, k[None, :33])[0]) + " %d" % -k[33] for k in must] + ["%d %s" % (len(ban), wh(ban)), str(len(W))] + ["%s %d %d %d %s" % (n, x, y, z, wh(e)) for n, x, y, z, e in W]
    txt += [str(len(any_))] + ["%s %d %s" % (n, len(v), " ".join("%d %s" % (len(l), wh(l)) for l in v)) for n, v in any_]
    return "\n".join(txt) + "\n", kinds, on, full


def tops(M, odd):
    """different first-order terms Q u H_u with Q, u odd and H_u even"""
    import build_colour as BC
    T = BC.Terms(M, M.at["N"][:1], 0)
    out = {}
    for h in M.at["~L"]:
        for i in M.at["Q"]:
            for j in M.at["u"]:
                if odd[i] and odd[j] and not odd[h] and T.least(i, j, h) == 0:
                    out.setdefault((tuple(M.pp[i]), tuple(M.pp[j]), tuple(M.pp[h])), (int(i), int(j), int(h)))
    return list(out.values())


def tree(path, q, reading, asks="THDLqt84", secs="100", first="0", each="10", most="200"):
    """complete search for every parity; asks as in problem()"""
    import time
    t0 = time.time()
    r, s, M = model(path, q, reading)
    print("string", q, r, "reading", reading, "asks", asks, flush=True)
    seen, tot = set(), C()
    for a, (odd, _, _) in enumerate(E.rules(M)[2]):
        if a < int(first):
            continue
        nd = [sum(odd[M.at[k]]) for k in ("d", "~d")]
        if nd[1] < 3:
            tot["odd ~d %d, too few" % nd[1]] += 1
            continue
        if time.time() - t0 > float(secs):
            print("clock at parity", a)
            break
        for top, pairing in itertools.product(tops(M, odd) if "f" in asks else [None], range(3) if "8" in asks else [None]):
            txt, kinds, on, full = problem(M, odd, asks, top, pairing)
            if txt in seen:
                continue
            seen.add(txt)
            res = subprocess.run([str(EXE.with_name("build_odd3_tree")), each, most], input=txt, capture_output=True, text=True, check=True).stdout.splitlines()
            tot[res[0].split()[0] + (", some" if any(l.startswith("set") for l in res) else ", none")] += 1
            print("  parity", a, "" if top is None else "top %d %d %d" % top, "" if pairing is None else "eights %d" % pairing, "values", len(kinds), res[0], "|", "; ".join(l[5:] for l in res if l.startswith("dead")), "| %.0f s" % (time.time() - t0), flush=True)
            yield M, odd, [on[[tuple(full[i]) in {tuple(kinds[int(k)]) for k in l.split()[1:]} for i in on]] for l in res if l.startswith("set")]
    print("  sum", dict(tot), flush=True)


def ask(*a):
    for _ in tree(*a):
        pass


def look(path, q, reading, asks="THDLqt", first="0", last="99", each="10", show="4"):
    """the sets found by the tree: orders, masses, hidden terms, light top and the miss"""
    import build_colour as BC
    got = []
    for n, (M, odd, sets) in enumerate(tree(path, q, reading, asks, "100", first, each, "60")):
        weak = round(float((np.abs(M.s.p[M.s.b == 1] @ M.c) > .5).sum() / 2))
        for v in sets:
            left, broken, _ = BC.visible(M, v)
            T = BC.Terms(M, v, 4)
            tab, lost = BC.table(M, T, v, odd, dict(broken) if left == 8 else {})
            lam, pf = E.braking(M, T)[1]
            got.append((BC.miss(tab, dict(broken), weak, E.loop_size(M, v), min(lam, 9) + min(pf, 5), 5 if "far" in asks else None), n, left - 8, len(v), int(np.linalg.matrix_rank(M.s.p[v], tol=1e-6)), {"".join(k) if k == "Higgs" else k[0] + " " + k[1]: w for k, w in tab.items()}, (lam, pf), tuple(map(float, E.light_top(M, T, odd))), M, odd, v))
        if n >= int(last):
            break
    got.sort(key=lambda w: (w[2] > 0, w[0][0]))
    for w in got[: int(show)]:
        print("  miss %s\n     found %d, roots beyond ours %d, values %d, rank %d\n     masses %s\n     28.8bar.8bar twice, 28^4 (to four values) %s, top %s" % w[:8], flush=True)
    return got


def best(path, q, reading, first, each="12", most="12"):
    """the found sets with the true orders beyond four values (integer programme by charges, sectors and planes), and the miss with them"""
    import build_colour as BC
    from scipy.optimize import linear_sum_assignment
    M, odd, sets = next(iter(tree(path, q, reading, "THDLqt", "1", first, each, most)))
    weak = round(float((np.abs(M.s.p[M.s.b == 1] @ M.c) > .5).sum() / 2))
    seen = set()
    for v in sets:
        left, broken, _ = BC.visible(M, v)
        T, memo = BC.Terms(M, v, 4), {}
        tab, _ = BC.table(M, T, v, odd, dict(broken))

        def order(*f, T=T, memo=memo, v=v):
            k = T.P[list(f)].sum(), tuple(T.S[list(f)].sum(0))
            if k not in memo:
                n = T.least(*f)
                memo[k] = n if n < 9 else BC.anyorder(M, v, f)
            return memo[k]
        for z, p in (("d", 0), ("L", 0), ("L", 1)):
            name = z, ("even", "odd")[p]
            if 9 not in tab.get(name, []):
                continue
            X, Y = [i for i in M.at[z] if odd[i] == p], [j for j in M.at["~" + z] if odd[j] == p]
            o = np.array([[order(i, j) for j in Y] for i in X])
            i, j = linear_sum_assignment(o)
            w = sorted(9 if n >= 98 else min(n, 8) for n in o[i, j].tolist())       # 9 = never
            tab[name] = w[:-1] if z == "L" and p == 0 else w
        O = np.array([[order(i, j) for j in M.at["L"] if not odd[j]] for i in M.at["~L"] if not odd[i]])
        top = [min(order(i, j, h) for i in M.at["Q"] if odd[i] for j in M.at["u"] if odd[j]) for h in M.at["~L"] if not odd[h]]
        key = str(tab), str(top)
        if key in seen:
            continue
        seen.add(key)
        lam, pf = E.braking(M, T)[1]
        print("  values", len(v), "| orders", {" ".join(k) if k != "Higgs" else k: w for k, w in tab.items()}, "| even ~L x L", O.tolist(), "| Q u H_u of each", top, "| hidden", (lam, pf), "| miss", BC.miss(tab, dict(broken), weak, E.loop_size(M, v), min(lam, 9) + min(pf, 5), None), flush=True)


def charged(path, q, reading):
    """may the energy W carry a number under an exact rule?  All linear conditions of a term together: charges, sectors, whole H of each plane, right momentum.
    A term is allowed when the fields plus m_i changes of picture add to W = (H 1, 1, 1; rest 0); a change in plane i takes one unit of H_i and adds a root of E6 of its class.  Rules = numbers on the quotient by the changes of picture"""
    import build_colour as BC
    r, s, M = model(path, q, reading)
    k8 = np.array([np.r_[k, np.zeros(8 - len(k))] for k in s.k])
    pic = [np.r_[np.zeros(35), -6 * np.eye(3)[i], 72 * z] for i in range(3) for z in BC.STEP[int(i == 2)]]
    F = np.c_[M.pp, s.a, s.b, np.round(6 * s.h), np.round(72 * k8)].astype(np.int64)
    zero = np.zeros(46, np.int64)
    turn = [zero.copy(), zero.copy()]
    turn[0][33], turn[1][34] = 6, 2
    free = np.round(np.array(pic + turn)).astype(np.int64)
    W = zero.copy()
    W[35:38] = 6
    member = lambda b, v: not _rest(b, v).any()
    b0 = E.basis(free)
    print("string", q, r, "reading", reading, "| W is a sum of changes of picture:", member(b0, W), flush=True)
    b1 = E.basis(np.r_[free, F])
    neutral = [v for v in b1 if not v[:33].any()]
    print("  combinations of fields without left charge: %d generators; all of them sums of changes of picture and whole turns: %s; those that are not: %s" % (len(neutral), all(member(b0, v) for v in neutral), [list(map(int, v[33:])) for v in neutral if not member(b0, v)]), flush=True)
    b2 = E.basis(np.r_[free, W[None]])
    print("  order of W in the quotient:", next((n for n in range(1, 73) if member(b0, n * W)), None), "| generators with W", len(b2), flush=True)


def anomaly(path, q, reading):
    """the premise of the sum rules: for every U(1) that commutes with our forces and SU(8), the anomaly with colour, weak, hypercharge x 3/5 and SU(8) is one number, minus the trace over 12 or so"""
    r, s, M = model(path, q, reading)
    y = E.null_y(M.S)
    y = y / np.unique(np.round(np.abs(s.p[M.at["e"]] @ y), 9))[0]
    fix = np.vstack([M.S, M.G8])
    out = np.eye(33) - np.linalg.pinv(fix) @ fix
    c = lambda r: (s.p.T * (s.p @ r) ** 2).sum(1) @ out
    four = dict(colour=c(M.S[0]) / 2, weak=c(M.S[3] if abs(M.S[3] @ M.S[0]) < 1e-9 and abs(M.S[3] @ M.S[1]) < 1e-9 else M.S[1]) / 2, Y=1.2 * c(y), su8=c(M.G8[0] * (1 if abs(s.p @ M.G8[0]).max() < 2.5 else .5)) / 2)
    t = M.t @ out
    n = np.linalg.norm(t)
    print("string", q, r, "reading", reading, "| anomaly / trace:", {k: round(float(v @ t / n**2), 5) for k, v in four.items()}, "| part not along the trace:", {k: round(float(np.linalg.norm(v - (v @ t) * t / n**2) / n), 6) for k, v in four.items()}, flush=True)


def _rest(b, v):
    v = np.array(v, object).copy()
    for q in b:
        c = next(i for i, x in enumerate(q) if x)
        if v[c] % q[c]:
            return v
        v = v - v[c] // q[c] * q
    return v


if __name__ == "__main__":
    import os
    EXE = Path(os.environ["S"]) / "build_odd3"
    dict(finite=finite, refine=refine, ask=ask, charged=charged, look=look, best=best, anomaly=anomaly)[sys.argv[1]](*sys.argv[2:])
