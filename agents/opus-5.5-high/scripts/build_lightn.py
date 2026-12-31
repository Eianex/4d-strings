# ruff: noqa: E501, E731
"""build-lightn: what keeps one right-handed neutrino light (R17815-R17819, R17830-R17839)

rules C N P mix [part parts] : content C of the 25 two-copy strings, hidden SU(N) kept, every rule of order P (3 or 4) of its charges that leaves three families and one Higgs pair,
              gives mass to every quark and charged lepton, lets the quarks mix (mix; empty = not asked) and lets D = 0 leave only our forces and the hidden one: net number of odd (N) and even (S) neutral fields
stored      : what the 1175 stored field sets of M65 leave
simple P    : M65, rules of order P equal on the quark families, by the breaking terms they allow (redoes a part of build_crack)
light KEY   : M65 at a stored vacuum, odd neutral fields without mass through four values, whatever the couplings
weigh KEY x : their mass with every product of seven values (x: common size instead of the stored ones)
last        : a scalar too light to give gauginos decays last
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_lightn.py rules 23 2 4 mix 0 2    (needs build_sisters.py, build_quiet.py, build_m65two.py and their data, branch build-planefam)
"""
import collections
import itertools
import sys
import time

import numpy as np

C = collections.Counter


def smith(A):
    """D, V with U A V = D diagonal, V unimodular (A integer)"""
    A = [[int(x) for x in r] for r in A]
    m, n = len(A), len(A[0])
    V = [[int(i == j) for j in range(n)] for i in range(n)]
    d, k = [], 0
    while k < min(m, n):
        piv = [(abs(A[i][j]), i, j) for i in range(k, m) for j in range(k, n) if A[i][j]]
        if not piv:
            break
        _, i, j = min(piv)
        A[k], A[i] = A[i], A[k]
        for M in (A, V):
            for r in M:
                r[k], r[j] = r[j], r[k]
        done = True
        for i in range(k + 1, m):
            q = A[i][k] // A[k][k]
            if q:
                A[i] = [a - q * b for a, b in zip(A[i], A[k], strict=True)]
            done &= not A[i][k]
        for j in range(k + 1, n):
            q = A[k][j] // A[k][k]
            if q:
                for M in (A, V):
                    for r in M:
                        r[j] -= q * r[k]
            done &= not A[k][j]
        if done:
            bad = next(((i, j) for i in range(k + 1, m) for j in range(k + 1, n) if A[i][j] % A[k][k]), None)
            if bad:
                A[k] = [a + b for a, b in zip(A[k], A[bad[0]], strict=True)]
                continue
            d.append(abs(A[k][k]))
            k += 1
    return d, np.array(V, dtype=np.int64)


def setup(content, hidden):
    import build_m65two as A
    B, G = A.B, A.G
    v = A.m65() if (content, hidden) == (23, 2) else B.make(content, hidden)
    f = v.f
    Bs = G.lattice_basis(f.raw)
    x = G.coords(Bs, f.raw)
    # hidden roots as integer charges: differences of charges of fields
    M = np.linalg.lstsq(f.X, f.raw.astype(float), rcond=None)[0]           # raw = X M
    assert np.allclose(f.X @ M, f.raw, atol=1e-6)
    r1 = np.array([r @ np.array(G.CT[0]).T for r in G.SM[:3]])
    two = np.vstack([r1, v.s.D[:3] - r1])                                  # colour and weak roots of each copy
    assert all(min(abs(np.vstack([f.roots, -f.roots]) - r).sum(1)) < 1e-6 for r in two), "copy roots"
    q = np.vstack([two, f.roots[v.K]]) @ M
    assert np.allclose(q, np.round(q), atol=1e-6), "roots not in the charge lattice"
    rt = G.coords(Bs, np.round(q).astype(int))
    return A, v, x, rt


def characters(rt, p):
    """columns generate every rule of order p trivial on the roots; the range of each coefficient"""
    d, V = smith(rt)
    gen, size = [], []
    for i in range(V.shape[0]):
        g = np.gcd(d[i], p) if i < len(d) else p
        if g > 1:
            gen.append(V[:, i] * (p // g))
            size.append(int(g))
    return np.array(gen).T % p, size


def families(v, s, x, N, p, kinds, mix=False):
    """filter: three whole families of each kind without light mirrors, and one join of colour and one of weak that the rule lets on"""
    ty, tw, xc = {}, np.round(v.X @ s.D.T).astype(int), x[v.m.fa]
    for k, z in kinds.items():
        g = (tw == v.o * np.array(z)).all(1).astype(int) - (tw == -v.o * np.array(z)).all(1)      # true charges: diagonal of the two copies
        i = np.nonzero(g)[0]
        y, inv = np.unique(xc[i] @ N % p, axis=0, return_inverse=True)
        inv = inv.ravel()
        ty[k] = (y.astype(np.float32), np.bincount(inv, np.maximum(g[i], 0)), np.bincount(inv, np.maximum(-g[i], 0)))
    link = {k: np.array([x[a] for a in s.links if bool(s.w1[a, :2].any()) == k]) for k in (True, False)}
    lk = [np.unique(y @ N % p, axis=0).astype(np.float32) for y in link.values()]

    def keep(c):
        for k in ("Q", "u", "e", "d", "L"):
            y, gp, gm = ty[k]
            u = (c @ y.T) % p
            net = np.stack([(u == z) @ gp - (u == (-z) % p) @ gm for z in range(p)], 1)
            c = c[(net >= 0).all(1) & (not mix or k not in "Qud" or net.max(1) == 3) if k != "L" else np.minimum(net, 0).sum(1) >= -1]
        for y in lk:
            c = c[((c @ y.T) % p == 0).any(1)]
        return c
    return keep


def digits(i, size):
    c = np.zeros((len(i), len(size)), np.float32)
    for j, q in enumerate(size):
        c[:, j] = i % q
        i = i // q
    return c


def scan(test, size, t0, base=None, limit=85):
    total, out, block = int(np.prod(size, dtype=object)), [], 2**17
    for a in range(0, total, block):
        if time.time() - t0 > limit:
            print("STOPPED at", round(a / total, 3), flush=True)
            break
        c = digits(np.arange(a, min(a + block, total)), size)
        out.append(test(c if base is None else base + 2 * c))
    return np.vstack(out).astype(np.int64)


def rules(content="23", hidden="2", order="3", mix="", part="0", parts="1"):
    t0 = time.time()
    A, v, x, rt = setup(int(content), int(hidden))
    p = int(order)
    N, size = characters(rt, p)
    print(f"content {content} hidden SU({hidden}) order {p}: rules {np.prod(size, dtype=object)}", size, flush=True)
    if p == 4:                                                  # first the rule modulo 2, then its lifts
        assert set(size) == {4}
        two = [2] * len(size)
        k2 = scan(families(v, v.s, x, N, 2, A.B.KIND, bool(mix)), two, t0)
        ok, _ = charged(A, v, x, N, k2, 2)
        k2 = k2[ok]
        neu, P, need = space(A, v)
        zero, back = np.unique(k2 @ (x[v.m.fa[neu]] @ N).T % 2 == 0, axis=0, return_inverse=True)
        bad, sure, _ = blocked(P, zero, need, t0)
        k2 = k2[sure[back.ravel()] & k2.any(1)]
        print("rules modulo 2 that pass charges and D = 0 (without the trivial one):", len(k2), "undecided", int((~bad & ~sure).sum()), round(time.time() - t0, 1), "s", flush=True)
        fam = families(v, v.s, x, N, 4, A.B.KIND, bool(mix))

        def test(c):
            c = fam(c)
            return c[charged(A, v, x, N, c, 4)[0]] if len(c) else c

        keep = [scan(test, two, t0, base=b, limit=95) for b in k2[int(part)::int(parts)] if time.time() - t0 < 95]
        print("lifted", len(keep), "of", len(k2[int(part)::int(parts)]), flush=True)
        keep = np.vstack(keep)
    else:
        keep = scan(families(v, v.s, x, N, p, A.B.KIND, bool(mix)), size, t0)
    print("with both joins, three whole families and no light mirror:", len(keep), round(time.time() - t0, 1), "s", flush=True)
    ok, net = charged(A, v, x, N, keep, p)
    keep = keep[ok]
    print("nothing charged left over besides three families and one Higgs pair:", len(keep), round(time.time() - t0, 1), "s")
    pat = [pattern({k: n[i] for k, n in net.items()}, p) for i in range(len(keep))]
    q = C((len(z) > 0, any((a + h) % p for a, h, _ in z)) for z in pat)
    print("(quarks and charged leptons can all have mass, the rule forbids Hu Hd):", dict(q), flush=True)
    good = np.array([len(z) > 0 and (not mix or net["Q"][i].max() == 3) for i, z in enumerate(pat)], bool)
    print("and the three quark families in one class, so that they mix:" if mix else "kept, mixing not asked:", int(good.sum()), flush=True)
    return finish(A, v, x, N, keep[good], p, t0, [z for z, g in zip(pat, good, strict=True) if g]) if good.any() else []


def space(A, v):
    """neutral fields without hidden charge and their charges in the directions that must be broken"""
    neu = np.nonzero(v.neu & ~v.ch)[0]
    need = 22 - 4 - v.kr
    sv = np.linalg.svd(v.X[neu])
    n = int((sv[1] > 1e-7).sum())
    anom = float(np.linalg.norm(v.s.s.m @ v.s.s.X))
    assert n == need and anom < 1e-6, ("rank or anomalous U(1)", n, need, anom)
    return neu, v.X[neu] @ sv[2][:need].T, need


def charged(A, v, x, N, keep, p):
    """net number of light fields by class for every true charge (diagonal colour and weak, hypercharge, hidden weight): only three families and one Higgs pair may stay"""
    D = v.s.D
    t = np.round(np.hstack([v.X @ D.T, v.X @ v.f.roots[v.K].T]), 4) + 0.0
    y = (x[v.m.fa] @ N % p).astype(np.float32)
    grp = collections.defaultdict(list)
    for a, w in enumerate(map(tuple, t.tolist())):
        grp[w].append(a)
    fam = {}
    for k, z in A.B.KIND.items():
        fam[tuple(float(v.o * b) + 0.0 for b in z) + (0.0,) * (t.shape[1] - 4)] = k
    ok, net = np.ones(len(keep), bool), {}
    for w in grp:
        m = tuple(-b + 0.0 for b in w)
        if not any(w):
            continue
        if min(w[:3]) < 0 or (w[1] + 0.0, w[0] + 0.0, w[2], m[3], *w[4:]) in fam:   # highest weights are enough; the mirrors of a family are counted with it
            continue
        cl = [(keep.astype(np.float32) @ y[grp.get(q, [])].T) % p for q in (w, m)]
        n = np.stack([(cl[0] == z).sum(1) - (cl[1] == (-z) % p).sum(1) for z in range(p)], 1)
        k = fam.get(w)
        if k:
            net[k] = n
        else:
            ok &= (n == 0).all(1)
    for k in ("Q", "u", "d", "e"):
        ok &= (net[k] >= 0).all(1) & (net[k].sum(1) == 3)
    ok &= (np.minimum(net["L"], 0).sum(1) >= -1) & (net["L"].sum(1) == 3)
    return ok, {k: n[ok] for k, n in net.items()}


def pattern(net, p):
    """choices (Hd, Hu) of the light Higgs pair, protected by the rule or not, that let every quark and charged lepton have a mass"""
    lo, res = net["L"], []
    for a in range(p):                                         # class of Hd
        for h in range(p):                                     # class of Hu
            L = lo.copy()
            L[a] -= 1
            L[(-h) % p] += 1
            if (L < 0).any():
                continue
            r = np.arange(p)
            if (net["u"][(-h - r) % p] == net["Q"]).all() and (net["d"][(-a - r) % p] == net["Q"]).all() and (net["e"][(-a - r) % p] == L).all():
                res.append((a, h, tuple(L.tolist())))
    return res


def blocked(P, zero, need, t0, limit=95):
    """sets of fields (rows of zero) whose D = 0 leaves more forces than ours and the hidden one. Without anomalous U(1) that happens exactly when
    some direction y has y.q >= 0 on the whole set and not zero on all of it, or when the charges do not span; each y found decides many sets at once"""
    from scipy.optimize import linprog
    bad, sure = np.zeros(len(zero), bool), np.zeros(len(zero), bool)
    order, lps = np.argsort(-zero.sum(1), kind="stable"), 0
    for a in order.tolist():
        if bad[a]:
            continue
        if time.time() - t0 > limit:
            break
        E = P[zero[a]]
        lps += 1
        if len(E) <= need or np.linalg.matrix_rank(E, tol=1e-7) < need:
            bad |= (zero <= zero[a]).all(1)
            continue
        r = linprog(-E.sum(0), A_ub=np.vstack([-E, E]), b_ub=np.r_[np.zeros(len(E)), np.ones(len(E))], bounds=(None, None))
        assert r.status == 0, r.message
        if -r.fun < 1e-6:
            sure[a] = True
            continue
        q = P @ r.x
        assert (q[zero[a]] > -1e-7).all()
        for sg in (q, -q):
            neg, pos = sg < -1e-7, sg > 1e-7
            bad |= ~(zero & neg).any(1) & (zero & pos).any(1)
    return bad, sure, lps


def finish(A, v, x, N, keep, p, t0, pat):
    """a rule must be respected by a vacuum: D = 0 with only our forces and the hidden one, first with every neutral field the rule allows, then with only its even ones"""
    B, G, Q, fa = A.B, A.G, A.Q, v.m.fa
    neu, P, need = space(A, v)
    cl = ((keep.astype(np.float32) @ (x[fa[neu]] @ N % p).T.astype(np.float32)) % p).astype(np.int8)
    zero, back = np.unique(cl == 0, axis=0, return_inverse=True)
    back = back.ravel()
    bad, sure, lps = blocked(P, zero, need, t0)
    print("neutral components", len(neu), "; different sets of allowed neutral fields", len(zero), "; D = 0 fails", int(bad.sum()), "passes", int(sure.sum()), "not decided", int((~bad & ~sure).sum()), "; programs", lps, round(time.time() - t0, 1), "s", flush=True)
    par = {}
    for h in parities(A, v):
        par.setdefault(tuple(G.par(v.bits & h)[fa[neu]].tolist()), h)
    W, hs = np.array(list(par)) == 1, list(par.values())
    print("matter parities, different on the neutral fields", len(W), flush=True)
    # net number of odd and even neutral fields for every rule and parity; only distinct rules (on the neutral fields and in the pattern of the charged ones)
    one = {(cl[i].tobytes(), str(pat[i])): i for i in range(len(cl)) if sure[back.ravel()[i]]}
    ids = np.array(list(one.values()))
    s1 = (cl[ids] == 1).astype(np.int64) - (cl[ids] == p - 1)
    nN, nS = s1 @ W.T.astype(np.int64), s1 @ (~W).T.astype(np.int64)
    print("distinct rules whose neutral fields allow D = 0:", len(ids), "; rule and parity pairs by net (N, S):", dict(C(zip(abs(nN).ravel().tolist(), abs(nS).ravel().tolist(), strict=True)).most_common(14)), flush=True)
    todo = collections.defaultdict(list)
    for i, w in zip(*np.nonzero(nN), strict=True):
        todo[tuple((cl[ids[i]] == 0) & ~W[w])].append((i, w))
    zz = np.array(list(todo))
    out, good = C(), []
    if len(zz):
        b2, s2, _ = blocked(P, zz, need, t0, 105)
        print("pairs with a net N: sets of even fields allowed", len(zz), "D = 0 fails", int(b2.sum()), "passes", int(s2.sum()), "not decided", int((~b2 & ~s2).sum()), round(time.time() - t0, 1), "s", flush=True)
        for z in zz[s2]:
            F = Q.flat(v, neu[z].tolist())
            j = {bool(v.w1[q[0], :2].any()) for q in v.joins if set(q) <= set(F)}
            for i, w in todo[tuple(z)]:
                n = (abs(int(nN[i, w])), abs(int(nS[i, w])))
                tag = "PASSES" if B.only_ours(v, F) and len(j) == 2 else "a join stays off"
                out[f"{tag}, net (odd N, even S) {n}, (Hd, Hu, L) {pat[ids[i]]}"] += 1
                if tag == "PASSES":
                    good.append((len(F), n, hs[w], keep[ids[i]].tolist(), pat[ids[i]], F))
    for k, z in out.items():
        print("  ", k, ":", z)
    print(round(time.time() - t0, 1), "s", flush=True)
    show = {}
    for g in good:
        show.setdefault((g[1], str(g[4])), g)
    for g in list(show.values())[:12]:
        print("   fields on", g[0], "net", g[1], "parity", g[2], "rule", g[3], "(Hd, Hu, L)", g[4])
    return good


def parities(A, v):
    G, s, f = A.G, v.s, v.f
    H = np.array([0], dtype=np.int64)
    for q in v.ns:
        H = np.concatenate([H, H ^ q])
    sg = [np.array([int(m) * ((tuple(w) == tuple(v.o * x for x in z)) - (tuple(w) == tuple(-v.o * x for x in z))) for w, m in zip(s.w.tolist(), f.m, strict=True)]) for z in A.B.KIND.values()]
    ks = [h for h in H.tolist() if all((g * (p := G.par(v.bits & h))).sum() == 3 and (g * (1 - p)).sum() == 0 for g in sg)]
    return ks


def stored():
    A, v, x, rt = setup(23, 2)
    q = C()
    for E, _, _ in A.sets():
        d, _ = smith(np.vstack([np.unique(x[v.m.fa[list(E)]], axis=0), rt]))
        q[len(E), 22 - len(d), tuple(z for z in d if z > 1)] += 1
    print("M65, stored sets: (fields on, continuous charges left, elementary divisors):", dict(q))


def simple(order="3"):
    """M65 again (corrects build_crack): rules equal on the three families, whatever the hidden group, by which breaking terms they allow"""
    t0, p = time.time(), int(order)
    A, v, x, rt = setup(23, 2)
    N, size = characters(rt[:6], p)
    c = scan(families(v, v.s, x, N, p, A.B.KIND, True), size, t0, limit=95)
    tw, xc = np.round(v.X @ v.s.D.T).astype(int), x[v.m.fa]
    net = {}
    for k, z in A.B.KIND.items():
        i, j = (np.nonzero((tw == o * np.array(z)).all(1))[0] for o in (v.o, -v.o))
        u, w = (c @ (xc[i] @ N % p).T) % p, (c @ (xc[j] @ N % p).T) % p
        net[k] = np.stack([(u == r).sum(1) - (w == (-r) % p).sum(1) for r in range(p)], 1)
    q = C()
    for i in range(len(c)):
        n = {k: a[i] for k, a in net.items()}
        for a, h, L in pattern(n, p):
            if max(L) < 3:
                q["leptons in different classes"] += 1
                continue
            u, d, el, e, qq = (int(np.argmax(y)) for y in (n["u"], n["d"], L, n["e"], n["Q"]))
            ok = {"L Hu": el + h, "u d d": u + 2 * d, "Q L d": qq + el + d, "L L e": 2 * el + e, "Q Q Q L": 3 * qq + el, "Hu Hd": a + h}
            q["allows " + ", ".join(k for k, z in ok.items() if z % p == 0)] += 1
    print("order", p, "rules equal on the quark families", len(c), dict(q), round(time.time() - t0, 1), "s")


def light(key="18 0 11", secs="60"):
    """odd neutral fields of M65 without mass at a stored vacuum. Upper bound of what the couplings can do: every product the charges and the plane allow, with the values that are on, with drawn strengths.
    Fields that stay without mass there stay without mass for any couplings. Then the first product of seven values for them, and L Hu N"""
    A, v, x, rt = setup(23, 2)
    G, t0 = A.G, time.time()
    v, E = A.ready(int(key.split()[0]))
    D = A.json.loads(A.STORE.read_text())[key]
    p = np.array(D["re"]) + 1j * np.array(D["im"])
    val = {a: abs(z) for a, z in zip(E, p, strict=True) if abs(z) > 1e-6}
    on, f = sorted(val), v.f
    odd = [int(a) for a in np.nonzero(v.neu & (v.p == 1) & ~v.ch)[0]]
    io = {a: i for i, a in enumerate(odd)}
    pr, kp = [(a, b) for i, a in enumerate(odd) for b in odd[i:]], []
    G.terms(v, on, pr, 4, kp)
    roots = [r for r in np.vstack([f.roots, -f.roots]) if (abs(r @ v.s.D.T) < 1e-6).all() and (abs(r @ f.roots[v.K].T) < 1e-6).all()]
    full = dict(zip(E, p, strict=True))
    W = np.array([[sum(full[o] * u[1] for o in on if (u := v.g.up(o, r)) and u[0] == a) for a in odd] for r in roots])
    sv = np.linalg.svd(W)
    k = int((sv[1] > 1e-9).sum())
    P = sv[2][k:]
    rng, res, n4 = np.random.default_rng(0), {}, C(len(m) for _, _, m in kp)
    for top in (1, 4):
        M = np.zeros((len(odd),) * 2)
        for j, _, mon in kp:
            if len(mon) <= top:
                a, b = (io[z] for z in pr[j])
                y = rng.normal()
                M[a, b] += y
                M[b, a] += y * (a != b)
        u, m, w = np.linalg.svd(P @ M @ P.T)
        n = int((m < 1e-9).sum())
        res[top] = (n, w[len(m) - n:].conj() @ P if n else np.zeros((0, len(odd))))
    print("vacuum", key, "values on", len(on), "odd neutral", len(odd), "eaten", k, "products by number of values", dict(n4), "| without mass with one value", res[1][0], ", with up to four", res[4][0], flush=True)
    z = res[4][1]
    wt = (abs(z) ** 2).sum(0)
    who = [i for i in np.argsort(-wt) if wt[i] > .02]
    print("   made of", [(v.lab(odd[i]), round(float(wt[i]), 2)) for i in who])
    empty = [a for a in odd if not any(a in pr[j] for j, _, _ in kp)]
    print("   in no product up to four values:", [v.lab(a) for a in empty])
    lh = [(a, b) for a in G.sel(v, (0, 0, 1, -3), 1) for b in G.sel(v, (0, 0, -1, 3), 0)]
    h, val_ = np.array([int(v.h[a]) for a in on], dtype=np.int64), np.array([val[a] for a in on])
    # sums of three and of four values
    n = len(on)
    i3 = np.array([(a, b, c) for a in range(n) for b in range(a, n) for c in range(b, n)])
    h3 = h[i3].sum(1)
    o3 = np.argsort(h3)
    h3s = h3[o3]
    i4 = np.array([(a, b) for a in range(n) for b in range(a, n)])
    h2 = h[i4].sum(1)
    for N in empty:
        for name, tails in (("L Hu N", [(a, b) for a, b in lh]), ("N N'", [(b,) for b in odd if b != N]), ("N N", [(N,)])):
            first = {}
            for kk in range(0, 8):
                if time.time() - t0 > float(secs):
                    print("STOPPED at", kk)
                    break
                best = (0, None)
                for tl in tails:
                    need = -int(v.h[N]) - sum(int(v.h[a]) for a in tl)
                    if kk <= 3:
                        cand = [(m, ()) for m in itertools.combinations_with_replacement(range(n), kk) if int(h[list(m)].sum()) == need] if kk < 3 else [(tuple(i3[o3[q]]), ()) for q in range(np.searchsorted(h3s, need), np.searchsorted(h3s, need, "right"))]
                        cand = [a + b for a, b in cand]
                    elif kk in (4, 5, 6, 7):
                        lead = {4: h[:, None][:, 0], 5: h2, 6: h3, 7: None}[kk]
                        if lead is None:
                            lead = (h3[:, None] + h[None]).ravel()      # three and one more, then three
                        lo, hi = np.searchsorted(h3s, need - lead), np.searchsorted(h3s, need - lead, "right")
                        hit = np.nonzero(hi > lo)[0]
                        cand = []
                        for q in hit[:4000]:
                            head = {4: (q,), 5: tuple(i4[q]) if kk == 5 else (), 6: tuple(i3[q]) if kk == 6 else (), 7: (*i3[q // n], q % n) if kk == 7 else ()}[kk]
                            cand += [head + tuple(i3[o3[r]]) for r in range(lo[q], min(hi[q], lo[q] + 3))]
                    for m in cand:
                        if v.m.right([*tl, N, *[on[q] for q in m]]):
                            s_ = float(np.prod(val_[list(m)]))
                            if s_ > best[0]:
                                best = (s_, [v.lab(a) for a in (*tl, *[on[q] for q in m])])
                if best[1]:
                    first = (kk, f"{best[0]:.0e}", best[1])
                    break
            print("   ", v.lab(N), name, "first with values:", first or "none found up to seven", round(time.time() - t0), "s", flush=True)


def weigh(key="18 0 11", size="0"):
    """mass of the field that is in no product up to four values, with its seven-value products at the sizes of the stored vacuum. Strengths drawn from 0.7 to 1.4 with free phases; the plane rule is not asked at seven (upper estimate).
    size: every value that is on put at this common size instead (a count of powers, not a vacuum)"""
    A, v, x, rt = setup(23, 2)
    G, t0 = A.G, time.time()
    v, E = A.ready(int(key.split()[0]))
    D = A.json.loads(A.STORE.read_text())[key]
    p = np.array(D["re"]) + 1j * np.array(D["im"])
    full = {a: z for a, z in zip(E, p, strict=True) if abs(z) > 1e-6}
    on, f = sorted(full), v.f
    if float(size):
        full = {a: z / abs(z) * float(size) for a, z in full.items()}
    odd = [int(a) for a in np.nonzero(v.neu & (v.p == 1) & ~v.ch)[0]]
    io = {a: i for i, a in enumerate(odd)}
    pr, kp = [(a, b) for i, a in enumerate(odd) for b in odd[i:]], []
    G.terms(v, on, pr, 4, kp)
    N = next(a for a in odd if not any(a in pr[j] for j, _, _ in kp))
    roots = [r for r in np.vstack([f.roots, -f.roots]) if (abs(r @ v.s.D.T) < 1e-6).all() and (abs(r @ f.roots[v.K].T) < 1e-6).all()]
    W = np.array([[sum(full[o] * u[1] for o in on if (u := v.g.up(o, r)) and u[0] == a) for a in odd] for r in roots])
    sv = np.linalg.svd(W)
    k = int((sv[1] > 1e-9).sum())
    P = sv[2][k:]
    d0, _ = smith(np.vstack([np.unique(x[v.m.fa[on]], axis=0), rt]))
    d1, _ = smith(np.vstack([np.unique(x[v.m.fa[on]], axis=0), rt, 2 * x[v.m.fa[N]]]))
    print("   N N is", "allowed at some order" if (len(d0), np.prod(d0, dtype=object)) == (len(d1), np.prod(d1, dtype=object)) else "forbidden at every order", "by the charges of the values that are on", d0[-3:], d1[-3:])
    print("vacuum", key, "|", v.lab(N), "part of it that is not eaten", round(float((abs(P[:, io[N]]) ** 2).sum()), 3))
    h, sq = np.array([int(v.h[a]) for a in on], dtype=np.int64), np.array([abs(full[a]) ** 2 for a in on])
    n = len(on)
    i3 = np.array(list(itertools.combinations_with_replacement(range(n), 3)))
    i4 = np.array(list(itertools.combinations_with_replacement(range(n), 4)))
    u3, inv = np.unique(h[i3].sum(1), return_inverse=True)
    w3 = np.bincount(inv.ravel(), sq[i3].prod(1))
    h4, inv = np.unique(h[i4].sum(1), return_inverse=True)
    w4 = np.bincount(inv.ravel(), sq[i4].prod(1))
    memo, e7 = {}, np.zeros((len(odd),) * 2)                    # every pair of odd neutral fields with seven values
    for a, b in pr:
        c = int(v.h[a]) + int(v.h[b])
        if c not in memo:
            at = np.minimum(np.searchsorted(u3, -c - h4), len(u3) - 1)
            memo[c] = float(np.sqrt((w4 * w3[at] * (u3[at] == -c - h4)).sum() / 35))      # each product is split 35 ways
        e7[io[a], io[b]] = e7[io[b], io[a]] = memo[c]
    eps = e7[io[N]]
    print("   largest seven-value entries with other N", sorted((f"{e:.0e}" for e in eps if e), key=float)[::-1][:5], "in how many", int((eps > 0).sum()), "| its own N N", f"{eps[io[N]]:.0e}")
    i5 = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), 5)), np.int8).reshape(-1, 5)
    h5, w5 = np.zeros(len(i5), np.int64), np.ones(len(i5))
    for c in range(5):
        h5 += h[i5[:, c]]
        w5 *= sq[i5[:, c]]
    del i5
    o = np.argsort(h5)
    h5, w5 = h5[o], np.r_[0, np.cumsum(w5[o])]
    need, ten = -2 * int(v.h[N]) - h5, 0.0
    for a in range(0, len(h5), 2**20):
        q = need[a:a + 2**20]
        s2 = w5[np.searchsorted(h5, q, "right")] - w5[np.searchsorted(h5, q)]
        ten += float(((w5[a + 1:a + 1 + len(q)] - w5[a:a + len(q)]) * s2).sum())
    ten = float(np.sqrt(ten / 252))                          # each product is split 252 ways
    print("   its own N N with ten values", f"{ten:.0e}", round(time.time() - t0), "s", flush=True)
    lo = []
    for seed in range(8):
        rng = np.random.default_rng(seed)
        M = np.zeros((len(odd),) * 2, complex)
        for j, _, mon in kp:
            a, b = (io[z] for z in pr[j])
            y = rng.uniform(.7, 1.4) * np.exp(2j * np.pi * rng.random()) * np.prod([full[o] for o in mon])
            M[a, b] += y
            M[b, a] += y * (a != b)
        e = np.triu(e7 * np.exp(2j * np.pi * rng.random(e7.shape)))
        M += e + np.triu(e, 1).T
        M[io[N], io[N]] += ten * np.exp(2j * np.pi * rng.random())
        lo.append(np.linalg.svd(P @ M @ P.T, compute_uv=False)[::-1][:3])
    lo = np.array(lo)
    print("   lightest odd neutral field, products to seven in all, string units, eight draws", f"{lo[:, 0].min():.0e} to {lo[:, 0].max():.0e}", "| second", f"{lo[:, 1].min():.0e} to {lo[:, 1].max():.0e}", "| largest value", round(max(abs(z) for z in full.values()), 2), round(time.time() - t0), "s", flush=True)


def last(c="0.01", ratio="0.05"):
    """a scalar lighter than two gauginos (ratio x m) that decays last with gravity strength, width c M^3 / M_P^2, starting at a distance of order M_P: what is left of the gauginos of the dilaton and of the stored excess"""
    MP, Ms = 2.435e18, 5e17
    print("m (GeV) | mass of the last scalar | temperature after it (MeV) | gauginos over 0.12 for inflation H = m, and H/m that makes them fit | stored excess needed: size of the flat direction / M_P | size given by (u d d)^2 / M_P")
    for m in (1e6, 1e7, 1e8, 1e9):
        M = float(ratio) * m
        T = (90 / (np.pi**2 * 10.75 if M < 3e6 else np.pi**2 * 80)) ** 0.25 * np.sqrt(float(c) * M**3 / MP)
        f = 3 / 55**2 * 6                                       # dilaton over scalar, H = m, starting distance M_P
        om = 2.8e8 * 0.75 * T / (55 * m) * f * 2 * 0.03 * m     # about two gauginos of mass 0.03 m per dilaton, no annihilation
        # excess per entropy = 0.75 T/m x (2 phi^2/M_P^2) at full phase
        phi = np.sqrt(8.7e-11 / (1.5 * T / m))
        print(f"{m:.0e} | {M:.0e} | {T * 1e3:.2g} | {om / 0.12:.1e} | {np.sqrt(0.12 / om):.2g} | {phi:.2g} | {(m * Ms**3) ** 0.25 / MP:.1e}")


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    {"rules": rules, "stored": stored, "simple": simple, "light": light, "weigh": weigh, "last": last}[sys.argv[1]](*sys.argv[2:])
