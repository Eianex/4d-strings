# ruff: noqa: E501, E731, E741, N803, N806
"""build-sister: a second string without superpartners chosen by what D20 lacks (report build-sister.md)

table A B : contents A..B-1 of the cleaned lists of build-nolock (local/nolock/good*.pkl): every string with the lock, every place of our forces,
            group by multiplets of SU(4) x SU(2)L x SU(2)R x SU(8), and the conditions of section A one after another
"""
import collections
import pickle
import sys

import numpy as np
from build_nolock import D, Gate, Mother, NoSusy, Place, lock, readings

C = collections.Counter


def boson_table(g):
    """scalars by multiplet (highest weights), with the visible hand = sum of the three helicities (one of each complex pair is its conjugate)"""
    p, out = g.p, C()
    up = (p.b @ g.all.T > -1e-6).all(1)
    for i in np.flatnonzero(up):
        lab = tuple(np.round(g.all @ p.b[i]).astype(int).tolist())
        out[g.name(lab), int(p.br[i][6:].sum())] += 1
    return out


def conditions(g, tops):
    """values that decide, for one place"""
    f = C({g.name(l): len(v) for l, v in g.by.items()})
    b = boson_table(g)
    hand = collections.defaultdict(C)
    for (n, h), k in b.items():
        hand[n][np.sign(h)] += k
    eights = [n for n in f if ";8" in n]
    v = {
        "eights blind": all(n.startswith("(1,1,") for n in eights),
        "net 28": f["(1,1,1;28)"] - f["(1,1,1;28b)"],
        "28 scalars": dict(hand["(1,1,1;28)"]), "28b scalars": dict(hand["(1,1,1;28b)"]),
        "S6": f["(6,1,1;1)"],
        "F": (f["(4,2,1;1)"], f["(4b,2,1;1)"]), "Fc": (f["(4b,1,2;1)"], f["(4,1,2;1)"]), "H": f["(1,2,2;1)"],
        "scalar F": (dict(hand["(4,2,1;1)"]), dict(hand["(4b,2,1;1)"])), "scalar Fc": (dict(hand["(4b,1,2;1)"]), dict(hand["(4,1,2;1)"])), "scalar H": dict(hand["(1,2,2;1)"]),
        "tops": (tops[0], tuple(tops[1])), "on": len(g.on),
    }
    return v, f, b


def table(a, b):
    n = C()
    for k in range(int(a), int(b)):
        M, seen = Mother(k), {}
        G = pickle.load(open(D + f"good{k}.pkl", "rb"))
        for num, (_row, d, e, three, lk) in enumerate(G):
            n["three families, no tachyon, no gravitino"] += 1
            if not lk:
                continue
            n["lock"] += 1
            s = NoSusy(M, d, *e).spectrum()
            R = readings(s)
            group = "+".join(sorted(f"{x}@{w}" for x, _, w in s.G))
            best = None
            for w, v in enumerate(three):
                if "A7@2" not in lock(s, R[v][2]):
                    continue
                p = Place(s, R[v])
                try:
                    g = Gate(p, 2).order()
                except StopIteration:
                    continue
                val, f, bo = conditions(g, p.tops())
                steps = [val["eights blind"], 1 in val["tops"][1], val["S6"] >= 6]
                if best is None or steps > best[0]:
                    best = (steps, w, val, f, bo)
            if best is None:
                n["lost: no whole SU(4) x SU(2) x SU(2) with the lock in SU(8)", group] += 1
                continue
            n["c: right-handed force and lock"] += 1
            steps, w, val, f, bo = best
            key = (group, str(val))
            for q, nm in zip(range(1, 4), ("d: eights blind", "one heavy quark at first order", "a: six or more (6,1,1)"), strict=True):
                if all(steps[:q]):
                    n[nm] += 1
            seen.setdefault(key, []).append((num, w, f, bo, steps))
        print("content", k, "row", M.row, "V", M.V, "with the lock and the right-handed force", sum(map(len, seen.values())), "different", len(seen), flush=True)
        for (gr, v), z in sorted(seen.items(), key=lambda x: x[1][0][0]):
            num, w, f, bo, steps = z[0]
            print("  ", len(z), "numbers", [q[0] for q in z][:8], "place", w, gr, "| passes", steps, "|", v)
            print("      fermions", dict(sorted(f.items())))
            print("      scalars", {f"{a} hand {h // 6:+d}" if h % 6 == 0 else f"{a} sum {h}": q for (a, h), q in sorted(bo.items())}, flush=True)
    print("COUNT")
    for q, v in n.items():
        print("  ", v, q)


def load(k, num, which="0", most=4):
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    return s, p, Gate(p, int(most)).order()


def hands(k, num, which="0"):
    """hidden hand h of every scalar (signs as in Place.b): contact term of four scalars = -(p_i.p_j) h_i h_j / 2, as in build-copy23, seen against every scalar with a visible hand; then all pairs are checked"""
    import build_copy23_flat as Q
    import build_loop20 as L20
    s, p, g = load(k, num, which, 2)
    x = L20.Loop(k, num).x
    _S, r6, cur = L20.current()
    vec = np.c_[p.br[:, :6] / 6 @ np.linalg.inv(L20.T10.simple(r6, np.random.default_rng(3).normal(size=6))).T, np.zeros(len(p.b)), p.br[:, 6:] / 6]
    hel = p.br[:, 6:].sum(1)
    h, G, RR = np.sign(hel).astype(int), p.b @ p.b.T, vec @ vec.T
    pics, memo, seen, n = {}, {}, collections.defaultdict(C), C()

    def pic(j):
        q = tuple(np.round(vec[j], 5))
        if q not in pics:
            Ps, _ = L20.picture(vec[j, :6], vec[j, 6:], r6, cur, x)
            pics[q] = np.array([P for P, _ in Ps]), np.array([w for _, w in Ps])
        return pics[q]
    cl = {}
    lab = [cl.setdefault(tuple(np.round(v, 5)), len(cl)) for v in vec]

    def sign(i, j):
        a, b = G[i, j], RR[i, j]
        if abs(a) < 1e-6 or abs(b - round(b)) < 1e-6:
            return 0
        q = round(a, 4), lab[i], lab[j]
        if q not in memo:
            P, w = pic(j)
            f = lambda y: Q.mp.mpf(round(y * 72)) / 72
            z = Q.mp.mpf(10)**-6                                            # weights as they are (in E6 they are not twelfths)
            memo[q] = round(float(-2 * (sum(Q.mp.mpf(float(v)) * Q.integral(f(a), f(u), z, -z / 2) for u, v in zip(vec[i] @ P.T, w, strict=True)) - z * Q.integral(f(a), f(b), z, -z / 2)) / a), 2)
        return memo[q]
    vis = np.flatnonzero(hel != 0)
    for i in np.flatnonzero(hel == 0):
        v = C(z * h[j] for j in vis if (z := sign(i, j)))
        seen[len(v)][tuple(sorted(v))] += 1
        if len(v) == 1:
            h[i] = int(next(iter(v)))
    N = range(len(p.b))
    for i in N:
        for j in N:
            if (z := sign(i, j)) and h[i] and h[j]:
                n["agree" if z == h[i] * h[j] else "DISAGREE"] += 1
    return s, p, g, h, seen, n, sorted(set(memo.values()))


def hand(k, num, which="0"):
    s, p, g, h, seen, n, val = hands(k, num, which)
    print("string", k, num, "place", which, "| signs seen by the scalars without visible hand", {a: dict(b) for a, b in seen.items()}, "| all pairs", dict(n), "| values", val[:12])
    out = C()
    for i in np.flatnonzero((p.b @ g.all.T > -1e-6).all(1)):
        out[g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())), "hidden" if p.br[i, 6:].sum() == 0 else "visible", int(h[i])] += 1
    for q, v in sorted(out.items()):
        print("   ", v, *q)
    np.save(f"local/nolock/hand_{k}_{num}_{which}.npy", h)


def right_side(k, num, p):
    """right vectors of the scalars (as Place.b) and the function that gives the zero-picture terms of scalar j: (vectors, complex coefficients, norm 1)"""
    import build_loop20 as L20
    x = L20.Loop(k, num).x
    _S, r6, cur = L20.current()
    vec = np.c_[p.br[:, :6] / 6 @ np.linalg.inv(L20.T10.simple(r6, np.random.default_rng(3).normal(size=6))).T, np.zeros(len(p.b)), p.br[:, 6:] / 6]
    pics, v6 = {}, np.array([0, 1, 1, -2]) / 6

    def pic(j):
        q = tuple(np.round(vec[j], 5))
        if q not in pics:
            out = []
            for (pl, _sg), c in cur.items():
                for i in np.flatnonzero(np.abs(c) > 1e-9):
                    for g in (1, -1):
                        if abs((y := r6[i] @ x + g * v6[pl]) - round(y)) < 1e-6:
                            P = vec[j].copy()
                            P[:6] += r6[i]
                            P[6 + pl] += g
                            if abs(P @ P - 2) < 1e-6:
                                out.append((P, c[i]))
            a = np.array([c for _, c in out])
            pics[q] = np.array([P for P, _ in out]), a / np.linalg.norm(a)
        return pics[q]
    return vec, pic


def triples(k, num, p):
    """cubic couplings of three massless scalars at tree level: pictures (-1, -1, 0), so p1 + p2 + p3 = 0 on the left and R1 + R2 + P3 = 0 on the right, P3 one of the zero-picture vectors.  List (i, j, l, |c|)"""
    vec, pic = right_side(k, num, p)
    key = lambda v: tuple(np.round(720 * v).astype(int).tolist())
    at = collections.defaultdict(list)
    for l in range(len(p.b)):
        at[key(p.b[l])].append(l)
    out = []
    for i in range(len(p.b)):
        for j in range(i, len(p.b)):
            if abs(p.b[i] @ p.b[j] + 1) > 1e-6:
                continue
            for l in at.get(key(-p.b[i] - p.b[j]), ()):
                P, c = pic(l)
                z = np.abs(P + vec[i] + vec[j]).max(1) < 1e-4
                if z.any():
                    out.append((i, j, l, float(abs(c[z].sum()))))
    return out


def cubic(k, num, which="0"):
    s, p, g = load(k, num, which, 2)
    hel = np.round(p.br[:, 6:].sum(1) / 6).astype(int)
    T = triples(k, num, p)
    nm = [g.name(tuple(np.round(g.all @ v).astype(int).tolist())) for v in p.b]
    rep = np.round(72 * (p.b - p.b @ g.span)).astype(int)
    up = (p.b @ g.all.T > -1e-6).all(1)
    high = {(tuple(rep[i]), tuple(p.br[i])): nm[i] for i in np.flatnonzero(up)}
    nm = [high.get((tuple(rep[i]), tuple(p.br[i])), "?") for i in range(len(p.b))]
    if "?" in nm:                                                          # two multiplets with the same rest: name by length
        at = collections.defaultdict(list)
        for i in np.flatnonzero(up):
            at[tuple(rep[i]), tuple(p.br[i])].append(nm[i])
    kind, size = C(), collections.defaultdict(set)
    for i, j, l, c in T:
        q = tuple(sorted(f"{nm[x]}{'+0-'[1 - hel[x]]}" for x in (i, j, l)))
        kind[q] += 1
        size[q].add(round(c, 4))
    print("string", k, num, "place", which, "| scalars", len(p.b), "without visible hand", int((hel == 0).sum()), "| cubic terms (ordered by picture)", len(T))
    for q, v in sorted(kind.items()):
        print("   ", v, " x ".join(q), "| sizes", sorted(size[q]))


def contacts(k, num, p, I, J):
    """c_ij of V = sum c_ij |f_i|^2 |f_j|^2 (one unit = g^2 of the gauge field with roots of norm 2) for i in I, j in J, from the four-scalar amplitude; nan where R_i.R_j and p_i.p_j are whole and another massless channel is open (none of the pairs used below)"""
    import build_copy23_flat as Q
    vec, pic = right_side(k, num, p)
    mp, memo, lab = Q.mp, {}, {}
    lab = [lab.setdefault(tuple(np.round(v, 5)), len(lab)) for v in vec]
    f = lambda y: mp.mpf(round(y * 72)) / 72
    out = np.zeros((len(I), len(J)))
    for x, i in enumerate(I):
        for y, j in enumerate(J):
            a = float(p.b[i] @ p.b[j])
            q = round(a, 4), lab[i], lab[j]
            if q not in memo:
                b = float(vec[i] @ vec[j])
                if abs(a - round(a)) < 1e-6 and abs(a) > .5:
                    memo[q] = np.nan
                else:
                    P, c = pic(j)
                    z = mp.mpf(10)**-6
                    memo[q] = float(sum(mp.mpf(float(v)) * Q.integral(f(a), f(u), z, -z / 2) for u, v in zip(vec[i] @ P.T, np.abs(c)**2, strict=True)) - z * Q.integral(f(a), f(b), z, -z / 2)) if abs(a) > 1e-6 else 0.
            out[x, y] = memo[q]
    return out


def push(k, num, *points):
    """tree-level mass squared that the scalars ON (D = 0) give to the scalars without visible hand: best case over all sizes of those fields"""
    from scipy.optimize import linprog
    s, p, g = load(k, num, "0", 2)
    hel = p.br[:, 6:].sum(1)
    hid = np.flatnonzero((hel == 0) & (p.b @ g.all.T > -1e-6).all(1))
    ch = [i for i in hid if g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())) != "(1,1,1;1)"]
    sets = {"all neutral": (list(g.on), [])}
    for q in points:
        on, br, _ = pickle.load(open(q, "rb"))
        sets[q.split("/")[-1]] = (list(on), list(br))
    for nm, (on, br) in sets.items():
        F = [*on, *br]
        H = ch + [i for i in hid if i not in ch]
        c = contacts(k, num, p, H, F)
        # one member of each pair with the same charges: trace; single ones: diagonal
        n = len(F)
        P = p.b[F]
        for what, rows in (("charged ones", range(len(ch))), ("all", range(len(H)))):
            A = c[list(rows)]
            bad = np.isnan(A)
            A = np.where(bad, 0, A)
            for least, tx in ((1e-3, "every field on"), (0, "some may be off")):
                r = linprog(np.r_[np.zeros(n), -1], A_ub=np.c_[-A, np.ones(len(A))], b_ub=np.zeros(len(A)), A_eq=np.r_[np.c_[P.T, np.zeros(33)], [np.r_[np.ones(n), 0]]], b_eq=np.r_[np.zeros(33), 1], bounds=[(least, None)] * n + [(None, None)], method="highs")
                print("string", k, num, "|", nm, "fields", n, "|", what, len(A), "pairs not read", int(bad.sum()), "|", tx, "| largest possible value of the least mass squared, in units g^2 x sum v^2:", None if r.x is None else round(r.x[-1], 5), flush=True)
    return


def who(k, num):
    """19:5: which of the scalars without visible hand can be negative alone: for (4,1,2) < 0 as far as possible with (4,2,1) >= 0, and the other way round; and the matter by sector of the division"""
    from scipy.optimize import linprog
    s, p, g = load(k, num, "0", 2)
    hel = p.br[:, 6:].sum(1)
    up = np.flatnonzero((hel == 0) & (p.b @ g.all.T > -1e-6).all(1))
    nm = {i: g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())) for i in up}
    F = list(g.on)
    n, P = len(F), p.b[F]
    X = {q: [i for i in up if nm[i] == q] for q in ("(4,2,1;1)", "(4,1,2;1)")}
    c = {q: contacts(k, num, p, v, F) for q, v in X.items()}
    print("the two members of each pair, smallest and largest c:", {q: [(round(float(z.min()), 3), round(float(z.max()), 3)) for z in v] for q, v in c.items()})
    for plus, minus in (("(4,2,1;1)", "(4,1,2;1)"), ("(4,1,2;1)", "(4,2,1;1)")):
        for least in (0, 1e-3):
            r = linprog(c[minus].mean(0), A_ub=-c[plus], b_ub=np.zeros(len(c[plus])), A_eq=np.r_[P.T, np.ones((1, n))], b_eq=np.r_[np.zeros(33), 1], bounds=[(least, None)] * n, method="highs")
            print("string", k, num, plus, ">= 0 and", minus, "as negative as possible; least size of each field", least, "|", None if r.x is None else (round(r.fun, 4), plus, (c[plus] @ r.x).round(4).tolist(), minus, (c[minus] @ r.x).round(4).tolist(), "fields on", int((r.x > 1e-9).sum())))
    d = C((g.name(l), int(s.out["f"][2][i][2])) for l, v in g.by.items() for i, _ in v)
    print("matter (name, sector of the division):", sorted(d.items()))
    d = C((g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())), int(s.out["s"][2][i][2]), int(hel[i])) for i in np.flatnonzero((p.b @ g.all.T > -1e-6).all(1)))
    print("scalars (name, sector, hand):", sorted(d.items()))


def pairs(k, num, *some):
    """D20: tree mass that a few given scalars, all with the same size, give to every scalar without visible hand; and the most negative case with D = 0"""
    from scipy.optimize import linprog
    s, p, g = load(k, num, "0", 2)
    hel = p.br[:, 6:].sum(1)
    up = np.flatnonzero((hel == 0) & (p.b @ g.all.T > -1e-6).all(1))
    nm = [g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())) for i in up]
    if some:
        F = [int(z) for z in some]
        c = contacts(k, num, p, up, F)
        print("fields", F, "| sum of the charges", float(np.abs(p.b[F].sum(0)).max().round(6)), "| c of each with", dict(zip(map(str, up), zip(nm, c.round(3).tolist(), strict=True), strict=True)), "| together", c.sum(1).round(3).tolist())
    F = list(g.on)
    c, n = contacts(k, num, p, up, F), len(F)
    for q in sorted(set(nm)):
        a = c[[i for i, z in enumerate(nm) if z == q]].mean(0)
        r = linprog(a, A_eq=np.r_[p.b[F].T, np.ones((1, n))], b_eq=np.r_[np.zeros(33), 1], bounds=[(0, None)] * n, method="highs")
        print("string", k, num, q, "most negative mean c with D = 0:", round(r.fun, 4), "fields", [F[i] for i in np.flatnonzero(r.x > 1e-9)])


SM = np.array([59.01, 29.59, 8.45])                                # 1/alpha of hypercharge (5/3), weak, colour at 91.19 GeV


def best(light, low=1e3, right=(1e10, 1e17), n=26):
    """smallest miss when every kind of pair left light has one free mass (from LOW GeV up) and the energy MR where the right-handed force breaks is free too; light = numbers of spare pairs (F, Fc), of Weyl (6,1,1) and of (1,2,2)"""
    from build_nolock_hand import above
    PAIR = np.array([[4 / 15 * .5 + 2 / 5, 2 + 2 / 3, 4 / 3], [16 / 15 + 4 / 15 + 4 / 5, 0, 4 / 3], [4 / 15, 0, 2 / 3], [2 / 5, 2 / 3, 0]])      # below MR: Q + L, u + d + e + nu, d, L pairs on hypercharge (5/3), weak, colour
    FULL = np.array([[4 / 3, 8 / 3, 0], [4 / 3, 0, 8 / 3], [2 / 3, 0, 0], [0, 2 / 3, 2 / 3]])       # above MR on SU(4), SU(2)L, SU(2)R
    w, top = 2 * np.pi, np.log(5e17)
    l = np.linspace(np.log(low), top, n)
    X = np.stack(np.meshgrid(*[l if q else np.array([top]) for q in light], indexing="ij"), -1).reshape(-1, 4)
    N, out = np.array(light), (99,)
    for m in np.linspace(*np.log(right), 22):
        a = SM - np.array([4.1, -19 / 6, -7]) * (m - np.log(91.19)) / w - (np.maximum(m - X, 0) * N) @ PAIR / w
        r = np.stack([a[:, 2], a[:, 1], 5 / 3 * a[:, 0] - 2 / 3 * a[:, 2]], 1) - np.array(above()) * (top - m) / w - ((top - np.maximum(X, m)) * N) @ FULL / w
        z = (r.max(1) - r.min(1)) / 2
        i = z.argmin()
        if z[i] < out[0]:
            out = round(float(z[i]), 2), f"MR {np.exp(m):.0e}", [f"{np.exp(y):.0e}" if q else "-" for y, q in zip(X[i], light, strict=True)], r[i].round(1).tolist()
    return out


def rules(k, num, order="3", clock="300"):
    """19:5: every charge rule of prime order that keeps SU(4) x SU(2) x SU(2) x SU(8).  Conditions in order: one heavy quark at first order; D = 0 with the neutral scalars it allows, no extra force; (4,1,2) negative and (4,2,1) not at tree level; charges of the light families as build-point20 asks; forces with free masses"""
    import time

    from build_nolock import kernel
    from scipy.optimize import linprog
    from sixth_susy_parity import coordinates
    P0, t0, n = int(order), time.time(), C()
    s, p, g = load(k, num, "0", 2)
    A = np.vstack([p.f, p.b])
    E_, f = coordinates(A, g.all)
    K = kernel(f(g.all), len(E_), P0)
    Q = f(A) @ K.T % P0
    Qf, Qb = Q[:len(p.f)], Q[len(p.f):]
    hel = p.br[:, 6:].sum(1)
    al, _ = p.neutral()
    on0 = al[np.abs(p.b[al] @ g.all.T).max(1) < 1e-6]
    up = np.flatnonzero((hel == 0) & (p.b @ g.all.T > -1e-6).all(1))
    nm = {i: g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())) for i in up}
    hF, hB = [i for i in up if nm[i] == "(4,2,1;1)"], [i for i in up if nm[i] == "(4,1,2;1)"]
    c = contacts(k, num, p, hF + hB, list(on0))
    col = {int(i): q for q, i in enumerate(on0)}
    kind = {q: [i for i, _ in g.by[l]] for l in g.by for q in [g.name(l)]}
    _n, _r, T = p.tops()
    # multiplet of every component of Q, u and its charges: components share the charge of the multiplet (roots have charge 0)
    F1, F2 = ("(4,2,1;1)", "(4b,2,1;1)"), ("(4b,1,2;1)", "(4,1,2;1)")
    big = lambda a, b: (a, b) if len(kind[a]) > len(kind[b]) else (b, a)
    F1, F2 = big(*F1), big(*F2)
    co = np.array(list(np.ndindex(*(P0,) * len(K))))
    co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] <= 1]
    memo, out, mb, ms, keep = {}, C(), {}, C(), []
    base = np.vstack([p.S, g.H, p.b[hB], p.f.sum(0)[None]])                 # the breaker and the anomalous charge remove their own forces
    hn = np.array([i for i in range(len(p.b)) if hel[i] == 0 and np.abs(p.b[i] @ g.all.T).max() < 1e-6], int)

    def net(a, b, qf):
        x, y = C(qf[kind[a]].tolist()), C((-qf[kind[b]] % P0).tolist())
        return [x[q] - y[q] for q in range(P0)]

    def vacuum(on):
        """(fields on, rank, rank with the neutral division scalars too, roots kept, mean c of (4,1,2) at best)"""
        z = g.zero(on)
        if not len(z):
            return None
        cc = c[:, [col[int(i)] for i in z]]
        cF, cB, m, P = cc[:len(hF)], cc[len(hF):], len(z), p.b[z]
        r = linprog(cB.mean(0), A_ub=-cF, b_ub=np.zeros(len(cF)), A_eq=np.r_[P.T, np.ones((1, m))], b_eq=np.r_[np.zeros(33), 1], bounds=[(1e-4, None)] * m, method="highs")
        return z, np.linalg.matrix_rank(np.vstack([base, P]), tol=1e-6), int((np.abs(s.roots @ np.vstack([P, p.b[hB[:1]]]).T).max(1) < 1e-6).sum()), None if r.x is None else round(r.fun, 4)
    for v in co:
        if time.time() - t0 > float(clock):
            n["CLOCK"] += 1
            break
        n["rules"] += 1
        qf, qb = Qf @ v % P0, Qb @ v % P0
        x, y = net(*F1, qf), net(*F2, qf)
        lF, lFc = [q for q in range(P0) for _ in range(max(x[q], 0))], [q for q in range(P0) for _ in range(max(y[q], 0))]
        if not any(qb[l] == 0 and qf[i] in lF and qf[j] in lFc for i, j, l in T):
            continue
        n["one heavy quark on light families, Higgs without charge"] += 1
        six, hig = net("(6,1,1;1)", "(6,1,1;1)", qf), net("(1,2,2;1)", "(1,2,2;1)", qf)
        light = len(lF) - 3, len(lFc) - 3, sum(max(q, 0) for q in six), sum(max(q, 0) for q in hig)
        if light not in mb:
            mb[light] = best(light)
        ms[light, mb[light][0]] += 1
        if mb[light][0] >= 2:
            continue
        n["forces could meet under 2 with free masses"] += 1
        on = on0[qb[on0] == 0]
        key = tuple(on.tolist())
        if key not in memo:
            memo[key] = vacuum(on)
        if memo[key] is None:
            continue
        n["D = 0 with something on"] += 1
        z, rank, rt, neg = memo[key]
        if neg is None or neg > -1e-3:
            continue
        n["(4,1,2) negative, (4,2,1) not"] += 1
        h = hn[qb[hn] == 0]
        rank2 = np.linalg.matrix_rank(np.vstack([base, p.b[z], p.b[h]]), tol=1e-6)
        n[f"rank missing {22 - rank}, with the neutral division scalars {22 - rank2}", "other roots", rt - 64] += 1
        out[22 - rank, 22 - rank2, rt - 64, len(z), light, str(mb[light])] += 1
        if rank == 22 and rt == 64:
            keep.append((v.tolist(), z.tolist(), light, mb[light], neg))
    pickle.dump(keep, open(f"local/nolock/rules_{k}_{num}_{P0}.pkl", "wb"))
    print("string", k, num, "order", P0, "| charges left free", len(K), "|", round(time.time() - t0), "s")
    for q, v in n.items():
        print("   ", v, q)
    print("  light content (spare F, Fc, (6,1,1), (1,2,2)) and miss with free masses, most frequent:", ms.most_common(8))
    for q, v in sorted(out.items())[:12]:
        print("    rank missing, with division scalars, roots, on, light, miss:", v, *q)


def point(k, num, order="3", want="0,0,3,0", show="2"):
    """the rules kept by rules() with light content WANT, with tree-level masses: two fermions of the unturned part (c = 0) only take the conjugates of the fields on, two of the division sector (c = 1) only the fields (holomorphy of either half); orders n of M x^n"""
    from build_loop20_forces import Hol
    from build_nolock import kernel
    from sixth_susy_parity import coordinates
    s, p, g = load(k, num, "0", 2)
    A = np.vstack([p.f, p.b])
    E_, f = coordinates(A, g.all)
    K = kernel(f(g.all), len(E_), int(order))
    Q = f(A) @ K.T % int(order)
    hel = p.br[:, 6:].sum(1)
    up = np.flatnonzero((hel == 0) & (p.b @ g.all.T > -1e-6).all(1))
    hB = [i for i in up if g.name(tuple(np.round(g.all @ p.b[i]).astype(int).tolist())) == "(4,1,2;1)"]
    seen = {}
    for v, on, light, b, neg in pickle.load(open(f"local/nolock/rules_{k}_{num}_{order}.pkl", "rb")):
        if light == tuple(map(int, want.split(","))):
            seen.setdefault(tuple(on), []).append((v, b, neg))
    print("string", k, num, "order", order, "light", want, "| rules", sum(map(len, seen.values())), "different sets of fields on", len(seen))
    for on, l in list(seen.items())[:int(show)]:
        on = list(on)
        O = Hol(p.b[on], p.br[on], 4)
        v, b, neg = l[0]
        q = Q @ np.array(v) % int(order)
        print("== fields on", len(on), "| bound", b, "| least mean c of (4,1,2)", neg, "| charges of the breakers", q[len(p.f):][hB].tolist())
        ix = {n: [i for i, _ in g.by[x]] for x in g.by for n in [g.name(x)]}
        for n, J in sorted(ix.items()):
            print("    charges", n, sorted(q[J].tolist()), "sector", sorted({int(s.out["f"][2][i][2]) for i in J}))
        for x in g.by:
            c = (*x[:3][::-1], x[3], x[4], *x[5:][::-1])
            if any(x[5:]) or c < x or c not in g.by:
                continue
            I, J = g.by[x], g.by[c]
            t = np.full((len(I), len(J)), 9)
            for a, (i, _) in enumerate(I):
                for d, (_j, w) in enumerate(J):
                    j = w[np.abs(p.f[w] @ g.span + p.f[i] @ g.span).max(1) < 1e-6][0]
                    u, r = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
                    t[a, d] = O.least(u, r) if r[6:].sum() == 6 else O.least(-u, -r)
            print("    masses", g.name(x), "with", g.name(c), "orders (9 = none up to 4 fields):")
            print(np.array2string(t, prefix="      ", max_line_width=150))


if __name__ == "__main__":
    {"table": table, "hand": hand, "cubic": cubic, "push": push, "who": who, "pairs": pairs, "rules": rules, "point": point}[sys.argv[1]](*sys.argv[2:])
