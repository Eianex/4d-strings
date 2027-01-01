# ruff: noqa: E501, E731, E741, N803, N806
r"""build-point20: one point of D20 (10:0) or its twins (9:0, 11:0) with forces and families at once (report build-point20.md)

Needs build_fam20.py (same folder), build_nolock.py and build_loop20_forces.py (branch build-nosusytop) and their inputs in local/nolock and local/loop20.

anomaly          : sum of charges for each force, all generators of the rules of order three
rules K          : conditions (a), (b), (c) on all rules of order three of content K; the points left go to rules_K.pkl
chance K         : condition (a) with random charges for the same fields
cut              : the mass matrix of u at the 48-field point, with and without the products of three large scalars
points K a n     : (b), (c) and nine masses without breakers, part a of n of rules_K.pkl, all sets of two to four breakers
sieve K          : (d), (e) to one loop at x = 1, without thresholds inside SU(4): only sorts the points
judge K X ...    : exact spectrum and forces of the best points of the sieve
second K a n     : the weaker condition on families, forces first, over all rules
table2 K X a b s : forces and nine couplings of the types that are left
best KEY X s n   : forces and nine couplings at one named point, s draws of the order-one numbers, n Higgs fields shown
ff K SOURCE a b   : F = 0 and D = 0 together inside each set (needs build_pot20.py, branch build-nosusytop)
clean K           : forces and nine couplings at the points written by ff
nuall a b         : the same for the sets of second, a to b
nu KEY X MR H S n  : heaviest neutrinos at a point of 10(0), needs build_nu20.py (branch build-noexo)
fam WHAT KEY ... : an order of build_fam20 (truth, who, light, decay, charge, real, level) at a named point
"""
import collections
import io
import itertools
import pathlib
import pickle
import sys

import build_fam20 as F
import build_nolock as K
import numpy as np
from sixth_susy_parity import coordinates

C = collections.Counter
NAMES = {"F": "(4b,2,1;1)", "~F": "(4,2,1;1)", "Fc": "(4,1,2;1)", "~Fc": "(4b,1,2;1)", "6": "(6,1,1;1)", "H": "(1,2,2;1)", "8": "(1,1,2;8b)", "28": "(1,1,1;28)", "70": "(1,1,1;70)", "622": "(6,2,2;1)"}


class Rules:
    def __init__(self, k):
        self.k = int(k)
        self.p, self.g = p, g = F.place(self.k, 0, 0)
        A = np.vstack([p.f, p.b])
        E_, f = coordinates(A, g.all)
        self.B = K.kernel(f(g.all), len(E_), 3)
        Q = f(A) @ self.B.T % 3
        self.Qf, self.Qb = Q[:len(p.f)], Q[len(p.f):]
        by = {g.name(l): [i for i, _ in v] for l, v in g.by.items()}
        self.kind = {n: np.array(by.get(m, []), int) for n, m in NAMES.items()}
        co = np.array(list(itertools.product(range(3), repeat=len(self.B))))
        self.co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] == 1]
        H8 = np.abs(p.b @ g.H.T).max(1) < 1e-6
        self.H = np.array([h for h in p.B["H_u"] if H8[h]])
        self.H22 = np.array([h for h in self.H if abs(p.b[h] @ g.all[4]) > .5])


def left(q, a, b):
    """charges of the a that find no opposite partner among the b, and of the b"""
    x, y = C(q[a].tolist()), C((-q[b] % 3).tolist())
    return sorted((x - y).elements()), sorted((-z) % 3 for z in (y - x).elements())


def real(q, a):
    x = C(q[a].tolist())
    return [1] * max(0, x[1] - x[2]) + [2] * max(0, x[2] - x[1])


def match(f, c):
    x, y = C(f), C((-z) % 3 for z in c)
    return sum((x & y).values())


def families(q, R, qH):
    """how many families find Q u H and Q d H* with a Higgs without charge; F left, Fc left, 6 left"""
    f, _ = left(q, R.kind["F"], R.kind["~F"])
    c, _ = left(q, R.kind["Fc"], R.kind["~Fc"])
    six = real(q, R.kind["6"])
    return match(f, c) if (qH == 0).any() else 0, f, c, six


def anomaly():
    for k in (10, 9, 11):
        R = Rules(k)
        rows = [(np.round(R.p.f @ R.g.all[i]).astype(int)**2) @ R.Qf % 3 for i in (0, 3, 4, 5)]
        print("content", k, {n: len(v) for n, v in R.kind.items()}, "| rules", len(R.co), "| SU(4), SU(2)L, SU(2)R, SU(8) for each generator", [r.tolist() for r in rows], "equal:", all((r == rows[0]).all() for r in rows), flush=True)


def rules(k, keep="1"):
    R = Rules(k)
    n, six_a, six, fam = C(), C(), C(), C()
    good = []
    QF, QH = R.Qf @ R.co.T % 3, R.Qb[R.H22] @ R.co.T % 3
    for r in range(len(R.co)):
        q = QF[:, r]
        m, f, c, s6 = families(q, R, QH[:, r])
        n["rules"] += 1
        n["families matched", m] += 1
        six[len(s6)] += 1
        if m >= 3:
            six_a[len(s6)] += 1
            fam[tuple(f), tuple(c)] += 1
            good.append(r)
    print("content", k, dict(n)), print("   coloured (6,1,1) left: all rules", sorted(six.items()), "| with (a)", sorted(six_a.items()))
    print("   charges of F and Fc left with (a)", fam.most_common(8), flush=True)
    if int(keep):
        pickle.dump(R.co[good], open(f"local/loop20/rules_{k}.pkl", "wb"))


def chance(k, many="29524"):
    R, G = Rules(k), np.random.default_rng(1)
    n, z = C(), 0
    for _ in range(int(many)):
        q = np.zeros(len(R.p.f), int)
        for v in R.kind.values():
            q[v] = G.integers(0, 3, len(v))
        m, *_ , s6 = families(q, R, G.integers(0, 3, len(R.H22)))
        n[m >= 3] += 1
        z += m >= 3 and not s6
    print("content", k, "random charges: (a) in", n[True], "of", sum(n.values()), "| and no (6,1,1) left", z, flush=True)


def points(k, part="0", parts="1"):
    """(b) a first-order top on the light families with a Higgs field without charge; (c) D = 0 on the diagonal, small sets of breakers with their mirror, only our forces and SU(8), no U(1); then nine masses without breakers (exact charges, breakers allowed in the masses of the pairs)"""
    from scipy.optimize import linprog
    k = int(k)
    R, s = Rules(k), F.Sift(int(k))
    p, g = R.p, R.g
    co = pickle.load(open(f"local/loop20/rules_{k}.pkl", "rb"))[int(part)::int(parts)]
    tp = K.Top(p, g)
    chi = p.fr[:, 6:].sum(1) == 3
    tp.ok = [o & (chi[A_][:, None] & chi[J][None]) for (A_, J), o in zip(tp.I, tp.ok, strict=True)]
    al, _ = p.neutral()
    no = np.abs(p.b[al] @ g.all.T).max(1) < 1e-6
    on0, ch = al[no], al[~no]
    base = np.vstack([p.S, g.H])
    n, out, first, seen = C(), [], tp.t, set()
    n["rules with (a)"] = len(co)
    for c in co:
        qf, qb = R.Qf @ c % 3, R.Qb @ c % 3
        lab = {(tuple(np.round(p.b[h] @ g.all.T).astype(int)), h) for h in R.H22 if qb[h] == 0}
        if not lab:
            n["no Higgs"] += 1
            continue
        tp.t = [z for z in first if qb[z[2]] == 0]
        tp.H = sorted({z[2] for z in tp.t})
        if not tp.H or tp.size([((qf[A_][:, None] + qf[J][None]) % 3 == 0) * 1. for A_, J in tp.I]) < .2:
            continue
        n["(b) first-order top"] += 1
        on = g.zero(on0[qb[on0] == 0])
        if not len(on):
            continue
        n["(c1) D = 0 with something on"] += 1
        _U, S_, Vt = np.linalg.svd(p.b[on])
        perp = Vt[(S_ > 1e-6).sum():]
        got = False
        s.cf, s.cb = qf, qb
        nine = False
        sig = set()
        for m in range(2, len(ch) + 1):
            for sub in itertools.combinations(ch.tolist(), m):
                t = tuple(sorted({(int(s.rb[j]), int(qb[j])) for j in sub}))
                if len({r for r, _ in t}) < 2 or t in sig:
                    continue
                r = linprog(np.zeros(m), A_eq=perp @ p.b[list(sub)].T, b_eq=np.zeros(len(perp)), bounds=[(1, 9)] * m, method="highs")
                if r.x is None:
                    continue
                every = np.r_[on, sub].astype(int)
                if np.linalg.matrix_rank(np.vstack([base, p.b[every]]), tol=1e-6) < 22 or int((np.abs(p.s.roots @ p.b[every].T).max(1) < 1e-6).sum()) != 64:
                    continue
                got = True
                sig.add(t)
                table(s, sub)
                for h, (o, many) in s.orders().items():
                    if max(max(y) for y in o) == 0:
                        nine = True
                        out.append((tuple(on.tolist()), sub, h, many, tuple(c.tolist()), len(real(qf, R.kind["6"]))))
        n["(c2) breakers with mirror, only our forces"] += got
        n["(a) again with the breakers: nine masses without v"] += nine
        if nine:
            seen.add(tuple(on.tolist()))
    n["different sets of scalars"] = len(seen)
    pickle.dump(out, open(f"local/loop20/nine_{k}_{part}.pkl", "wb"))
    print("content", k, "part", part, "of", parts, dict(n), "| (6,1,1) left in the last ones", sorted(C({(z[0], z[5]) for z in out} and [y for _, y in {(z[0], z[5]) for z in out}]).items()), "| sets of breakers", len({(z[0], z[1]) for z in out}), "of sizes", C(len(z[1]) for z in {(z[0], z[1]) for z in out}), flush=True)


def table(s, sub):
    """least number of breakers for each (charge of the third right generator, finite charge)"""
    one = {(int(sg * s.rb[i]), int(sg * s.cb[i] % 3)) for i in sub for sg in (1, -1)}
    sums, at = {(0, 0)}, {(0, 0): 0}
    for b in range(1, 7):
        sums = {(r + a, (q + z) % 3) for r, q in sums for a, z in one}
        for z in sums:
            at.setdefault(z, b)
    s.T = np.full((13, 3), 99)
    for (r, q), b in at.items():
        if abs(r) <= 6:
            s.T[r + 6, q] = b


def short(P, i, j):
    """the products that build_loop20 lists: up to four large scalars without breakers, up to two with one or two breakers; tree part, one-loop part"""
    p, T = P.p, P.T
    q, h = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
    tree = [z for z in T.options(q, h, 0, int(h[6:].sum())) if z[1] <= (2 if z[0] else 4)]
    n = P.O.least(q, h)
    loop = [(0, n)] if n < 9 else [(b, m) for b in (1, 2) if (m := min((P.O.after(q + a, h + r, b) for a, r in P.sums[b]), default=9)) < 9]
    return tree, loop


def cut(x="0.6"):
    """the disagreement on the 48-field point: the matrix of u entry by entry with both lists, then the forces with both"""
    P, x = F.point("D20"), float(x)
    p, (A, B_) = P.p, P.I["u"]
    for i in A:
        for j in B_:
            q, h = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
            print("  u", int(i), "with", int(j), "| all products (breakers, large): tree", P.T.options(q, h), "loop", P.least(q, h), "| list of build_loop20: tree", short(P, i, j)[0], "loop", short(P, i, j)[1])
    SC = F.scalars(10)
    for nm in ("all products", "list of build_loop20"):
        for loop in (True, False):
            z = F.spread2(P, x, SC=SC, loop=loop)
            print("  ", nm, "one-loop masses" if loop else "tree only", f"x {x}: miss {z[0]:.2f} MR {z[1]:.1e}", {n: v[:3] for n, v in z[3].items()}, flush=True)
        for n, (I, J) in P.I.items():
            for a, i in enumerate(I):
                for b, j in enumerate(J):
                    t, l = short(P, i, j)
                    P.tt[n][a][b] = t, min(l, key=lambda z: z[0] * 13 + z[1] * .5) if l else None


def strong(r, push, MR, MS, b8=26.):
    """K.strong with the iteration done on one number (same result, faster)"""
    m, q, top = float(r.mean()), float(push.mean()) / (2 * np.pi), float(np.log(MS / MR))
    u = m
    for _ in range(60):
        t = min(2 * np.pi * max(u, 0) / b8, top)
        u = (u + m - q * t) / 2
    return r - push / (2 * np.pi) * t


def quick(R, s, c, sub, A0):
    """first sieve of the forces: pairs with b breakers at M v^b (tree) or 0.0023 M v^b, the rest at M; least miss over MR"""
    from build_nolock_hand import SM
    A1, SC, ab = A0
    qf = R.Qf @ c % 3
    s.cf, s.cb = qf, R.Qb @ c % 3
    table(s, sub)
    g = R.g
    b = {n: [int(round(z)) for z in K.sizes(np.minimum(s.matrix(I, J), 9.)) if z > -1] if len(J) else [] for n, (I, J) in s.I.items()}
    push, E8 = np.zeros(3), np.zeros(3)
    for l, v in g.by.items():                                              # what finds no partner above MR
        cb = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
        if l > cb:
            continue
        i, j = [z for z, _ in v], [z for z, _ in g.by.get(cb, [])]
        if l == cb:
            push += g.slopes(l)[:3] * len(real(qf, np.array(i, int)))
        else:
            x, y = left(qf, np.array(i, int), np.array(j, int))
            k = min(len(x), len(y))
            push += (g.slopes(l) + g.slopes(cb))[:3] * k
            if any(l[5:]):
                E8 += (g.slopes(l) if len(i) > len(j) else g.slopes(cb))[:3] * abs(len(i) - len(j))
    best = (99., 0., 0)
    for e in (1., F.ELL):
        for q in np.arange(9.5, 14.6, .1):
            MR = 10**q
            v, lg = MR / F.MS, np.log(F.MS / MR)
            a = np.array([A1[0] * 5 / 3, A1[1], A1[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
            low = 1e20
            for n, z in b.items():
                for w in z:
                    if w:
                        m = F.MS * e * v**w
                        low = min(low, m)
                        if m < MR:
                            a -= 2 * np.array(F.SPLIT[n]) / (2 * np.pi) * np.log(MR / max(m, 91.19))
            if low < 1e3:
                continue
            r = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - ab / (2 * np.pi) * lg - push / (2 * np.pi) * lg - SC
            r = strong(r, E8, MR, F.MS)
            best = min(best, (float(r.max() - r.min()) / 2, MR, e))
    return best


def sieve(k, target="1.0"):
    """quick() for every set of points(k)"""
    from build_nolock_hand import A, above
    k = int(k)
    R, s = Rules(k), F.Sift(k)
    A0 = np.array(A), F.scalars(k) if k != 11 else np.zeros(3), np.array(above())
    out, n = {}, C()
    for part in range(10):
        for on, sub, h, _many, c, six in pickle.load(open(f"local/loop20/nine_{k}_{part}.pkl", "rb")):
            out.setdefault((on, sub), [c, six, []])[2].append(h)
    got = []
    for (on, sub), (c, six, h) in out.items():
        z = quick(R, s, np.array(c), sub, A0)
        n["sets"] += 1
        n["(6,1,1) left", six] += 1
        n["miss by halves", min(8, int(2 * z[0]))] += 1
        got.append((z, on, sub, c, six, h))
    got.sort(key=lambda z: z[0][0])
    pickle.dump(got, open(f"local/loop20/sieve_{k}.pkl", "wb"))
    print("content", k, dict(sorted(n.items(), key=str)))
    for z in got[:12]:
        print("   miss", round(z[0][0], 2), f"MR {z[0][1]:.0e} factor {z[0][2]:.4f}", "| large", len(z[1]), "small", z[2], "| (6,1,1) left", z[4], flush=True)


def judge(k, x="0.17,0.3,0.6,1.0", six="3", first="0", last="6", target="2.0"):
    """exact forces (every allowed product, tree and one loop) for different sets of sieve(k): SIX = number of (6,1,1) left; one of each (number of large scalars, breakers); no new quark under 2 TeV"""
    k = int(k)
    SC = F.scalars(k) if k != 11 else np.zeros(3)
    rep = {}
    for z, on, sub, _c, n6, _h in pickle.load(open(f"local/loop20/sieve_{k}.pkl", "rb")):
        if n6 == int(six) and z[0] < float(target):
            rep.setdefault((on, sub), z)
    print("content", k, "sets", len(rep), "of large", len({a for a, _ in rep}), flush=True)
    for (on, sub), z in list(rep.items())[int(first):int(last)]:
        F.KEYS["now"] = k, 0, 0, None
        P = F.Point("now", (list(on), list(sub), None))
        print("large", len(on), "sum", sum(on), "small", sub, "| first sieve", round(z[0], 2))
        for y in map(float, x.split(",")):
            b = F.spread2(P, y, floor=2e3, SC=SC)
            print(f"    x {y}: miss {b[0]:.2f} MR {b[1]:.1e} 1/alpha {b[2]} d {b[3].get('d')}", flush=True)


MEMO = {}


def fast(R, s, c, sub, A0):
    """quick() remembered by what it reads: charges of our fields, of the multiplets left, and of the breakers"""
    qf, qb = R.Qf @ c % 3, R.Qb @ c % 3
    k = tuple(tuple(sorted(zip(s.rf[I].tolist(), qf[I].tolist(), strict=True))) for pair in s.I.values() for I in pair), tuple(len(real(qf, R.kind[n])) for n in ("6", "H", "8", "28", "70", "622")), tuple(tuple(left(qf, R.kind[a], R.kind[b])[0]) for a, b in (("F", "~F"), ("Fc", "~Fc"))), tuple(sorted({(int(s.rb[j]), int(qb[j])) for j in sub}))
    if k not in MEMO:
        MEMO[k] = quick(R, s, c, sub, A0)
    return MEMO[k]


def second(k, part="0", parts="1", target="1.0"):
    """condition (a'): two families without breakers and the third with one at most, for every kind; any Higgs class.  All the rules of order three with at least two families matched; order: top, first sieve of the forces under TARGET, D = 0, breakers with mirror, only our forces, powers of v"""
    from build_nolock_hand import A, above
    from scipy.optimize import linprog
    k = int(k)
    R, s = Rules(k), F.Sift(k)
    p, g = R.p, R.g
    A0 = np.array(A), F.scalars(k) if k != 11 else np.zeros(3), np.array(above())
    tp = K.Top(p, g)
    chi = p.fr[:, 6:].sum(1) == 3
    tp.ok = [o & (chi[A_][:, None] & chi[J][None]) for (A_, J), o in zip(tp.I, tp.ok, strict=True)]
    al, _ = p.neutral()
    no = np.abs(p.b[al] @ g.all.T).max(1) < 1e-6
    on0, ch = al[no], al[~no]
    base = np.vstack([p.S, g.H])
    n, out = C(), {}
    for c in R.co[int(part)::int(parts)]:
        n["rules"] += 1
        qf, qb = R.Qf @ c % 3, R.Qb @ c % 3
        f, _ = left(qf, R.kind["F"], R.kind["~F"])
        fc, _ = left(qf, R.kind["Fc"], R.kind["~Fc"])
        if max(sum((C(f) & C((-h - z) % 3 for z in fc)).values()) for h in range(3)) < 2:
            continue
        n["two families matched"] += 1
        if tp.size([((qf[A_][:, None] + qf[J][None]) % 3 == 0) * 1. for A_, J in tp.I]) < .2:
            continue
        n["top"] += 1
        sets, sig = [], set()
        for m in range(2, 5):
            for sub in itertools.combinations(ch.tolist(), m):
                t = tuple(sorted({(int(s.rb[j]), int(qb[j])) for j in sub}))
                if len({r for r, _ in t}) == 2 and len(t) == m and t not in sig:
                    if fast(R, s, c, sub, A0)[0] < float(target):
                        sets.append(sub)
                    sig.add(t)
        if not sets:
            continue
        n["forces, first sieve"] += 1
        on = g.zero(on0[qb[on0] == 0])
        if not len(on):
            continue
        _U, S_, Vt = np.linalg.svd(p.b[on])
        perp = Vt[(S_ > 1e-6).sum():]
        n["D = 0"] += 1
        ok = last = False
        want = {tuple(sorted({(int(s.rb[j]), int(qb[j])) for j in sub})) for sub in sets}
        done = set()
        for m in range(2, 5):
            for sub in itertools.combinations(ch.tolist(), m):
                t = tuple(sorted({(int(s.rb[j]), int(qb[j])) for j in sub}))
                if t not in want or t in done or len(t) != m:
                    continue
                r = linprog(np.zeros(m), A_eq=perp @ p.b[list(sub)].T, b_eq=np.zeros(len(perp)), bounds=[(1, 9)] * m, method="highs")
                every = np.r_[on, sub].astype(int)
                if r.x is None or np.linalg.matrix_rank(np.vstack([base, p.b[every]]), tol=1e-6) < 22 or int((np.abs(p.s.roots @ p.b[every].T).max(1) < 1e-6).sum()) != 64:
                    continue
                ok = True
                done.add(t)
                s.cf, s.cb = qf, qb
                table(s, sub)
                for h, (o, _many) in s.orders().items():
                    if all(y[1] == 0 and y[2] <= 1 for y in map(sorted, o)):
                        last = True
                        out.setdefault((tuple(on.tolist()), sub), []).append((h, o, fast(R, s, c, sub, A0), len(real(qf, R.kind["6"]))))
        n["breakers, only our forces"] += ok
        n["(a') with the breakers"] += last
    pickle.dump(out, open(f"local/loop20/second_{k}_{part}.pkl", "wb"))
    print("content", k, "part", part, "of", parts, dict(n), "| sets", len(out), flush=True)


DATA = {"up": (3.5e-3, 6e-6), "down": (1.4e-2, 2.8e-4, 1.4e-5), "lepton": (2e-2, 1.2e-3, 5.6e-6)}   # over the top, carried to MR at one loop (section 3, one figure)


def pattern(P, key, x, v, seeds=3):
    """for each Higgs field: the light doublet is that field plus the conjugates of the same exact charge, mixed by x^n (n = least number of scalars, 3 = three or more); nine couplings over the top, median; worst logarithm against DATA"""
    U, W, _mu, mix = F.doublets(P)
    L, out = [F.Real(key, x, v, i) for i in range(seeds)], []
    for a in U:
        m = {b: mix[min(a, b), max(a, b)] for b in W}
        for nm, use in (("alone", []), ("mixed", [b for b in W if m[b] and m[b][0] == 0])):
            if nm == "mixed" and not use:
                continue
            r = []
            for l in L:
                w = {a: 1.} | {b: x**m[b][1] * l.R.uniform(.5, 1.5) * l.R.choice([-1, 1]) for b in use}
                r.append([z for q in F.PAIR for z in l.values(q, w)])
            r = np.exp(np.median(np.log(np.array(r) + 1e-30), 0))
            top = r[0]
            rel = r / top
            d = np.log10(np.r_[rel[1:3] / DATA["up"], rel[3:6] / DATA["down"], rel[6:] / DATA["lepton"]])
            out.append((float(np.abs(d).max()), int((np.abs(d) < 1).sum()), a, nm, float(top), rel, d))
    return sorted([z for z in out if z[4] > .1], key=lambda z: (-z[1], z[0]))


def table2(k, x="0.3,0.6", first="0", last="100", each="1", show="2"):
    """one set (EACH) of each type of second(k): exact forces and nine couplings"""
    k = int(k)
    SC = F.scalars(k) if k != 11 else np.zeros(3)
    d, g = {}, collections.defaultdict(list)
    for i in (0, 1):
        d |= pickle.load(open(f"local/loop20/second_{k}_{i}.pkl", "rb"))
    for (on, sub), v in d.items():
        g[v[0][3], round(v[0][2][0], 2), len(on), len(sub)].append((on, sub))
    todo = [(t, z) for t, v in sorted(g.items()) for z in v[:int(each)]]
    print("content", k, "sets", len(d), "types", len(g), "to do", len(todo), flush=True)
    for t, (on, sub) in todo[int(first):int(last)]:
        F.KEYS["now"] = k, 0, 0, None
        P = F.NOW["now"] = F.Point("now", (list(on), list(sub), None))
        print("(6,1,1) left", t[0], "first sieve", t[1], "| large", len(on), "sum", sum(on), "small", sub, flush=True)
        for y in map(float, x.split(",")):
            b = F.spread2(P, y, floor=2e3, SC=SC)
            print(f"   x {y}: miss {b[0]:.2f} MR {b[1]:.1e} d", b[3].get("d", [])[:6], flush=True)
            if b[0] < 1:
                for z in pattern(P, "now", y, b[1] / F.MS)[:int(show)]:
                    print(f"        Higgs {z[2]} {z[3]}: within a factor 10: {z[1]} of 8, worst 10^{z[0]:.1f} | top {z[4]:.1f} | over the top: up", " ".join(f"{q:.0e}" for q in z[5][1:3]), "| down", " ".join(f"{q:.0e}" for q in z[5][3:6]), "| lepton", " ".join(f"{q:.0e}" for q in z[5][6:]), flush=True)


def best(key, x="0.4,0.5,0.6,0.8", seeds="6", show="4"):
    """one point: forces and the nine couplings over the top for every Higgs field that gives a top"""
    P = F.point(key)
    SC = F.scalars(F.KEYS[key][0]) if F.KEYS[key][0] != 11 else np.zeros(3)
    for y in map(float, x.split(",")):
        b = F.spread2(P, y, floor=2e3, SC=SC)
        print(f"{key} x {y}: miss {b[0]:.2f} MR {b[1]:.1e} 1/alpha {b[2]} masses {b[3]}", flush=True)
        for z in pattern(P, key, y, b[1] / F.MS, int(seeds))[:int(show)]:
            print(f"     Higgs {z[2]} {z[3]}: within a factor 10: {z[1]} of 8, worst 10^{z[0]:.1f} | top {z[4]:.1f} | over the top: up", " ".join(f"{q:.0e}" for q in z[5][1:3]), "| down", " ".join(f"{q:.0e}" for q in z[5][3:6]), "| lepton", " ".join(f"{q:.0e}" for q in z[5][6:]), "| log of (here / data)", z[6].round(1).tolist(), flush=True)


F.KEYS |= {"N43": (10, 0, 0, "point_10_N43.pkl"), "N46": (10, 0, 0, "point_10_N46.pkl"), "N43c": (10, 0, 0, "point_10_N43c.pkl"), "N46c": (10, 0, 0, "point_10_N46c.pkl"), "E11": (11, 0, 0, "point_11_E11.pkl"), "E46": (11, 0, 0, "point_11_E46.pkl")}

for _f in pathlib.Path("local/nolock").glob("point_*_Z*.pkl"):                   # clean points written by ff
    F.KEYS[_f.stem.split("_")[2]] = (int(_f.stem.split("_")[1]), 0, 0, _f.name)


def fam(what, *a):
    """an order of build_fam20 (truth, who, light, decay, charge, real, level) at one of the points found here"""
    dict(truth=F.truth, who=F.who, light=F.light, decay=F.decay, charge=F.charge, real=F.real, level=F.level, rule=F.rule)[what](*a)


def sister(k):
    """build_nu20 for string K; for 11(0) the one-loop scalar masses do not exist and count as none (they only enter its forces, not used here)"""
    import builtins
    import os
    os.environ["D20"], keep = str(k), builtins.open
    if int(k) == 11:
        builtins.open = lambda a, *m, **w: io.BytesIO(pickle.dumps([])) if "masses_11" in str(a) else keep(a, *m, **w)
    import build_nu20 as N
    builtins.open = keep
    return N


def blur(A, R):
    return A * R.uniform(.5, 1.5, A.shape) * R.choice([-1, 1], A.shape)


def seesaw(P, y, M, ep, W, seeds):
    """light neutrinos in eV (seed, three) for each Higgs of W = list of {field: weight}"""
    import build_nu20 as N
    pari, v, out = N.pari, M / N.MS, [[] for _ in W]
    NN, ml, D = N.value(P.NN, y, v, ep), N.value(P.T["L"], y, v, ep), {h: N.value(t, y, v, ep) for h, t in P.D.items()}
    for seed in range(seeds):
        R = np.random.default_rng(seed)
        m = blur(ml, R)
        r, q = m.shape
        ker = pari.matrix(q, r, [pari(repr(float(z))) for z in m.T.ravel()]).matker()
        UL = np.linalg.qr(np.array([[float(ker[a, b]) for b in range(r - q)] for a in range(r)]))[0].T
        k = blur(NN, R)
        k = np.triu(k) + np.triu(k, 1).T
        k = pari.matrix(len(k), len(k), [pari(repr(float(z))) for z in k.ravel()])
        DD = {h: blur(t, R) for h, t in D.items()}
        for e, w in zip(out, W, strict=True):
            d = UL @ sum(a * DD[b] for b, a in w.items())
            d = pari.matrix(*d.shape, [pari(repr(float(z))) for z in d.ravel()])
            w = d * k.matsolve(d.mattranspose())
            w = (w + w.mattranspose()) / 2
            e.append(sorted((abs(float(z)) * 174**2 / N.MS * 1e9 for z in pari.qfjacobi(w)[0]), reverse=True))
    return [np.array(e) for e in out]


def nu(key, x, MR, higgs, S="0", seeds="5"):
    """condition (g) at a point of 10(0): heaviest light neutrinos for the given Higgs fields (327+0.01*246: a mixture), with the neutral matrix of build_nu20"""
    N = sister(F.KEYS[key][0])
    from scipy.optimize import linear_sum_assignment
    P = N.Point(f"local/nolock/{F.KEYS[key][3]}")
    W = [{int(z.split("*")[-1]): float(z.split("*")[0]) if "*" in z else 1. for z in h.split("+")} for h in higgs.split(",")]
    N.TERMS = [(0, 0, h) for w in W for h in w]
    P.neutral()
    c = np.array([[min((z[1] + .1 * z[3] + 1e-3 * z[0] for z in y if not z[2]), default=100.) for y in r] for r in P.NN])
    low = (c > .9) * 1.
    i, j = linear_sum_assignment(low)
    free = int(low[i, j].sum())
    i, j = linear_sum_assignment(c)
    print(key, "neutral fermions", len(N.N0), "paired by (breakers, loops):", {round(float(k), 1): int(n) for k, n in zip(*np.unique(np.round(c[i, j], 1), return_counts=True), strict=True)}, "| without mass before the breakers, loops included:", free, flush=True)
    for y, M, ep in itertools.product(map(float, x.split(",")), map(float, MR.split(",")), map(float, S.split(","))):
        for h, e in zip(higgs.split(","), seesaw(P, y, M, max(ep, 1e-12), W, int(seeds)), strict=True):
            print(f"   x {y} MR {M:.1e} S {ep:.0e} Higgs {h}: three neutrinos in eV, median", " ".join(f"{z:.0e}" for z in np.median(e, 0)), "| heaviest from", f"{e[:, 0].min():.0e} to {e[:, 0].max():.0e}", flush=True)


def nuall(first, last, x="0.6", MR="2.5e12", higgs="246,327,373,384"):
    """condition (g) for the different sets of large scalars of second_10_*.pkl, those with the best forces first"""
    import build_nu20 as N
    d = {}
    for i in (0, 1):
        d |= pickle.load(open(f"local/loop20/second_10_{i}.pkl", "rb"))
    todo = sorted({(round(float(z[0][2][0]), 2), on, br) for (on, br), z in d.items()})
    H = list(map(int, higgs.split(",")))
    N.TERMS = [(0, 0, h) for h in H]
    print("sets", len(todo), flush=True)
    for z, on, br in todo[int(first):int(last)]:
        pickle.dump((list(on), list(br), None), open("local/nolock/point20_now.pkl", "wb"))
        P = N.Point("local/nolock/point20_now.pkl").neutral()
        e = seesaw(P, float(x), float(MR), 1e-12, [{h: 1.} for h in H], 3)
        print("first sieve", z, "large", len(on), "sum", sum(on), "small", br, "| heaviest neutrino, eV:", {h: f"{np.median(t[:, 0]):.0e}" for h, t in zip(H, e, strict=True)}, flush=True)


def ff(k, source, first="0", last="999", tries="10", clock="50"):
    """F = 0 and D = 0 together (build_pot20): random starts inside each set of large scalars of SOURCE (a name of KEYS, second or sieve); the zero that breaks most charges with the breakers of the set.  22 = no force too many"""
    from time import time

    import build_pot20 as T
    t0 = time()
    if int(k) == 11:                                                          # one-loop masses are not known there: zero in their place; D and F do not need them
        T.open = lambda a, m: io.BytesIO(pickle.dumps([dict(members=slice(None), conj=slice(None), m2=0.)])) if "masses" in a else open(a, m)
    V = T.Full(int(k))
    V.use, mu = 0 * V.mu, V.mu
    if source in F.KEYS:
        sets = [(0., *map(tuple, pickle.load(open(f"local/nolock/{F.KEYS[source][3]}", "rb"))[:2]))]
    elif source == "second":
        d = {}
        for i in (0, 1):
            d |= pickle.load(open(f"local/loop20/second_{k}_{i}.pkl", "rb"))
        sets = sorted({(round(float(z[0][2][0]), 2), tuple(on), tuple(br)) for (on, br), z in d.items()})
    else:
        sets = sorted({(round(float(z[0][0]), 2), tuple(z[1]), tuple(z[2])) for z in pickle.load(open(f"local/loop20/sieve_{k}.pkl", "rb")) if z[0][0] < 1})
    by = collections.defaultdict(list)
    for z, on, br in sets:
        by[on].append((z, br))
    todo = sorted(by.items(), key=lambda y: min(y[1]))
    print("string", k, source, "sets", len(sets), "different large sets", len(todo), flush=True)
    base = np.vstack([V.p.S, V.g.H])
    for n, (on, brs) in enumerate(todo[int(first):int(last)], int(first)):
        if time() - t0 > float(clock):
            print("stopped by the clock before", n)
            break
        a, rng, seen = np.array([V.at[i] for i in on]), np.random.default_rng(5), {}
        for _ in range(int(tries)):
            h, v = T.settle(V, a, rng.normal(size=2 * len(a)) * .2, total=1.)
            if v < 1e-9:
                s = tuple(int(V.F[i]) for i in np.flatnonzero(np.abs(h)**2 > 1e-5))
                seen[s] = float(mu @ np.abs(h)**2)
        out = []
        for s in seen:
            for _z, br in brs:
                o = np.r_[list(s), br].astype(int)
                out.append((int(np.linalg.matrix_rank(np.vstack([base, V.p.b[o]]), tol=1e-6)), -int((np.abs(V.s.roots @ V.p.b[o].T).max(1) < 1e-6).sum()), len(s), s, br))
        out.sort(reverse=True)
        print(n, "first sieve", min(brs)[0], "large", len(on), "sum", sum(on), "| zeros", len(seen), "| best: breaks", *(f"{out[0][0]} of 22, roots {-out[0][1]}, fields {out[0][2]}, small {out[0][4]}" if out else "nothing").splitlines(), "| products inside", sum(set(t) <= set(a) for t in V.three), flush=True)
        if out and out[0][0] == 22 and out[0][1] == -64:
            pickle.dump((list(out[0][3]), list(out[0][4]), None), open(f"local/nolock/point_{k}_Z{sum(on)}.pkl", "wb"))


def clean(k, x="0.6,0.45", good="0.7"):
    """forces at every clean point (D = F = 0) of string K written by ff, and where the miss is under GOOD the nine couplings of the best Higgs fields"""
    for key in sorted(q for q, v in F.KEYS.items() if q[0] == "Z" and v[0] == int(k)):
        P = F.point(key)
        for y in map(float, x.split(",")):
            b = F.spread2(P, y, floor=2e3, SC=F.scalars(10) if int(k) == 10 else np.zeros(3))
            print(key, "fields", len(P.on), "x", y, f"miss {b[0]:.2f} MR {b[1]:.1e} light d {[q for q in b[3]['d'] if float(q) < 1e9]}" if len(b) > 3 else "no spectrum", flush=True)
            if b[0] < float(good):
                for z in pattern(P, key, y, b[1] / F.MS, 3)[:3]:
                    print(f"     Higgs {z[2]} {z[3]}: within a factor 10: {z[1]} of 8, worst 10^{z[0]:.1f} | top {z[4]:.1f} | up", " ".join(f"{q:.0e}" for q in z[5][1:3]), "| down", " ".join(f"{q:.0e}" for q in z[5][3:6]), "| lepton", " ".join(f"{q:.0e}" for q in z[5][6:]), flush=True)
        F.NOW.pop(key, None)


if __name__ == "__main__":
    dict(anomaly=anomaly, rules=rules, chance=chance, points=points, cut=cut, sieve=sieve, judge=judge, fam=fam, second=second, table2=table2, best=best, nu=nu, nuall=nuall, ff=ff, clean=clean)[sys.argv[1]](*sys.argv[2:])
