# ruff: noqa: B023, B905, E501, E731, E741, F405, F403, I001, N803, N806
"""build-loop20: masses of D20 with the couplings it inherits at tree level (report build-loop20.md, section 5)

All scalars but the eights, and all fermions but the eights, are the unturned part of a string with superpartners divided by W (-1)^F.  So a mass of two matter fermions
uses only the scalars themselves (never their conjugates), and a partner of a separated force pairs with matter by one conjugate scalar.  Same orders as in build_nolock: every, close.
"""
import collections
import itertools
import pickle
import sys
import time

import numpy as np
from build_nolock import C, D, KIND, Gate, Mother, NoSusy, Orders, Place, Top, changes, kernel, readings, sizes, strong

T8 = 1.                                                                    # weight of the forces below


class Long(Orders):
    """after() of Orders stops at two large scalars next to the ones that break; here up to four (found missing by build-fam20)"""
    def after(self, p, r, k):
        with np.errstate(over="ignore"):
            a, b = -self.left(p[None])[0], np.int64(-(r @ self.q))
            key = int(a), int(b), k, "long"
            if key not in self.memo:
                n = super().after(p, r, k)
                if n == 9 and len(self.S[1]):
                    for m in (3, 4):
                        A, B_ = self.S[2], self.S[m - 2]
                        while len(self.P) < m + k:
                            self.P.append(np.unique((self.P[-1][:, None] + self.P[1][None]).ravel()))
                        z = a - B_[:, 0]
                        lo, hi = np.searchsorted(A[:, 0], z), np.searchsorted(A[:, 0], z, side="right")
                        d = [A[lo[i]:hi[i], 1] + B_[i, 1] for i in np.flatnonzero(hi > lo)]
                        if d and np.isin(np.unique(np.concatenate(d)) - b, self.P[m + k - 1]).any():
                            n = m
                            break
                self.memo[key] = n
            return self.memo[key]


class Hol(Long):
    def __init__(self, p, r, most=4):
        super().__init__(p, r, most)
        with np.errstate(over="ignore"):
            U = np.unique(np.c_[self.left(-p), -r @ self.q], axis=0)
            self.S = {1: U}
            self.S[2] = np.unique((U[:, None] + U[None]).reshape(-1, 2), axis=0)
            c = (lambda c: c[c[:, 6:].sum(1) == -6])(changes()) @ self.q     # one hand: every picture change with the same sign
            self.P = [np.array([0], np.int64)]
            for _ in range(3):
                self.P.append(np.unique((self.P[-1][:, None] + c[None]).ravel()))
            assert (r[:, 6:].sum(1) == 6).all()
        self.star = {tuple(np.round(72 * a).astype(int)) + tuple(b) for a, b in zip(p, r, strict=True)}
        self.at = {n: collections.defaultdict(set) for n in (1, 2)}
        for n in (1, 2):
            for a, b in self.S[n].tolist():
                self.at[n][a].add(b)

    def least(self, p, r):
        h = r[6:].sum()
        if h == -6:
            return 1 if tuple(np.round(-72 * p).astype(int)) + tuple(-r) in self.star else 9
        return super().least(p, r) if h == 6 else 9


def every(k, num, which="0", order="3", part="0", parts="1", clock="1000"):
    """complete list of the charge rules of prime order that keep SU(4) x SU(2) x SU(2) x SU(8), filters without forces: top on the light families, D = 0 with something on, breakers with their mirror, no extra U(1) and exactly our own roots; the points left go to every_*.pkl"""
    from scipy.optimize import linprog
    from sixth_susy_parity import coordinates
    P0, t0 = int(order), time.time()
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, 4).order()
    A = np.vstack([p.f, p.b])
    E_, f = coordinates(A, g.all)
    K = kernel(f(g.all), len(E_), P0)
    Q = f(A) @ K.T % P0
    Qf, Qb = Q[:len(p.f)], Q[len(p.f):]
    al, _ = p.neutral()
    ch = al[np.abs(p.b[al] @ g.all.T).max(1) > 1e-6]
    on0 = al[np.abs(p.b[al] @ g.all.T).max(1) < 1e-6]
    co = np.array(list(itertools.product(range(P0), repeat=len(K))))
    co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] <= 1]
    tp, n, seen, out = Top(p, g), C(), set(), []
    chi = p.fr[:, 6:].sum(1) == 3
    tp.ok = [o & (chi[A_][:, None] & chi[J][None]) for (A_, J), o in zip(tp.I, tp.ok, strict=True)]
    base = np.vstack([p.S, g.H])
    kinds, done = {}, set()
    for l in g.by:
        c = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
        if l not in done:
            done |= {l, c}
            kinds[l, c] = np.array([i for i, _ in g.by[l]], int), np.array([i for i, _ in g.by.get(c, [])], int)
    for c in co[int(part)::int(parts)]:
        if time.time() - t0 > float(clock):
            n["CLOCK"] += 1
            break
        n["rules"] += 1
        qf = Qf @ c % P0
        if tp.size([((qf[A_][:, None] + qf[J][None]) % P0 == 0) * 1. for A_, J in tp.I]) < .2:
            continue
        n["top stays"] += 1
        on = on0[(Qb[on0] @ c % P0) == 0]
        if tuple(on) in seen:
            continue
        seen.add(tuple(on))
        n["different sets"] += 1
        on = g.zero(on)
        if not len(on) or (tuple(on), 1) in seen:
            continue
        seen.add((tuple(on), 1))
        n["different sets with D = 0"] += 1
        m = len(ch)
        if m == 0:
            continue
        _U, S_, Vt = np.linalg.svd(p.b[on])
        perp = Vt[(S_ > 1e-6).sum():]
        r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([perp @ p.b[ch].T, np.zeros((len(perp), m))]), b_eq=np.zeros(len(perp)), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs")
        if r.x is None:
            n["solver failed, not counted"] += 1
            continue
        br = ch[r.x[m:] > .5]
        if not len(br):
            continue
        n["breakers with mirror"] += 1
        a = np.vstack([base, p.b[on], p.b[br]])
        if np.linalg.matrix_rank(a, tol=1e-6) < 22 or int((np.abs(s.roots @ p.b[np.r_[on, br]].T).max(1) < 1e-6).sum()) != 64:
            continue
        n["exactly our forces and SU(8)"] += 1
        left = []
        for (l, c_), (A_, J) in kinds.items():                             # pairs that no product of the scalars without charge can join
            a_, b_ = C(zip((qf[A_] % P0).tolist(), chi[A_].tolist())), C(zip((-qf[J] % P0).tolist(), chi[J].tolist()))
            gain = 0
            for q in range(P0):                                             # partner with partner: no mass
                x1, x0, y1, y0 = a_[q, True], a_[q, False], b_[q, True], b_[q, False]
                gain += min(x1 + x0, y1 + y0, x1 + y1)
            left.append((len(A_) if l == c_ else min(len(A_), len(J))) - gain)
        out.append((on.tolist(), br.tolist(), tuple(left)))
    pickle.dump(([(g.name(l), g.name(c), len(a), len(b)) for (l, c), (a, b) in kinds.items()], out), open(f"local/loop20/every_{k}_{num}_{which}_{order}_{part}.pkl", "wb"))
    print("content", k, "number", num, "place", which, "order", P0, "part", part, "of", parts, "| scalars", len(on0), "breakers", len(ch), "|", dict(n), "| sizes", C(len(a[0]) for a in out).most_common(8), "|", round(time.time() - t0), "s", flush=True)


def pairs(g, O):
    """like Gate.masses, but the whole matrix of least orders of every kind"""
    p, out, done = g.p, {}, set()
    for l, A_ in g.by.items():
        cb = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
        if l in done:
            continue
        done |= {l, cb}
        J = g.by.get(cb, [])
        t = np.full((len(A_), len(J)), 9)
        for i, (a, _) in enumerate(A_):
            want = -(p.f[a] @ g.span)
            for j, (_b, v) in enumerate(J):
                q = v[np.abs(p.f[v] @ g.span - want).max(1) < 1e-6]
                t[i, j] = O.least(p.f[a] + p.f[q[0]], p.fr[a] + p.fr[q[0]])
        if l == cb and (l[3] + l[4] + l[0] + l[2]) % 2 == 1:
            np.fill_diagonal(t, 9)
        out[l, cb] = len(A_), len(J), t, l == cb
    return out


def close(k, num, which="0", order="3", first="0", last="10", x="0.3,0.6", each="2", target="1.0", loop="1", mfile="none"):
    """points of every() with bound under TARGET: for each kind of what is left light the EACH largest sets of scalars; exact masses M x^n v^b of all pairs of our charges, top on the light families, forces"""
    import mpmath as mp
    from build_nolock_hand import MS, A, SM, above
    mp.mp.dps = 60
    PUSH = {"d": (2 / 9, 0, 1 / 3), "L": (1 / 3, 1 / 3, 0), "Q": (1 / 9, 1, 2 / 3), "u": (8 / 9, 0, 1 / 3), "e": (2 / 3, 0, 0)}
    ELL = float(loop) and .37 / 16 / np.pi**2                                # terms that superpartners forbid at tree level come at one loop; 0 switches them off
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[int(which)]])
    g = Gate(p, 4).order()
    tag = f"{k}_{num}_{which}_{order}_0"
    _names, pts = pickle.load(open(f"local/loop20/every_{tag}.pkl", "rb"))
    bound = pickle.load(open(f"local/loop20/bound_{tag}.pkl", "rb"))
    by = collections.defaultdict(list)
    for on, br, l in pts:
        if bound[l][0] < float(target):
            by[l].append((on, br))
    todo = [(l, *z) for l in sorted(by, key=lambda l: bound[l][0]) for z in sorted(by[l], key=lambda z: -len(z[0]))[:int(each)]]
    print("content", k, "number", num, "place", which, "| kinds", len(by), "points to do", len(todo), "| this part", first, last, flush=True)
    H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
    at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
    uo = np.array([-1, 0, 1, 0])
    I = {"d": (at(KIND["d"]), at(-KIND["d"])), "L": (at(KIND["L"]), at(-KIND["L"])), "Q": (at(KIND["Q"]), at(-KIND["Q"])), "u": (at(uo), at(-uo)), "e": (at(KIND["e"]), at(-KIND["e"]))}
    _n, _r, terms = p.tops()
    SC = np.zeros(3)
    if mfile != "none":                                                     # scalars at their one-loop size instead of at the string; one Higgs and one breaker are already counted
        for z in pickle.load(open(mfile, "rb")):
            lab = np.round(g.all @ p.b[z["members"]].T).astype(int).T
            for y in lab[(lab >= 0).all(1)]:
                SC += g.slopes(tuple(y))[:3] / 2 / (2 * np.pi) * np.log(5e17 / (np.sqrt(abs(z["m2"]) * .37) * 7.4e17))
        print("push of the scalars on 1/alpha:", SC.round(2))
    for l, on, br in todo[int(first):int(last)]:
        O, OL = Hol(p.b[on], p.br[on], 4), Long(p.b[on], p.br[on], 4)
        both = {tuple(np.round(72 * sg * p.b[i]).astype(int)) + tuple(sg * p.br[i]): (sg * p.b[i], sg * p.br[i]) for i in br for sg in (1, -1)}
        L1 = list(both.values())
        L2 = list({tuple(np.round(72 * (a + c)).astype(int)) + tuple(b + f): (a + c, b + f) for (a, b), (c, f) in itertools.combinations_with_replacement(L1, 2)}.values())
        B1 = {tuple(np.round(72 * p.b[i]).astype(int)) + tuple(p.br[i]): (p.b[i], p.br[i]) for i in br}
        star, B1 = set(B1), [(-a, -c) for a, c in B1.values()]
        B2 = {tuple(np.round(72 * (a + c)).astype(int)) + tuple(b + f): (a + c, b + f) for (a, b), (c, f) in itertools.combinations_with_replacement(B1, 2)}
        B2 = list(B2.values())

        def mass(i, j, O=O, B1=B1, B2=B2, star=star, OL=OL, L1=L1, L2=L2):
            q, h = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
            out = [(O.least(q, h), 0)]
            if h[6:].sum() == -6:                                          # partner of a separated force: only the conjugate scalar, once
                if tuple(np.round(-72 * q).astype(int)) + tuple(-h) in star:
                    out.append((0, 1))
            elif h[6:].sum() == 6 and out[0][0] == 9:
                out += [(min((O.after(q + a, h + c, b) for a, c in L_), default=9), b) for b, L_ in ((1, B1), (2, B2))]
            out = [(*z, 0) for z in out if z[0] < 9]
            if ELL:
                n = OL.least(q, h)
                out.append((n, 0, 1))
                if n == 9:
                    out += [(min((OL.after(q + a, h + c, b) for a, c in L_), default=9), b, 1) for b, L_ in ((1, L1), (2, L2))]
            return [z for z in out if z[0] < 9]
        T = {nm: [[mass(i, j) for j in J] for i in I_] for nm, (I_, J) in I.items()}
        mt, ml = pairs(g, O), pairs(g, OL)
        m = mt
        E8 = sum(((g.slopes(a) if x_ > y_ else g.slopes(b))[:3] * abs(x_ - y_) for (a, b), (x_, y_, _o, real) in m.items() if any(a[5:]) and not real), np.zeros(3))
        for xx in map(float, x.split(",")):
            lx, le = -np.log(xx), -np.log(ELL) if ELL else 1e6
            push = []
            for (a, b), (_x, _y, tt, real) in mt.items():
                tl = ml[a, b][2]
                cost = np.minimum(np.where(tt < 9, tt * lx, 1e3), np.where(tl < 9, tl * lx + le, 1e3))
                if cost.size:
                    push += [((g.slopes(a) if real else g.slopes(a) + g.slopes(b))[:3], q) for q in sizes(cost) if q > -1]
            best = (99,)
            for q in range(400, 880, 5):
                MR = 10**(q / 50)
                v, ms = MR / MS, {}
                for nm, t in T.items():
                    if not t or not t[0]:
                        ms[nm] = []
                        continue
                    ms[nm] = sorted(MS * np.exp(-sizes(np.array([[min((-n * np.log(xx) - b * np.log(v) + e_ * le for n, b, e_ in m_), default=99.) for m_ in r_] for r_ in t]))))
                a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
                for nm, z in ms.items():
                    for w_ in z:
                        if w_ < MR:
                            a -= 2 * np.array(PUSH[nm]) / (2 * np.pi) * np.log(MR / max(w_, 91.19))
                lg = np.log(MS / MR)
                r3 = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * lg
                for z, n in push:
                    r3 = r3 - z / (2 * np.pi) * (min(lg, n))
                r3 = strong(r3 - SC, E8, MR, MS)
                if min(w_ for z in ms.values() for w_ in z) > 1e3:
                    best = min(best, ((r3.max() - r3.min()) / 2, MR, r3.round(1).tolist(), {nm: [f"{w_:.0e}" for w_ in z] for nm, z in ms.items()}), key=lambda z: z[0])
            if len(best) == 1:
                print("  ", l, "on", len(on), "breakers", len(br), "x", xx, "a pair under 1 TeV everywhere", flush=True)
                break
            v, tops = best[1] / MS, []
            for seed in range(3):
                R, U = np.random.default_rng(seed), {}
                for nm in ("Q", "u"):
                    t = T[nm]
                    W = mp.matrix([[max((xx**n * v**b * np.exp(-e_ * le) for n, b, e_ in m_), default=0.) * R.uniform(.5, 1.5) * R.choice([-1, 1]) for m_ in r_] for r_ in t])
                    n, c = len(t), len(t[0])
                    U[nm] = np.eye(n) if c == 0 else (lambda Q_: np.array([[float(Q_[a, b]) for a in range(n)] for b in range(c, n)]))(mp.qr(W, mode="full")[0])
                y = {}
                for i, j, h in terms:
                    y.setdefault(h, np.zeros((len(I["Q"][0]), len(I["u"][0]))))[list(I["Q"][0]).index(i), list(I["u"][0]).index(j)] = 1
                tops.append(max((np.linalg.svd(U["Q"] @ z @ U["u"].T)[1][:2].round(2).tolist() for z in y.values()), default=[0]))
            print("  ", l, "on", len(on), "breakers", len(br), "x", xx, f"MISS {best[0]:.2f} MR {best[1]:.1e} 1/alpha {best[2]} top {tops} masses {best[3]}", flush=True)
            pickle.dump((on, br, l), open(f"local/loop20/point_{tag}_{len(on)}_{best[0]:.2f}.pkl", "wb")) if best[0] < 1 and min(z[0] for z in tops) > .2 else None


def signs(k="10", point="local/nolock/point_10_0_0_3_0_48_0.12.pkl", mfile="local/loop20/masses_10_0_8_0.pkl"):
    """one-loop masses at the empty point by class: colour, breakers, neutral ones on and off, doublets; and the tree-level partner of every coloured scalar"""
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[0]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[0]])
    g = Gate(p, 4).order()
    on, br, _l = pickle.load(open(point, "rb"))
    ms = pickle.load(open(mfile, "rb"))
    m2 = np.zeros(len(p.b))
    for z in ms:
        m2[z["members"] + z["conj"]] = z["m2"]
    al, _ = p.neutral()
    neu = al[np.abs(p.b[al] @ g.all.T).max(1) < 1e-6]
    chs = al[np.abs(p.b[al] @ g.all.T).max(1) > 1e-6]
    off = np.setdiff1d(neu, on)
    pr = lambda nm, i: print(f"{nm:34s}", len(i), "| negative", int((m2[i] < -1e-4).sum()), "| least, mean, largest", np.round([m2[i].min(), m2[i].mean(), m2[i].max()], 4), flush=True)
    pr("all", np.arange(len(m2)))
    pr("neutral, on", np.array(on))
    pr("neutral, off", off)
    pr("breakers (all)", chs)
    pr("breakers on", np.array(br))
    lab = np.round(p.b @ g.all.T).astype(int)
    hi = (p.b @ g.all.T > -1e-6).all(1)
    names = collections.defaultdict(list)
    for i in np.flatnonzero(hi):
        names[g.name(tuple(lab[i]))].append(i)
    for nm, i in sorted(names.items()):
        pr(nm, np.array(i))
        print("        ", sorted(C(np.round(m2[i], 4).tolist()).items()))
    # is there a cut in m2 that gives the 48?
    order = np.sort(m2[neu])
    print("neutral scalars by m^2: the", len(on), "chosen; negative ones", int((m2[neu] < -1e-4).sum()), "; chosen and negative", int((m2[on] < -1e-4).sum()), "| D = 0 with the negative ones only:", len(g.zero(neu[m2[neu] < -1e-4])), "scalars", order[:3])
    return p, g, m2, neu, chs, on, br


def color(k="10", point="local/nolock/point_10_0_0_3_0_48_0.12.pkl", mfile="local/loop20/masses_10_0_8_0.pkl"):
    """scalars of every charged kind as fields of one hand: tree-level pairs with the values on, and with every neutral scalar on; what is left keeps the one-loop sign.  Then the D = 0 direction that one loop likes best"""
    from scipy.optimize import linprog
    p, g, m2, neu, chs, on, br = signs(k, point, mfile)
    hel = p.br[:, 6:].sum(1)
    hi = (p.b @ g.all.T > -1e-6).all(1)
    lab = np.round(p.b @ g.all.T).astype(int)
    rest = np.round(72 * (p.b - p.b @ g.span)).astype(int)
    by = collections.defaultdict(list)
    for i in np.flatnonzero(hi & (hel == 6)):
        by[tuple(lab[i])].append(i)
    good0 = g.zero(neu)
    for nm, S_, _b in (("the 48", list(on), list(br)), ("all neutral ones that D = 0 allows", list(good0), [])):
        O, done = Hol(p.b[S_], p.br[S_], 4), set()
        print("== values on:", nm, len(S_))
        for l in by:
            cb = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
            if l in done or not any(l):
                continue
            done |= {l, cb}
            A_, J = by[l], by.get(cb, [])
            T = np.full((len(A_), len(J)), 9)
            for x, i in enumerate(A_):
                for y, j in enumerate(J):
                    # member of j opposite to i
                    c = [z for z in np.flatnonzero((np.abs(rest - rest[j]).max(1) == 0) & (p.br == p.br[j]).all(1)) if np.abs(p.b[z] @ g.span + p.b[i] @ g.span).max() < 1e-6]
                    if c:
                        T[x, y] = O.least(-(p.b[i] + p.b[c[0]]), -(p.br[i] + p.br[c[0]] - 6 * np.r_[np.zeros(6, int), 1, 1, 1]))
            print("  ", g.name(l), len(A_), "m^2", np.round(m2[A_], 4).tolist(), "|", g.name(cb), len(J), "m^2", np.round(m2[J], 4).tolist(), "| least orders", T.tolist(), flush=True)
    q = p.b
    for nm, idx in (("all neutral", neu), ("the 48", np.array(on)), ("neutral and breakers", np.r_[neu, chs])):
        r = linprog(m2[idx], A_eq=np.vstack([q[idx].T, np.ones(len(idx))]), b_eq=np.r_[np.zeros(33), 1], bounds=[(0, None)] * len(idx), method="highs")
        if r.x is None:
            print(nm, "no D = 0 direction")
            continue
        z = np.flatnonzero(r.x > 1e-9)
        print("best D = 0 direction,", nm, ": mean m^2", round(r.fun, 5), "| scalars", idx[z].tolist(), "weights", r.x[z].round(3).tolist(), "m^2", m2[idx[z]].round(4).tolist(), "in the 48:", int(np.isin(idx[z], on).sum()))


def shift(k="10", mfile="local/loop20/masses_10_0_8_0.pkl", point="local/nolock/point_10_0_0_3_0_48_0.12.pkl"):
    """m^2 + q.D for free D terms of the U(1) and of the hidden forces' Cartan: the best least mass of the coloured scalars, and the combination of charges that forbids more (dual)"""
    import contextlib
    import io
    from scipy.optimize import linprog
    with contextlib.redirect_stdout(io.StringIO()):
        p, g, m2, neu, chs, on, br = signs(k, point, mfile)
    hel = p.br[:, 6:].sum(1)
    hi = (p.b @ g.all.T > -1e-6).all(1)
    lab = np.round(p.b @ g.all.T).astype(int)
    kind = {i: g.name(tuple(lab[i])) for i in np.flatnonzero(hi & (hel == 6))}
    U = p.b - p.b @ g.span                                                  # charges outside SU(4) x SU(2) x SU(2) x SU(8)
    for nm, sel in (("(4,2,1) and conjugates", ("(4,2,1;1)", "(4b,2,1;1)")), ("those and (6,1,1)", ("(4,2,1;1)", "(4b,2,1;1)", "(6,1,1;1)")), ("only (4,2,1), without its conjugate", ("(4,2,1;1)",))):
        idx = np.array([i for i, n in kind.items() if n in sel])
        r = linprog(np.r_[np.zeros(33), -1], A_ub=np.c_[-U[idx], np.ones(len(idx))], b_ub=m2[idx], bounds=[(None, None)] * 33 + [(None, 1)], method="highs")
        w = -r.ineqlin.marginals
        z = np.flatnonzero(w > 1e-7)
        print(nm, len(idx), "| best least m^2 with free D terms", round(-r.fun, 5), "| obstruction", [(kind[idx[y]], round(w[y], 3), round(m2[idx[y]], 4)) for y in z], flush=True)
    # same with the values on asked not to be pushed off: the D = 0 combination with all of them on does not feel D
    idx = np.array([i for i, n in kind.items() if n in ("(4,2,1;1)", "(4b,2,1;1)", "(6,1,1;1)")])
    r = linprog(np.r_[np.zeros(33), -1], A_ub=np.vstack([np.c_[-U[idx], np.ones(len(idx))], np.c_[U[on], np.zeros(len(on))]]), b_ub=np.r_[m2[idx], -m2[on]], bounds=[(None, None)] * 33 + [(None, 1)], method="highs")
    print("the same, asking that every value on is pushed up by one loop:", "impossible" if r.x is None else round(-r.fun, 5))
    P = p.b[on]
    r = linprog(np.r_[m2[on], 0], A_eq=np.vstack([np.c_[P.T, np.zeros(33)], np.r_[np.ones(len(on)), 0]]), b_eq=np.r_[np.zeros(33), 1], bounds=[(0, None)] * (len(on) + 1), method="highs")
    r2 = linprog(np.r_[np.zeros(len(on)), -1], A_ub=np.c_[-np.eye(len(on)), np.ones(len(on))], b_ub=np.zeros(len(on)), A_eq=np.vstack([np.c_[P.T, np.zeros(33)], np.r_[np.ones(len(on)), 0]]), b_eq=np.r_[np.zeros(33), 1], method="highs")
    print("mean m^2 of the 48 with the most even D = 0 values:", round(float(m2[on] @ r2.x[:-1]), 5), "| of the best direction", round(r.fun, 5))
    # each choice of three (4,2,1) left: do different fields share their left vector?
    for nm in ("(4,2,1;1)", "(4b,2,1;1)", "(6,1,1;1)"):
        i = [j for j, n in kind.items() if n == nm]
        print(nm, "different charges", len({tuple(np.round(U[j], 4)) for j in i}), "of", len(i), [(j, round(m2[j], 4)) for j in i])


def old(k="10", path="local/nolock/point_10_0_0_3_0_48_0.12.pkl", x="0.3,0.6"):
    """the point of build-nolock with the inherited masses"""
    on, br, l = pickle.load(open(path, "rb"))
    pickle.dump(([], [(on, br, l)]), open(f"local/loop20/every_{k}_0_0_1_0.pkl", "wb"))
    pickle.dump({l: (0, 0)}, open(f"local/loop20/bound_{k}_0_0_1_0.pkl", "wb"))
    for lo, m in ((0, "none"), (1, "none"), (1, f"local/loop20/masses_{k}_0_8_0.pkl")):
        print("== one-loop mass terms", bool(lo), "| scalars", m)
        close(k, 0, 0, 1, 0, 1, x, loop=lo, mfile=m)


def clean(k, path, out, low=.02):
    """D = 0 outside the diagonal: pairs of values on that differ by a root of the forces (same right labels), and the largest part of the point with none of them, D = 0 on the diagonal and all its breakers (mixed integer programme, as in build-end8)"""
    import itertools
    from scipy.optimize import Bounds, LinearConstraint, milp
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[0]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[0]])
    on, br, l = pickle.load(open(path, "rb"))
    ex, n, m = np.r_[on, br], len(on), len(br)
    w, K = np.round(72 * p.b).astype(int), n + m
    roots = {tuple(np.round(72 * x).astype(int)) for x in s.roots}
    bad = [(a, b) for a, b in itertools.combinations(range(K), 2) if (p.br[ex[a]] == p.br[ex[b]]).all() and tuple(w[ex[a]] - w[ex[b]]) in roots]
    print(path, "| values", n, "breakers", m, "| pairs that differ by a root", len(bad))
    unit = np.r_[np.ones(n), np.full(m, 1e-2)]
    A = np.zeros((len(bad), 2 * K))
    for i, (a, b) in enumerate(bad):
        A[i, K + a] = A[i, K + b] = 1
    con = [LinearConstraint(np.c_[(p.b[ex] * unit[:, None]).T, np.zeros((33, K))], -1e-10, 1e-10), LinearConstraint(np.c_[np.eye(K), -np.eye(K)], -np.inf, 0), LinearConstraint(np.c_[np.eye(K), -float(low) * np.eye(K)], 0, np.inf)]
    con += [LinearConstraint(A, -np.inf, 1)] if bad else []
    r = milp(-np.r_[np.zeros(K), np.ones(K)], constraints=con, integrality=np.r_[np.zeros(K), np.ones(K)], bounds=Bounds(np.r_[np.zeros(2 * K - m), np.ones(m)], np.r_[np.full(K, 1.), np.ones(K)]), options=dict(time_limit=60))
    if r.x is None:
        print("no part of it with D = 0:", r.message)
        return
    y = r.x[K:] > .5
    on2 = [int(i) for i in np.array(on)[y[:n]]]
    print("largest part without pairs:", len(on2), "values and", int(y[n:].sum()), "breakers | largest D", np.abs((p.b[ex] * unit[:, None]).T @ r.x[:K]).max(), "| rank", np.linalg.matrix_rank(p.b[on], tol=1e-6), "->", np.linalg.matrix_rank(p.b[on2], tol=1e-6), on2)
    pickle.dump((on2, list(br), l), open(out, "wb"))


def one(k, path, x="0.3,0.6"):
    """forces of one point, all scalars with their one-loop masses"""
    z = pickle.load(open(path, "rb"))
    pickle.dump(([], [z]), open(f"local/loop20/every_{k}_0_0_1_0.pkl", "wb"))
    pickle.dump({z[2]: (0, 0)}, open(f"local/loop20/bound_{k}_0_0_1_0.pkl", "wb"))
    close(k, 0, 0, 1, 0, 1, x, loop=1, mfile=f"local/loop20/masses_{k}_0_8_0.pkl")


if __name__ == "__main__":
    dict(clean=clean, one=one, every=every, close=close, old=old, signs=signs, shift=shift, color=color)[sys.argv[1]](*sys.argv[2:])
