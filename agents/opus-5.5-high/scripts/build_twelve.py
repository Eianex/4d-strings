# ruff: noqa: E501, E731, E741, N803, N806
"""build-threeplanes: strings of ONE generator t of order twelve, right turn (1,7,4)/12 (Coxeter element of E6) with a whole turn more, left shift V of E8 + E8 + E6 (report build-threeplanes.md)

test                     : the general engine against the order-six one; gravitino of t^2; states at the light level
squares SECONDS FIRST    : shifts U = 2V of order six (superpartners) with an SU(5) of six net tens: the list for V
twelve SECONDS FIRST STEP: every V with 2V = U: conditions one after another
"""
import collections
import itertools
import pickle
import sys
import time

import build_oneturn as T
import build_ten as T10
import numpy as np
from build_nolock import KIND, whole

C = collections.Counter
_mem = {}


def rights(n, angles, sign):
    """(massless, tachyons) by sector of one generator of order n: right shift rho/n of E6 and ANGLES of the planes (sum zero), SIGN = whole turn more; state = (kind, class, phase, labels): p.V + phase - a V^2/2 whole"""
    _, _, e6, c6, r6 = T10.lat()
    S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
    x = np.linalg.solve(S, np.ones(6)) / n
    v = np.r_[float(sign), np.array(angles) / n]
    N = np.array(list(itertools.product(range(-3, 4), repeat=4)), float)
    bos, N = N[N.sum(1) % 2 == 1], N + .5
    fer = N[N.sum(1) % 2 == 0]
    out, tach = {}, {}
    for a in range(n):
        aa = a if a <= n // 2 else a - n
        y = aa * x
        for _ in range(12):
            y = y + e6[c6 == 0][((e6[c6 == 0] + y)**2).sum(1).argmin()]
        K = e6 + y
        k2, M, H = (K**2).sum(1), [], []
        # one representative of the SO(8) shift with the same conjugacy class
        D4 = np.array([z for z in itertools.product(range(-2, 3), repeat=4) if sum(z) % 2 == 0 and sum(q * q for q in z) <= 4], float)
        s = aa * v
        for _ in range(12):
            s = s + D4[((D4 + s)**2).sum(1).argmin()]
        for kind, R in (("b", bos), ("f", fer)):
            r = R + s
            r2 = (r**2).sum(1)
            for i in np.flatnonzero(r2 < 1.001):
                for j in np.flatnonzero(k2 + r2[i] < 1.001):
                    e, h = k2[j] + r2[i], r[i, 0]
                    g = -K[j] @ x - r[i] @ v + aa * (x @ x + v @ v) / 2
                    lab = tuple(np.round(n * np.r_[S @ K[j], r[i, 1:]]).astype(int).tolist())
                    if e < .999:
                        H.append((int(c6[j]), g, round(1 + e, 6)))
                    elif kind == "b" and abs(h) < .01:
                        M.append(("s", int(c6[j]), g, lab))
                    elif kind == "b" and h > 0:
                        M.append(("v", int(c6[j]), g, lab))
                    elif kind == "f" and h < 0:
                        M.append(("f", int(c6[j]), g, lab))
        out[a], tach[a] = M, H
    return out, tach, x @ x + v @ v


class Gen(T.Turn):
    """string of one generator: order n, rights R = rights(...), V by blocks"""
    def __init__(self, vb, n, R):
        super().__init__(vb=vb)
        self.n, (self.M, self.H, self.rr) = n, R

    def level(self):
        return bool(whole(self.n * (self.V2 - self.rr) / 2))

    def sec(self, a):
        return a if a <= self.n // 2 else a - self.n

    def tachyon(self):
        for a in range(self.n):
            aa, memo = self.sec(a), {}
            for cl, g, top in {(c, round(g % 1, 5) % 1, t) for c, g, t in self.H[a]}:
                if top not in memo:
                    memo[top] = self.left(aa, top)
                X = memo[top].get(cl)
                if X is not None and self.ok(aa, X, g).any():
                    return a
        return None

    def gravitini(self):
        m = 0
        for a in range(self.n):
            X = self.left(self.sec(a), 0.).get(0)
            if X is not None:
                m += sum(int(self.ok(self.sec(a), X, g).sum()) for k, c, g, _ in self.M[a] if k == "f" and c == 0)
        return m

    def fermions(self, sectors=None):
        P, S = [], []
        for a in sectors if sectors is not None else range(self.n):
            X = self.left(self.sec(a), 2.)
            for (c, g), m in C((c, round(g % 1, 5) % 1) for k, c, g, _ in self.M[a] if k == "f").items():
                if c in X:
                    x = X[c][self.ok(self.sec(a), X[c], g)]
                    P += [x] * m
                    S += [a] * (len(x) * m)
        return (-np.vstack(P) if P else np.zeros((0, 33))), np.array(S)

    def spectrum(self):
        out = {"f": [], "s": [], "v": []}
        for a in range(self.n):
            X = self.left(self.sec(a), 2.)
            for kind, c, g, lab in self.M[a]:
                if c in X:
                    out[kind] += [(x, lab, (a, 0, a % 2)) for x in X[c][self.ok(self.sec(a), X[c], g)]]
        self.out = {k: (np.array([x[0] for x in v]).reshape(-1, 33), np.array([x[1] for x in v]).reshape(-1, 9), np.array([x[2] for x in v]).reshape(-1, 3)) for k, v in out.items()}
        self.extra = len(self.out["v"][0]) - len(self.roots)
        return self


def engine(name):
    if name not in _mem:
        _mem[name] = {"six": lambda: rights(6, (1, 1, -2), 0), "six1": lambda: rights(6, (1, 1, -2), 1), "twelve": lambda: rights(12, (1, 7, -8), 1), "twelve0": lambda: rights(12, (1, 7, -8), 0)}[name]()
    return _mem[name]


def test():
    V, _ = T.labels()
    for i in (5, 700, 1500, 2600, 3000):
        vb = [T.E.comp(t)[4][j][1] for t, j in zip(T.TYPES, V[i], strict=True)]
        a, b = T.Turn(vb=vb), Gen(vb, 6, engine("six1"))
        fa, fb = a.fermions(), b.fermions()
        k = lambda P: C(tuple(x) for x in np.round(36 * P).astype(int).tolist())
        s = Gen(vb, 6, engine("six")).spectrum()
        print("level", b.level(), "tachyon", a.tachyon(), b.tachyon(), "gravitini", a.gravitini(), b.gravitini(), "same fermions", k(fa[0]) == k(fb[0]), len(fa[0]), "| with superpartners: gravitini", s.gravitini(), "fermions", len(s.out["f"][0]), "scalars", len(s.out["s"][0]), "vectors", len(s.out["v"][0]))
    for nm in ("twelve", "twelve0"):
        M, H, rr = engine(nm)
        print(nm, "x^2 + v^2 =", rr, {a: dict(C(z[0] for z in m)) for a, m in M.items()}, "tachyon levels", {a: sorted({z[2] for z in h}) for a, h in H.items()})
        print("   box 0 fermions: phase in twelfths", sorted((round(12 * (g % 1), 3) % 12, lab[6:]) for k, _, g, lab in M[0] if k == "f"))


def squares(seconds="55", first="0"):
    V, _ = T.labels()
    t0, hit, c = time.time(), [], C()
    for q in range(int(first), len(V)):
        if time.time() - t0 > float(seconds):
            print("CLOCK at", q)
            break
        s = Gen([T.E.comp(t)[4][j][1] for t, j in zip(T.TYPES, V[q], strict=True)], 6, engine("six"))
        A = [(w, T.chain(T.full(x, s.roots))) for _, x, w in s.G if len(x) >= 4 and w]
        A = [(w, np.array(x)) for w, x in A if x]
        c["close"] += 1
        if not A:
            continue
        P = s.fermions()[0]
        for w, (a, b, x, d) in A:
            m = T.nets(P, np.array([a, b, x, d]))
            c["equal in the five", len(set(m)) == 1] += 1
            c["N", abs(m[0])] += 1
            if abs(m[0]) == 6:
                hit.append((V[q], w, m))
    print(round(time.time() - t0), "s", sorted(c.items(), key=str))
    print("six tens:", len(hit), C(w for _, w, _ in hit))
    pickle.dump(hit, open(f"local/twelve_squares_{first}.pkl", "wb"))


def roots(ty):
    return T.E.comp(ty)[0]


def halves(ty, u):
    """v = u/2 + H, 2H in the roots of the block: one per count of root phases"""
    r, s = T.E.comp(ty)[:2]
    X = np.array(list(itertools.product((0, 1), repeat=len(s)))) @ s / 2 + u / 2
    key = np.sort(np.round(12 * (X @ r.T)).astype(int) % 12, 1)
    _, i = np.unique(key, axis=0, return_index=True)
    return X[np.sort(i)]


def half(r, v):
    """kept roots, roots with phase 1/2"""
    p = (r @ v) % 1
    return r[np.minimum(p, 1 - p) < 1e-4], r[np.abs(p - .5) < 1e-4]


def spots(ty, v):
    """(a, b, x, c) in one block: colour and weak force in two whole factors, x with V.x = 1/2, one of each kind"""
    k, h = half(roots(ty), v)
    if not len(h):
        return []
    G, out, seen = T.algebra(k), [], set()
    for (n1, r1), (n2, r2) in itertools.permutations([(g[0], g[1]) for g in G], 2):
        pr = next(((p, q) for p in r1[:1] for q in r1 if abs(p @ q + 1) < 1e-6), None)
        if pr is None:
            continue
        a, b = pr
        for c in r2:
            for x in h[(np.abs(h @ a) < 1e-6) & (np.abs(h @ b + 1) < 1e-6) & (np.abs(h @ c + 1) < 1e-6)]:
                key = n1, n2, tuple(np.round(c, 3)), tuple(np.sort(np.round(12 * (k @ x)).astype(int)).tolist()), tuple(np.round(np.sort(np.abs(k @ x)), 3).tolist())
                if key not in seen:
                    seen.add(key)
                    out.append((n1, n2, np.array([a, b, x, c])))
    return out


def locks(ty, v):
    """hidden factors of a block whose span holds a root of phase 1/2, least sets"""
    k, h = half(roots(ty), v)
    if not len(h) or not len(k):
        return []
    F = [(g[0], g[1]) for g in T.algebra(k)]
    for m in range(1, len(F) + 1):
        out = set()
        for s in itertools.combinations(F, m):
            r = np.vstack([z[1] for z in s])
            if (np.abs(h - h @ np.linalg.pinv(r) @ r).max(1) < 1e-6).any():
                out.add("+".join(sorted(z[0] for z in s)))
        if out:
            return sorted(out)
    return []


def twelve(seconds="55", first="0", step="1"):
    hit = pickle.load(open("local/twelve_squares_0.pkl", "rb"))
    R, t0, n, good, by, memo = engine("twelve"), time.time(), C(), [], C(), {}
    lab = [T.E.comp(t)[4] for t in T.TYPES]
    for q in range(int(first), len(hit), int(step)):
        W, w, _ = hit[q]
        bl = []
        for i, (ty, j) in enumerate(zip(T.TYPES, W, strict=True)):
            if (ty, j) not in memo:
                memo[ty, j] = [(v, v @ v, spots(ty, v), locks(ty, v)) for v in halves(ty, lab[i][j][1])]
            bl.append(memo[ty, j])
        n["U"] += 1
        for z in itertools.product(*bl):
            n["V"] += 1
            if not whole(6 * sum(x[1] for x in z)):
                continue
            n["close"] += 1
            if not z[w - 1][2]:
                continue
            n["place, V.x = 1/2"] += 1
            lk = [(i + 1, x[3]) for i, x in enumerate(z) if i != w - 1 and x[3]]
            if time.time() - t0 > float(seconds):
                print("CLOCK at U", q)
                break
            s = Gen([x[0] for x in z], 12, R)
            f = s.fermions(range(0, 12, 2))[0]
            pad = (T.OFF[w - 1], T.OFF[-1] - T.OFF[w])
            three = []
            for n1, n2, S in z[w - 1][2]:
                S = np.pad(S, ((0, 0), pad))
                m = T.nets(f, S)
                n["Q + u = six", abs(m[0] + m[1]) == 6] += 1
                if len(set(m)) == 1 and abs(m[0]) == 3:
                    three.append((n1, n2, S))
            if not three:
                continue
            n["three families"] += 1
            if lk:
                n["three families, lock"] += 1
            t = s.tachyon()
            if t is not None:
                n["tachyon in", t] += 1
                continue
            g = s.gravitini()
            n["clean", "gravitini", g, "lock", bool(lk)] += 1
            if g:
                continue
            gr = "+".join(sorted(f"{a}@{c}" for a, _, c in s.G))
            by[three[0][:2], str(lk), gr] += 1
            good.append((s.vb, w, three, lk, gr, q))
        else:
            continue
        break
    print(round(time.time() - t0), "s")
    for a, b in sorted(n.items(), key=str):
        print("   ", b, a)
    for a, b in by.most_common(40):
        print("   ", b, a)
    pickle.dump(good, open(f"local/twelve_{first}_{step}.pkl", "wb"))


def born(o, j):
    """(box, plane) of a fermion; plane 0 = not in box 0; plane "lost" = partner of a lost force"""
    a, r = int(o.s.out["f"][2][j, 0]), o.p.fr[j][6:]
    if a == 0 and len(set(np.sign(r).tolist())) == 1:
        return 0, "lost"
    return a, int(np.argmax(r * np.sign(r.prod()))) + 1 if a == 0 else 0


def products(o):
    """first-order Q u H_u and Q d H_d, L e H_d by scalar: {scalar: [(born Q, born u)]}, rank"""
    p = o.p
    at = collections.defaultdict(list)
    for a, b, h in p.tops()[2]:
        at[h].append((a, b))
    down = (p.lf == 2 * np.array([0, 1, -1, 1])).all(1)
    return at, down


def look(z):
    """everything asked about one string"""
    from build_onebest import Our
    vb, w, three, lk, gr, q = z
    s = Gen(vb, 12, engine("twelve")).spectrum()
    lk = [(i, x) for i, v in lk for x in v]
    lk = sorted(lk, key=lambda y: ("+" in y[1], y[1].count("+")))[:1]
    out = []
    for _n1, _n2, S in three:
        o = Our((vb, (w - 1,), lk, 0, S), s)
        d = o.summary()
        a, b, x, c = np.array(S)
        col = (2 * a + b) / 3, (a + 2 * b) / 3
        y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
        v = o.vis
        free = np.abs(v @ np.array([a, b, c]).T).max(1) < 1e-6
        d["right"] = int((free & (np.abs(6 * v @ y) > .5)).sum())            # kept roots without colour or weak force and with charge: right-handed force
        d["lepto"] = int(((np.abs(v @ np.array([a, b]).T).max(1) > 1e-6) & (np.abs(6 * v @ y) > .5)).sum())
        d["boxes"] = {a: n for a, n in boxes12(o).items() if any(n)}
        for k in "Que":
            d["born " + k] = sorted((born(o, j) for j in o.p.F[k]), key=str)
            d["born ~" + k] = sorted((born(o, j) for j in o.p.F["~" + k]), key=str)
        at, _ = products(o)
        d["products"] = sorted([sorted(((born(o, a), born(o, b)) for a, b in v), key=str) + [("H", int(s.out["s"][2][h, 0]))] for h, v in at.items()], key=str)
        d["extra vectors"] = s.extra
        out.append((d, o))
    return out


def boxes12(o):
    a = o.s.out["f"][2][:, 0]
    return {q: [int((a[o.p.F[k]] == q).sum() - (a[o.p.F["~" + k]] == q).sum()) for k in KIND] for q in range(0, 12, 2)}


def load():
    L = []
    for i in range(8):
        L += pickle.load(open(f"local/twelve_{i}_8.pkl", "rb"))
    return L


def exam(seconds="55"):
    L, t0 = load(), time.time()
    try:
        D = pickle.load(open("local/twelve_exam.pkl", "rb"))
    except FileNotFoundError:
        D = {}
    for i, z in enumerate(L):
        if i not in D and time.time() - t0 < float(seconds):
            D[i] = [d for d, _ in look(z)]
    pickle.dump(D, open("local/twelve_exam.pkl", "wb"))
    print("strings", len(L), "done", len(D), round(time.time() - t0), "s")
    c, by = C(), collections.defaultdict(list)
    for i, v in sorted(D.items()):
        for j, d in enumerate(v):
            pl = str({k: sorted([p if b == 0 else f"box {b}" for b, p in d["born " + k] if p != "lost"], key=str) for k in "Que"}) if d["right"] == 0 and d["lock"] else "-"
            c[("lock", bool(d["lock"])), ("right-handed force", d["right"] > 0), ("SU(4)", d["lepto"] > 0), ("families", pl), ("ranks of the up products", str(sorted(set(d["tops"][1]))))] += 1
            by[str(d)].append((i, j))
    print("places", sum(c.values()), "different", len(by))
    for a, b in sorted(c.items(), key=str):
        print("   ", b, a)
    for a, b in by.items():
        print(b[:3], len(b), a)


def one(*num):
    """NUMBER:PLACE ... : where the weak force sits, forces, products with their Higgs and couplings of d and e, scalars by box, D = 0"""
    from build_onebest import forces
    L = load()
    for nm in num:
        i, j = map(int, nm.split(":"))
        d, o = look(L[i])[j]
        s, p = o.s, o.p
        S = np.array(p.S)
        fac = [(n, w, bool((np.abs(S[3] @ r.T) > 1e-6).any()), bool((np.abs(S[:2] @ r.T) > 1e-6).any())) for n, r, w in s.G]
        print(nm, d["group"], "| factors (name, block, holds the weak force, holds colour)", [z for z in fac if z[2] or z[3]], "| 36 V", np.round(36 * s.v, 2).tolist())
        print("    lock", d["lock"], "gravitini", s.gravitini(), "tachyon", s.tachyon(), "anomaly", T.B.anomaly(T.Box(p.f)))
        forces(o)
        sec = s.out["f"][2][:, 0]
        for k in KIND:
            for g in ("", "~"):
                v = p.F[g + k]
                if len(v):
                    print("    ", g + k, [(born(o, q), dims(o, p.f[q])) for q in v])
        for a, b, h in p.tops()[2]:
            print("     product", "Q", born(o, a), dims(o, p.f[a]), "u", born(o, b), dims(o, p.f[b]), "H", int(h), "box", int(s.out["s"][2][h, 0]), dims(o, p.b[h]))
        half = sec % 2 == 1
        print("     half charges: hidden factors felt", C(dims(o, q) for q in p.f[half]))
        odd = s.out["s"][2][:, 0] % 2 == 1
        print("     odd scalars", C((int(a), dims(o, q)) for a, q in zip(s.out["s"][2][odd, 0], p.b[odd], strict=True)))


def weakest(n, loose=.05):
    """largest common 1 / alpha at 3e17 GeV with the three forces joined (difference below LOOSE), pairs n with free masses above 1 TeV, one loop, k_Y = 5/3; None if they do not join"""
    from scipy.optimize import linprog
    A3 = {1: 0, 3: .5, 6: 2.5, 8: 3}
    sp = [(k, v) for k, v in sorted(n.items()) if v and k != (1, 1, 0)]
    b = np.array([[4 / 3 * (y / 6)**2 * c * w * .6, 4 / 3 * c * {1: 0, 2: .5, 3: 2}[w], 4 / 3 * A3[c] * w] for (c, w, y), _ in sp]).T
    top = 5.27e17 * .6
    up = np.array([.6 * 127.95 * (1 - .2312), 127.95 * .2312, 1 / .118]) - np.array([41 / 10, -19 / 6, -7]) * np.log(top / 91.19) / 2 / np.pi
    lg, k = np.log(top / 1e3) / 2 / np.pi, len(sp)
    A = np.vstack([np.c_[-b, -np.ones(3)], np.c_[b, np.ones(3)]])
    r = linprog(np.r_[np.zeros(k), -1.], A_ub=A, b_ub=np.r_[loose - up, up + loose], bounds=[(0, v * lg) for _, v in sp] + [(0, None)], method="highs")
    return None if r.x is None else (round(float(r.x[k]), 1), {q: round(float(x / lg), 2) for (q, _), x in zip(sp, r.x, strict=False) if x > 1e-6})


def downs(o):
    """first-order products of b and tau: [(born Q, born d, box of H_d)], [(born L, born e, box)]"""
    from build_nolock import FIVE
    p = o.p
    at = lambda l, w: np.flatnonzero((l == 2 * np.array(w)).all(1))
    Q, H3, H4 = at(p.lf, FIVE[0] + FIVE[4]), at(p.lb, -FIVE[3]), at(p.lb, -FIVE[4])
    box = lambda h: int(o.s.out["s"][2][h, 0])
    return (sorted({(born(o, a), born(o, b), box(h)) for a, b, h in p.terms(Q, p.F["d"], H4)}, key=str) if len(H4) else [], len(p.terms(Q, p.F["d"], H4)),
            sorted({(born(o, a), born(o, b), box(h)) for a, b, h in p.terms(p.F["L"], p.F["e"], H3)}, key=str) if len(H3) else [], len(p.terms(p.F["L"], p.F["e"], H3)))


def best(out=""):
    """locked strings without right-handed force: forces, bottom, tau; all clean strings to the file OUT"""
    import contextlib
    import io

    from build_nofall import miss
    from build_onebest import forces
    rows, seen, tot = [], {}, C()
    for i, z in enumerate(load()):
        for j, (d, o) in enumerate(look(z)):
            with contextlib.redirect_stdout(io.StringIO()):
                forces(o)
            free = o.pairs[False]
            weak = next(n for n, r, w in o.s.G if (np.abs(np.array(o.p.S)[3] @ r.T) > 1e-6).any())
            col = next(n for n, r, w in o.s.G if (np.abs(np.array(o.p.S)[:2] @ r.T) > 1e-6).any())
            v = dict(colour_in=col, weak_in=weak, right=d["right"], pairs=d["pairs"], miss=miss(free)[0], weakest=weakest(free), odd=(d["odd_scalars"], d["odd_coloured"], d["odd_weak"]), half=(d["half"], d["half_coloured"], d["half_weak"]), left_by_D=d["breaker"][1:], ups=[len(d["products"]), sorted(set(d["tops"][1]))], downs=downs(o))
            yes = lambda q: "yes" if q else "no"
            pl = {k: sorted((C(p for b, p in d["born " + k] if b == 0 and p != "lost") - C(p for b, p in d["born ~" + k] if b == 0 and p != "lost")).elements()) for k in "Que"}
            x = np.array(o.p.S)[2]
            bad = sum(int(((np.round(2 * o.s.out[q][0] @ x).astype(int) - o.s.out[q][2][:, 0]) % 2).any()) for q in "fsv")
            tot["states"] += sum(len(o.s.out[q][0]) for q in "fsv") * (j == 0)
            tot["strings with a state against the law"] += bad > 0
            col5 = f"lock {yes(d['lock'])} | lock in one force {yes(d['lock'] and '+' not in d['lock'][0][1])} | no right-handed force {yes(not d['right'])} | only SU(3)xSU(2) of our side as it stands {yes(len(o.vis) == 8)} | D = 0 leaves only SU(3)xSU(2) {yes(d['breaker'][1] == 8)} | planes of net Q {pl['Q']} u {pl['u']} e {pl['e']} all three {yes(all(v == [1, 2, 3] for v in pl.values()))} | one heavy up quark per Higgs {yes(set(d['tops'][1]) == {1})} | twins (two equal) {yes(2 in d['tops'][1])} | charge + colour/3 = box/2 {yes(not bad)}"
            tot[col5.split(" | planes")[0], "u, e planes 1 2 3:", pl["u"] == pl["e"] == [1, 2, 3], "one per Higgs", set(d["tops"][1]) == {1}] += 1
            rows.append(f"{i}:{j} | {col5} | k 6 | net {d['net']} pairs {d['pairs']} | lock {d['lock']} | group {d['group']} | {v} | boxes {d['boxes']} | up products {d['products']} | place36 {np.round(36 * np.array(o.p.S)).astype(int).tolist()} | V72 {np.round(72 * o.s.v).astype(int).tolist()}")
            assert np.abs(np.round(72 * o.s.v) / 72 - o.s.v).max() < 1e-5
            if d["lock"] and not d["right"]:
                seen.setdefault((d["group"], str(d["lock"]), str(v)), []).append(f"{i}:{j}")
    for (g, lk, v), n in sorted(seen.items(), key=lambda x: x[0][2]):
        print(n[:3], len(n), g, lk, v)
    print("lack of string 12 (8 d, 7 L): with Q pairs added", {q: (miss({(3, 1, 2): 8, (1, 2, 3): 7, (3, 2, 1): q, (3, 2, 5): 1}), weakest({(3, 1, 2): 8, (1, 2, 3): 7, (3, 2, 1): q, (3, 2, 5): 1})) for q in (0, .5, 1, 2)})
    for a, b in sorted(tot.items(), key=str):
        print("   ", b, a)
    if out:
        with open(out, "w") as f:
            f.write("# clean three-family strings of ONE generator of order twelve: right turn (1,7,4)/12 with a whole turn more, left shift V = V72/72 (33 coordinates, blocks E8 (12) E8 (12) E6 (9) of build_noexo.E, lattice E8+E8+E6), 6 V.x = 3, no tachyon, no gravitino\n# read: build_twelve.Gen([V[0:12], V[12:24], V[24:33]], 12, engine('twelve')).spectrum(); place36/36 = a, b (colour), x (lost), c (weak); NUMBER:PLACE\n" + "\n".join(rows) + "\n")


def draw(seconds="55", seed="1", most="40"):
    """second lattice N(E6^4) minus A2: random order-six squares U with six tens, then up to MOST random V with 2V = U and a place, each; conditions one after another"""
    T.other("E6E6E6A2A2")
    rng, n, t0, R6, R, good = np.random.default_rng(int(seed)), C(), time.time(), engine("six"), engine("twelve"), []
    lab = [T.E.comp(t)[4] for t in T.TYPES]
    words = set(T.L.words)
    while time.time() - t0 < float(seconds):
        j = [int(rng.integers(len(x))) for x in lab]
        u = [x[i][1] for x, i in zip(lab, j, strict=True)]
        if tuple(x[i][2] for x, i in zip(lab, j, strict=True)) not in words or not whole(3 * sum(x @ x for x in u)):
            continue
        n["U that close"] += 1
        s = Gen(u, 6, R6)
        A = [(w, T.chain(T.full(x, s.roots))) for _, x, w in s.G if len(x) >= 4 and w]
        A = [(w, np.array(x)) for w, x in A if x]
        if not A:
            continue
        P = s.fermions()[0]
        for w in {w for w, x in A if abs(T.nets(P, x)[0]) == 6}:
            n["U with six tens"] += 1
            seen = 0
            for _ in range(40 * int(most)):
                if seen >= int(most) or time.time() - t0 > float(seconds):
                    break
                v = [x / 2 + rng.integers(0, 2, len(T.E.comp(ty)[1])) @ T.E.comp(ty)[1] / 2 for ty, x in zip(T.TYPES, u, strict=True)]
                if not whole(6 * sum(x @ x for x in v)):
                    continue
                sp = spots(T.TYPES[w - 1], v[w - 1])
                if not sp:
                    continue
                seen += 1
                n["V with a place"] += 1
                z = Gen(v, 12, R)
                f = z.fermions(range(0, 12, 2))[0]
                three = []
                for n1, n2, S in sp:
                    S = np.pad(S, ((0, 0), (T.OFF[w - 1], T.OFF[-1] - T.OFF[w])))
                    m = T.nets(f, S)
                    if len(set(m)) == 1 and abs(m[0]) == 3:
                        three.append((n1, n2, S))
                if not three:
                    continue
                n["three families"] += 1
                a = z.tachyon()
                n["tachyon in", a] += 1
                if a is not None or z.gravitini():
                    continue
                lk = [(i + 1, y) for i, (ty, x) in enumerate(zip(T.TYPES, v, strict=True)) if i != w - 1 and (y := locks(ty, x))]
                n["clean, lock", bool(lk)] += 1
                good.append((z.vb, w, three, lk, "+".join(sorted(f"{a}@{c}" for a, _, c in z.G)), -1))
    for a, b in sorted(n.items(), key=str):
        print("   ", b, a)
    c = C()
    for z in good:
        for d, _ in look(z):
            c[("lock", str(d["lock"])), ("right", d["right"] > 0), ("SU(4)", d["lepto"] > 0), ("left by D", d["breaker"][1]), d["group"], str(d["pairs"]), str([d["born " + k] for k in "Que"]), str(d["tops"][1])] += 1
    for a, b in c.most_common(30):
        print("   ", b, a)
    pickle.dump(good, open(f"local/twelve_draw_{seed}.pkl", "wb"))


def dims(o, q):
    """simple factors felt by a vector, apart from ours"""
    return "+".join(sorted(f"{n}@{w}" for n, r, w in o.s.G if np.abs(r @ q).max() > 1e-6)) or "none"


if __name__ == "__main__":
    {"test": test, "squares": squares, "twelve": twelve, "exam": exam, "one": one, "best": best, "draw": draw}[sys.argv[1]](*sys.argv[2:])
