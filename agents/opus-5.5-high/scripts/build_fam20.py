# ruff: noqa: E501, E731, E741, B007, B023, N803, N806
r"""build-fam20: the three families of D20 (build-nolock) at its point (report build-fam20.md)

Needs build_nolock.py and its inputs in local/nolock/ (branch build-nosusytop @ 43d8d2b3).  Point: large scalars x = 0.17 to 1, breakers v = MR/M.
A product with b breakers exists at some order if the total (left weight, right label, 1) is in the lattice made of the large scalars (p, r, 1), the picture changes (0, c, 1) and (0, 0, 2).

rule KEY     : least (b, n) of every mass of the extra pairs
table KEY    : least (b, n) of every entry Q u H, Q d H*, L e H*, for every Higgs doublet
rank KEY     : the three matrices on the light families, generic numbers (one for each invariant of SU(4) x SU(2) x SU(2)), 90 digits
charge KEY   : classes of the fields under the finite charge that the large scalars leave
sift K       : the stored list of points of content K: powers of v of the nine masses for each class of Higgs doublets
fewer K      : the same with every smaller set of breakers
neutral K     : the cure: neutral scalars with the finite charge at the value of the breakers
truth KEY X V : the nine couplings with the rule inherited at tree level (one hand only) and conjugates at one loop
real KEY X   : forces with that rule
light KEY X V : the Higgs that stays light (tree masses, then one-loop mixing) and its nine couplings
who KEY X V   : |V_tb| and the quotients b/tau, s/mu, d/e
redo K X     : the stored sets of fewer() with the inherited rule
again K X    : the sets of fewer(), as they are and with neutral small scalars, forces with every allowed product
miss KEY X   : forces with every product the lattice allows
level KEY    : D = 0 and the forces left at a point
hierarchy KEY X V : the nine masses for one class of Higgs doublets with their mixing by x^n
decay KEY X MR H SEEDS : extra quarks, their lives, and the proton
forces K X   : forces of every set of fewer(), exact masses
"""
import collections
import functools
import itertools
import pickle
import sys

import build_nolock as K
import numpy as np

C = collections.Counter
MS = 5e17
KEYS = {"D20": (10, 0, 0, "point_10_0_0_3_0_48_0.12.pkl"), "9:0": (9, 0, 0, "point_9_0_0_3_0_46_0.12.pkl"), "9:0b": (9, 0, 0, "point_9_0_0_3_0_54_0.23.pkl"), "F20": (10, 0, 0, "point_10_2062_two.pkl"), "D9": (9, 0, 0, "point_9_2893_two.pkl"), "F20five": (10, 0, 0, "point_10_2062_five.pkl"),
        "F40": (10, 0, 0, "point_10_4819_two.pkl"), "P42": (10, 0, 0, "../loop20/point_10_0_0_3_0_42_0.41.pkl"), "P46": (10, 0, 0, "../loop20/point_10_0_0_3_0_46_0.82.pkl"), "P40": (10, 0, 0, "../loop20/point_10_0_0_3_0_40_0.86.pkl")}


class Lattice:
    """integer row span of G, exact membership"""
    def __init__(self, G):
        import cypari2
        pari = cypari2.Pari()
        G = np.array(G, dtype=object)
        G = G[[bool(any(r)) for r in G]]
        A = pari.matrix(len(G), G.shape[1], [int(z) for z in G.ravel()])
        H = pari.mathnf(A.mattranspose())                                    # columns span the lattice
        k = int(H.matsize()[1])
        self.H = np.array([[int(H[i, j]) for j in range(k)] for i in range(G.shape[1])], dtype=object)
        self.piv = []
        for j in range(k):                                                   # pivot of column j: last nonzero row
            i = max(i for i in range(G.shape[1]) if self.H[i, j])
            self.piv.append((i, j))
        self.piv.sort(reverse=True)

    def rest(self, t):
        """representative of t modulo the lattice"""
        t = np.array([int(z) for z in t], dtype=object)
        for i, j in self.piv:
            q = t[i] // self.H[i, j]
            if q:
                t = t - q * self.H[:, j]
        return t

    def has(self, t):
        return not any(self.rest(t))


@functools.cache
def place(k, num, which):
    M = K.Mother(k)
    _r, d, e, three, _lk = pickle.load(open(K.D + f"good{k}.pkl", "rb"))[num]
    s = K.NoSusy(M, d, *e).spectrum()
    p = K.Place(s, K.readings(s)[three[which]])
    return p, K.Gate(p, 4).order()


class Point:
    def __init__(self, key="D20", sets=None):
        k, num, which, file = KEYS[key]
        self.p, self.g = p, g = place(k, num, which)
        self.on, self.br, self.kind = sets or pickle.load(open(K.D + file, "rb"))
        self.O = K.Orders(p.b[self.on], p.br[self.on], 4)
        ch = K.changes()
        self.gen = [self.row(p.b[i], p.br[i], 1) for i in self.on]
        self.pic = [np.r_[np.zeros(33, int), c, 1] for c in ch] + [np.r_[np.zeros(42, int), 2]]
        self.Lat = Lattice(self.gen + self.pic)
        self.sums = [[(np.zeros(33), np.zeros(9, int))]]
        one = {}
        for i in self.br:
            for sg in (1, -1):
                one[tuple(np.round(72 * sg * p.b[i]).astype(int)) + tuple(sg * p.br[i])] = (sg * p.b[i], sg * p.br[i])
        self.one = list(one.values())
        for _b in range(4 if len(self.br) < 6 else 2):
            new = {}
            for a, r in self.sums[-1]:
                for q, h in self.one:
                    new[tuple(np.round(72 * (a + q)).astype(int)) + tuple(r + h)] = (a + q, r + h)
            self.sums.append(list(new.values()))
        H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
        at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
        self.weights = {"Q": K.KIND["Q"], "u": np.array([-1, 0, 1, 0]), "d": K.KIND["d"], "L": K.KIND["L"], "e": K.KIND["e"]}
        self.I = {n: (at(w), at(-w)) for n, w in self.weights.items()}
        H8b = np.abs(p.b @ g.H.T).max(1) < 1e-6
        self.higgs = [int(h) for h in p.B["H_u"] if H8b[h]]
        self.T = Tree(self)
        self.c = p.S[3] * p.g                                                # root of the weak force, sign in which labels are read
        self.memo = {}

    @staticmethod
    def row(p, r, n):
        return np.r_[np.round(72 * p).astype(int), r, n]

    def least(self, q, h, extra=0):
        """(b, n): least number of breakers, then of large scalars, that joins two fermions; extra: scalars already in the total. n = 5: more than looked at. None: at no order with b up to 4"""
        k = tuple(self.row(q, h, extra))
        if k in self.memo:
            return self.memo[k]
        out = None
        for b, L in enumerate(self.sums):
            z = [(a, r) for a, r in L if self.Lat.has(-self.row(q + a, h + r, extra + b + 1))]
            if z:
                n = 5
                if b + extra <= 2:
                    n = min((self.O.after(q + a, h + r, b + extra) if b + extra else self.O.least(q, h)) for a, r in z)
                    n = 5 if n == 9 else n
                out = (b, int(n))
                break
        self.memo[k] = out
        return out

    def entry(self, m, i, j, H, both=False):
        """least (b, n) of the coupling of fields i, j with Higgs doublet H (up) or its conjugate (down, lepton), on matching components"""
        p = self.p
        q, h = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
        if m == "up":
            q, h = q + p.b[H], h + p.br[H]
        else:
            q, h = q - p.b[H], h - p.br[H]
            q = q - np.round(q @ self.c) / 2 * self.c                        # other member of the weak doublet: Q goes down, L up
        return self.least(q, h, 1) if not both else (q, h, 1)


ELL = .37 / 16 / np.pi**2                                                    # what superpartners forbid at tree level comes at one loop (same size as in build-loop20)


class Tree:
    """products of fields of one hand only: one inserts the opposite of (p, r) of each scalar; N of them in total need N - 1 picture changes of the same sign.  Up to six scalars in all"""
    def __init__(self, P):
        p, rng = P.p, np.random.default_rng(12)
        self.P, self.w, self.q, self.memo = P, rng.integers(1, 2**61, 33, dtype=np.int64), rng.integers(1, 2**61, 9, dtype=np.int64), {}
        with np.errstate(over="ignore"):
            U = np.unique(np.c_[self.left(-p.b[P.on]), -p.br[P.on] @ self.q], axis=0)
            S = [np.zeros((1, 2), np.int64), U]
            for _ in range(2):
                S.append(np.unique((S[-1][:, None] + U[None]).reshape(-1, 2), axis=0))
            self.S = S
            c = K.changes()
            c = c[c[:, 6:].sum(1) == 6] @ self.q
            self.C = [np.array([0], np.int64)]
            for _ in range(5):
                self.C.append(np.unique((self.C[-1][:, None] + c[None]).ravel()))
        one = [(-p.b[i], -p.br[i]) for i in P.br]
        self.B = [[(np.zeros(33), np.zeros(9, int))]]
        for _ in range(2):
            self.B.append(list({tuple(np.round(72 * (a + q)).astype(int)) + tuple(r + h): (a + q, r + h) for a, r in self.B[-1] for q, h in one}.values()))

    def left(self, p):
        with np.errstate(over="ignore"):
            return np.round(72 * p).astype(np.int64) @ self.w

    def hit(self, a, r, n, k):
        """n large scalars that bring the left sum a and the right sum r, with k picture changes, to zero"""
        m = min(n, 3)
        A, B_ = self.S[m], self.S[n - m]
        with np.errstate(over="ignore"):
            z = -a - B_[:, 0]
            lo, hi = np.searchsorted(A[:, 0], z), np.searchsorted(A[:, 0], z, side="right")
            t = [int(u) for i in np.flatnonzero(hi > lo) for u in A[lo[i]:hi[i], 1] + B_[i, 1]]
            return bool(t) and bool(np.isin(-(np.unique(np.array(t, np.int64)) + r), self.C[k]).any())

    def options(self, q, h, extra=0, pair=6):
        """all (b, n) worth keeping: one more breaker only if it saves large scalars"""
        k = (*self.P.row(q, h, extra), pair)
        if k in self.memo:
            return self.memo[k]
        out = []
        if pair == -6 and extra:                                               # the same with the Higgs as the conjugate scalar
            out = [] if np.any(np.round(72 * q)) or np.any(h) else [(0, 0)]
        elif pair == -6:                                     # partner of a separated force with matter: one conjugate scalar
            for b, I in ((0, self.P.on), (1, self.P.br)):
                if any(not np.any(np.round(72 * (q + self.P.p.b[i]))) and not np.any(h + self.P.p.br[i]) for i in I):
                    out.append((b, 1 - b))
        elif pair == 6 and h[6:].sum() == 6 - 6 * extra:
            most = 9
            for b, L in enumerate(self.B):
                for n in range(7 - b - extra):
                    N = n + b + extra
                    if n < most and N and any(self.hit(self.left((q + a)[None])[0], (h + r) @ self.q, n, N - 1) for a, r in L):
                        out.append((b, n))
                        most = n
                        break
        self.memo[k] = out
        return out

    def parts(self, q, h, extra, x, v, pair=6):
        """sizes of the tree part and of the one-loop part"""
        z = self.P.least(q, h, extra)
        return max((v**b * x**n for b, n in self.options(q, h, extra, pair)), default=0.), 0. if z is None else ELL * v**z[0] * x**z[1]



PAIR = {"up": ("Q", "u"), "down": ("Q", "d"), "lepton": ("L", "e")}


NOW = {}


def point(key):
    if key not in NOW:
        NOW[key] = Point(key)
    return NOW[key]


def show(z):
    return "." if z is None else f"{z[0]}/{z[1]}"


def rule(key="D20"):
    P = point(key)
    p = P.p
    T = P.gen + P.pic
    full = Lattice(T + [P.row(p.b[i], p.br[i], 1) for i in P.br])
    S8 = Lattice(T)
    for nm, L in (("large scalars only", S8), ("with the breakers", full)):
        print(key, nm, "rank", len(L.piv), flush=True)
    for nm, (A, B_) in P.I.items():
        print("  masses", nm, A.tolist(), "x", B_.tolist())
        for i in A:
            print("     ", int(i), [show(P.least(p.f[i] + p.f[j], p.fr[i] + p.fr[j])) for j in B_], flush=True)


def table(key="D20"):
    P = point(key)
    p = P.p
    for H in P.higgs:
        lab = np.round(p.b[H] @ P.g.all.T).astype(int)
        print(f"Higgs {H}", "(1,2,2)" if lab[4] else "(4,2,1)", "right", p.br[H].tolist())
        for m, (a, b) in PAIR.items():
            A, B_ = P.I[a][0], P.I[b][0]
            for i in A:
                print("   ", m, int(i), [show(P.entry(m, i, j, H)) for j in B_], flush=True)


def size(z, x, v):
    return 0. if z is None else x**z[1] * v**z[0]


class Light:
    """matrices with generic numbers: one for each invariant at b = 0 (quarks and leptons of one block share it), free for b > 0"""
    def __init__(self, key, x, v, seed):
        import mpmath as mp
        mp.mp.dps = 90
        self.P, self.x, self.v, self.R, self.num = point(key), x, v, np.random.default_rng(seed), {}
        p, self.mp = self.P.p, mp
        self.block = {int(i): m for m, (_l, _i, w) in enumerate(self.P.g.M) for i in w}
        self.U, self.heavy = {}, {}
        for n, (A, B_) in self.P.I.items():
            m = [[self.number(i, j, None, z := self.P.least(p.f[i] + p.f[j], p.fr[i] + p.fr[j])) * size(z, x, v) for j in B_] for i in A]
            self.heavy[n] = m
            if not len(B_):
                self.U[n] = mp.eye(len(A))
                continue
            q, _r = mp.qr(mp.matrix(m), mode="full")
            self.U[n] = q[:, len(B_):].T

    def number(self, i, j, H, z):
        a, b = self.block[int(i)], self.block[int(j)]
        k = (min(a, b), max(a, b), H) if z is not None and z[0] == 0 else (int(i), int(j), H)
        if k not in self.num:
            self.num[k] = self.R.uniform(.5, 1.5) * self.R.choice([-1, 1])
        return self.num[k]

    def yukawa(self, m, mix):
        """light 3 x 3 matrix of kind m for the Higgs made of {doublet: weight}"""
        mp = self.mp
        a, b = PAIR[m]
        A, B_ = self.P.I[a][0], self.P.I[b][0]
        Y = mp.zeros(len(A), len(B_))
        for H, w in mix.items():
            for r, i in enumerate(A):
                for c, j in enumerate(B_):
                    z = self.P.entry(m, i, j, H)
                    if z is not None and w:
                        Y[r, c] += w * self.number(i, j, (H, m != "up"), z) * size(z, self.x, self.v)
        return self.U[a] * Y * self.U[b].T

    def values(self, m, mix):
        return sorted((float(z) for z in self.mp.svd_r(self.yukawa(m, mix), compute_uv=False)), reverse=True)


def mixing(P, H, G):
    """least (b, n > 0) of a mass term between two doublets: scalars only, one picture change less"""
    p = P.p
    if H == G:
        return 0, 0
    q, h = p.b[H] - p.b[G], p.br[H] - p.br[G]
    q = q - np.round(q @ P.c) / 2 * P.c
    for b, L in enumerate(P.sums):
        if any(P.Lat.has(-P.row(q + a, h + r, b)) for a, r in L):
            return b
    return None


def rank(key="D20", x=".6", v="2e-6", seeds="2", only=""):
    P, x, v = point(key), float(x), float(v)
    f = lambda z: " ".join(f"{y:.0e}" for y in z)
    B_ = np.array([[mixing(P, H, G) if H != G else 0 for G in P.higgs] for H in P.higgs])
    print(key, "x", x, "v", v, "| breakers needed to mix two doublets"), print("      ", P.higgs)
    for H, r in zip(P.higgs, B_, strict=True):
        print("      ", H, r.tolist())
    for seed in range(int(seeds)):
        L = Light(key, x, v, seed)
        for H, r in zip(P.higgs, B_, strict=True):
            if only and str(H) not in only.split(","):
                continue
            for nm, mix in (("alone", {H: 1.}), ("with its admixtures", {G: float(v)**b * (1 if G == H else L.R.uniform(.5, 1.5) * L.R.choice([-1, 1])) for G, b in zip(P.higgs, r, strict=True)})):
                print(f"  seed {seed} Higgs {H} {nm}:", " | ".join(f"{m} {f(L.values(m, mix))}" for m in PAIR), flush=True)


def charge(key="D20"):
    """finite charge left by the large scalars alone: fields of one kind in classes; the order of each difference; q is fixed modulo 3 by the first-order couplings"""
    P = point(key)
    p = P.p
    kinds = {n: (p.f, p.fr, A) for n, (A, _B) in P.I.items()} | {"~" + n: (p.f, p.fr, B_) for n, (_A, B_) in P.I.items()} | {"H": (p.b, p.br, P.higgs), "breakers": (p.b, p.br, P.br)}
    for n, (w, r, I) in kinds.items():
        cl = []
        for i in I:
            for c in cl:
                if P.Lat.has(P.row(w[i] - w[c[0]], r[i] - r[c[0]], 0)):
                    c.append(int(i))
                    break
            else:
                cl.append([int(i)])
        lab = {c[0]: np.round(w[c[0]] @ P.g.all[:5].T).astype(int).tolist() for c in cl}
        od = [[next((k for k in range(1, 73) if P.Lat.has(P.row(k * (w[a[0]] - w[c[0]]), k * (r[a[0]] - r[c[0]]), 0))), 0) for c in cl] for a in cl]
        print(key, n, cl, "| labels", lab, "| order of the differences (0: none)", od, flush=True)


class Sift:
    """the stored lists of points (every_K_0_0_3_0.pkl), read by charge modulo 3 only: least number b of breakers of every entry"""
    def __init__(self, k):
        from sixth_susy_parity import coordinates
        self.k = k
        KEYS[f"list{k}"] = (k, 0, 0, None)
        k, num, which, _ = KEYS[f"list{k}"]
        M = K.Mother(k)
        _r, d, e, three, _lk = pickle.load(open(K.D + f"good{k}.pkl", "rb"))[num]
        s = K.NoSusy(M, d, *e).spectrum()
        self.p = p = K.Place(s, K.readings(s)[three[which]])
        self.g = g = K.Gate(p, 4).order()
        A = np.vstack([p.f, p.b])
        E_, f = coordinates(A, g.all)
        Q = f(A) @ K.kernel(f(g.all), len(E_), 3).T % 3
        self.qf, self.qb = Q[:len(p.f)], Q[len(p.f):]
        R = g.all[4]
        self.rf, self.rb = np.round(p.f @ R).astype(int), np.round(p.b @ R).astype(int)
        H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
        at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
        w = {"Q": K.KIND["Q"], "u": np.array([-1, 0, 1, 0]), "d": K.KIND["d"], "L": K.KIND["L"], "e": K.KIND["e"]}
        self.I = {n: (at(z), at(-z)) for n, z in w.items()}
        self.H = np.array([h for h in p.B["H_u"] if np.abs(p.b[h] @ g.H.T).max() < 1e-6])

    def setup(self, on, br):
        c = K.kernel(self.qb[on], self.qb.shape[1], 3)
        if len(c) != 1:
            return False
        self.cf, self.cb = self.qf @ c[0] % 3, self.qb @ c[0] % 3
        one = {(int(sg * self.rb[i]), int(sg * self.cb[i] % 3)) for i in br for sg in (1, -1)}
        sums, at = {(0, 0)}, {(0, 0): 0}
        for b in range(1, 7):
            sums = {(r + a, (q + z) % 3) for r, q in sums for a, z in one}
            for z in sums:
                at.setdefault(z, b)
        self.T = np.full((13, 3), 99)
        for (r, q), b in at.items():
            if abs(r) <= 6:
                self.T[r + 6, q] = b
        return True

    def b(self, r, q):
        return self.T[-r + 6, -q % 3]

    def matrix(self, A, J, H=None, sg=1):
        r, q = self.rf[A][:, None] + self.rf[J][None], self.cf[A][:, None] + self.cf[J][None]
        if H is not None:
            r, q = r + sg * self.rb[H], q + sg * self.cb[H]
        return self.b(r, q)

    def orders(self):
        """for each class of Higgs doublets: orders of v of the light up, down, lepton masses, exact for independent coefficients: largest minors of the full matrix (Yukawa and heavy masses) by assignment; a coupling costs 60 more than a mass"""
        out = {}
        for h in self.H:
            k = (int(self.rb[h]), int(self.cb[h]))
            if k in out:
                out[k][1] += 1
                continue
            o = []
            for m, (a, b) in PAIR.items():
                (A, Ab), (B, Bb) = self.I[a], self.I[b]
                c = np.block([[60 + np.minimum(self.matrix(A, B, h, 1 if m == "up" else -1), 9.), np.minimum(self.matrix(A, Ab), 9.)], [np.minimum(self.matrix(B, Bb), 9.).T, np.full((len(Bb), len(Ab)), 120.)]])
                o.append(tuple(int(z) for z in np.round(K.sizes(c)[-3:] - 60)))
            out[k] = [tuple(o), 1]
        return out


def sift(k, first="0", last="100000"):
    s = Sift(int(k))
    _n, pts = pickle.load(open(K.D + f"every_{k}_0_0_3_0.pkl", "rb"))
    bound = pickle.load(open(K.D + f"bound_{k}_0_0_3_0.pkl", "rb"))
    n, best = C(), {}
    for num, (on, br, l) in enumerate(pts[int(first):int(last)]):
        if not s.setup(on, br):
            n["rule not single"] += 1
            continue
        n["points"] += 1
        got = s.orders()
        heavy = lambda o: sum(z == 0 for z in o)
        for (_r, _q), (o, many) in got.items():
            key = tuple(heavy(z) for z in o), tuple(max(z) for z in o)
            n[key] += 1
            if key not in best or bound[l][0] < best[key][0]:
                best[key] = bound[l][0], num, many, o
    print("content", k, {q: v for q, v in n.items() if isinstance(q, str)})
    print("  (up, down, lepton): number of masses without v; largest power of v | times | best optimistic miss of the forces, point, Higgs of the class, powers")
    for q, v in sorted(((q, v) for q, v in n.items() if not isinstance(q, str)), key=lambda z: (-min(z[0][0]), -sum(z[0][0]))):
        print("   ", q, v, best[q], flush=True)


def fewer(k, part="0", parts="1", target="1.0"):
    """points under TARGET (optimistic forces) with every subset of the breakers that keeps D = 0 and exactly our forces: Higgs classes with at least two masses of each kind without v and the third with one v at most"""
    from scipy.optimize import linprog
    k = int(k)
    s = Sift(k)
    names, pts = pickle.load(open(K.D + f"every_{k}_0_0_3_0.pkl", "rb"))
    bound = pickle.load(open(K.D + f"bound_{k}_0_0_3_0.pkl", "rb"))
    base, n, out = np.vstack([s.p.S, s.g.H]), C(), []
    todo = [i for i, z in enumerate(pts) if bound[z[2]][0] < float(target)][int(part)::int(parts)]
    for i in todo:
        on, br, l = pts[i]
        if not s.setup(on, br):
            continue
        n["points"] += 1
        _U, S_, Vt = np.linalg.svd(s.p.b[on])
        perp = Vt[(S_ > 1e-6).sum():]
        seen = set()
        for m in range(1, len(br) + 1):
            for sub in itertools.combinations(br, m):
                sig = tuple(sorted({(int(s.rb[j]), int(s.cb[j])) for j in sub}))
                if sig in seen or len({r for r, _ in sig}) < 2:
                    continue
                A = perp @ s.p.b[list(sub)].T
                r = linprog(np.zeros(m), A_eq=A, b_eq=np.zeros(len(perp)), bounds=[(1, 9)] * m, method="highs")
                if r.x is None:
                    continue
                every = np.r_[on, sub].astype(int)
                if np.linalg.matrix_rank(np.vstack([base, s.p.b[every]]), tol=1e-6) < 22 or int((np.abs(s.p.s.roots @ s.p.b[every].T).max(1) < 1e-6).sum()) != 64:
                    continue
                seen.add(sig)
                n["sets of breakers"] += 1
                s.setup(on, list(sub))
                for c, (o, many) in s.orders().items():
                    h = [sum(z == 0 for z in y) for y in o]
                    if min(h) >= 2 and max(max(y) for y in o) <= 1:
                        out.append((i, sub, sig, l, c, o, many, round(bound[l][0], 2)))
                        n["good Higgs classes"] += 1
    pickle.dump((names, out), open(K.D + f"few_{k}_{part}.pkl", "wb"))
    print("content", k, "part", part, "of", parts, dict(n), "different points", len({z[0] for z in out}), "smaller sets of breakers", len({(z[0], z[1]) for z in out if len(z[1]) < 5}), flush=True)
    for q, v in sorted(C((z[3], z[7], len(z[1]), z[5]) for z in out).items(), key=lambda z: z[0][1]):
        print("   ", q, v, flush=True)


def forces(k, x="0.6"):
    """exact forces of build_nolock.close for every set found by fewer()"""
    names, out = pickle.load(open(K.D + f"few_{k}_0.pkl", "rb"))
    _n, pts = pickle.load(open(K.D + f"every_{k}_0_0_3_0.pkl", "rb"))
    new = sorted({(z[7], z[3], z[0], tuple(z[1])) for z in out})
    pickle.dump((names, [(pts[i][0], list(sub), l) for _, l, i, sub in new]), open(K.D + f"every_{k}_0_0_few_0.pkl", "wb"))
    pickle.dump(pickle.load(open(K.D + f"bound_{k}_0_0_3_0.pkl", "rb")), open(K.D + f"bound_{k}_0_0_few_0.pkl", "wb"))
    print("content", k, "sets", len(new), "of points", len({z[2] for z in new}), flush=True)
    K.close(k, 0, "0", "few", 0, 10**6, x, 10**6)


def decay(key="D20", x=".6", MR="1e12", H="254", seeds="4"):
    """full down matrix (Q and ~d) x (d and ~Q) with the Higgs on at 174 GeV: share of the blocks (6,1,1) in the light right- and left-handed down quarks, coupling of the light extra quarks to (light quark)(Higgs) and their lives, and the proton through the SU(4) vectors"""
    x, MR, H = float(x), float(MR), int(H)
    v, hbar = MR / MS, 6.582e-25
    for seed in range(int(seeds)):
        L = Real(key, x, v, seed)
        mp, P = L.mp, L.P
        p = P.p
        (Q, Qb), (d, db) = P.I["Q"], P.I["d"]
        six = lambda i: np.abs(p.f[i] @ P.g.all[3:5].T).max() < 1e-6            # d-like fields of (6,1,1): neutral under both SU(2)
        A = mp.zeros(len(Q) + len(db), len(d) + len(Qb))
        for r, i in enumerate(Q):
            for c, j in enumerate(d):
                A[r, c] = L.term(i, j, H, "down") * 174 / MS
            for c in range(len(Qb)):
                A[r, len(d) + c] = L.heavy["Q"][r][c]
        for r in range(len(db)):
            for c in range(len(d)):
                A[len(Q) + r, c] = L.heavy["d"][c][r]
        U, S, V = mp.svd_r(A)
        n = len(S)
        lt = range(n - 3, n)
        r6 = [float(sum(V[k, c]**2 for c, j in enumerate(d) if six(j))) for k in lt]
        l6 = [float(mp.sqrt(sum(U[len(Q) + r, k]**2 for r, j in enumerate(db) if six(j)))) for k in lt]
        print(f"{key} x {x} MR {MR:.0e} Higgs {H} seed {seed}: light down masses", [mp.nstr(S[k] * MS, 2) for k in lt], "GeV | share of (6,1,1) in the right-handed ones", [round(z, 2) for z in r6], "| amplitude of (6,1,1) in the left-handed ones", [f"{z:.0e}" for z in l6], flush=True)
        for k in range(n - 4, -1, -1):
            m = float(S[k] * MS)
            if m > 1e9:
                break
            y = max(abs(float(sum(U[r, q] * A[r, c] * V[k, c] for r in range(len(Q)) for c in range(len(d))))) for q in lt) * MS / 174
            w = max(abs(float(sum(U[r, k] * A[r, c] * V[q, c] for r in range(len(Q)) for c in range(len(d))))) for q in lt) * MS / 174
            y = max(y, w)
            print(f"      extra quark {m:.0e} GeV: coupling to (light quark)(Higgs) {y:.0e}, life {hbar * 16 * np.pi / (y * y * m):.0e} s")
        th = max(l6[1:]) * max(r6[1:])**.5                                 # d and s only: the heaviest state, b, is not in the proton or the kaon
        G = (.938**2 - .494**2)**2 / (32 * np.pi * .938**3 * .13**2) * (.014 * 2.5)**2 * th**2 / MR**4
        print(f"      proton to K neutrino through SU(4): about {hbar / G / 3.156e7:.0e} years", flush=True)


def neutral(k, part="0", parts="1", many="3", x="0.6", each="1"):
    """the cure: to the sets of fewer() add neutral scalars that carry the finite charge, with the value of the breakers (MANY of each charge, the first ones); powers of v of the nine masses again, then exact forces"""
    k, many = int(k), int(many)
    s = Sift(k)
    names, out = pickle.load(open(K.D + f"few_{k}_0.pkl", "rb"))
    _n, pts = pickle.load(open(K.D + f"every_{k}_0_0_3_0.pkl", "rb"))
    al, _ = s.p.neutral()
    al = al[np.abs(s.p.b[al] @ s.g.all.T).max(1) < 1e-6]
    new, seen, n = [], C(), C()
    for i, sub, _sig, l, _c, _o, _m, _b in sorted(out, key=lambda z: (z[7], z[3], -len(pts[z[0]][0]), z[0], z[1])):
        if (i, sub) in seen:
            continue
        seen[i, sub] = 1
        on = pts[i][0]
        s.setup(on, list(sub))
        add = [int(j) for q in (1, 2) for j in [j for j in al if s.cb[j] == q and j not in on][:many]]
        s.setup(on, list(sub) + add)
        good = [(c, o) for c, (o, _) in s.orders().items() if min(sum(z == 0 for z in y) for y in o) >= 2 and max(max(y) for y in o) <= 1]
        n["sets"] += 1
        if not good:
            n["masses lost"] += 1
            continue
        for _c1, o in good:
            n[o] += 1
        key = l, len(sub), len(on), good[0][1]
        seen[key] += 1
        if seen[key] <= int(each):
            new.append((on, list(sub) + add, l))
    print("content", k, dict(n), "| to compute", len(new), flush=True)
    new = new[int(part)::int(parts)]
    pickle.dump((names, new), open(K.D + f"every_{k}_0_0_add_0.pkl", "wb"))
    pickle.dump(pickle.load(open(K.D + f"bound_{k}_0_0_3_0.pkl", "rb")), open(K.D + f"bound_{k}_0_0_add_0.pkl", "wb"))
    K.close(k, 0, "0", "add", 0, 10**6, x, 10**6)


def hierarchy(key="F20", x="0.17,0.3", v="1.6e-6", seeds="6", H="246,254,327,562,684,692"):
    """one class of Higgs doublets: mixing of the doublets by x^n (total of n scalars and n picture changes), light masses for each member with these admixtures: median and range over the seeds, all over the top"""
    P, H = point(key), [int(h) for h in H.split(",")]
    p = P.p

    def order(a, b):
        if a == b:
            return 0
        n = P.O.after(p.b[a] - p.b[b], p.br[a] - p.br[b], 1)
        return 3 if n == 9 else int(n)
    N = {(a, b): order(a, b) for a in H for b in H}
    print(key, "scalars needed to mix (3: three or more)")
    for a in H:
        print("     ", a, [N[a, b] for b in H])
    for a in H:
        for m in PAIR:
            I, J = (P.I[q][0] for q in PAIR[m])
            f = [(int(i), int(j)) for i in I for j in J if P.entry(m, i, j, a) == (0, 0)]
            print("      first order", a, m, f) if f else None
    for y in map(float, x.split(",")):
        R = {a: {m: [] for m in PAIR} for a in H}
        for seed in range(int(seeds)):
            L = Light(key, y, float(v), seed)
            for a in H:
                mix = {b: y**N[a, b] * (1 if a == b else L.R.uniform(.5, 1.5) * L.R.choice([-1, 1])) for b in H}
                for m in PAIR:
                    R[a][m].append(L.values(m, mix))
        for a in H:
            print(f"  x {y} Higgs {a}:", " | ".join(f"{m} " + " ".join(f"{z:.0e}" for z in np.exp(np.median(np.log(np.array(R[a][m]) + 1e-30), 0))) for m in PAIR), "| spread of the logarithm (top, bottom)", [round(float(np.std(np.log10(np.array(R[a][m])[:, 0]))), 1) for m in ("up", "down")], flush=True)


def level(key="F20"):
    """equilibrium of the forces (D = 0) with the small scalars on, and what they leave: all U(1) but hypercharge gone, only our roots and SU(8)"""
    from scipy.optimize import linprog
    P = point(key)
    p = P.p
    P0, on = p.b[P.on], len(P.on)
    r = linprog(np.r_[np.zeros(on), -1], A_ub=np.hstack([-np.eye(on), np.ones((on, 1))]), b_ub=np.zeros(on), A_eq=np.hstack([P0.T, np.zeros((33, 1))]), b_eq=np.zeros(33), bounds=[(0, 1)] * on + [(0, 1)], method="highs")
    neutral = [i for i in P.br if np.abs(p.b[i] @ P.g.all.T).max() < 1e-6]
    four = [i for i in P.br if i not in neutral]
    out = lambda v: float(np.abs(v - np.linalg.pinv(P0) @ P0 @ v).max())
    print(key, "| large", on, "smallest square over largest", round(float(r.x[-1]), 3), "| (4,1,2) scalars", four, "their sum outside the span of the large ones", out(p.b[four].sum(0)), "| neutral small ones", neutral, "each outside the span", [round(out(p.b[i]), 6) for i in neutral])
    every = np.r_[P.on, P.br]
    print("   U(1) left", 22 - int(np.linalg.matrix_rank(np.vstack([p.S, P.g.H, p.b[every]]), tol=1e-6)), "| roots left", int((np.abs(p.s.roots @ p.b[every].T).max(1) < 1e-6).sum()), "(ours 8, SU(8) 56) | forces of the hidden side that the large scalars break", len(P.g.other), flush=True)
    print("   masses with the conjugates, least number of small scalars / large scalars")
    for n, (A, B_) in P.I.items():
        print("     ", n, C(show(P.least(p.f[i] + p.f[j], p.fr[i] + p.fr[j])) for i in A for j in B_).most_common(8), flush=True)


SPLIT = {"d": (2 / 9, 0, 1 / 3), "L": (1 / 3, 1 / 3, 0), "Q": (1 / 9, 1, 2 / 3), "u": (8 / 9, 0, 1 / 3), "e": (2 / 3, 0, 0)}


def spread(P, x, long, floor=1.5e3):
    """one loop as in build_nolock.close, with every product the lattice allows (its list stopped at two large scalars when a breaker enters): long = number of large scalars given to the longer ones"""
    from build_nolock_hand import SM, A, above
    p, g = P.p, P.g
    if not hasattr(P, "tab"):
        P.tab = {n: [[P.least(p.f[i] + p.f[j], p.fr[i] + p.fr[j]) for j in B_] for i in A_] for n, (A_, B_) in P.I.items()}
        P.hi = g.masses(P.O)
    push = [((g.slopes(a) if real else g.slopes(a) + g.slopes(b))[:3], n) for (a, b), (_x, _y, o, real) in P.hi.items() for n in o]
    E8 = sum(((g.slopes(a) if x_ > y_ else g.slopes(b))[:3] * abs(x_ - y_) for (a, b), (x_, y_, _o, real) in P.hi.items() if any(a[5:]) and not real), np.zeros(3))
    best = (99., 0, None, {})
    for q in range(400, 880, 5):
        MR = 10**(q / 50)
        lv, lx, lg = -np.log(MR / MS), -np.log(x), np.log(MS / MR)
        ms = {n: sorted(MS * np.exp(-K.sizes(np.array([[99. if z is None else z[0] * lv + (long if z[1] == 5 else z[1]) * lx for z in r] for r in t])))) if t and t[0] else [] for n, t in P.tab.items()}
        a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
        for n, z in ms.items():
            for w in z:
                if w < MR:
                    a -= 2 * np.array(SPLIT[n]) / (2 * np.pi) * np.log(MR / max(w, 91.19))
        r3 = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * lg
        for z, n in push:
            r3 = r3 - z / (2 * np.pi) * (min(lg, n * lx) if n < 9 else lg)
        r3 = K.strong(r3, E8, MR, MS)
        if min(w for z in ms.values() for w in z) > floor and (r3.max() - r3.min()) / 2 < best[0]:
            best = float((r3.max() - r3.min()) / 2), MR, r3.round(1).tolist(), {n: [f"{w:.0e}" for w in z] for n, z in ms.items()}
    return best


def miss(key="D20", x="0.17,0.3,0.6,1.0"):
    P = point(key)
    for y in map(float, x.split(",")):
        for long in (3, 5):
            b = spread(P, y, long)
            print(f"{key} x {y} long products with {long} large scalars: miss {b[0]:.2f} MR {b[1]:.1e} 1/alpha {b[2]} masses {b[3]}", flush=True)


def again(k, x="0.2,0.6", first="0", last="1000", plain="0"):
    """the sets of fewer(), one of each (kind, number of breakers, number of large ones, powers): forces with every allowed product; as they are, and with 1 neutral scalar of either charge or 3 of both at the value of the breakers"""
    k = int(k)
    KEYS[f"list{k}"] = (k, 0, 0, None)
    s = Sift(k)
    _names, out = pickle.load(open(K.D + f"few_{k}_0.pkl", "rb"))
    _n, pts = pickle.load(open(K.D + f"every_{k}_0_0_3_0.pkl", "rb"))
    al, _ = s.p.neutral()
    al = al[np.abs(s.p.b[al] @ s.g.all.T).max(1) < 1e-6]
    rep = {}
    for i, sub, _sig, l, _c, o, _m, b in sorted(out, key=lambda z: (z[7], z[3], -len(pts[z[0]][0]), z[0], z[1])):
        rep.setdefault((l, len(sub), len(pts[i][0]), o), (i, sub, b))
    print("content", k, "representatives", len(rep), flush=True)
    for (l, _a, _b, _o), (i, sub, b) in list(rep.items())[int(first):int(last)]:
        on = pts[i][0]
        s.setup(on, list(sub))
        by = {q: [int(j) for j in al if s.cb[j] == q and j not in on] for q in (1, 2)}
        for nm, add in (("as it is", []), ("one of charge 1", by[1][:1]), ("one of charge 2", by[2][:1]), ("three of both", by[1][:3] + by[2][:3])):
            if nm != "as it is" and (not add or int(plain)):
                continue
            s.setup(on, list(sub) + add)
            good = sorted({o for o, _ in s.orders().values() if min(sum(z == 0 for z in y) for y in o) >= 2 and max(max(y) for y in o) <= 1})
            P = Point(f"list{k}", (on, list(sub) + add, l))
            r = [spread(P, float(y), 4) for y in x.split(",")]
            print(l, "point", i, "on", len(on), "small", list(sub), nm, add, "| good Higgs classes", good, "|", " ; ".join(f"x {y}: miss {z[0]:.2f} MR {z[1]:.0e} d {z[3].get('d', [])[:4]}" for y, z in zip(x.split(","), r, strict=True)), flush=True)


class Real:
    """matrices with what D20 inherits: tree part with fields of one hand, one-loop part with conjugates (ELL), generic numbers of order one, one for each invariant when no breaker enters"""
    def __init__(self, key, x, v, seed):
        import mpmath as mp
        mp.mp.dps = 60
        self.P, self.x, self.v, self.R, self.num, self.mp = point(key), x, v, np.random.default_rng(seed), {}, mp
        self.block = {int(i): m for m, (_l, _i, w) in enumerate(self.P.g.M) for i in w}
        self.U, self.heavy = {}, {}
        for n, (A, B_) in self.P.I.items():
            self.heavy[n] = [[self.term(i, j, None, "") for j in B_] for i in A]
            self.U[n] = mp.qr(mp.matrix(self.heavy[n]), mode="full")[0][:, len(B_):].T if len(B_) else mp.eye(len(A))

    def term(self, i, j, H, m):
        P, p = self.P, self.P.p
        q, h, e = P.entry(m, i, j, H, True) if m else (p.f[i] + p.f[j], p.fr[i] + p.fr[j], 0)
        t = P.T.parts(q, h, e, self.x, self.v, int((p.fr[i] + p.fr[j])[6:].sum()))
        z, a, b = P.least(q, h, e), self.block[int(i)], self.block[int(j)]
        out = 0.
        for w, y in enumerate(t):
            if y:
                k = (min(a, b), max(a, b), H, m == "up", w) if z is not None and z[0] == 0 else (int(i), int(j), H, m, w)
                if k not in self.num:
                    self.num[k] = self.R.uniform(.5, 1.5) * self.R.choice([-1, 1])
                out += self.num[k] * y
        return out

    def yukawa(self, m, mix):
        a, b = PAIR[m]
        A, B_ = self.P.I[a][0], self.P.I[b][0]
        Y = self.mp.matrix([[sum(w * self.term(i, j, H, m) for H, w in mix.items() if w) for j in B_] for i in A])
        return self.U[a] * Y * self.U[b].T

    def values(self, m, mix):
        return sorted((float(z) for z in self.mp.svd_r(self.yukawa(m, mix), compute_uv=False)), reverse=True)


def truth(key="D20", x="0.3,0.6", v="1e-5", seeds="3", only=""):
    """the nine couplings for every Higgs doublet alone, with the inherited rule"""
    P = point(key)
    for y in map(float, x.split(",")):
        L = [Real(key, y, float(v), s) for s in range(int(seeds))]
        for H in P.higgs:
            if only and str(H) not in only.split(","):
                continue
            med = lambda m: " ".join(f"{z:.0e}" for z in np.exp(np.median([np.log(np.array(l.values(m, {H: 1.})) + 1e-30) for l in L], 0)))
            print(f"{key} x {y} v {v} Higgs {H} {'(1,2,2)' if round(float(P.p.b[H] @ P.g.all[4])) else '(4,2,1)'} ({'field' if P.p.br[H][6:].sum() < 0 else 'conjugate'}):", " | ".join(f"{m} {med(m)}" for m in PAIR), flush=True)


def spread2(P, x, floor=1.5e3, loop=True, SC=0.):
    """forces at one loop with the inherited masses, tree and one-loop part; multiplets of SU(4) x SU(2) x SU(2) as in build_loop20_forces"""
    import build_loop20_forces as W
    from build_nolock_hand import SM, A, above
    p, g = P.p, P.g
    if not hasattr(P, "tt"):
        P.tt = {n: [[(P.T.options(q := p.f[i] + p.f[j], h := p.fr[i] + p.fr[j], 0, int(h[6:].sum())), P.least(q, h)) for j in B_] for i in A_] for n, (A_, B_) in P.I.items()}
        P.mt, P.ml = W.pairs(g, W.Hol(p.b[P.on], p.br[P.on], 4)), W.pairs(g, P.O)
    lx, le = -np.log(x), -np.log(ELL) if loop else 1e6
    push = []
    for (a, b), (_x, _y, t, real) in P.mt.items():
        u = P.ml[a, b][2]
        cost = np.minimum(np.where(t < 9, t * lx, 1e3), np.where(u < 9, u * lx + le, 1e3))
        if cost.size:
            push += [((g.slopes(a) if real else g.slopes(a) + g.slopes(b))[:3], q) for q in K.sizes(cost) if q > -1]
    E8 = sum(((g.slopes(a) if x_ > y_ else g.slopes(b))[:3] * abs(x_ - y_) for (a, b), (x_, y_, _o, real) in P.mt.items() if any(a[5:]) and not real), np.zeros(3))
    best = (99., 0, None, {})
    for q in range(400, 880, 5):
        MR = 10**(q / 50)
        lv, lg = -np.log(MR / MS), np.log(MS / MR)
        ms = {n: sorted(MS * np.exp(-K.sizes(np.array([[min([b * lv + k * lx for b, k in o] + ([z[0] * lv + z[1] * lx + le] if z else []), default=99.) for o, z in r] for r in t])))) if t and t[0] else [] for n, t in P.tt.items()}
        a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
        for n, z in ms.items():
            for w in z:
                if w < MR:
                    a -= 2 * np.array(SPLIT[n]) / (2 * np.pi) * np.log(MR / max(w, 91.19))
        r3 = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * lg
        for z, n in push:
            r3 = r3 - z / (2 * np.pi) * min(lg, n)
        r3 = K.strong(r3 - SC, E8, MR, MS)
        if min(w for z in ms.values() for w in z) > floor and (r3.max() - r3.min()) / 2 < best[0]:
            best = float((r3.max() - r3.min()) / 2), MR, r3.round(1).tolist(), {n: [f"{w:.0e}" for w in z] for n, z in ms.items()}
    return best


@functools.cache
def scalars(k):
    """push on 1/alpha of the scalars at their one-loop masses (stored by build_loop20), one Higgs and one breaker already counted"""
    p, g = place(k, 0, 0)
    out = np.zeros(3)
    for z in pickle.load(open(f"local/loop20/masses_{k}_0_8_0.pkl", "rb")):
        lab = np.round(g.all @ p.b[z["members"]].T).astype(int).T
        for y in lab[(lab >= 0).all(1)]:
            out += g.slopes(tuple(y))[:3] / 2 / (2 * np.pi) * np.log(5e17 / (np.sqrt(abs(z["m2"]) * .37) * 7.4e17))
    return out


def real(key="D20", x="0.17,0.3,0.6,1.0", sc="1"):
    SC = scalars(KEYS[key][0]) if int(sc) else np.zeros(3)
    print("push of the scalars", SC.round(2))
    for y in map(float, x.split(",")):
        b = spread2(point(key), y, SC=SC)
        print(f"{key} x {y}: miss {b[0]:.2f} MR {b[1]:.1e} 1/alpha {b[2]} masses {b[3]}", flush=True)


def doublets(P):
    """tree-level masses of the doublets as fields of one hand (rows: those that give mass to up quarks; columns: to down quarks), and least (b, n) of the one-loop mixing of any two"""
    p, H = P.p, P.higgs
    if not hasattr(P, "mu"):
        U, W = [h for h in H if p.br[h][6:].sum() < 0], [h for h in H if p.br[h][6:].sum() > 0]
        half, mu, mix = np.r_[np.zeros(6, int), 3, 3, 3], {}, {}
        for a in U:
            for b in W:
                q = p.b[a] - p.b[b]
                mu[a, b] = P.T.options(q - np.round(q @ P.c) / 2 * P.c, p.br[a] - p.br[b] + 2 * half)
        for a, b in itertools.combinations(H, 2):
            q, h = p.b[a] - p.b[b], p.br[a] - p.br[b]
            q = q - np.round(q @ P.c) / 2 * P.c
            mix[a, b] = None
            for k, L in enumerate(P.sums[:4]):
                z = [(u, r) for u, r in L if P.Lat.has(-P.row(q + u, h + r, k))]
                if z:
                    n = min(P.O.after(q + u, h + r, k + 1) for u, r in z)
                    mix[a, b] = k, 3 if n == 9 else int(n)
                    break
        P.mu = U, W, mu, mix
    return P.mu


def light(key="F20", x="0.3,0.6", v="5e-6", seeds="6", show_="1"):
    """the Higgs that stays light: doublets without a tree-level mass, mixed by one-loop masses of the size the rules allow (generic numbers), lowest combination; then the nine couplings with it"""
    P = point(key)
    U, W, mu, mix = doublets(P)
    H, v = P.higgs, float(v)
    if int(show_):
        print(key, "tree-level masses of the doublets, rows", U, "columns", W)
        for a in U:
            print("     ", a, [str(mu[a, b]).replace(" ", "") for b in W])
    sz = lambda z, y: 0. if z is None else v**z[0] * y**z[1]
    for y in map(float, x.split(",")):
        res = {m: [] for m in PAIR}
        for seed in range(int(seeds)):
            L = Real(key, y, v, seed)
            c = lambda: L.R.uniform(.5, 1.5) * L.R.choice([-1, 1])
            T = np.array([[c() * max((v**b * y**n for b, n in mu[a, w]), default=0.) for w in W] for a in U])
            u, s, vt = np.linalg.svd(T)
            s = np.r_[s, np.zeros(max(T.shape))]
            keep = [np.r_[u[:, i], np.zeros(len(W))] for i in range(len(U)) if s[i]**2 < ELL] + [np.r_[np.zeros(len(U)), vt[i]] for i in range(len(W)) if s[i]**2 < ELL]
            B_, idx = np.array(keep), {h: i for i, h in enumerate(U + W)}
            M2 = np.zeros((len(H), len(H)))
            for h in H:
                M2[idx[h], idx[h]] = c()
            for (a, b), z in mix.items():
                M2[idx[a], idx[b]] = M2[idx[b], idx[a]] = c() * sz(z, y)
            _e, V = np.linalg.eigh(B_ @ M2 @ B_.T)
            h = V[:, 0] @ B_
            w = {q: float(h[idx[q]]) for q in H if abs(h[idx[q]]) > 1e-12}
            out = {m: L.values(m, w) for m in PAIR}
            for m in PAIR:
                res[m].append(out[m])
            big = sorted(w, key=lambda q: -abs(w[q]))[:4]
            print(f"  x {y} seed {seed}: doublets left {len(keep)}; the light one", {q: round(w[q], 2) for q in big}, "|", " | ".join(f"{m} " + " ".join(f"{z:.0e}" for z in out[m]) for m in PAIR), flush=True)


def redo(k, x="0.3,0.6", first="0", last="1000", target="1.0"):
    """the sets of fewer(), one of each (kind, number of breakers, number of large ones, powers), with the inherited rule: forces; for the ones under TARGET the nine couplings of the best Higgs (largest least coupling)"""
    k = int(k)
    KEYS[f"list{k}"] = (k, 0, 0, None)
    _names, out = pickle.load(open(K.D + f"few_{k}_0.pkl", "rb"))
    _n, pts = pickle.load(open(K.D + f"every_{k}_0_0_3_0.pkl", "rb"))
    p = place(k, 0, 0)[0]
    rep, SC = {}, scalars(k)
    for i, sub, _sig, l, _c, o, _m, b in sorted(out, key=lambda z: (z[7], z[3], -len(pts[z[0]][0]), z[0], z[1])):
        rep.setdefault((l, len(sub), len(pts[i][0])), (i, sub, b))
    print("content", k, "representatives", len(rep), flush=True)
    for (l, _a, _b), (i, sub, b) in list(rep.items())[int(first):int(last)]:
        P = Point(f"list{k}", (pts[i][0], list(sub), l))
        for y in map(float, x.split(",")):
            z = spread2(P, y, SC=SC)
            print(l, "point", i, "on", len(P.on), "small", list(sub), f"x {y}: miss {z[0]:.2f} MR {z[1]:.0e} d {z[3].get('d', [])[:4]}", flush=True)
            if z[0] < float(target):
                NOW["now"] = P
                L = Real("now", y, z[1] / MS, 0)
                R = {H: [L.values(m, {H: 1.}) for m in PAIR] for H in P.higgs if p.br[H][6:].sum() < 0}
                for H, r in sorted(R.items(), key=lambda q: -min(map(min, q[1])))[:2]:
                    print("      Higgs", H, " | ".join(f"{m} " + " ".join(f"{q:.0e}" for q in w) for m, w in zip(PAIR, r, strict=True)), flush=True)


def who(key="P42", x="0.6", v="6e-5", seeds="6", only="246,254,327,373,384,408,419"):
    """does b go with t and tau with b: |V_tb|, |V_cs|, |V_us| at the scale MR and the quotients of down quarks and leptons, median and range over the seeds"""
    y = float(x)
    L = [Real(key, y, float(v), s) for s in range(int(seeds))]
    for H in map(int, only.split(",")):
        R = []
        for l in L:
            A, B_, E = (l.yukawa(m, {H: 1.}) for m in PAIR)
            (ua, sa, _), (ub, sb, _), (_u, se, _) = (l.mp.svd_r(z) for z in (A, B_, E))
            V = ua.T * ub                                                    # both kinds ordered from heavy to light
            R.append([abs(float(V[0, 0])), abs(float(V[1, 1])), abs(float(V[2, 1])), *(float(sb[i] / se[i]) for i in range(3)), float(sa[1] / sa[0]), float(sb[0] / sa[0])])
        R = np.array(R)
        print(f"{key} x {y} Higgs {H}:", " | ".join(f"{n} {np.median(c):.2g} ({c.min():.1g} to {c.max():.1g})" for n, c in zip(("V_tb", "V_cs", "V_us", "b/tau", "s/mu", "d/e", "c/t", "b/t"), R.T, strict=True)), flush=True)


if __name__ == "__main__":
    dict(rule=rule, table=table, rank=rank, charge=charge, sift=sift, fewer=fewer, forces=forces, decay=decay, neutral=neutral, hierarchy=hierarchy, level=level, miss=miss, again=again, truth=truth, real=real, light=light, redo=redo, who=who)[sys.argv[1]](*sys.argv[2:])
