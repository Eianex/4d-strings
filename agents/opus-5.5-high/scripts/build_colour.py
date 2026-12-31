# ruff: noqa: B007, B023, E501, E731, E741, N803, N806, UP031
r"""build-colour: least orders with the whole rule of the right side, and the coloured matter that the forces ask for (report build-colour.md)

Right side in the shift form of the turn (1,1,2)/6: every vertex is an exponential with a weight k of E6.  A term of n + 3 fields needs m_i = H_i - 1 changes of picture in plane i.
Each one adds to the sum of k one root of E6 with height 1 mod 6 (planes 1 and 2: 14 roots) or -2 mod 6 (plane 3: 13).  The total must be zero.  Necessary condition.
"""
import collections
import itertools
import sys

import build_eight as E
import numpy as np
from sixth_susy_engine import ST

C = collections.Counter


def steps():
    z = ST.Lx.R
    h = np.round(6 * z @ ST.x).astype(int)
    return z[h % 6 == 1], z[h % 6 == 4]


STEP = steps()
WK = np.random.default_rng(7).integers(1, 2**40, 8) * 2 + 1
WP = np.random.default_rng(1).integers(1, 2**40, 33) * 2 + 1
kint = lambda k: np.round(72 * np.asarray(k)).astype(np.int64)
_reach = {}


def reach(m, n):
    """hashes of all sums of m roots of planes 1, 2 and n of plane 3"""
    if (m, n) not in _reach:
        z = np.zeros(1, np.int64)
        for s, q in ((STEP[0], m), (STEP[1], n)):
            for _ in range(q):
                z = np.unique((z[:, None] + (kint(s) @ WK)[None]).ravel())
        _reach[m, n] = z
    return _reach[m, n]


class Terms:
    """least number of neutral values in front of a product; same calls as in build_eight"""
    def __init__(self, M, on, most=4, right=True):
        s = M.s
        self.most, self.right = most, right
        H = np.round(6 * s.h).astype(np.int64)
        K = np.array([np.r_[k, np.zeros(8 - len(k))] for k in s.k])
        self.P, self.K = M.pp @ WP, kint(K) @ WK
        self.S = np.c_[s.a, s.b, H].astype(np.int64)
        self.lab = np.c_[M.pp, s.a, s.b, H]
        z = np.unique(np.c_[self.P[on], self.K[on], self.S[on]], axis=0)
        self.one = z[np.argsort(z[:, 0], kind="stable")]
        i, j = np.triu_indices(len(z))
        two = np.unique(z[i] + z[j], axis=0)
        self.two = two[np.argsort(two[:, 0], kind="stable")]
        self.memo = {}

    def good(self, T):
        """rows = total (P, K, a, b, H1, H2, H3) with P = 0 already"""
        H = T[:, 4:]
        T = T[(T[:, 2] % 6 == 0) & (T[:, 3] % 2 == 0) & (H % 6 == 0).all(1) & (H >= 6).all(1)]
        if not len(T) or not self.right:
            return len(T) > 0
        m = T[:, 4:] // 6 - 1
        q = m[:, 0] + m[:, 1], m[:, 2]
        return any(np.isin(-T[(q[0] == a) & (q[1] == b), 1], reach(int(a), int(b))).any() for a, b in set(zip(*(x.tolist() for x in q), strict=True)))

    def pairs(self, z, A, B):
        """totals z + a + b with charge zero"""
        need = -z[0] - A[:, 0]
        lo, hi = np.searchsorted(B[:, 0], need, "left"), np.searchsorted(B[:, 0], need, "right")
        i = np.repeat(np.arange(len(A)), hi - lo)
        j = np.concatenate([np.arange(a, b) for a, b in zip(lo, hi, strict=True) if b > a]) if len(i) else i
        return z + A[i] + B[j]

    def least(self, *f):
        f = list(f)
        z = np.r_[self.P[f].sum(), self.K[f].sum(), self.S[f].sum(0)]
        k0 = z.tobytes()
        if k0 not in self.memo:
            self.memo[k0] = self._least(z)
        return self.memo[k0]

    def _least(self, z):
        if z[0] == 0 and self.good(z[None]):
            return 0
        zero = np.zeros((1, 7), np.int64)
        for n, (A, B) in enumerate(((zero, self.one), (zero, self.two), (self.one, self.two), (self.two, self.two)), 1):
            if n > self.most:
                break
            t = self.pairs(z, A, B)
            if len(t) and self.good(t):
                return n
        return 9


def check(path, *row):
    """the rule against exact statements: cubic terms, phase of the turn, and how many two-field masses it keeps"""
    s, R = E.load(path, *row)
    M = E.Model(s, R[0])
    print("roots per change of picture", [len(z) for z in STEP])
    on = M.flat(M.at["N"])
    A, B = E.Terms(M, on, 4), Terms(M, on, 4, right=False)
    T = Terms(M, on, 4)
    x = ST.x[:8]
    K = np.array([np.r_[k, np.zeros(8 - len(k))] for k in s.k])
    c, bad, tot, kept = C(), 0, 0, 0
    for a, b in (("Q", "~Q"), ("u", "~u"), ("d", "~d"), ("~L", "L")):
        for i, j in itertools.product(M.at[a], M.at[b]):
            c[A.least(i, j), B.least(i, j), T.least(i, j)] += 1
            z = np.r_[T.P[[i, j]].sum(), T.K[[i, j]].sum(), T.S[[i, j]].sum(0)]
            t = T.pairs(z, np.zeros((1, 7), np.int64), T.two)
            H = t[:, 4:]
            t = t[(t[:, 2] % 6 == 0) & (t[:, 3] % 2 == 0) & (H % 6 == 0).all(1) & (H >= 6).all(1)]
            tot += len(t)
            kept += sum(T.good(q[None]) for q in t)
    print("masses: (old counter, new without the right rule, new with it): times", dict(sorted(c.items())))
    print("two-field masses by charges and H", tot, "kept by the right rule", kept)
    # phase of the turn on random-free sample: all triples (i, j, neutral) with charges and H allowed
    for i, j in itertools.product(M.at["Q"], M.at["~Q"]):
        for q in itertools.combinations_with_replacement(on, 2):
            f = [i, j, *q]
            if (M.pp[f].sum(0) == 0).all() and s.a[f].sum() % 6 == 0 and s.b[f].sum() % 2 == 0:
                H = np.round(6 * s.h[f].sum(0)).astype(int)
                if (H % 6 == 0).all() and (H >= 6).all():
                    m = H // 6 - 1
                    v = 6 * K[f].sum(0) @ x + m[0] + m[1] - 2 * m[2]
                    bad += abs(v / 6 - round(v / 6)) > 1e-6
                    c["phase"] += 1
    print("phase of the turn: products", c["phase"], "not whole", bad)
    for nm, k3 in E.PROD.items():
        print("  ", nm, "old", dict(sorted(C(A.least(*f) for f in itertools.product(*[M.at[z] for z in k3])).items())), "new", dict(sorted(C(T.least(*f) for f in itertools.product(*[M.at[z] for z in k3])).items())), flush=True)


FIT = {"d": (1, 0, .4), "u": (1, 0, 1.6), "e": (0, 0, 1.2), "Q": (2, 3, .2), "L": (0, 1, .6), "8": (3, 0, 0), "R3": (0, 0, 1.2)}


def forces(y, x, v, extra, weak=0, brake=5):
    """1/alpha of colour, weak, Y / (5/3) at the string (arrays); v = SU(4) x SU(2)_R breaks; extra = [(b, mass)], with all members of the extra matter in the list, above v too"""
    W, L = 2 * np.pi, np.log
    m = E.K0 * np.sqrt(y) * np.exp(-W * y / 6) * x ** (brake / 6)
    p = [8.47 + 7 / W * L(m / 91.2) + 3 / W * L(E.MS / m), 29.57 + 19 / 6 / W * L(m / 91.2) - 1 / W * L(E.MS / m), 59.0 - 4.1 / W * L(m / 91.2) - 6.6 / W * L(E.MS / m)]
    v8 = np.clip((2 * m * E.MP**2 / 6 / x) ** (1 / 3), m, E.MS)
    p[1] = p[1] - weak / 2 * L(E.MS / v8) / W
    p[2] = p[2] - .3 * (16 - weak) * L(E.MS / v8) / W
    p[0], p[2] = p[0] + 2 / W * L(E.MS / v), p[2] + 5.6 / W * L(E.MS / v)             # broken forces, and the breaking pair without its triplet
    p[0], p[2] = p[0] - 1 / W * L(E.MS / v), p[2] - .4 / W * L(E.MS / v)                 # its triplet, at v
    for b, M in extra:
        M = np.maximum(M, m)
        for q in range(3):
            p[q] = p[q] - b[q] / W * L(E.MS / M)
    return p, m, v8


def hand():
    """which matter closes the gap: least half spread over the mass M of the extra pairs, 1/alpha and v; everything else at the string, x = 0.2"""
    y, M, v = np.meshgrid(np.arange(14, 34, .1), np.geomspace(1e3, E.MS, 80), np.geomspace(1e9, .2 * E.MS, 45), indexing="ij")
    for weak in (0, 16):
        for nm in (["8"], ["R3"], *map(list, ("dddd", "d" * 6, "d" * 8, "", "d", "dd", "ddd", "u", "uu", "Q", "e", "L", "Qd", "Qdd", "ud", "uQ", "udQ", "ude", "dL", "ddL", "dddLL", "ddddLL", "uedd"))):
            p, m, _ = forces(y, .2, v, [(FIT[c], M) for c in nm], weak)
            z = np.stack([*p, y])
            h = np.ptp(z, axis=0) / 2
            i = np.unravel_index(np.argmin(h), h.shape)
            hv = np.where(v > .9 * .2 * E.MS, h, 99)
            j = np.unravel_index(np.argmin(hv), h.shape)
            ok = M[h < .5]
            print("weak eights", weak, "extra", "".join(nm) or "none", "| miss %.2f M %.0e v %.0e m %.0e 1/alpha %s brake %.1f" % (h[i], max(M[i], m[i]), v[i], m[i], np.round(z[:3, *i], 1).tolist(), y[i]), "| SU(4) broken at x M_s: miss %.2f M %.0e m %.0e" % (hv[j], max(M[j], m[j]), m[j]), "| within 0.5 for M", ["%.0e" % q for q in (ok.min(), ok.max())] if len(ok) else None)


def visible(M, on):
    """roots of the visible forces: the ones the values leave, and the kinds of the broken pairs"""
    s = M.s
    r = B1(s)
    left = r[(np.abs(r @ s.p[on].T) < 1e-6).all(1)] if len(on) else r
    lab = lambda z: tuple(np.round(z @ M.S.T).astype(int).tolist())
    e = np.array([(1, 0, 0, 0), (-1, 1, 0, 0), (0, -1, 1, 0), (0, 0, -1, 1), (0, 0, 0, -1)])
    top = {"Q": e[0] + e[3], "u": e[1] + e[2], "e": e[3] + e[4], "d": -e[0], "L": -e[4]}
    top = {tuple(v.tolist()): z for z, v in top.items()}
    return len(left), C(top[lab(x)] for x in r if lab(x) in top), sum(lab(x) == (0, 0, 0, 0) for x in r)


def B1(s):
    """all roots of the first block kept by V and W"""
    import build_noexo_string as N
    r = N.R[N.whole(N.R @ s.v) & N.whole(N.R @ s.W)]
    return r[np.abs(r[:, 12:]).max(1) < 1e-6]


def anyorder(M, on, z, most=14):
    """least order by charges, sectors and whole H at any number of fields (integer programme), or 99 when no product exists at all.  z = fields"""
    from scipy.optimize import LinearConstraint, milp
    s = M.s
    m = len(on)
    H = np.round(6 * s.h).astype(float)
    P = M.pp[on].T.astype(float)
    keep = np.flatnonzero(np.abs(M.pp[list(on) + list(z)]).any(0))
    # unknown: n_i, wraps of a, b, and the whole H of each plane (>= 1)
    A = np.zeros((len(keep) + 5, m + 5))
    A[: len(keep), :m] = P[keep]
    A[len(keep), :m], A[len(keep), m] = s.a[on], -6
    A[len(keep) + 1, :m], A[len(keep) + 1, m + 1] = s.b[on], -2
    for q in range(3):
        A[len(keep) + 2 + q, :m], A[len(keep) + 2 + q, m + 2 + q] = H[on, q], -6
    b = -np.r_[M.pp[list(z)].sum(0)[keep], s.a[list(z)].sum(), s.b[list(z)].sum(), H[list(z)].sum(0)]
    from scipy.optimize import Bounds
    r = milp(np.r_[np.ones(m), np.zeros(5)], constraints=LinearConstraint(A, b, b), integrality=np.ones(m + 5), bounds=Bounds(np.r_[np.zeros(m + 2), np.ones(3)], np.r_[np.full(m, most), np.full(5, 200)]), options={"time_limit": 5})
    return round(r.fun) if r.success else (98 if r.status == 1 else 99)


def table(M, T, on, odd, eaten):
    """pairs of each kind and parity by least order: {(kind, 'odd' or 'even'): [orders]}; the pairs eaten by the broken forces count as order one"""
    from scipy.optimize import linear_sum_assignment
    out = {}
    for z in "QuedL":
        for par in (0, 1):
            X, Y = [i for i in M.at[z] if odd[i] == par], [i for i in M.at["~" + z] if odd[i] == par]
            if not X or not Y:
                continue
            o = np.array(E.orders(T, X, Y))
            c = np.where(o == 9, 30, o)
            i, j = linear_sum_assignment(c)
            v = sorted(int(o[a, b]) for a, b in zip(i, j, strict=True))
            out[z, "odd" if par else "even"] = v
    lost = {}
    for z, k in eaten.items():
        for _ in range(k):
            q = max((w for w in out if w[0] == z and out[w]), key=lambda w: (w[1] == "even", max(out[w])), default=None)
            if q:
                out[q].remove(max(out[q]))
                lost[z] = lost.get(z, 0) + 1
    higgs = out.get(("L", "even"), [])
    if higgs:
        out["Higgs"] = [higgs.pop()]
    return out, lost


def miss(tab, eaten, weak, loop, brake, far=5, show=False):
    """least half spread over 1/alpha and x with every mass M_s x^n; order 9 weighs x^far (far = None: as the superpartners)"""
    W, L = 2 * np.pi, np.log
    y, x = np.meshgrid(np.arange(10, 34, .1), np.geomspace(.1, .7, 60), indexing="ij")
    ex = []
    m = E.K0 * np.sqrt(y) * np.exp(-W * y / 6) * x ** (brake / 6)
    for k, v in tab.items():
        if k != "Higgs":
            ex += [(FIT[k[0]], m if n == 9 and far is None else E.MS * x ** (far if n == 9 else n)) for n in v]
    p = [8.47 + 7 / W * L(m / 91.2) + 3 / W * L(E.MS / m), 29.57 + 19 / 6 / W * L(m / 91.2) - 1 / W * L(E.MS / m), 59.0 - 4.1 / W * L(m / 91.2) - 6.6 / W * L(E.MS / m)]
    v8 = np.clip((2 * m * E.MP**2 / 6 / x) ** (1 / 3), m, E.MS)
    p[1], p[2] = p[1] - weak / 2 * L(E.MS / v8) / W, p[2] - .3 * (16 - weak) * L(E.MS / v8) / W
    for z, k in eaten.items():
        ex.append((tuple(-2 * k * c for c in FIT[z]), E.MS * x))              # -3 of the broken forces, +1 of the pair they eat
    for b, q in ex:
        q = np.maximum(q, m)
        for c in range(3):
            p[c] = p[c] - b[c] / W * L(E.MS / q)
    z = np.stack([*p, y])
    h = np.ptp(z, axis=0) / 2
    h[x**2 < 4 * np.pi / y * (E.MP / E.MS) ** 2 / (192 * np.pi**2) * loop] = 99
    i = np.unravel_index(np.argmin(h), h.shape)
    return round(float(h[i]), 2), dict(x=round(float(x[i]), 2), brake=round(float(y[i]), 1), forces=np.round(z[:3, *i], 1).tolist(), m="%.0e" % m[i])


def pick(path, first="0", last="999", least="10", secs="600"):
    """every distinct rule of a string: values on, what is left, masses by order, light Higgs and top, miss"""
    import time

    import build_noexo_string as N
    t0 = time.time()
    for q, (_, r, V, W) in enumerate(N.rows(path)):
        if not int(first) <= q < int(last):
            continue
        s, R = E.load(path, *r)
        if "A7" not in [n for n, _, w in s.G if w == 2]:
            continue
        for rd in R:
            M = E.Model(s, rd)
            weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
            lr, seen = E.rules(M)[2], {}
            for odd, on, k in lr:
                if k < int(least):
                    continue
                n, broken, _ = visible(M, on)
                left = n - 8
                seen.setdefault((11 - k, left, tuple(int(odd[M.at[z]].sum()) for z in "QuedL"), len(on), round(E.loop_size(M, on), 2)), []).append((odd, on, broken))
            print("##", q, r, V, "+".join(sorted(f"{n}@{w}" for n, _, w in s.G)), "weak eights", weak, "| fields", {z: M.n[z] for z in ("Q", "~Q", "u", "~u", "e", "~e", "d", "~d", "L", "~L", "N")}, "| rules", len(lr), "distinct", len(seen), flush=True)
            for (u1, left, od, no, loop), v in sorted(seen.items(), key=lambda w: w[0]):
                if left > 0 and u1 == 0:
                    pass
                odd, on, broken = v[0]
                eaten = dict(broken) if not left else {}
                T = Terms(M, on, 4)
                lam, pf = E.braking(M, T)[1]
                tab, lost = table(M, T, on, odd, eaten)
                lt = E.light_top(M, T, odd)
                a, b = (miss(tab, eaten, weak, loop, min(lam, 9) + min(pf, 5), f) for f in (5, None))
                print("  left U(1)", u1, "roots beyond ours", left, "| odd Q u e d L", od, "on", no, "loop n", loop, "times", len(v), "| brake", (lam, pf), "| eaten", eaten, lost, "| light top", (float(lt[0]), float(lt[1])), "| masses", {"".join(k) if k == "Higgs" else k[0] + " " + k[1]: w for k, w in tab.items()}, "| miss, never = x^5:", a, "| never = superpartners:", b, flush=True)
            if time.time() - t0 > float(secs):
                print("clock")
                return


def one(path, q, reading, no, loop, show="1"):
    """one rule in full: which masses and proton terms exist at any order"""
    import build_noexo_string as N
    q = int(q)
    _, r, V, W = next(w for i, w in enumerate(N.rows(path)) if i == q)
    s, R = E.load(path, *r)
    M = E.Model(s, R[int(reading)])
    odd, on, k = next(w for w in E.rules(M)[2] if len(w[1]) == int(no) and abs(E.loop_size(M, w[1]) - float(loop)) < .02 and w[2] >= 10)
    T = Terms(M, on, 4)
    memo = {}

    def order(*f):
        n = T.least(*f)
        if n < 9:
            return n
        key = T.P[list(f)].sum(), tuple(T.S[list(f)].sum(0))
        if key not in memo:
            memo[key] = anyorder(M, on, f)
        return memo[key]
    print("orders to four with every rule; beyond, least order by charges, sectors and planes; 99 = never")
    for z in "QuedL":
        for par in (0, 1):
            X, Y = [i for i in M.at[z] if odd[i] == par], [i for i in M.at["~" + z] if odd[i] == par]
            if X and Y:
                print("  ", z, "odd" if par else "even", [[order(i, j) for j in Y] for i in X], flush=True)
    r_ = M.S[0] + M.S[1]
    H8 = np.round(6 * s.h).astype(int)

    def turn(i, sg, z):
        return next(j for j in M.at[z] if s.a[j] == s.a[i] and np.abs(s.p[j] - s.p[i] - sg * r_).max() < 1e-6 and (H8[j] == H8[i]).all() and T.K[j] == T.K[i])
    o = lambda z: [i for i in M.at[z] if odd[i]]
    e = lambda z: [i for i in M.at[z] if not odd[i]]
    print("  proton terms through each even triplet, all families: least order")
    print("   triplet by triplet: Q Q ~D", [[[order(i, j, turn(g, -1, "~d3")) for j in o("Q2")] for i in o("Q")] for g in e("~d")], "u e ~D", [[[order(i, j, g) for j in o("e")] for i in o("u")] for g in e("~d")])
    print("   Q Q ~D", [min(order(i, j, turn(g, -1, "~d3")) for i in o("Q") for j in o("Q2")) for g in e("~d")])
    print("   u e ~D", [min(order(i, j, g) for i in o("u") for j in o("e")) for g in e("~d")])
    print("   Q L D ", [min(order(i, j, h) for i in o("Q") for j in o("L4")) for h in e("d")])
    print("   u d D ", [min(order(i, j, turn(h, 1, "d3")) for i in o("u") for j in o("d2")) for h in e("d")])
    print("   u d d ", min(order(i, j, h) for i in o("u") for j in o("d2") for h in o("d3")), flush=True)
    for h in e("~L"):
        print("  H_u", int(h), "with H_d", [order(h, j) for j in e("L")], "| Q u H_u", [[order(i, j, h) for j in o("u")] for i in o("Q")], flush=True)


def member(rows, mods, v):
    """is v an integer combination of the rows (last columns modulo mods)?  Echelon form over the integers"""
    k = len(mods)
    A = np.vstack([rows, np.c_[np.zeros((k, rows.shape[1] - k), int), np.diag(mods)]])
    b = E.basis(A)
    r = [int(x) for x in v]
    for q in b:
        c = next(i for i, x in enumerate(q) if x)
        if r[c] % q[c]:
            return False
        f = r[c] // q[c]
        r = [x - f * y for x, y in zip(r, q, strict=True)]
    return not any(r)


def guard(path, q, reading, no, loop):
    """what protects the even triplets.  1: do the values pay the charge with any integers (then no discrete charge is left)?  2: with positive numbers (linear programme; if not, the sign of the values protects, at every order)?
    3: least number of values and conjugate values in front of the mass that superpartner breaking gives, m x^k"""
    import build_noexo_string as N
    from scipy.optimize import Bounds, LinearConstraint, milp
    _, r, V, W = next(w for i, w in enumerate(N.rows(path)) if i == int(q))
    s, R = E.load(path, *r)
    M = E.Model(s, R[int(reading)])
    odd, on, k = next(w for w in E.rules(M)[2] if len(w[1]) == int(no) and abs(E.loop_size(M, w[1]) - float(loop)) < .02 and w[2] >= 10)
    H = np.round(6 * s.h).astype(int)
    full = np.c_[M.pp, s.a, s.b, H]
    P, m = M.s.p[on], len(on)
    for z in "duL":
        X, Y = [i for i in M.at[z] if not odd[i]], [i for i in M.at["~" + z] if not odd[i]]
        a, b, c = [], [], []
        for i in X:
            for j in Y:
                a.append(member(full[on], [6, 2, 6, 6, 6], full[i] + full[j]))
                g = E.linprog(np.ones(m), A_eq=P.T, b_eq=-(s.p[i] + s.p[j]), bounds=[(0, None)] * m, method="highs")
                b.append(g.status == 0)
                w = milp(np.ones(2 * m), constraints=LinearConstraint(np.c_[72 * P.T, -72 * P.T].round(), -(full[i] + full[j])[:33], -(full[i] + full[j])[:33]), integrality=np.ones(2 * m), bounds=Bounds(0, 6), options={"time_limit": 4})
                c.append(round(w.fun) if w.success else None)
        f = lambda v: np.array(v, object).reshape(len(X), len(Y)).tolist()
        print("  even", z, "| paid by integers", f(a), "| paid by positive numbers", f(b), "| least number of values and conjugates", f(c), flush=True)


def odd_light(path, q, reading, no, loop, secs="110"):
    """switch values off, kind by kind (equal charges together), keeping D = 0 and SU(4) x SU(2)_R broken, so that ODD triplets lose their mass term; the best step by the miss is taken, until none helps.
    Odd triplets without a mass term weigh as the superpartners; everything else with none to four values weighs M_s x^5 (favourable to nothing: it is only a mark)"""
    import time

    import build_noexo_string as N
    t0 = time.time()
    _, r, V, W = next(w for i, w in enumerate(N.rows(path)) if i == int(q))
    s, R = E.load(path, *r)
    M = E.Model(s, R[int(reading)])
    weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
    odd, on, k = next(w for w in E.rules(M)[2] if len(w[1]) == int(no) and abs(E.loop_size(M, w[1]) - float(loop)) < .02 and w[2] >= 10)
    key = lambda i: tuple(M.pp[i])

    def judge(v):
        n, broken, _ = visible(M, v)
        if n != 8:
            return None
        T = Terms(M, v, 4)
        tab, _ = table(M, T, v, odd, dict(broken))
        L = {}
        for a, w in tab.items():
            L[a] = [E_ if not (E_ == 9 and a != ("d", "odd")) else 5 for E_ in w] if a != "Higgs" else w
        lam, pf = E.braking(M, T)[1]
        m = miss(L, dict(broken), weak, E.loop_size(M, v), min(lam, 9) + min(pf, 5), None)
        return m[0], len(v), int(np.linalg.matrix_rank(s.p[v], tol=1e-6)), m[1], tab, (lam, pf), E.light_top(M, T, odd)
    now = judge(on)
    print("start", now, flush=True)
    while time.time() - t0 < float(secs):
        best = None
        for c in sorted({key(i) for i in on}):
            v = M.flat([i for i in on if key(i) != c])
            if not len(v) or time.time() - t0 > float(secs):
                continue
            w = judge(v)
            if w and max(w[5]) < 9 and (best is None or w[0] < best[0][0]):
                best = w, v
        if best is None or best[0][0] > now[0] - .02:
            break
        now, on = best
        print("step", now, flush=True)
    print("end after", round(time.time() - t0), "s: miss", now[0], "values", len(on), "odd triplets without mass", now[4].get(("d", "odd"), []).count(9))


def fate(M, v, odd):
    """for the values v: least order at any number of fields (99 = no product at all) of what the table calls 9, and the proton couplings of the even triplets and of the odd ones"""
    T = Terms(M, v, 4)
    far = lambda f: T.least(*f) if T.least(*f) < 9 else anyorder(M, v, f)
    for z, par in (("d", 0), ("d", 1), ("L", 0)):
        X, Y = [i for i in M.at[z] if odd[i] == par], [i for i in M.at["~" + z] if odd[i] == par]
        print("       mass", z, "odd " if par else "even", [[far((i, j)) for j in Y] for i in X])
    memo, r_, H8 = {}, M.S[0] + M.S[1], np.round(6 * M.s.h).astype(int)
    s = M.s

    def order(*f):
        key = T.P[list(f)].sum(), tuple(T.S[list(f)].sum(0))
        if key not in memo:
            memo[key] = far(f)
        return memo[key]

    def turn(i, sg, z):
        return next(j for j in M.at[z] if s.a[j] == s.a[i] and np.abs(s.p[j] - s.p[i] - sg * r_).max() < 1e-6 and (H8[j] == H8[i]).all() and T.K[j] == T.K[i])
    o = lambda z: [i for i in M.at[z] if odd[i]]
    for par in (0, 1):
        Y, X = [i for i in M.at["~d"] if odd[i] == par], [i for i in M.at["d"] if odd[i] == par]
        print("       proton, triplets", "odd " if par else "even", "| Q Q ~D", [min(order(i, j, turn(g, -1, "~d3")) for i in o("Q") for j in o("Q2")) for g in Y], "| u e ~D", [min(order(i, j, g) for i in o("u") for j in o("e")) for g in Y],
              "| Q L D", [min(order(i, j, h) for i in o("Q") for j in o("L4")) for h in X], "| u d D", [min(order(i, j, turn(h, 1, "d3")) for i in o("u") for j in o("d2")) for h in X], flush=True)
    e = [i for i in M.at["~L"] if not odd[i]]
    print("       Q u H_u", [min(order(i, j, h) for i in o("Q") for j in o("u")) for h in e], flush=True)
    one_ = type("T", (), dict(least=lambda self, *f: min(order(*f), 40) / 10))()                        # tenths: braking() stops at nine
    print("       28.8bar.8bar for two pairs of eights, and 28^4 (40 or more: never)", [round(10 * w) for w in E.braking(M, one_)[1]], flush=True)


def sign(path, q, reading, want="3", first="0", secs="110", brake="1", heavy="1", show="1", higgs="0", only="0"):
    """exact question, by an integer programme for every distinct rule: is there a subset of the even values, with D = 0 and an even breaker on, and a charge Q >= 0 on all of them, such that Q > 0 on the mass of WANT odd partners ~d with every odd d?
    Then those odd triplets have no mass term at any order.  The largest subset is kept; the table and the miss follow.
    brake = 1: Q may not forbid 28.8bar.8bar for two pairs of eights nor 28^4.  heavy = 1: Q may not forbid the masses of all even triplets together, nor of the even Q.
    heavy = 2: with higgs = 1, nor of the even doublets left when H_u and one L are taken out (one choice of L after the other).
    higgs = 1: Q also forbids the mass of one even H_u with every even H_d, and allows its top (first order, or one value)"""
    import time

    import build_noexo_string as N
    from scipy.optimize import Bounds, LinearConstraint, milp
    t0 = time.time()
    _, r, V, W = next(w for i, w in enumerate(N.rows(path)) if i == int(q))
    s, R = E.load(path, *r)
    M = E.Model(s, R[int(reading)])
    weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
    NN = M.at["N"]
    Y0 = E.null_y(M.S)
    g = np.vstack([w for n, w, l in s.G if l == 1 and np.abs(w @ Y0).max() > 1e-6])
    nu = set(NN[(np.abs(s.p[NN] @ g.T) > 1e-6).any(1)].tolist())
    hw = M.G8
    ones = [i for i in range(len(s.p)) if s.b[i] == 0 and (np.abs(s.p[i] @ hw.T) > 1e-6).any()]
    proj = np.eye(33) - np.linalg.pinv(hw) @ hw
    k28 = {(int(s.a[i]), *np.round(72 * s.p[i] @ proj).astype(int).tolist()) for i in ones}
    k8 = sorted({(int(s.a[i]), *np.round(72 * s.p[i] @ proj).astype(int).tolist()) for i in np.flatnonzero(s.b == 1)})
    big, eig = np.array([v[1:] for v in k28]) / 72, np.array([v[1:] for v in k8]) / 72
    pay = [[big[0] + eig[i] + eig[j] for i, j in w] + [4 * big[0]] for w in (((0, 3), (1, 2)), ((0, 1), (2, 3)), ((0, 2), (1, 3)))]
    seen = set()
    U = np.linalg.svd(s.p[NN], full_matrices=False)
    U = U[2][U[1] > 1e-6]                                                    # directions that the neutral values see
    for no, (odd, on, k) in enumerate(E.rules(M)[2]):
        X, Yd = [i for i in M.at["d"] if odd[i]], [i for i in M.at["~d"] if odd[i]]
        mark = tuple(sorted(tuple(M.pp[i]) for i in X)), tuple(sorted(tuple(M.pp[i]) for i in NN[~odd[NN]]))
        if no < int(first) or (int(only) and no > int(first)) or mark in seen or len(Yd) < int(want):
            continue
        seen.add(mark)
        on = NN[~odd[NN]]
        br = [a for a, i in enumerate(on) if int(i) in nu]
        if not br:
            continue
        m, d = len(on), len(U)
        P = s.p[on]
        found = []
        light = [None]
        if int(higgs):
            F = Terms(M, M.flat(on), 1)
            light = {}
            for h in M.at["~L"]:
                if not odd[h]:
                    for i, j in itertools.product([i for i in M.at["Q"] if odd[i]], [j for j in M.at["u"] if odd[j]]):
                        n = F.least(i, j, h)
                        if n < 2:
                            light.setdefault((tuple(M.pp[h]), tuple(M.pp[[i, j, h]].sum(0))), (n, h, i, j))
            light = sorted(light.values(), key=lambda w: w[0])
            if int(heavy) == 2:
                rest = {tuple(M.pp[l]): l for l in M.at["L"] if not odd[l]}
                light = [(n, h, i, j, l) for n, h, i, j in light for l in rest.values()]
        for Ys, terms, hl in itertools.product(itertools.combinations(Yd, int(want)), (pay[:1] if int(higgs) else pay) if int(brake) else [[]], light):
            if time.time() - t0 > float(secs):
                print("clock at rule", no)
                return
            # unknowns: z (m, whole), n (m), Q (d)
            A, lo, hi = [], [], []
            A.append(np.c_[np.eye(m) * -8, np.zeros((m, m)), P @ U.T])                       # Q.p >= -8 (1 - z)
            lo.append(np.full(m, -8.))
            hi.append(np.full(m, np.inf))
            A.append(np.c_[np.eye(m) * -60, np.eye(m), np.zeros((m, d))])
            lo.append(np.full(m, -np.inf))
            hi.append(np.zeros(m))
            A.append(np.c_[np.zeros((33, m)), P.T, np.zeros((33, d))])
            lo.append(-M.t)
            hi.append(-M.t)
            Z = np.array([s.p[x] + s.p[y] for x in X for y in Ys])
            A.append(np.c_[np.zeros((len(Z), 2 * m)), Z @ U.T])
            lo.append(np.full(len(Z), .05))
            hi.append(np.full(len(Z), np.inf))
            if hl:
                z = np.array([s.p[hl[1]] + s.p[l] for l in M.at["L"] if not odd[l]])
                A.append(np.c_[np.zeros((len(z), 2 * m)), z @ U.T])
                lo.append(np.full(len(z), .05))
                hi.append(np.full(len(z), np.inf))
                A.append(np.r_[np.zeros(2 * m), U @ s.p[list(hl[1:4])].sum(0)][None])
                lo.append([-np.inf])
                hi.append([0.])
                if len(hl) == 5:
                    z = [l for n in ("L", "~L") for l in M.at[n] if not odd[l] and l not in (hl[1], hl[4])]
                    A.append(np.r_[np.zeros(2 * m), U @ s.p[z].sum(0)][None])
                    lo.append([-np.inf])
                    hi.append([0.])
            if terms:
                A.append(np.c_[np.zeros((len(terms), 2 * m)), np.array(terms) @ U.T])
                lo.append(np.full(len(terms), -np.inf))
                hi.append(np.zeros(len(terms)))
            if int(heavy):
                for z in "dQ":
                    x, y = [i for i in M.at[z] if not odd[i]], [i for i in M.at["~" + z] if not odd[i]]
                    if x and len(x) == len(y):
                        A.append(np.r_[np.zeros(2 * m), U @ s.p[[*x, *y]].sum(0)][None])
                        lo.append([-np.inf])
                        hi.append([0.])
            a = np.zeros(2 * m + d)
            a[[m + b for b in br]] = 1
            A.append(a[None])
            lo.append([.2])
            hi.append([np.inf])
            w = milp(np.r_[-np.ones(m), np.zeros(m + d)], constraints=LinearConstraint(np.vstack(A), np.concatenate(lo), np.concatenate(hi)), integrality=np.r_[np.ones(m), np.zeros(m + d)],
                     bounds=Bounds(np.r_[np.zeros(2 * m), np.full(d, -1.)], np.r_[np.ones(m), np.full(m, 60.), np.full(d, 1.)]), options={"time_limit": 6})
            if w.x is not None:
                found.append((round(-w.fun), on[w.x[:m] > .5]))
            elif w.status == 1:
                found.append((0, None))
        good = [f for f in found if f[1] is not None]
        print("rule", no, "odd d", len(X), "odd ~d", len(Yd), "even values", m, "| choices of", want, "partners:", len(found), "of", len(list(itertools.combinations(Yd, int(want)))) * ((1 if int(higgs) else 3) if int(brake) else 1) * len(light), "possible; undecided", sum(f[1] is None for f in found), flush=True)
        for n, v in sorted(good, key=lambda f: -f[0])[: int(show)]:
            v = M.flat(v)
            left, broken, _ = visible(M, v)
            T = Terms(M, v, 4)
            tab, lost = table(M, T, v, odd, dict(broken) if left == 8 else {})
            lam, pf = E.braking(M, T)[1]
            print("     values", len(v), "rank", int(np.linalg.matrix_rank(s.p[v], tol=1e-6)), "roots beyond ours", left - 8, "| masses", {"".join(k) if k == "Higgs" else k[0] + " " + k[1]: w for k, w in tab.items()}, "| brake", (lam, pf), "| top", E.light_top(M, T, odd), "| miss", miss(tab, dict(broken), weak, E.loop_size(M, v), min(lam, 9) + min(pf, 5), None), flush=True)
            if int(only):
                fate(M, v, odd)


if __name__ == "__main__":
    dict(check=check, hand=hand, pick=pick, one=one, guard=guard, odd_light=odd_light, sign=sign)[sys.argv[1]](*sys.argv[2:])
