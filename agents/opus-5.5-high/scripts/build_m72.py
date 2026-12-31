# ruff: noqa: E501, E741
"""build-m72: M72 against its seven colour triplet pairs  (report build-m72.md)

proton ROWS   : every exact matter parity: which extra d are even, first-order couplings of the triplets to two quarks and to a quark and a lepton, allowed ones to all orders with the even neutral fields on
order ROWS    : the parities that leave B - L: fewest neutral fields in every mass and in the couplings of the even triplets, with all even fields on and without those that give first-order masses
decay ROWS    : the same couplings family by family, with the exact charges of both sides up to three neutral fields
rule ROWS     : exact rule, all orders: whole-number span of the fields that are on
mass ROWS     : fewest fields in the masses of the pairs, exact charges of both sides, up to four
choose ROWS N K : large fields with D = 0 that leave the seven triplet pairs without mass up to N fields and give the bottom, the tau (K fields at most) and the u pair theirs
point ROWS W T rest proton : orders in the choice kept (ON)
lazy ROWS A B : the same with no triplet mass up to A fields and no Q L D and u e T up to B fields, products added as they appear
world ROWS    : ON, the answer of lazy 3 5: all masses, couplings and W, exact both sides
meet          : the three forces with those masses, x the only free number
bound ROWS    : least miss of the forces when the 43 pairs of charge 1/2 weigh as much as they can, against the size x
most ROWS A SECONDS parity|none B : two sizes of field: how many pairs of charge 1/2 can be heavy (up to B large fields) while no triplet pair is (up to A large fields)
guard ROWS P  : complete list of the rules of order P that forbid the mass of all seven triplet pairs
ROWS = data/build_pure8.txt of branch build-pure
"""
import collections
import itertools
import sys

import numpy as np

C = collections.Counter
V72 = (17, 0, 78, 54, 95, 1)


def load(path):
    import sixth_lattices_tests as T
    r = next(q for q in T.read(path) if q["V"] == V72 and abs(q["kY"] - 13 / 6) < 1e-3 and q["up"] and (q["xu"], q["xd"], q["xe"]) == (1, 4, 0))
    M = T.model("d4", r)
    names = [f"{n}:{i}" for i, (n, s) in enumerate(M.al) if i not in (M.ic, M.iw) and np.abs(M.P @ s.T).max() < 1e-6]
    return M, names


def comp(M, c, w, y):
    P = M.P
    return np.flatnonzero((np.round(P @ M.c.T) == c).all(1) & (np.round(P @ M.w[0]) == w) & (np.abs(6 * P @ M.Y - y) < 1e-3))


def proton(path):
    from sixth_susy_parity import Even, parities
    M, names = load(path)
    print("pure force", names, "fields", len(M.P), {k: len(v) for k, v in M.at.items()})
    E, X, Z = parities(M)
    # one component each; colours (1,0), (-1,1), (0,-1)
    col = [(1, 0), (-1, 1), (0, -1)]
    bar = [(-1, 0), (1, -1), (0, 1)]
    T = {a: comp(M, col[a], 0, -2) for a in range(3)}
    d = {a: comp(M, bar[a], 0, 2) for a in range(3)}
    Qu, Qd = ({a: comp(M, col[a], s, 1) for a in range(3)} for s in (1, -1))
    u = {a: comp(M, bar[a], 0, -4) for a in range(3)}
    e, Lu, Ld = M.at["e"], M.at["L+"], M.at["L-"]
    kinds = {"Q Q T": (Qu[0], Qd[1], T[2]), "u e T": (u[0], e, T[0]), "Q L D": (Qu[0], Ld, d[0]), "u d D": (u[0], d[1], d[2])}
    seen = set()
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = tuple(odd.tolist())
        if k in seen:
            continue
        seen.add(k)
        v = Even(M, odd, names)
        if not len(v.p) or not v.solvable():
            print("parity without D = 0")
            continue
        v.prepare()
        left = 22 - np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], v.p[v.i], M.al[int(names[0].split(":")[1])][1]]), tol=1e-6)
        print(f"parity: even neutral {int((~odd[M.at['N']]).sum())}, on {len(v.i)}, U(1) left {left};  triplets T even {int((~odd[T[0]]).sum())} of {len(T[0])}, D even {int((~odd[d[0]]).sum())} of {len(d[0])};  H_u even {int((~odd[M.at['Hu-']]).sum())} of {len(M.at['Hu-'])}, H_d even {int((~odd[Lu]).sum())} of {len(Lu)}")
        for nm, (A, B, D) in kinds.items():
            first = [(int(A[i]), int(B[j]), int(D[l])) for i, j, l in M.cubic(A, B, D)]
            par = C("".join("even"[0] if not odd[x] else "o" for x in t) for t in first)
            # matter fields odd, triplet even, all orders
            f = [(a, b, t) for a, b, t in itertools.product(A[odd[A]], B[odd[B]], D[~odd[D]])]
            if nm == "u d D":
                f = [x for x in f if x[1] != x[2]]
            ok = sum(v.ok(M.P[a] + M.P[b] + M.P[t]) for a, b, t in f)
            print(f"   {nm}: first order {len(first)} by parity {dict(par)}; with the triplet even and matter odd: to all orders {ok} of {len(f)}")


def words(v, q, most=12):
    """fewest fields that are on whose charges add to -q (left charges only: a lower bound of the order)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    k = tuple(np.round(360 * q).astype(int).tolist())
    if k in v.short:
        return v.short[k]
    v.short[k] = 99
    if v.ok(q):
        A = v.p[v.i]
        r = milp(np.ones(len(A)), constraints=[LinearConstraint(v.B @ A.T, -v.B @ q - 1e-6, -v.B @ q + 1e-6)], integrality=np.ones(len(A)), bounds=Bounds(0, most), options={"time_limit": 20})
        v.short[k] = int(round(r.fun)) if r.x is not None else 98
    return v.short[k]


def vacuum(M, names, odd, off):
    """fields that are on: even, not in off, D = 0"""
    from sixth_susy_parity import Even
    bad = odd.copy()
    bad[list(off)] = True
    v = Even(M, bad, names)
    if not len(v.p) or not v.solvable():
        return None
    v.prepare()
    v.short = {}
    _, w, B = np.linalg.svd(np.vstack([M.P]), full_matrices=False)
    v.B = B[:int((w > 1e-6).sum())]
    v.left = 22 - np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], v.p[v.i], M.al[int(names[0].split(":")[1])][1]]), tol=1e-6)
    return v


def first(M):
    """neutral fields that give a first-order mass to a triplet pair or a doublet pair without hypercharge"""
    a, out = M.at["N"], {}
    for nm, (A, B) in {"3(-2/6)": (comp(M, (1, 0), 0, -2), comp(M, (-1, 0), 0, 2)), "3(1/6)": (comp(M, (1, 0), 0, 1), comp(M, (-1, 0), 0, -1)), "2(0/6)": (comp(M, (0, 0), 1, 0), comp(M, (0, 0), -1, 0)), "3(4/6)": (comp(M, (1, 0), 0, 4), comp(M, (-1, 0), 0, -4))}.items():
        for _, _, l in M.cubic(A, B, a):
            out.setdefault(int(a[l]), set()).add(nm)
    return out


def order(path):
    from sixth_susy_parity import parities, species
    M, names = load(path)
    E, X, Z = parities(M)
    F = first(M)
    print("neutral fields with first-order masses:", {k: sorted(v) for k, v in F.items()})
    off0 = [k for k, v in F.items() if v - {"3(4/6)"}]
    seen = set()
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        k = tuple(odd[M.at["N"]].tolist())
        if k in seen or int((~odd[M.at["N"]]).sum()) < 80:
            continue
        seen.add(k)
        for nm, off in (("all even on", ()), ("without the first-order ones", off0)):
            v = vacuum(M, names, odd, off)
            if v is None:
                print(nm, "no D = 0")
                continue
            print(f"== even neutral {sum(~odd[M.at['N']])}, {nm}: on {len(v.i)}, U(1) left {v.left}", flush=True)
            for n, y, I, J in species(M):
                J = np.array([j for j in range(len(M.P)) if abs(6 * M.P[j] @ M.Y + y) < .02 and (np.round(M.P[j] @ M.c.T) == -np.round(M.P[I[0]] @ M.c.T)).all() and np.round(M.P[j] @ M.w[0]) == -np.round(M.P[I[0]] @ M.w[0])]) if len(I) else J
                if n == "(1,1)" and y != 6:
                    continue
                T = [[words(v, M.P[i] + M.P[j]) if odd[i] == odd[j] else 99 for j in J] for i in I]
                print("  mass", n, f"{y:g}/6", len(I), "x", len(J), "shortest per row, even rows then odd:", sorted(min(t) for t, i in zip(T, I, strict=True) if not odd[i]) if len(J) else "", sorted(min(t) for t, i in zip(T, I, strict=True) if odd[i]) if len(J) else "", flush=True)
            D, T = comp(M, (-1, 0), 0, 2), comp(M, (1, 0), 0, -2)
            Dc, Tc = comp(M, (0, 1), 0, 2), comp(M, (0, -1), 0, -2)
            same = lambda i, S: next(j for j in S if abs(M.w @ (M.P[i] - M.P[j])).max() < 1e-6 and abs((M.P[i] - M.P[j]) - np.linalg.pinv(M.c) @ M.c @ (M.P[i] - M.P[j])).max() < 1e-6 and abs(M.h[i] - M.h[j]).max() < 1e-6 and abs(M.k[i] - M.k[j]).max() < 1e-6)     # noqa: E731, B023
            d1 = comp(M, (1, -1), 0, 2)
            for t in D:
                if odd[t]:
                    continue
                c = same(t, Dc)
                ql = min(words(v, M.P[q] + M.P[l] + M.P[t]) for q in M.at["Q+"] for l in M.at["L-"] if odd[q] and odd[l])
                ud = min(words(v, M.P[a] + M.P[b] + M.P[c]) for a in M.at["u"] for b in d1 if odd[a] and odd[b])
                print(f"  even D {t} (T{M.K[t]}): shortest u d D {ud}, Q L D {ql}", flush=True)
            for t in T:
                if odd[t]:
                    continue
                c = same(t, Tc)
                qq = min(words(v, M.P[a] + M.P[b] + M.P[c]) for a in M.at["Q+"] for b in comp(M, (-1, 1), -1, 1) if odd[a] and odd[b])
                ue = min(words(v, M.P[a] + M.P[b] + M.P[t]) for a in M.at["u"] for b in M.at["e"] if odd[a] and odd[b])
                print(f"  even T {t} (T{M.K[t]}): shortest Q Q T {qq}, u e T {ue}", flush=True)


class Rule:
    """exact charges on both sides: sum p = 0 and sum (k, h) = (0, 1, 1, 1) minus n picture changes (root, +-e_a) without phase"""
    def __init__(self, M, on):
        from sixth_susy_engine import ST
        self.M, self.on = M, list(on)
        self.R = np.round(72 * np.c_[M.k, M.h]).astype(int)
        self.L = np.round(360 * M.P).astype(int)
        r = np.array([z for z in itertools.product((-1, 0, 1), repeat=8) if sum(map(abs, z)) == 2] + [z for z in itertools.product((-.5, .5), repeat=8) if sum(x < 0 for x in z) % 2 == 0])
        e = np.eye(8)                                                             # simple roots of the E6 of the right side
        d = np.array([(e[0] + e[7] - e[1:7].sum(0)) / 2, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(4)])
        r = r[np.abs(r - r @ np.linalg.pinv(d) @ d).max(1) < 1e-6]
        self.nroot, self.pic = len(r), []
        for b in r:
            for a in range(3):
                for sg in (1, -1):
                    t = b @ ST.x + sg * ST.s[1 + a]
                    if abs(t - round(t)) < 1e-6:
                        self.pic.append(tuple(np.round(72 * np.r_[b, sg * np.eye(3)[a]]).astype(int).tolist()))
        self.one = set(self.pic)
        self.two = {tuple(x + y for x, y in zip(a, b, strict=True)) for a in self.pic for b in self.pic}
        self.by1, self.by2, self.memo = {}, {}, {}
        for i in self.on:
            self.by1.setdefault(tuple(self.L[i].tolist()), []).append((i,))
        for i, j in itertools.combinations_with_replacement(self.on, 2):
            self.by2.setdefault(tuple((self.L[i] + self.L[j]).tolist()), []).append((i, j))
        self.goal = np.r_[np.zeros(8, int), 72, 72, 72]

    def right(self, f, n):
        t = self.goal - self.R[list(f)].sum(0)
        k = tuple(t.tolist())
        if n < 0:
            return False
        if n == 0:
            return not t.any()
        if n == 1:
            return k in self.one
        if n == 2:
            return k in self.two
        if n == 3:
            return any(tuple((t - np.array(p)).tolist()) in self.two for p in self.pic)
        if k not in self.memo:
            self.memo[k] = any(tuple((t - np.array(p)).tolist()) in self.two for p in self.two) if n == 4 else any(self.right_of(t - np.array(p), 4) for p in self.pic)
        return self.memo[k]

    def right_of(self, t, n):
        k = tuple(t.tolist())
        if (k, n) not in self.memo:
            self.memo[k, n] = any(tuple((t - np.array(p)).tolist()) in self.two for p in self.two)
        return self.memo[k, n]

    def terms(self, f, n):
        """products f + n neutral fields allowed on both sides"""
        w = -self.L[list(f)].sum(0)
        near = lambda D, w: D.get(tuple(w.tolist()), [])                          # noqa: E731, B023
        if n == 0:
            c = [()] if not w.any() else []
        elif n == 1:
            c = near(self.by1, w)
        elif n == 2:
            c = near(self.by2, w)
        elif n == 4:
            if not hasattr(self, "keys"):
                self.keys = np.array(list(self.by2))
            c = {tuple(sorted((*a, *b))) for q in self.keys for b in near(self.by2, w - q) for a in self.by2[tuple(q.tolist())]}
        else:
            assert n == 3
            c = {tuple(sorted((*t, i))) for i in self.on for t in near(self.by2, w - self.L[i])}
        return [t for t in c if self.right((*f, *t), len(f) + n - 3)]                # a product of m fields takes m - 3 picture changes

    def least(self, f, most=3):
        return next((n for n in range(most + 1) if self.terms(f, n)), 99)


def decay(path):
    """family by family: fewest neutral fields in u d D and Q L D (same D), Q Q T and u e T (same T), Q Q T, T D, Q L D"""
    from sixth_susy_parity import parities
    M, names = load(path)
    E, X, Z = parities(M)
    F = first(M)
    odd = next(o for z in Z if int((~(o := (X @ z % 2).astype(bool))[M.at["N"]]).sum()) >= 80)
    for nm, off in (("all even on", ()), ("without the first-order ones", [k for k, v in F.items() if v - {"3(4/6)"}])):
        v = vacuum(M, names, odd, off)
        on = [i for q in v.i for i in v.kinds[q]]
        R = Rule(M, on)
        print(f"== {nm}: {len(on)} fields on; roots {R.nroot}, picture changes {len(R.pic)}")
        S = lambda c, w, y, o: [int(i) for i in comp(M, c, w, y) if odd[i] == o]    # noqa: E731, B023
        u, d1, D2, D0 = S((-1, 0), 0, -4, 1), S((1, -1), 0, 2, 1), S((0, 1), 0, 2, 0), S((-1, 0), 0, 2, 0)
        Q0, Q1, L_, e = S((1, 0), 1, 1, 1), S((-1, 1), -1, 1, 1), S((0, 0), -1, -3, 1), S((0, 0), 0, 6, 1)
        T2, T0 = S((0, -1), 0, -2, 0), S((1, 0), 0, -2, 0)
        Cc = np.linalg.pinv(M.c) @ M.c
        mate = lambda i, S: next(j for j in S if max(abs(x).max() for x in ((M.P[i] - M.P[j]) @ (np.eye(len(Cc)) - Cc), M.h[i] - M.h[j], M.k[i] - M.k[j])) < 1e-6)   # noqa: E731, B023
        D2, T2 = [mate(i, D2) for i in D0], [mate(i, T2) for i in T0]
        print("fields u", u, "d", d1, "D", D0, D2, "Q", Q0, Q1, "L", L_, "e", e, "T", T0, T2)
        tab = lambda A, B, c: np.array([[R.least((a, b, c)) for b in B] for a in A])  # noqa: E731, B023
        ud, ql = {i: tab(u, d1, x) for i, x in enumerate(D2)}, {i: tab(Q0, L_, x) for i, x in enumerate(D0)}
        qq, ue = {i: tab(Q0, Q1, x) for i, x in enumerate(T2)}, {i: tab(u, e, x) for i, x in enumerate(T0)}
        for n, t in (("u d D (rows u, columns d)", ud), ("Q L D (rows Q, columns L)", ql), ("Q Q T", qq), ("u e T (rows u, columns e)", ue)):
            print("  ", n, *(f"{i}: {x.tolist()}" for i, x in t.items()), flush=True)
        TD = np.array([[R.least((a, b)) for b in D0] for a in T0])
        print("   mass T D", TD.tolist(), flush=True)
        # most protected choice of the light family: one u, one Q, two d (d and s), two leptons (all but the tau)
        two = list(itertools.combinations(range(3), 2))
        best = {}
        best["u d D, Q L D"] = max(min(ud[k][a, b] + ql[k][q, l] for k in ud for b in bb for l in ll) for a in range(len(u)) for q in range(3) for bb in itertools.combinations(range(len(d1)), 2) for ll in two)
        best["Q Q T, u e T"] = max(min(qq[k][q, q] + ue[k][a, l] for k in qq for l in ll) for a in range(len(u)) for q in range(3) for ll in two)
        print("   neutral fields in the product of the two couplings, best choice of the light family:", {k: int(x) for k, x in best.items()}, " any family:", {"u d D, Q L D": int(min(ud[k].min() + ql[k].min() for k in ud)), "Q Q T, u e T": int(min(qq[k].min() + ue[k].min() for k in qq))}, flush=True)


class Span:
    """whole-number span of the fields that are on and of the picture changes, both sides: a product with fields f exists at some order, up to signs of the numbers, only if goal - f is in it"""
    def __init__(self, R):
        g = [np.r_[R.L[i], R.R[i]] for i in R.on] + [np.r_[np.zeros(R.L.shape[1], int), p] for p in R.pic]
        self.R, self.H = R, []
        for v in g:
            self.add([int(x) for x in v])

    def reduce(self, v):
        v = list(v)
        for piv, h in self.H:
            if v[piv]:
                q = v[piv] // h[piv]
                v = [a - q * b for a, b in zip(v, h, strict=True)]
        return v

    def add(self, v):
        """echelon form over the integers, pivots in increasing order"""
        H = dict(self.H)
        for c in range(len(v)):
            if not v[c]:
                continue
            if c not in H:
                H[c] = v if v[c] > 0 else [-x for x in v]
                break
            h = H[c]
            while v[c]:                                                           # Euclid
                q = h[c] // v[c]
                h, v = v, [a - q * b for a, b in zip(h, v, strict=True)]
            H[c] = h if h[c] > 0 else [-x for x in h]
        self.H = sorted(H.items())

    def has(self, f=()):
        g = np.r_[np.zeros(self.R.L.shape[1], int), self.R.goal]
        for i in f:
            g = g - np.r_[self.R.L[i], self.R.R[i]]
        return not any(self.reduce([int(x) for x in g]))


KINDS = {"T D (3,-2/6)": ((1, 0), 0, -2), "3(1/6)": ((1, 0), 0, 1), "3(4/6)": ((1, 0), 0, 4), "2(0/6)": ((0, 0), 1, 0), "H_u L": ((0, 0), 1, 3)}


def mass(path, most="4"):
    """fewest neutral fields, exact charges of both sides, up to four, in every mass of the pairs; and the goal itself as a sum of picture changes"""
    from sixth_susy_parity import parities
    M, names = load(path)
    E, X, Z = parities(M)
    odd = next(o for z in Z if int((~(o := (X @ z % 2).astype(bool))[M.at["N"]]).sum()) >= 80)
    v = vacuum(M, names, odd, [k for k, q in first(M).items() if q - {"3(4/6)"}])
    R = Rule(M, [i for q in v.i for i in v.kinds[q]])
    G = Span(type("Only", (), dict(L=R.L, R=R.R, on=[], pic=R.pic, goal=R.goal)))
    print("(0; 1, 1, 1) is a whole-number sum of picture changes alone:", G.has())
    for k, (c, w, y) in KINDS.items():
        A, B = comp(M, c, w, y), comp(M, (-c[0], -c[1]), -w, -y)
        if len(A) > 8:
            continue
        t = np.array([[R.least((i, j), int(most)) if odd[i] == odd[j] else -1 for j in B] for i in A])
        n = {}
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                if t[i, j] in range(6):
                    n[int(a), int(b)] = len(R.terms((a, b), int(t[i, j])))
        print("  ", k, "rows", [(int(i), f"T{M.K[i]}", "odd" if odd[i] else "even") for i in A], "columns", [(int(i), f"T{M.K[i]}") for i in B], "\n     fewest fields", t.tolist(), "number of products", list(n.values()), flush=True)


def groups(M, odd, R, most):
    """products with neutral fields (even ones), up to `most` of them, by purpose; every colour or weak component once"""
    S = lambda c, w, y: comp(M, c, w, y)                                           # noqa: E731, B023
    out = {}

    def fill(nm, *lists):
        out[nm] = {n: [(f, t) for f in itertools.product(*lists) if sum(odd[list(f)]) % 2 == 0 for t in R.terms(f, n)] for n in range((most if nm in ("T D", "3(1/6)", "Q L D", "u e T", "Q Q T") else min(most, 2)) + 1)}
    fill("T D", S((1, 0), 0, -2), S((-1, 0), 0, 2))
    fill("3(1/6)", S((1, 0), 0, 1), S((-1, 0), 0, -1))
    fill("u pair", S((1, 0), 0, 4), S((-1, 0), 0, -4))
    fill("2(0/6)", S((0, 0), 1, 0), S((0, 0), -1, 0))
    fill("H_u H_d", S((0, 0), 1, 3)[~odd[S((0, 0), 1, 3)]], S((0, 0), -1, -3)[~odd[S((0, 0), -1, -3)]])
    a = M.at
    o = lambda x: a[x][odd[a[x]]]                                                  # noqa: E731, B023
    ev = lambda x: a[x][~odd[a[x]]]                                                # noqa: E731, B023
    fill("bottom", o("Q-"), o("d"), ev("L+"))
    fill("tau", o("e"), o("L-"), ev("L+"))
    if most > 2:
        fill("Q L D", o("Q+"), o("L-"), ev("d"))
        fill("u e T", o("u"), o("e"), ev("~d"))
        fill("Q Q T", o("Q+"), [i for i in S((-1, 1), -1, 1) if odd[i]], [i for i in S((0, -1), 0, -2) if not odd[i]])
    fill("top", o("Q+"), o("u"), ev("Hu-"))
    return out


def choose(path, most="2", want="1", kind="80", proton_=""):
    """fields that are on and large: D = 0, no mass for any of the seven triplet pairs up to `most` fields, a mass for the u pair up to `most`, and bottom and tau couplings with `want` fields at most.  whole-number programme"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from sixth_susy_parity import parities
    M, names = load(path)
    E, X, Z = parities(M)
    most, want, seen = int(most), int(want), set()
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        N = [int(i) for i in M.at["N"] if not odd[i]]
        if tuple(N) in seen or len(N) < int(kind):
            continue
        seen.add(tuple(N))
        R = Rule(M, N)
        g = groups(M, odd, R, most)
        print(f"== even neutral {len(N)}; products by number of fields:", {k: {n: len(t) for n, t in q.items()} for k, q in g.items()}, flush=True)
        at = {i: n for n, i in enumerate(N)}
        nf = len(N)
        no = {frozenset(t) for k in ("T D", "3(1/6)", *(proton_.replace("_", " ").split(",") if proton_ else ())) for n in range(most + 1) for _, t in g[k][n]}
        no = [t for t in no if not any(s < t for s in no)]
        for asked in (("bottom", "tau", "u pair"), ("bottom", "tau"), ("bottom", "u pair"), ("tau", "u pair"), ("bottom",), ("tau",), ("u pair",), ())[:8 if most < 3 else 2]:
            sets = {k: list({frozenset(t) for n in range((min(most, 2) if k == "u pair" else want) + 1) for _, t in g[k][n]}) for k in asked}
            nz = sum(map(len, sets.values()))
            n = 2 * nf + nz                                                       # on (0 or 1), size, product chosen
            A, lo, hi = [], [], []

            def row(d, a, b, A=A, lo=lo, hi=hi, n=n):
                r = np.zeros(n)
                for k, x in d.items():
                    r[k] += x
                A.append(r)
                lo.append(a)
                hi.append(b)
            for t in no:
                row({at[i]: 1 for i in t}, -np.inf, len(t) - 1)
            for i in range(nf):
                row({nf + i: 1, i: -1}, -np.inf, 0)
                row({nf + i: 1, i: -.01}, 0, np.inf)
            for c in (M.P[N].T if True else ()):
                if abs(c).max() > 1e-6:
                    row({nf + i: x for i, x in enumerate(c)}, -1e-7, 1e-7)
            s = 2 * nf
            for k in asked:
                row({s + j: 1 for j in range(len(sets[k]))}, 1, np.inf)
                for j, t in enumerate(sets[k]):
                    for i in t:
                        row({s + j: 1, at[i]: -1}, -np.inf, 0)
                s += len(sets[k])
            r = milp(-np.r_[np.ones(nf), np.zeros(n - nf)], constraints=[LinearConstraint(np.array(A), lo, hi)], integrality=np.r_[np.ones(nf), np.zeros(nf), np.ones(nz)], bounds=Bounds(0, 1), options={"time_limit": 15, "mip_rel_gap": .02})
            if r.x is None:
                print("   asked", asked, ":", "impossible" if r.status == 2 else f"undecided ({r.message[:40]})", flush=True)
                continue
            on = [N[i] for i in range(nf) if r.x[i] > .5]
            S = np.vstack([M.c, M.w, M.Y[None], M.P[on] if on else np.zeros((1, M.P.shape[1])), M.al[int(names[0].split(":")[1])][1]])
            T = Span(Rule(M, on))
            al = {}
            for k in ("T D (3,-2/6)", "3(1/6)", "3(4/6)", "2(0/6)", "H_u L"):
                (c, w, y) = KINDS[k]
                I, J = comp(M, c, w, y), comp(M, (-c[0], -c[1]), -w, -y)
                m = np.array([[T.has((i, j)) for j in J] for i in I])
                al[k] = f"{int(m.sum())} of {m.size}"
            print("   allowed at some order:", al)
            print("   asked", asked, f": {len(on)} on, U(1) left {22 - np.linalg.matrix_rank(S, tol=1e-6)}", on, flush=True)


ON = [10, 16, 17, 18, 19, 32, 33, 34, 35, 42, 43, 44, 45, 59, 62, 63, 64, 72, 75, 87, 88, 90, 93, 117, 120, 160, 161, 164, 165, 166, 167, 179, 195, 214, 215, 218, 219, 250, 251, 270, 271, 272, 273, 274, 275, 276, 277, 301, 302, 303, 315, 322, 323, 324]      # answer of lazy 3 5


def point(path, *what):
    """the choice of `choose` (ON): orders of every mass, of W itself, and of the couplings that break the proton"""
    import time

    from sixth_susy_parity import parities
    M, names = load(path)
    E, X, Z = parities(M)
    odd = next(o for z in Z if int((~(o := (X @ z % 2).astype(bool))[M.at["N"]]).sum()) >= 80)
    R, t0 = Rule(M, ON), time.time()
    S = lambda c, w, y: comp(M, c, w, y)                                           # noqa: E731, B023
    if "W" in what:
        for n in (3, 4):
            t = R.terms((), n)
            print("terms of W made of fields that are on, with", n, "fields:", len(t), t[:12], round(time.time() - t0), "s", flush=True)
    if "T" in what:
        for nm, A, B in (("T D", S((1, 0), 0, -2), S((-1, 0), 0, 2)), ("3(1/6)", S((1, 0), 0, 1), S((-1, 0), 0, -1))):
            for n in (4,):
                got = {}
                for a, b in itertools.product(A, B):
                    if odd[a] == odd[b]:
                        q = R.terms((a, b), n)
                        if q:
                            got[int(a), int(b)] = len(q)
                print(nm, "masses with", n, "fields:", got, round(time.time() - t0), "s", flush=True)
                if time.time() - t0 > 60:
                    return
    if "rest" in what:
        q = np.round(6 * M.P @ M.Y, 2) + 0.
        one = (abs(M.P @ M.c.T) < .1).all(1) & (abs(M.P @ M.w[0]) < .1)
        for nm, A, B in (("u pair", S((1, 0), 0, 4), S((-1, 0), 0, -4)), ("2(0/6)", S((0, 0), 1, 0), S((0, 0), -1, 0)), ("H_u L", S((0, 0), 1, 3), S((0, 0), -1, -3)), *[(f"1({y:g}/6)", np.flatnonzero(one & (q == y)), np.flatnonzero(one & (q == -y))) for y in sorted({abs(x) for x in q[one]} - {0., 6.})]):
            t = np.array([[R.least((a, b), 3) if odd[a] == odd[b] else 99 for b in B] for a in A])
            from sixth_susy_vacuum import Vac
            r = [Vac.match(None, t <= n) for n in (1, 2, 3)]
            print(nm, t.shape, "rank with up to 1, 2, 3 fields:", r, round(time.time() - t0), "s", flush=True)
    if "proton" in what:
        o = lambda I: [int(i) for i in I if odd[i]]                                # noqa: E731, B023
        e_ = lambda I: [int(i) for i in I if not odd[i]]                           # noqa: E731, B023
        Cc = np.linalg.pinv(M.c) @ M.c
        mate = lambda i, J: next(j for j in J if max(abs(x).max() for x in ((M.P[i] - M.P[j]) @ (np.eye(len(Cc)) - Cc), M.h[i] - M.h[j], M.k[i] - M.k[j])) < 1e-6)   # noqa: E731, B023
        D0, T0 = e_(S((-1, 0), 0, 2)), e_(S((1, 0), 0, -2))
        D2, T2 = [mate(i, e_(S((0, 1), 0, 2))) for i in D0], [mate(i, e_(S((0, -1), 0, -2))) for i in T0]
        u, d1, Q0, Q1, L_, e = o(S((-1, 0), 0, -4)), o(S((1, -1), 0, 2)), o(S((1, 0), 1, 1)), o(S((-1, 1), -1, 1)), o(S((0, 0), -1, -3)), o(S((0, 0), 0, 6))
        for nm, A, B, D in (("u d D", u, d1, D2), ("Q L D", Q0, L_, D0), ("Q Q T", Q0, Q1, T2), ("u e T", u, e, T0)):
            print(nm, "rows", A, "columns", B, {k: np.array([[R.least((a, b, x), 3) for b in B] for a in A]).tolist() for k, x in enumerate(D)}, round(time.time() - t0), "s", flush=True)
        yuk = {"top": ("Q+", "u", "Hu-"), "bottom": ("Q-", "d", "L+"), "tau": ("e", "L-", "L+")}
        for nm, (a, b, h) in yuk.items():
            for x in e_(M.at[h]):
                print("  ", nm, "Higgs", x, [[R.least((i, j, x), 2) for j in o(M.at[b])] for i in o(M.at[a])], flush=True)


class Fast:
    """products of up to six neutral fields by sums of random 64-bit weights (left charges), then the right side exactly"""
    def __init__(self, R, on):
        rng = np.random.default_rng(7)
        self.R, self.r, self.q = R, rng.integers(1, 2**62, R.L.shape[1], dtype=np.int64), rng.integers(1, 2**62, 11, dtype=np.int64)
        self.on = np.array(on)
        with np.errstate(over="ignore"):
            self.h = R.L @ self.r
            self.g = R.R @ self.q
            self.S = [np.array([0]), *[None] * 5]
            p = np.array(R.pic) @ self.q
            self.S[1] = np.unique(p)
            for n in (2, 3):
                self.S[n] = np.unique((self.S[n - 1][:, None] + p[None]).ravel())
            self.goal = R.goal @ self.q
        self.H, self.ix = [None] * 4, [None] * 4
        for n in (1, 2, 3):
            t = np.array(list(itertools.combinations_with_replacement(range(len(on)), n)))
            h = self.h[self.on[t]].sum(1)
            o = np.argsort(h, kind="stable")
            self.H[n], self.ix[n] = h[o], t[o]

    def closes(self, t, n):
        """is the right side t (hash) a sum of n picture changes"""
        if n <= 3:
            return np.isin(t, self.S[n])
        a = self.S[n - 3]
        return np.array([np.isin(x - a, self.S[3], assume_unique=True).any() for x in t])

    def terms(self, f, n, most=400):
        """list of products (fields) with exactly n neutral ones"""
        f = list(f)
        w, g = -self.h[f].sum(), self.goal - self.g[f].sum()
        if n <= 3:
            i = np.arange(np.searchsorted(self.H[n], w), np.searchsorted(self.H[n], w, "right"))
            T = self.on[self.ix[n][i]]
        else:
            a, b = 3, n - 3
            U = np.unique(self.H[b])
            U = U[np.isin(w - U, self.H[a])]
            T = []
            for x in U:
                A = self.ix[a][np.searchsorted(self.H[a], w - x):np.searchsorted(self.H[a], w - x, "right")]
                B = self.ix[b][np.searchsorted(self.H[b], x):np.searchsorted(self.H[b], x, "right")]
                T += [np.r_[p, q] for p in A[:60] for q in B[:20]]
                if len(T) > 20 * most:
                    break
            T = self.on[np.unique(np.sort(np.array(T), 1), axis=0)] if T else np.zeros((0, n), int)
        if not len(T):
            return []
        t = g - self.g[T].sum(1)
        u, inv = np.unique(t, return_inverse=True)
        ok = self.closes(u, len(f) + n - 3)
        return [tuple(int(i) for i in x) for x in T[ok[inv]][:most]]


def lazy(path, triplets="3", decays="5", rounds="12", seconds="95"):
    """as `choose`, adding the products found in each answer: no triplet mass up to TRIPLETS fields, no Q L D and u e T up to DECAYS fields"""
    import time

    from scipy.optimize import Bounds, LinearConstraint, milp
    from sixth_susy_parity import parities
    M, names = load(path)
    E, X, Z = parities(M)
    t0, nt, nd = time.time(), int(triplets), int(decays)
    odd = next(o for z in Z if int((~(o := (X @ z % 2).astype(bool))[M.at["N"]]).sum()) >= 80)
    N = [int(i) for i in M.at["N"] if not odd[i]]
    R = Rule(M, N)
    g = groups(M, odd, R, 3)
    at, nf = {i: n for n, i in enumerate(N)}, len(N)
    cut = {frozenset(t) for k in ("T D", "3(1/6)", "Q L D", "u e T") for n in range(4) for _, t in g[k][n]}
    S = lambda c, w, y: [int(i) for i in comp(M, c, w, y)]                          # noqa: E731, B023
    a = M.at
    o, ev = (lambda x: [int(i) for i in a[x] if odd[i]]), (lambda x: [int(i) for i in a[x] if not odd[i]])   # noqa: E731, B023
    P2 = [f for f in [*itertools.product(S((1, 0), 0, -2), S((-1, 0), 0, 2)), *itertools.product(S((1, 0), 0, 1), S((-1, 0), 0, -1))] if odd[f[0]] == odd[f[1]]]
    P3 = [*itertools.product(o("Q+"), o("L-"), ev("d")), *itertools.product(o("u"), o("e"), ev("~d"))]
    asked = ("bottom", "tau", "u pair")
    sets = [list({frozenset(t) for n in range((2 if k == "u pair" else 1) + 1) for _, t in g[k][n]}) for k in asked]
    nz = sum(map(len, sets))
    n = 2 * nf + nz
    for step in range(int(rounds)):
        no = [t for t in cut if not any(s < t for s in cut)] if len(cut) < 4000 else list(cut)
        A, lo, hi = [], [], []

        def row(d, x, y, A=A, lo=lo, hi=hi):
            r = np.zeros(n)
            for k, z in d.items():
                r[k] += z
            A.append(r)
            lo.append(x)
            hi.append(y)
        for t in no:
            row({at[i]: 1 for i in t}, -np.inf, len(t) - 1)
        for i in range(nf):
            row({nf + i: 1, i: -1}, -np.inf, 0)
            row({nf + i: 1, i: -.01}, 0, np.inf)
        for c in M.P[N].T:
            if abs(c).max() > 1e-6:
                row({nf + i: x for i, x in enumerate(c)}, -1e-7, 1e-7)
        s = 2 * nf
        for z in sets:
            row({s + j: 1 for j in range(len(z))}, 1, np.inf)
            for j, t in enumerate(z):
                for i in t:
                    row({s + j: 1, at[i]: -1}, -np.inf, 0)
            s += len(z)
        r = milp(-np.r_[np.ones(nf), np.zeros(n - nf)], constraints=[LinearConstraint(np.array(A), lo, hi)], integrality=np.r_[np.ones(nf), np.zeros(nf), np.ones(nz)], bounds=Bounds(0, 1), options={"time_limit": 25, "mip_rel_gap": .1})
        if r.x is None:
            print("round", step, "cuts", len(no), "impossible" if r.status == 2 else f"undecided {r.message}", round(time.time() - t0), "s", flush=True)
            return
        on = [N[i] for i in range(nf) if r.x[i] > .5]
        F = Fast(R, on)
        new, count = set(), C()
        for L_, lim, nm in ((P2, nt, "mass"), (P3, nd, "decay")):
            for f in L_:
                for k in range(1, lim + 1):
                    t = F.terms(f, k)
                    if t:
                        new |= {frozenset(x) for x in t}
                        count[nm, k] += 1
                        break
        rank = np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], M.P[on], M.al[int(names[0].split(":")[1])][1]]), tol=1e-6)
        print("round", step, "cuts", len(no), ":", len(on), "on, U(1) left", 22 - rank, "; products still there", dict(count), round(time.time() - t0), "s", flush=True)
        if not new:
            print("   ANSWER", on)
            return
        cut |= new
        if time.time() - t0 > float(seconds):
            print("clock")
            return


def world(path):
    """ON: first order of every mass and dangerous coupling, exact on both sides, to six fields; allowed at any order or not"""
    from sixth_susy_parity import parities
    from sixth_susy_vacuum import Vac
    M, names = load(path)
    E, X, Z = parities(M)
    odd = next(o for z in Z if int((~(o := (X @ z % 2).astype(bool))[M.at["N"]]).sum()) >= 80)
    R = Rule(M, ON)
    F, G = Fast(R, ON), Span(R)
    S = lambda c, w, y: [int(i) for i in comp(M, c, w, y)]                          # noqa: E731, B023
    o, ev = (lambda I: [i for i in I if odd[i]]), (lambda I: [i for i in I if not odd[i]])   # noqa: E731, B023

    def low(f, lim):
        return next((n for n in range(lim + 1) if (R.terms(f, n) if n == 0 else F.terms(f, n, 1))), 99)
    print("W of fields that are on:", {n: len(F.terms((), n, 10**5)) for n in (3, 4, 5)})
    q = np.round(6 * M.P @ M.Y, 2) + 0.
    one = (abs(M.P @ M.c.T) < .1).all(1) & (abs(M.P @ M.w[0]) < .1)
    kinds = {k: (S(*v), S((-v[0][0], -v[0][1]), -v[1], -v[2])) for k, v in KINDS.items()}
    kinds["1(3/6)"] = ([int(i) for i in np.flatnonzero(one & (q == 3))], [int(i) for i in np.flatnonzero(one & (q == -3))])
    for k, (A, B) in kinds.items():
        t = np.array([[low((a, b), 5) if odd[a] == odd[b] else 99 for b in B] for a in A])
        al = np.array([[odd[a] == odd[b] and G.has((a, b)) for b in B] for a in A])
        print(f"mass {k} {t.shape}: rank with up to 1..5 fields", [Vac.match(None, t <= n) for n in range(1, 6)], "rank allowed at some order", Vac.match(None, al), flush=True)
        if len(A) < 8:
            print("    ", A, B, t.tolist(), flush=True)
    a = M.at
    for nm, L_ in {"u d D": (o(S((-1, 0), 0, -4)), o(S((1, -1), 0, 2)), ev(S((0, 1), 0, 2))), "Q Q T": (o(S((1, 0), 1, 1)), o(S((-1, 1), -1, 1)), ev(S((0, -1), 0, -2))), "Q L D": (o(a["Q+"]), o(a["L-"]), ev(a["d"])), "u e T": (o(a["u"]), o(a["e"]), ev(a["~d"]))}.items():
        t = [low(f, 6 if nm in ("Q L D", "u e T") else 3) for f in itertools.product(*L_)]
        print(nm, L_, "orders", dict(sorted(C(t).items())), "allowed at some order", sum(G.has(f) for f in itertools.product(*L_)), "of", len(t), flush=True)
    for nm, L_ in {"Q Q Q L": (o(S((1, 0), 1, 1)), o(S((-1, 1), -1, 1)), o(S((0, -1), 1, 1)), o(S((0, 0), -1, -3)))}.items():
        f = list(itertools.product(*L_))
        print(nm, "orders", dict(sorted(C(low(x, 4) for x in f).items())), "allowed", sum(G.has(x) for x in f), "of", len(f), flush=True)
    for nm, (x, y, h) in {"top": ("Q+", "u", "Hu-"), "bottom": ("Q-", "d", "L+"), "tau": ("e", "L-", "L+")}.items():
        print(nm, {h_: [[low((i, j, h_), 2) for j in o(a[y])] for i in o(a[x])] for h_ in ev([int(i) for i in a[h]])}, flush=True)


SHIELD = [[10, 32, 33, 40, 41, 42, 43, 59, 63, 78, 83, 84, 97, 114, 146, 147, 164, 165, 179, 246, 247, 250, 272, 273, 274, 275, 282, 283, 284, 285, 303, 323, 324],
          [10, 16, 17, 32, 33, 44, 45, 59, 63, 75, 83, 84, 97, 110, 146, 147, 164, 165, 179, 244, 247, 251, 272, 273, 274, 275, 278, 279, 284, 285, 303, 322, 325],
          [10, 18, 19, 40, 41, 42, 43, 62, 63, 78, 83, 84, 97, 114, 146, 147, 164, 165, 179, 246, 247, 250, 270, 271, 274, 275, 282, 283, 284, 285, 301, 323, 324],
          [10, 16, 17, 18, 19, 44, 45, 62, 63, 75, 83, 84, 97, 110, 146, 147, 164, 165, 179, 244, 247, 251, 270, 271, 274, 275, 278, 279, 284, 285, 301, 322, 325],
          [10, 34, 35, 40, 41, 42, 43, 59, 62, 78, 83, 84, 97, 114, 146, 147, 164, 165, 179, 246, 247, 250, 270, 271, 272, 273, 282, 283, 284, 285, 302, 323, 324],
          [10, 16, 17, 34, 35, 44, 45, 59, 62, 75, 83, 84, 97, 110, 146, 147, 164, 165, 179, 244, 247, 251, 270, 271, 272, 273, 278, 279, 284, 285, 302, 322, 325],
          [10, 16, 17, 18, 19, 32, 33, 34, 35, 44, 45, 72, 88, 90, 110, 116, 117, 160, 161, 164, 165, 166, 167, 181, 191, 218, 219, 250, 270, 271, 272, 273, 274, 275, 322, 325],
          [10, 18, 19, 34, 35, 40, 41, 42, 43, 62, 78, 84, 90, 97, 114, 120, 146, 147, 152, 153, 166, 167, 179, 191, 212, 213, 214, 215, 246, 272, 273, 274, 275, 282, 283, 303, 305, 315, 323, 324]]      # guard 3; the last two: guard 3 90 38 2


def shield(path, which="0"):
    """the world of a rule of order 3 (best answers of guard): masses and proton at any order, first orders, and the forces with nothing moved: seven triplet pairs at m, the rest M x^n"""
    import math

    import build_pureworld as B
    from scipy.optimize import linear_sum_assignment
    M, names = load(path)
    on = SHIELD[int(which)]
    R = Rule(M, on)
    F, G = Fast(R, on), Span(R)
    S = lambda c, w, y: [int(i) for i in comp(M, c, w, y)]                          # noqa: E731, B023
    print("neutral on", len(on), "U(1) left", 22 - np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], M.P[on], M.al[int(names[0].split(':')[1])][1]]), tol=1e-6))
    print("W of fields that are on, by number of fields:", {n: len(F.terms((), n, 10**5)) for n in (3, 4, 5)}, "allowed at some order:", G.has())
    q = np.round(6 * M.P @ M.Y, 2) + 0.
    one = (abs(M.P @ M.c.T) < .1).all(1) & (abs(M.P @ M.w[0]) < .1)
    kinds = {k: (S(*v), S((-v[0][0], -v[0][1]), -v[1], -v[2])) for k, v in KINDS.items()}
    kinds["1(3/6)"] = ([int(i) for i in np.flatnonzero(one & (q == 3))], [int(i) for i in np.flatnonzero(one & (q == -3))])
    orders, key = {}, {"T D (3,-2/6)": ("3", -2.), "3(1/6)": ("3", 1.), "3(4/6)": ("3", 4.), "2(0/6)": ("2", 0.), "H_u L": ("2", 3.), "1(3/6)": ("1", 3.)}
    for k, (I, J) in kinds.items():
        al = np.array([[G.has((a, b)) for b in J] for a in I])
        t = np.array([[next((n for n in range(6) if (R.terms((a, b), 0) if n == 0 else F.terms((a, b), n, 1))), 6) if al[i, j] else 99 for j, b in enumerate(J)] for i, a in enumerate(I)])
        i, j = linear_sum_assignment(np.where(t < 99, t, 1000))
        ns = sorted(int(x) for x in t[i, j] if x < 99)
        half = 2 if k == "2(0/6)" else 1                                           # both halves of a pair are in the same list
        want = len(I) // half
        ns = ns[::half]
        orders[key[k]] = tuple(ns) + (99,) * (want - len(ns))
        print(f"mass {k}: pairs {want}, heavy at some order {len(ns)}, first orders (6 = six or more) {dict(sorted(C(ns).items()))}", flush=True)
    a = M.at
    for nm, L_ in {"u d D": (S((-1, 0), 0, -4), S((1, -1), 0, 2), S((0, 1), 0, 2)), "Q Q T": (S((1, 0), 1, 1), S((-1, 1), -1, 1), S((0, -1), 0, -2)), "Q L D": (a["Q+"], a["L-"], a["d"]), "u e T": (a["u"], a["e"], a["~d"]), "top Q u H_u": (a["Q+"], a["u"], a["Hu-"]), "bottom Q d H_d": (a["Q-"], a["d"], a["L+"]), "tau e L H_d": (a["e"], a["L-"], a["L+"])}.items():
        f = [tuple(int(i) for i in x) for x in itertools.product(*L_)]
        g = [x for x in f if G.has(x)]
        n = C(next((n for n in range(4) if (R.terms(x, 0) if n == 0 else F.terms(x, n, 1))), 4) for x in g)
        print(f"{nm}: allowed at some order {len(g)} of {len(f)}, first orders (4 = four or more) {dict(sorted(n.items()))}", flush=True)
    B.SIZE_OF_FORCE[0], k = 6, 13 / 6

    def three(y, x, od):
        m, Ms = B.brake(y), B.string(y)
        r = B.inv(m) + B.BS * math.log(Ms / m) / B.PI2
        for sp, ns in od.items():
            for n in ns:
                r = r - B.slope(sp) / B.PI2 * math.log(Ms / max(min(x**n, 1) * Ms if n < 99 else m, m))
        return r / np.array([k, 1, 1])
    alt = {**orders, ("2", 0.): (99,) * 7}
    no1 = {**orders, ("1", 3.): tuple(n for n in orders[("1", 3.)] if n < 99)}
    for nm, od in (("as they come", orders), ("doublets of zero hypercharge at m", alt), ("without the light singlets", no1)):
        g = min((abs(three(y, x, od) - y).max(), x, y) for x in (.01, .03, .1, .2, .3, .5, 1.) for y in np.arange(8, 26, .1))
        print(f"forces, {nm}: least miss {g[0]:.2f} at x {g[1]:g}, m {B.brake(g[2]):.1e} GeV, the three {three(g[2], g[1], od).round(1).tolist()} against {g[2]:.1f}", flush=True)


def bound(path):
    """string, not point: the 43 pairs of charge 1/2 without colour at their best (every neutral field on, least number of fields), every coloured or weak pair with a free mass between m and the string: least miss of the forces for each size x"""
    import math

    import build_pureworld as B
    from scipy.optimize import linprog
    from sixth_susy_parity import parities
    from sixth_susy_vacuum import Vac
    M, names = load(path)
    E, X, Z = parities(M)
    big = next(o for z in Z if int((~(o := (X @ z % 2).astype(bool))[M.at["N"]]).sum()) >= 80)
    q = np.round(6 * M.P @ M.Y, 2) + 0.
    one = (abs(M.P @ M.c.T) < .1).all(1) & (abs(M.P @ M.w[0]) < .1)
    I, J = np.flatnonzero(one & (q == 3)), np.flatnonzero(one & (q == -3))
    B.SIZE_OF_FORCE[0], k = 6, 13 / 6
    free = {("3", -2.): 4, ("3", 1.): 3, ("3", 4.): 1, ("2", 0.): 7, ("2", 3.): 6}
    for nm, odd in (("parity, 84 even", big), ("no parity, all 93", np.zeros(len(M.P), bool))):
        N = [int(i) for i in M.at["N"] if not odd[i]]
        F = Fast(Rule(M, N), N)
        t = np.array([[next((n for n in (1, 2, 3, 4) if F.terms((a, b), n, 1)), 5) if odd[a] == odd[b] else 99 for b in J] for a in I])
        r = [0] + [Vac.match(None, t <= n) for n in (1, 2, 3, 4)]
        ns = [n for n in (1, 2, 3, 4) for _ in range(r[n] - r[n - 1])] + [5] * (len(I) - r[4])
        print(nm, "pairs of charge 1/2:", len(I), "that can have a mass with up to 1, 2, 3, 4 fields:", r[1:], flush=True)
        for x in (.01, .03, .1, .2, .3, .5):
            for nu in (1., 2.):
                best = (99,)
                for y in np.arange(9, 24, .2):
                    m, Ms = B.brake(y), B.string(y)
                    T = math.log(Ms / m)
                    lo = B.inv(m) + B.BS * T / B.PI2
                    lo[0] -= .5 / B.PI2 * sum(min(T, max(0, -n * math.log(nu * x))) for n in ns)
                    S = np.array([B.slope(p) for p in free])
                    w = 1 / np.array([k, 1, 1])
                    A = np.vstack([np.c_[-(S * w).T / B.PI2, -np.ones(3)], np.c_[(S * w).T / B.PI2, -np.ones(3)]])
                    h = linprog(np.r_[np.zeros(5), 1], A_ub=A, b_ub=np.r_[y - lo * w, lo * w - y], bounds=[(0, c * T) for c in free.values()] + [(0, None)], method="highs")
                    best = min(best, (h.fun, y, m))
                print(f"   x {x:g}, {nu:g} for each field: least miss {best[0]:.2f} at m {best[2]:.0e}", flush=True)


def most(path, triplets="3", limit="35", which="parity", back="2", prefer="1"):
    """two sizes of field: the most pairs of charge 1/2 that can have a mass with one or two large fields while no triplet pair has one with up to TRIPLETS large fields; D = 0 among the large ones.  Counts rows with a product on: an upper bound of the rank"""
    import time

    from scipy.optimize import Bounds, LinearConstraint, milp
    from sixth_susy_parity import parities
    M, names = load(path)
    E, X, Z = parities(M)
    odd = next(o for z in Z if int((~(o := (X @ z % 2).astype(bool))[M.at["N"]]).sum()) >= 80) if which == "parity" else np.zeros(len(M.P), bool)
    N = [int(i) for i in M.at["N"] if not odd[i]]
    F, at, nf = Fast(Rule(M, N), N), {i: n for n, i in enumerate(N)}, len(N)
    S = lambda c, w, y: [int(i) for i in comp(M, c, w, y)]                          # noqa: E731, B023
    P2 = [f for f in [*itertools.product(S((1, 0), 0, -2), S((-1, 0), 0, 2)), *itertools.product(S((1, 0), 0, 1), S((-1, 0), 0, -1))] if odd[f[0]] == odd[f[1]]]
    if which != "parity":                                                         # three of the seven antitriplets are the quarks d: only the pairs of charge 1/6 are asked to be light
        P2 = [f for f in P2 if abs(6 * M.P[f[0]] @ M.Y - 1) < 1e-3]
    cut = {frozenset(t) for f in P2 for n in range(1, int(triplets) + 1) for t in F.terms(f, n, 10**6)}
    cut = [t for t in cut if not any(s < t for s in cut)]
    q = np.round(6 * M.P @ M.Y, 2) + 0.
    one = (abs(M.P @ M.c.T) < .1).all(1) & (abs(M.P @ M.w[0]) < .1)
    I, J = (np.flatnonzero(one & (q == y)) for y in (3, -3))
    prod, rows_ = {}, []
    for a in I:
        r = set()
        for b in J:
            if odd[a] == odd[b]:
                r |= {frozenset(t) for n in range(1, int(back) + 1) for t in F.terms((a, b), n, 10**6)}
        rows_.append(r)
        for t in r:
            prod.setdefault(t, len(prod))
    nz, nr = len(prod), len(rows_)
    n = 2 * nf + nz + nr
    A, lo, hi = [], [], []

    def row(d, x, y):
        r = np.zeros(n)
        for k, z in d.items():
            r[k] += z
        A.append(r)
        lo.append(x)
        hi.append(y)
    for i in range(nf):
        row({nf + i: 1, i: -1}, -np.inf, 0)
        row({nf + i: 1, i: -.001}, 0, np.inf)
    for c in M.P[N].T:
        if abs(c).max() > 1e-6:
            row({nf + i: x for i, x in enumerate(c)}, -1e-8, 1e-8)
    for t, j in prod.items():
        for i in t:
            row({2 * nf + j: 1, at[i]: -1}, -np.inf, 0)
    for k, r in enumerate(rows_):
        row({2 * nf + nz + k: 1, **{2 * nf + prod[t]: -1 for t in r}}, -np.inf, 0)
    t0, done = time.time(), set()
    while time.time() - t0 < float(limit):
        for t in cut:
            if t not in done:
                row({at[i]: 1 for i in t}, -np.inf, len(t) - 1)
                done.add(t)
        r = milp(-np.r_[np.full(nf, .001 * float(prefer)), np.zeros(nf + nz), np.ones(nr)], constraints=[LinearConstraint(np.array(A), lo, hi)], integrality=np.r_[np.ones(nf), np.zeros(nf + nz), np.ones(nr)], bounds=Bounds(0, 1), options={"time_limit": 20})
        if r.x is None:
            print(which, "cuts", len(done), "no answer; status", r.status, round(time.time() - t0), "s", flush=True)
            return
        on = [N[i] for i in range(nf) if r.x[i] > .5]
        O_ = Rule(M, on)
        G, H = Span(O_), Fast(O_, on)
        never = [f for f in P2 if not G.has(f)]
        new = {}
        for f in P2:
            for o_ in range(1, 7 if len(on) < 45 else 6):
                t = H.terms(f, o_)
                if t:
                    new[o_] = new.get(o_, 0) + 1
                    cut += [frozenset(x) for x in t]
                    break
        rk = np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], M.P[on], M.al[int(names[0].split(":")[1])][1]]), tol=1e-6)
        heavy = round(r.x[2 * nf + nz:].sum())
        print(which, "cuts", len(done), ":", len(on), "on, U(1) left", 22 - rk, "; pairs of charge 1/2 with at most", back, "large fields:", heavy, "of", nr, "bound", round(-r.mip_dual_bound, 1), "; triplet masses never allowed", len(never), "of", len(P2), "; first order of the others", new, round(time.time() - t0), "s", flush=True)
        if not new:
            print("   on:", on)
            return


def kernel(A, n, p):
    """basis of the x in F_p^n with A x = 0, and pivots"""
    A, piv, k = np.array(A, dtype=np.int64).reshape(-1, n) % p, [], 0
    for c in range(n):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        A[k] = A[k] * pow(int(A[k, c]), -1, p) % p
        for j in range(len(A)):
            if j != k and A[j, c]:
                A[j] = (A[j] - A[j, c] * A[k]) % p
        piv.append(c)
        k += 1
        if k == len(A):
            break
    out = []
    for c in [c for c in range(n) if c not in piv]:
        z = np.zeros(n, dtype=np.int64)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = -A[i, c] % p
        out.append(z)
    return np.array(out, dtype=np.int64).reshape(-1, n)


def guard(path, p="2", seconds="90", least="43", keep="2"):
    """complete list of the rules of prime order P (elements of the torus that commute with colour and weak force): no triplet pair of the seven may have a mass; then the 43 pairs of charge 1/2 and the u pair must, and D = 0 with the neutral fields without charge"""
    import time

    from sixth_susy_parity import coordinates
    from sixth_susy_vacuum import Vac
    M, names = load(path)
    p, t0 = int(p), time.time()
    E, f = coordinates(M.P, np.vstack([M.c, M.w]))
    X, r = f(M.P), len(E)
    K = kernel(f(np.vstack([M.c, M.w])), r, p)
    Q = X @ K.T % p                                                                # charge of every field under each generator
    S = lambda c, w, y: comp(M, c, w, y)                                           # noqa: E731, B023
    T, D, T1, D1 = S((1, 0), 0, -2), S((-1, 0), 0, 2), S((1, 0), 0, 1), S((-1, 0), 0, -1)
    trip = np.r_[T, D, T1, D1]
    # change of generators: first those seen by the triplets
    ker = kernel(Q[trip], len(K), p)
    rk = len(K) - len(ker)
    print(f"order {p}: generators {len(K)}, seen by the triplets {rk}, not seen {len(ker)}", flush=True)
    B, have = [], [list(x) for x in ker]
    for v in np.eye(len(K), dtype=np.int64):
        if len(kernel(np.array([*have, v]), len(K), p)) < len(kernel(np.array(have), len(K), p)) if have else True:
            have.append(list(v))
            B.append(v)
    B = np.array(B[:rk])
    q3 = np.round(6 * M.P @ M.Y, 2) + 0.
    one = (abs(M.P @ M.c.T) < .1).all(1) & (abs(M.P @ M.w[0]) < .1)
    I, J = (np.flatnonzero(one & (q3 == y)) for y in (3, -3))
    U, V = S((1, 0), 0, 4), S((-1, 0), 0, -4)
    nT, nD, nT1 = len(T), len(D), len(T1)
    C1, good = C(), []
    R = Q[trip] @ B.T % p
    ksub = p**len(ker)
    kall = np.array(list(itertools.product(range(p), repeat=len(ker)))) @ ker % p if ksub <= 300000 else None
    chunk = 1 << 16
    for s in range(0, p**rk, chunk):
        m = np.arange(s, min(s + chunk, p**rk))
        co = np.stack([m // p**i % p for i in range(rk)], 1)
        v = co @ R.T % p
        t, d, t1, d1 = v[:, :nT], v[:, nT:nT + nD], v[:, nT + nD:nT + nD + nT1], v[:, nT + nD + nT1:]
        ok = (((t[:, :, None] + d[:, None, :]) % p) != 0).all((1, 2)) & (((t1[:, :, None] + d1[:, None, :]) % p) != 0).all((1, 2))
        C1["triplets protected"] += int(ok.sum())
        if time.time() - t0 > float(seconds):
            print("clock; not complete: done", s, "of", p**rk, dict(C1))
            break
        first = np.argmax(co != 0, 1)
        ok &= co[np.arange(len(co)), first] == 1                                   # g and its multiples are one rule
        C1["different up to multiples"] += int(ok.sum())
        for c in co[ok]:
            g = (c @ B + kall) % p                                                 # all completions
            a, b, u, w = (g @ Q[i].T % p for i in (I, J, U, V))
            k = sum(np.minimum((a == x).sum(1), (-b % p == x).sum(1)) for x in range(p)) >= int(least)
            C1["rules"] += len(g)
            C1[f"and charge 1/2 heavy, at least {least}"] += int(k.sum())
            k &= ((u[:, :, None] + w[:, None, :]) % p == 0).any((1, 2))
            good += list(g[k])
    print(dict(C1), "and the u pair", len(good), round(time.time() - t0), "s", flush=True)
    at, seen = M.at["N"], set()
    lefts = C()
    for g in good:
        z = Q @ g % p
        on = at[z[at] == 0]
        if tuple(on) in seen:
            continue
        seen.add(tuple(on))
        if 14 - np.linalg.matrix_rank(M.P[on], tol=1e-6) > int(keep):              # even all of them on leave more U(1)
            lefts["more before D = 0"] += 1
            continue
        M.at["N"] = on
        v = Vac(M, names)
        ok = len(v.p) and v.solvable()
        if ok:
            v.prepare()
            left = 22 - np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], v.p[v.i], M.al[int(names[0].split(":")[1])][1]]), tol=1e-6)
            lefts[int(left)] += 1
            if left > int(keep):
                M.at["N"] = at
                continue
            m = v.match(v.table(I, J))
            print("   neutral without charge", len(on), "ON", sorted(i for k in v.i for i in v.kinds[k]) if left <= 2 else "-", "on", len(v.i), "U(1) left", left, "pairs of charge 1/2 heavy at some order", m, "| charges T", z[T], "D", z[D], "T'", z[T1], "D'", z[D1], "Q", z[M.at["Q+"]], "u", z[M.at["u"]], "H_u", z[M.at["Hu-"]], "L", z[M.at["L+"]], flush=True)
        M.at["N"] = at
    print("different sets", len(seen), "| with D = 0, by number of U(1) left:", dict(sorted(lefts.items(), key=str)), flush=True)


# pairs of ON by the number of fields of their mass (world); 6 stands for six or more
ORDERS = {("3", -2.): (4, 6, 6, 6), ("3", 1.): (4, 4, 6), ("3", 4.): (2,), ("2", 0.): (3, 3, 3, 4, 4, 4, 6), ("2", 3.): (1, 1, 4, 4, 4, 6), ("1", 3.): (1,) * 18 + (2,) * 10 + (3,) * 3 + (4,) * 2 + (6,) * 10}


def meet(sm_only=""):
    """the three forces with the masses M x^n of ON, nothing moved: only x is free; below m a pair keeps its fermions (two thirds)"""
    import math

    import build_pureworld as B
    B.SIZE_OF_FORCE[0], k = 6, 13 / 6

    def three(m, y, x, orders, nu):
        Ms = B.string(y)
        a = B.inv(m) + B.BS * math.log(Ms / m) / B.PI2
        for sp, ns in orders.items():
            for n in ns:
                mass = min(nu**n * x**n * Ms, Ms)
                b = B.slope(sp) / B.PI2
                a = a - b * math.log(Ms / max(mass, m)) - (2 / 3 * b * math.log(m / max(mass, 1e3)) if mass < m else 0)
        return a / np.array([k, 1, 1])
    heavy = {q: v for q, v in ORDERS.items() if q != ("1", 3.)}
    for nm, od in (("all pairs", ORDERS), ("singlets of charge 1/2 taken away", heavy)):
        best = []
        for x in 10**np.arange(-4., -.99, .05):
            for y in np.arange(8, 30, .1):
                a = three(B.brake(y), y, x, od, 1.)
                best.append((abs(a - y).max(), x, y, a))
        for g in sorted(best, key=lambda z: z[0])[:1]:
            print(f"{nm}: least miss {g[0]:.2f} at x {g[1]:.4f}, 1/alpha {g[2]:.1f}, m {B.brake(g[2]):.1e} GeV; the three at the string {g[3].round(1).tolist()}")
        for x in (.003, .0063, .0126, .025):
            g = min((z for z in best if abs(math.log(z[1] / x)) < .06), key=lambda z: z[0])
            print(f"     x {g[1]:.4f}: miss {g[0]:.2f}, 1/alpha {g[2]:.1f}, m {B.brake(g[2]):.1e}, x^4 M {g[1]**4 * B.string(g[2]):.0e}, the three {g[3].round(1).tolist()}")


def rule(path):
    """is there a rule?  exact, all orders: constant of W, masses, couplings, for both choices of the fields that are on"""
    from sixth_susy_parity import parities
    M, names = load(path)
    E, X, Z = parities(M)
    F = first(M)
    done = set()
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        for nm, off in (("all even on", ()), ("without the first-order ones", [k for k, v in F.items() if v - {"3(4/6)"}])):
            v = vacuum(M, names, odd, off)
            if v is None:
                continue
            on = [i for q in v.i for i in v.kinds[q]]
            if tuple(on) in done:
                continue
            done.add(tuple(on))
            G = Span(Rule(M, on))
            print(f"== {nm}: {len(on)} on, U(1) left {v.left}; a term of W made only of fields that are on: {G.has()}", flush=True)
            for k, (c, w, y) in KINDS.items():
                A, B = comp(M, c, w, y), comp(M, (-c[0], -c[1]), -w, -y)
                m = np.array([[G.has((i, j)) for j in B] for i in A])
                print("  ", k, "allowed even-even", int(m[np.ix_(~odd[A], ~odd[B])].sum()), "of", int((~odd[A]).sum() * (~odd[B]).sum()), " odd-odd", int(m[np.ix_(odd[A], odd[B])].sum()), "of", int(odd[A].sum() * odd[B].sum()), " largest rank", v.match(m), "of", min(m.shape), flush=True)
            q = np.round(6 * M.P @ M.Y, 2) + 0.
            one = np.flatnonzero((abs(M.P @ M.c.T) < .1).all(1) & (abs(M.P @ M.w[0]) < .1) & (abs(q) > .02))
            for y in sorted({abs(x) for x in q[one]}):
                A, B = one[q[one] == y], one[q[one] == -y]
                if len(B):
                    m = np.array([[G.has((i, j)) for j in B] for i in A])
                    print(f"   1({y:g}/6) largest rank {v.match(m)} of {min(m.shape)}", flush=True)


if __name__ == "__main__":
    print("==", sys.argv[1], flush=True)
    dict(proton=proton, order=order, decay=decay, rule=rule, mass=mass, choose=choose, point=point, lazy=lazy, world=world, meet=meet, bound=bound, most=most, guard=guard, shield=shield)[sys.argv[1]](*sys.argv[2:])
