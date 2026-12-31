# ruff: noqa: E501, B905, E741
"""core-exists5: exact massless spectrum of ONE E8 x E8 string (third turn, one Wilson line), and a published control.

WHAT COUNTS AS A FAILURE, written before the first run.  Any one closes the line ("at lowest order" stays):
  K  control: the program does not give the spectrum of hep-th/0301177 (tables II to V), copies and hands included
  1  a level or modular condition fails: 3V, 3A in the lattice; 3(X^2 - 2/3) even at the three kinds of fixed
     point X = V + nA; 3 A^2 even; 3 V.A whole; a twisted state off the steps of 1/3
  2  the sums of three charges of all left-handed states do not close with ONE two-index field
     (sum ppp = c (delta t), c = 1/12, t = sum p), or t is not parallel to V, or t touches the second E8
  3  a coloured state without mass in a turned sector, with the six values off or on
  4  F2: no (3,2), or some coloured state that feels the weak force and is not of that kind and hand
  5  with the values on: a colour triplet keeps zero mass, or a force with colour other than SU(3) does, or the
     weak force stays
  6  D = 0 cannot be solved with six positive sizes for a one-loop term of either sign, or a D-term off the
     charge axes is not zero
  7  some product of the six fields, of any length, alone or with one more massless field, is allowed in W

FIRST RUN (commit 593bf5ec plus the reduction of shifts): 1 to 7 passed and K FAILED.  Cause: Table II of the
paper prints the untwisted multiplet with its hand reversed ("we reversed the chirality to compare directly with
the twisted sectors"), so it is the list of phase 1/3; I had compared the list of phase 2/3.  Both comparisons
are printed now.  Nothing was changed in the part on the string, except that check 7 now drops the rule of
plane 1, which allows more products.

All arithmetic is whole numbers (charges times 18), fractions or symbols.  Generic size of the torus; T^6 is a
product of three planes.  Usage: python core_exists5.py     (seconds, one process)
"""

import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

S = 18
S2 = S * S
bad = []


def ok(tag, cond, text):
    print(f"  [{'ok' if cond else 'FAIL'}] {tag}: {text}")
    if not cond:
        bad.append(tag)


def roots_std():
    r = [
        [x * S if k == i else y * S if k == j else 0 for k in range(8)]
        for i, j in itertools.combinations(range(8), 2)
        for x in (1, -1)
        for y in (1, -1)
    ]
    r += [[s * S // 2 for s in e] for e in itertools.product((1, -1), repeat=8) if np.prod(e) == 1]
    return np.array(r)


def roots_su9():
    r = [
        [S * ((k == i) - (k == j)) for k in range(9)]
        for i, j in itertools.permutations(range(9), 2)
    ]
    for t in itertools.combinations(range(9), 3):
        w = [S * (k in t) - S // 3 for k in range(9)]
        r += [w, [-x for x in w]]
    return np.array(r)


def short(r):
    """0, the 240 vectors of norm 2 and the 2160 of norm 4."""
    s = (r[:, None] + r[None]).reshape(-1, r.shape[1])
    s = np.unique(s[(s * s).sum(1) == 4 * S2], axis=0)
    assert len(r) == 240 and len(s) == 2160 and set((r @ r.T).ravel() % S2) == {0}
    return np.vstack([0 * r[:1], r, s])


def inlat(x, r):
    """E8 is its own dual: x is in it when all products with the roots are whole."""
    return not ((r @ x) % S2).any()


def shorter(x, r):
    while True:
        y = x + r
        n = (y * y).sum(1)
        if n.min() >= x @ x:
            return x
        x = y[n.argmin()]


class Model:
    def __init__(self, r1, r2, V, A):
        self.n1 = r1.shape[1]
        self.r1, self.r2 = r1, r2
        self.V, self.A = [np.array([int(Fr(x) * S) for x in v]) for v in (V, A)]
        z1, z2 = np.zeros((240, r2.shape[1]), int), np.zeros((240, self.n1), int)
        self.roots = np.vstack([np.hstack([r1, z1]), np.hstack([z2, r2])])
        inv = (self.roots @ self.A) % S2 == 0
        ph = (self.roots @ self.V) % S2
        self.gauge = self.roots[inv & (ph == 0)]
        self.untw = {k: self.roots[inv & (ph == k * S2 // 3)] for k in (1, 2)}
        L1, L2 = short(r1), short(r2)
        self.L = (L1, L2)
        self.tw = {}
        for n in (0, 1, -1):
            X = self.V + n * self.A
            # same coset of the lattice, shortest vector first: the set of states does not change
            X = np.hstack([shorter(X[: self.n1], r1), shorter(X[self.n1 :], r2)])
            a, b = L1 + X[: self.n1], L2 + X[self.n1 :]
            na, nb = (a * a).sum(1), (b * b).sum(1)
            top = 4 * S2 // 3
            # the lists reach every state only if |P| <= |X| + sqrt(4/3) stays below sqrt(6) in each E8
            for part in (X[: self.n1], X[self.n1 :]):
                assert float(part @ part / S2) ** 0.5 + (4 / 3) ** 0.5 < 6**0.5
            a, na, b, nb = a[na <= top], na[na <= top], b[nb <= top], nb[nb <= top]
            out = []
            for i in range(len(a)):
                for j in np.nonzero(na[i] + nb <= top)[0]:
                    m = Fr(int(na[i] + nb[j]), 2 * S2)
                    left = Fr(2, 3) - m
                    assert left.denominator in (1, 3)  # steps of 1/3
                    out.append((np.hstack([a[i], b[j]]), {0: 1, 1: 3, 2: 9}[int(left * 3)]))
            self.tw[n] = out

    def simple(self):
        g = self.gauge
        f = np.array([10007 ** (k % 3) + 997 * k * k + 13 * k for k in range(g.shape[1])])
        h = g @ f
        assert (h != 0).all()
        pos = g[h > 0]
        s = {tuple(x) for x in pos}
        sums = {tuple(x + y) for x in pos for y in pos}
        sim = [np.array(x) for x in s - sums]
        comp = []
        left = list(range(len(sim)))
        while left:
            c, todo = [], [left.pop(0)]
            while todo:
                i = todo.pop()
                c.append(i)
                nb = [j for j in left if sim[i] @ sim[j]]
                left = [j for j in left if j not in nb]
                todo += nb
            comp.append([sim[i] for i in c])
        out = []
        for c in comp:
            n = sum(
                1
                for x in g
                if any(x @ y for y in c) and all(not (x @ z) for d in comp if d is not c for z in d)
            )
            out.append((len(c), n, c))
        return sorted(out, key=lambda t: (-t[0], -t[1]))

    def reps(self, states):
        """All weights of one list have one length per oscillator level, so each multiplet is one Weyl orbit."""
        fac = self.simple()
        sim = [x for f in fac for x in f[2]]
        cnt = Counter()
        for p, m in states:
            if all(p @ x >= 0 for x in sim):
                dims = []
                for f in fac:
                    orb, todo = {tuple(p)}, [p]
                    while todo:
                        y = todo.pop()
                        for x in f[2]:
                            z = y - (y @ x) // S2 * x
                            if tuple(z) not in orb:
                                orb.add(tuple(z))
                                todo.append(z)
                    dims.append(len(orb))
                cnt[(tuple(dims), tuple(tuple(int(p @ x) // S2 for x in f[2]) for f in fac))] += m
        return cnt

    def left(self, k):
        """Left-handed: 3 copies of the untwisted list of phase k/3 and 9 of each turned list."""
        return [(p, 3) for p in self.untw[k]] + [(p, 9 * m) for n in self.tw for p, m in self.tw[n]]

    def cubic(self, k):
        """(closes, c, t) for sum ppp = c (delta_ij t_k + 2 more), on the 16 charge axes."""
        P = np.array([p for p, _ in self.left(k)], dtype=object)
        m = np.array([m for _, m in self.left(k)], dtype=object)
        t = (P * m[:, None]).sum(0)
        d = P.shape[1]
        pr = [[Fr(int(i == j)) for j in range(d)] for i in range(d)]
        if self.n1 == 9:
            for i in range(9):
                for j in range(9):
                    pr[i][j] -= Fr(1, 9)
        T = {}
        for i, j, l in itertools.combinations_with_replacement(range(d), 3):
            T[i, j, l] = Fr(int((m * P[:, i] * P[:, j] * P[:, l]).sum()), S2)
        U = {
            x: pr[x[0]][x[1]] * t[x[2]] + pr[x[0]][x[2]] * t[x[1]] + pr[x[1]][x[2]] * t[x[0]]
            for x in T
        }
        c = next((T[x] / U[x] for x in T if U[x]), None)
        return all(T[x] == (c or 0) * U[x] for x in T), c, t


def modular(M):
    n1 = M.n1
    q = lambda x, y: Fr(int(x @ y), S2)  # noqa: E731
    inl = all(inlat(3 * x[:n1], M.r1) and inlat(3 * x[n1:], M.r2) for x in (M.V, M.A))
    lev = [3 * (q(M.V + n * M.A, M.V + n * M.A) - Fr(2, 3)) for n in (0, 1, -1)]
    a, va = 3 * q(M.A, M.A), 3 * q(M.V, M.A)
    good = inl and all(x.denominator == 1 and x % 2 == 0 for x in lev + [a]) and va.denominator == 1
    return (
        good,
        f"3V, 3A in the lattice {inl}; 3(X^2-2/3) = {[str(x) for x in lev]}; 3A^2 = {a}; 3V.A = {va}",
    )


def control():
    print(
        "K. CONTROL, hep-th/0301177: v = (0^5 1 1 2)/3, a1 = (1 1 1 0 0 1 1 5)/3, second E8 untouched"
    )
    t = Fr(1, 3)
    M = Model(
        roots_std(),
        roots_std(),
        [0] * 5 + [t, t, 2 * t] + [0] * 8,
        [t, t, t, 0, 0, t, t, 5 * t] + [0] * 8,
    )
    fac = M.simple()
    print("  forces (rank, roots):", [f[:2] for f in fac])
    ok("K", [f[:2] for f in fac] == [(8, 240)] + [(2, 6)] * 4, "E8 x SU(3)^4, as published")
    print("  ", modular(M)[1])

    def mine(states, mult):
        c = Counter()
        for (dims, lab), m in M.reps(states).items():
            c[
                tuple(
                    (0 if d == 1 else 1 if sum(i * x for i, x in enumerate(la, 1)) == 1 else -1)
                    for d, la in zip(dims[1:], lab[1:])
                )
            ] += mult * m
        return c

    tw = [mine(M.tw[n], 9) for n in (0, 1, -1)]
    # published, 1 = 3, -1 = 3bar; the untwisted list is printed there with the hand reversed
    pub = [
        {(-1, 1, 0, -1): 3},
        {(0, 0, 0, 1): 27, (-1, 1, 0, 0): 9, (1, 0, -1, 0): 9, (0, -1, 1, 0): 9},
        {(0, -1, 0, 0): 27, (0, 0, -1, 1): 9, (-1, 0, 0, -1): 9, (1, 0, 1, 0): 9},
        {(1, 0, 0, 0): 27, (0, 0, 1, 1): 9, (0, -1, -1, 0): 9, (0, 1, 0, -1): 9},
    ]

    def match(got, pub):
        return [
            (pe, si)
            for pe in itertools.permutations(range(4))
            for si in itertools.product((1, -1), repeat=4)
            if all(
                {tuple(si[i] * x[pe[i]] for i in range(4)): m for x, m in g.items()} == p
                for g, p in zip(got, pub)
            )
        ]

    un = {k: mine([(p, 1) for p in M.untw[k]], 3) for k in (1, 2)}
    hits = match([un[1]] + tw, pub)
    print(
        "   matches: three turned tables alone",
        len(match(tw, pub[1:])),
        "| with the untwisted list of phase 1/3",
        len(hits),
        "| of phase 2/3 (first run)",
        len(match([un[2]] + tw, pub)),
    )
    for name, g in zip(("untwisted, phase 1/3", "V", "V+A", "V-A"), [un[1]] + tw):
        print("  ", name, dict(g))
    ok(
        "K",
        bool(hits),
        f"all four tables, copies included, up to names of the SU(3)s and of 3/3bar: {len(hits)} matches",
    )
    res = {k: M.cubic(k)[0] for k in (1, 2)}
    print(
        "   anomalies close with the untwisted list of phase k/3 in the hand of the turned states:",
        res,
    )
    ok("K", sum(res.values()) == 1, "exactly one relative hand closes")
    return next(k for k in res if res[k])


def main():
    hand = control()
    print("\nTHE STRING: first E8 on the nine axes of SU(9), second on the usual eight")
    t, n = Fr(1, 3), Fr(1, 9)
    V = [0] * 5 + [t, t, -t, -t] + [t, t, t, t, 2 * t, 0, 0, 0]
    A = [8 * n] + [-n] * 8 + [0] * 5 + [2 * t, 0, 0]
    M = Model(roots_su9(), roots_std(), V, A)
    fac = M.simple()
    print(
        "  forces (rank, roots):", [f[:2] for f in fac], "and U(1)s:", 16 - sum(f[0] for f in fac)
    )

    print("1. levels")
    good, text = modular(M)
    ok("1", good, text)
    print("   turned states sit on steps of 1/3 (asserted state by state)")

    print("SPECTRUM, left-handed multiplets: copies x (dimensions) [first E8 or second]")
    where = [("1" if any(x[:9].any() for x in f[2]) else "2") + f":{f[1]} roots" for f in fac]
    print("   order of the factors:", where)
    lists = [(f"untwisted (phase {hand}/3)", [(p, 1) for p in M.untw[hand]], 3)]
    lists += [(f"turned, V{n:+d}A", M.tw[n], 9) for n in (0, 1, -1)]
    total = 0
    for name, st, mult in lists:
        for (dims, lab), m in sorted(M.reps(st).items(), key=str):
            print(f"   {name}: {mult * m} x {dims}  labels {lab}")
        total += mult * sum(m for _, m in st)
    print("   left-handed charged states:", total)

    print("2. sums of three charges")
    closes, c, tt = M.cubic(hand)
    ok("2", closes and c == Fr(1, 12), f"all axes at once, one ratio c = {c}")
    k = next(i for i in range(17) if M.V[i])
    ratio = Fr(int(tt[k]), int(M.V[k]))
    ok(
        "2",
        all(tt[i] == ratio * M.V[i] for i in range(9)) and not any(tt[9:]),
        f"t = {ratio} V on the first E8, zero on the second",
    )
    print("   other relative hand closes:", M.cubic(3 - hand)[0])

    # colour = axes 1,2,3; weak = axes 6,7
    col = np.zeros((2, 17), int)
    col[0, :2], col[1, 1:3] = (1, -1), (1, -1)
    wk = np.zeros(17, int)
    wk[5:7] = 1, -1
    C = lambda p: tuple(int(x) for x in (col @ p) // S)  # noqa: E731
    W = lambda p: int(wk @ p) // S  # noqa: E731
    print("3a. turned sectors, values off")
    ncol = sum(m for n in M.tw for p, m in M.tw[n] if any(C(p)))
    ok("3", ncol == 0, f"coloured massless states: {ncol}")

    print("4. F2, values off: every massless left-handed fermion, gluinos and the like included")
    three, bar = {(1, 0), (-1, 1), (0, -1)}, {(0, 1), (1, -1), (-1, 0)}
    fer = M.left(hand) + [(p, 1) for p in M.gauge]
    kind = Counter()
    for p, m in fer:
        if any(C(p)):
            kind["3" if C(p) in three else "3bar" if C(p) in bar else "8", abs(W(p))] += m
    print("   states (colour, |weak label|):", dict(kind))
    q = {x for x, w in kind if w}
    other = sum(m for p, m in fer if any(C(p)) and abs(W(p)) > 1)
    ok(
        "4",
        len(q) == 1 and "8" not in q and other == 0,
        f"weak doublets with colour are all {q}: {sum(kind[x, 1] for x in q) // 6} quark doublets, no mirror",
    )
    chi = Counter()
    for p, m in M.left(hand):
        if any(C(p)):
            chi["3" if C(p) in three else "3bar"] += m
    print("   chiral triplets and antitriplets:", {x: v // 3 for x, v in chi.items()})

    print("5. values on: plane 1, a = 6-4, 8-6, 4-8 and b = 7-5, 9-7, 5-9")
    # a field with charge e_i - e_j is the matrix unit E_ij
    on = [(6, 4), (8, 6), (4, 8), (7, 5), (9, 7), (5, 9)]
    vec = []
    for i, j in on:
        p = np.zeros(17, int)
        p[i - 1], p[j - 1] = S, -S
        vec.append(p)
    inlist = {tuple(p) for p in M.untw[1]}
    print(
        "   phase of the six under V: 1/3 for all:",
        all(tuple(p) in inlist for p in vec),
        "| in the list of the hand of the turned states:",
        all(tuple(p) in {tuple(x) for x in M.untw[hand]} for p in vec),
    )
    sg = 1 if hand == 1 else -1  # the left-handed fields are the ones of phase hand/3
    if sg == -1:
        vec, on = [-p for p in vec], [(j, i) for i, j in on]
    ok(
        "5",
        all(tuple(p) in {tuple(x) for x in M.untw[hand]} for p in vec),
        "the six are left-handed fields of plane 1",
    )
    v = sp.symbols("v1:4 w1:4", positive=True)
    Phi = sp.zeros(9, 9)
    for (i, j), x in zip(on, v):
        Phi[i - 1, j - 1] = x
    unit = {}
    for lab, L in (("lam", M.gauge), ("psi", M.untw[hand])):
        unit[lab] = [(int(np.argmax(p[:9])), int(np.argmin(p[:9])), p) for p in L if p[:9].any()]
        assert all(
            sorted(p[:9])[1:-1] == [0] * 7 for _, _, p in unit[lab]
        )  # only SU(9) roots are left by A

    def E(i, j):
        m = sp.zeros(9, 9)
        m[i, j] = 1
        return m

    def block(X, Y, F):
        return sp.Matrix(
            len(X),
            len(Y),
            lambda a, b: (F * (E(*X[a][:2]) * E(*Y[b][:2]) - E(*Y[b][:2]) * E(*X[a][:2]))).trace(),
        )

    dets = {}
    for nm, X, Y, F in (
        ("plane 2 with plane 3", "psi", "psi", Phi),
        ("partners of forces with plane 1", "lam", "psi", Phi.T),
    ):
        for mu in sorted(three | bar):
            x = [u for u in unit[X] if C(u[2]) == mu]
            y = [u for u in unit[Y] if C(u[2]) == tuple(-z for z in mu)]
            assert len(x) == len(y)
            dets[nm, mu] = sp.factor(block(x, y, F).det())
    for nm in ("plane 2 with plane 3", "partners of forces with plane 1"):
        ds = sorted({str(d) for (a, _), d in dets.items() if a == nm})
        print(f"   {nm}: blocks {len(x)} x {len(x)} per colour, determinants {ds}")
    ok(
        "5",
        all(d.is_nonzero for d in dets.values()),
        "no determinant vanishes for values that are not zero: every triplet, and every coloured force outside SU(3), weighs",
    )
    # the forces that stay: matrices without phase that commute with Phi and with its transpose
    num = Phi.subs(dict(zip(v, (1, 1, 1, 2, 2, 2))))
    gen = [(C(p), E(i, j)) for i, j, p in unit["lam"]] + [
        ((0, 0), E(i, i) - E(8, 8)) for i in range(8)
    ]
    neut = [m for c0, m in gen if c0 == (0, 0)]
    com = sp.Matrix([list(num * m - m * num) + list(num.T * m - m * num.T) for m in neut])
    stay = [m for m in com.T.nullspace()]
    diag = all(
        all(
            sum((x[a] * neut[a] for a in range(len(neut))), sp.zeros(9, 9))[i, j] == 0
            for i in range(9)
            for j in range(9)
            if i != j
        )
        for x in stay
    )
    ok(
        "5",
        diag and len(stay) == 4,
        f"colourless forces of the first E8 that stay: {len(stay)}, all charge axes (two of them of SU(3)); the weak force is broken",
    )

    print("3b. turned sectors, values on (equal sizes in a, equal in b: a free surface)")
    a = np.array(vec)
    B = [sp.Matrix([int(x) // S for x in p]) for p in (a[0], a[1], a[3], a[4])]
    B = sp.Matrix.hstack(*B)
    proj = sp.eye(17) - B * (B.T * B).inv() * B.T
    pr3 = np.array((3 * proj).tolist(), dtype=int)
    counts = {}
    for n in (0, 1, -1):
        X = M.V + n * M.A
        f = np.unique((M.L[0] + X[:9]) @ pr3[:9, :9].T, axis=0)  # charges times 54
        g = M.L[1] + X[9:]
        nf, ng = (f * f).sum(1), 9 * (g * g).sum(1)
        top = 8 * 9 * S2 // 9  # p^2 <= 8/9
        tot = colour = 0
        ng = ng[ng <= top]
        for i in np.nonzero(nf <= top)[0]:
            for y in ng[nf[i] + ng <= top]:
                left = Fr(4, 9) - Fr(int(nf[i] + y), 2 * 9 * S2)
                assert left.denominator in (1, 3)
                m = {0: 1, 1: 5}[int(left * 3)]  # 3 + 2 turned oscillators
                tot += m
                colour += m * bool((col[:, :9] @ f[i]).any())
        counts[n] = (tot, sum(m for _, m in M.tw[n]), colour)
    print("   massless states per fixed point (on, off, coloured on):", counts)
    ok(
        "3",
        all(x[2] == 0 for x in counts.values()),
        "coloured massless turned states with the values on: none",
    )
    ok(
        "3",
        all(x[0] == x[1] for x in counts.values()),
        "same number on and off, as it must be on a flat line",
    )

    print("6. D = 0")
    K = (Phi * Phi.T - Phi.T * Phi).applyfunc(sp.expand)
    ok(
        "6",
        all(K[i, j] == 0 for i in range(9) for j in range(9) if i != j),
        "off the charge axes: zero for any six sizes",
    )
    for sign in (1, -1):
        s = sp.symbols("s1:7")
        eq = [
            sum(s[i] * int(vec[i][k]) for i in range(6)) / S
            + sign * int(tt[k]) * sp.Rational(1, S) * sp.Rational(1, 10**4)
            for k in range(17)
        ]
        sol = sp.solve(eq + [s[2] - 1, s[5] - 4], s, dict=True)
        val = [sol[0][x] for x in s] if sol else []
        ok(
            "6",
            bool(val) and all(x > 0 for x in val),
            f"one-loop term {sign:+d} t/10^4: squares of the six sizes {[str(x) for x in val]}",
        )

    print(
        "7. products allowed in W: turn number k = 0 mod 3, and sum R = 1 mod 3 in planes 1, 2, 3"
    )
    axes = np.array([[int(M.V[i]) for i in range(17)]])
    print("   field   charge (nine axes)            phase V  phase A  R        k  charge along t")
    for (i, j), p in zip(on, vec):
        print(
            f"   {i}-{j}",
            [int(x) // S for x in p[:9]],
            Fr(int(p @ M.V) % S2, S2),
            Fr(int(p @ M.A) % S2, S2),
            "(1,0,0) 0",
            Fr(int((axes @ p)[0]), S2),
        )
    third = Fr(1, 3)
    X = {
        f"untwisted, plane {i + 1}": (0, tuple(Fr(int(i == j)) for j in range(3))) for i in range(3)
    }
    for i in range(3):
        for j in range(3):
            X[f"shape {i + 1},{j + 1}bar"] = (
                0,
                tuple(Fr(int(x == i) - int(x == j)) for x in range(3)),
            )
    X["turned"] = (1, (third,) * 3)
    for j in range(3):
        X[f"turned, one oscillator {j + 1}bar"] = (1, tuple(third - int(x == j) for x in range(3)))
    law = lambda k, R: k % 3 == 0 and all((x - 1) % 3 == 0 for x in R)  # noqa: E731
    U = [X[f"untwisted, plane {i}"] for i in (1, 2, 3)]
    add = lambda f: (sum(x[0] for x in f), tuple(sum(x[1][i] for x in f) for i in range(3)))  # noqa: E731
    assert (
        law(*add(U))
        and law(*add([X["turned"]] * 3))
        and not law(*add([U[0]] * 3))
        and not law(*add([U[0], U[0], U[1]]))
    )
    print("   rule tried on known products: U1U2U3 yes, TTT yes, U1U1U1 no, U1U1U2 no")
    weak = lambda k, R: law(k, (1, R[1], R[2]))  # rule of plane 1 dropped: more products pass   # noqa: E731
    hit = [n for n in range(9) if weak(0, (n, 0, 0))]
    for name, (k, R) in X.items():
        hit += [(name, n) for n in range(9) if weak(k, (R[0] + n, R[1], R[2]))]
    ok(
        "7",
        not hit,
        f"n = 0 to 8 fields on (planes 2 and 3 do not see n, so any n), alone or with one of {len(X)} kinds of massless field: {hit}",
    )
    print(
        "   planes 2 and 3 decide: the six have R = 0 there, and no field that is not turned has R = 1 in both"
    )
    G = sp.Matrix(9, 9, lambda i, j: sp.Symbol(f"p{i}{j}"))
    H = sp.Matrix(9, 9, lambda i, j: sp.Symbol(f"q{i}{j}"))
    W3 = (Phi * (G * H - H * G)).trace()
    zero = {x: 0 for x in list(G) + list(H)}
    ok(
        "7",
        all(sp.diff(W3, x).subs(zero) == 0 for x in zero),
        "the exact cubic W has no slope there",
    )
    print("\nRESULT:", "no failure" if not bad else f"FAILURES {sorted(set(bad))}")


if __name__ == "__main__":
    main()
