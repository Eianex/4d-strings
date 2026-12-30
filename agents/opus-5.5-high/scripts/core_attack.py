"""core-attack: exact checks on real strings that try to break step 1 and 'our quarks -> D = 4'.

No scan. Four small exact computations (fractions):
 1. the identity of core-timelike2 1.5 C on the closed example with own spin of level 3;
 2. the published 8D throat with SU(16): colour, weak force and the sum b k2 = 12 N k3;
 3. one Standard Model family from D8-branes at angles in D = 8 (open strings, own example);
 4. a dilaton linear in time: how fast the couplings would run today.
Run: python agents/opus-5.5-high/scripts/core_attack.py
"""

from fractions import Fraction as Fr
from itertools import combinations, product
from math import factorial

H = Fr(1, 2)
D = 4
ETA = [-1, 1, 1, 1]
PAIRS = list(combinations(range(D), 2))

# ---------------------------------------------------------------- 1. Fock space
# An operator is (kind, index, mode). Kinds: J (boson), P (psi), C (chi, index in PAIRS).
# State: {tuple of creation operators in canonical order: coefficient}; |p> is the empty tuple.


def metric(a, b):
    if a[0] != b[0] or a[1] != b[1]:
        return 0
    if a[0] == "C":
        i, j = PAIRS[a[1]]
        return ETA[i] * ETA[j]
    return ETA[a[1]]


def add(s, k, v):
    if v:
        s[k] = s.get(k, 0) + v
        if s[k] == 0:
            del s[k]


def act(op, state, p):
    kind, idx, m = op
    out = {}
    for word, c in state.items():
        if kind == "J" and m == 0:
            add(out, word, c * p[idx])
        elif m < 0:
            if kind == "J":
                add(out, tuple(sorted(word + (op,))), c)
            elif op not in word:
                bos = tuple(o for o in word if o[0] == "J")
                fer = [o for o in word if o[0] != "J"]
                pos = sum(1 for o in fer if o < op)
                add(out, tuple(sorted(bos + tuple(fer) + (op,))), c * (-1) ** pos)
        else:
            fer = [o for o in word if o[0] != "J"]
            for k, o in enumerate(word):
                if o[2] == -m and metric(op, o):
                    val = metric(op, o)
                    if kind == "J":
                        val *= m
                    else:
                        val *= (-1) ** fer.index(o)
                    add(out, word[:k] + word[k + 1:], c * val)
    return out


def plus(a, b, f=1):
    out = dict(a)
    for k, v in b.items():
        add(out, k, f * v)
    return out


MODES = [Fr(k, 2) for k in (-5, -3, -1, 1, 3, 5)]


def bilinear(a, b, n, state, p):
    """Mode n of :ab: with distinct fermions (no ordering constant)."""
    out = {}
    for r in MODES:
        s = n - r
        if s in MODES:
            out = plus(out, act((*a, s), act((*b, r), state, p), p)) if r > 0 else plus(
                out, act((*b, r), act((*a, s), state, p), p), -1)
    return out


def chi(i, j):
    """chi^{ij} with upper indices: (sign, field)."""
    return (1, ("C", PAIRS.index((i, j)))) if i < j else (-1, ("C", PAIRS.index((j, i))))


def spin_psi(m, n, k, state, p):
    return bilinear(("P", m), ("P", n), k, state, p)


def spin_chi(m, n, k, state, p):
    """S'^{mn} = chi^{m r} chi^n_r."""
    out = {}
    for r in range(D):
        if r not in (m, n):
            s1, a = chi(m, r)
            s2, b = chi(n, r)
            out = plus(out, bilinear(a, b, k, state, p), s1 * s2 * ETA[r])
    return out


def g_cubic(n, state, p):
    """Mode n of the sum over triples i<j<k of chi^{ij} chi^{jk} chi^{ki} with lowered indices."""
    out = {}
    for i, j, k in combinations(range(D), 3):
        fs = [chi(i, j), chi(j, k), chi(k, i)]
        sg = fs[0][0] * fs[1][0] * fs[2][0] * ETA[i] * ETA[j] * ETA[k]
        a, b, c = (f[1] for f in fs)
        for r, s in product(MODES, MODES):
            t = n - r - s
            if t not in MODES:
                continue
            ops = [(*a, r), (*b, s), (*c, t)]
            # normal order: annihilators to the right, with the sign of the permutation
            order = sorted(range(3), key=lambda q: ops[q][2] > 0)
            inv = sum(1 for x, y in combinations(range(3), 2) if order[x] > order[y])
            st = state
            for q in reversed(order):
                st = act(ops[q], st, p)
            out = plus(out, st, sg * (-1) ** inv)
    return out


def g_free(n, state, p):
    """Mode n of psi.J."""
    out = {}
    for mu in range(D):
        for r in MODES:
            m = n - r
            a, b = ("P", mu, r), ("J", mu, int(m))
            st = act(b, act(a, state, p), p)
            out = plus(out, st, ETA[mu])
    return out


def identity():
    p = [Fr(1), Fr(0), Fr(0), Fr(1)]
    e = [Fr(1), Fr(0), Fr(0), Fr(0)]  # e.p = -1, a turned polarisation
    start = {}
    for mu in range(D):
        add(start, (("P", mu, -H),), e[mu] * ETA[mu])
    # G = psi.J + kappa * cubic; G_{1/2} on the state, both parts
    low = g_free(H, start, p)
    assert g_cubic(H, start, p) == {}
    ep = sum(ETA[m] * e[m] * p[m] for m in range(D))
    assert low == {(): ep}
    free, cub = g_free(-Fr(3, 2), low, p), g_cubic(-Fr(3, 2), low, p)
    vac = {(): Fr(1)}
    c3 = g_cubic(Fr(3, 2), g_cubic(-Fr(3, 2), vac, p), p)[()]
    print("1. identity on the closed example, D = 4, k = 3")
    # the cubic is antihermitian, so its hermitian norm is -c3 and kappa = i / sqrt 2
    kap2 = -2 / c3
    print("   hermitian norm of the cubic:", -c3, " so |kappa|^2 =", kap2,
          "(central charge 3 of six fermions)")
    neg = 0
    for m, n in PAIRS:
        left_free = plus(spin_psi(m, n, 1, free, p), spin_chi(m, n, 1, free, p))
        left_cub = plus(spin_psi(m, n, 1, cub, p), spin_chi(m, n, 1, cub, p))
        want = {}
        add(want, (("P", m, -H),), ep * p[n])
        add(want, (("P", n, -H),), -ep * p[m])
        ratio = {k: v / want[k] for k, v in left_free.items()} if want else {}
        assert set(left_free) == set(want) and len(set(ratio.values())) <= 1
        ((word, coef),) = left_cub.items()
        assert word == (("C", PAIRS.index((m, n)), -H),)
        for g in (g_free, g_cubic):
            assert g(H, left_cub, p) == {}  # physical
        norm = (coef / ep) ** 2 * kap2 * ETA[m] * ETA[n]
        sign = next(iter(ratio.values())) if ratio else "-"
        neg += norm < 0
        print(f"   S^{m}{n}: rotated graviton x {sign}; chi^{m}{n} x {coef / ep} kappa, "
              f"norm {norm}")
    print("   negative-norm states caught:", neg)
    assert neg == 3


# ---------------------------------------------------------------- 2. SU(16) in D = 8
def su16():
    print("2. throat of the 6-brane, D = 8: left fermions in the 120 of SU(16)")
    print("   b = triplets minus antitriplets, all levels 1")
    for z in range(1, 7):
        w = 16 - 3 - 2 * z
        quark, trip, anti = z, 2 * z + w, 1
        b = trip - anti
        k3, k2 = 1, z  # embedding indices
        print(f"   16 = 3 + {z} x 2 + {w} x 1: quark doublets N = {quark}, b = {b},"
              f" b k2 = {b * k2}, 12 N k3 = {12 * quark * k3}")
        assert b * k2 == 12 * quark * k3
    # irreducible part: tr_A F^5 = (n - 16) tr F^5 + 10 tr F^2 tr F^3
    x = [Fr(v) for v in (1, 2, -3, 5, -1, -4, 7, 3, -2, -8, 6, 1, -9, 4, 2, -4)]
    s = [sum(v**q for v in x) for q in range(6)]
    assert s[1] == 0
    assert sum((x[i] + x[j]) ** 5 for i, j in combinations(range(16), 2)) == 10 * s[2] * s[3]
    print("   tr_120 F^5 = 10 tr F^2 tr F^3 exactly: one B field pays all of it")


# ---------------------------------------------------------------- 3. D8-branes at angles, D = 8
def branes():
    n_ = {"a": 3, "b": 2, "c": 1, "d": 1}
    cyc = {"a": (1, 0), "b": (0, 1), "c": (-1, -1), "d": (-2, -1)}
    y = {"a": Fr(1, 6), "b": Fr(0), "c": Fr(-1, 2), "d": Fr(1, 2)}
    print("3. D8-branes on 1-cycles of a two-torus, D = 8: own example, not from a paper")
    for q in (0, 1):
        assert sum(n_[s] * cyc[s][q] for s in n_) == 0
        assert sum(n_[s] * y[s] * cyc[s][q] for s in n_) == 0
    print("   charges of the branes add to zero; hypercharge has no mixed term: massless")
    inter = {}
    for s, t in combinations("abcd", 2):
        i = cyc[s][0] * cyc[t][1] - cyc[s][1] * cyc[t][0]
        inter[s, t] = i
        charge = (y[s] - y[t]) * (1 if i > 0 else -1)
        print(f"   {s}{t}: {abs(i)} left field(s), sizes {n_[s]} x {n_[t]}, "
              f"{'(s, t*)' if i > 0 else '(s*, t)'}, Y = {charge}")
    # anomaly: degree-5 part of sum I_ab ch(F_a) ch(-F_b), numeric eigenvalues
    f = {"a": [2, 3, -7], "b": [5, -1], "c": [4], "d": [-6]}

    def ch(s, k):
        return sum(Fr(v) ** k for v in f[s]) / factorial(k)

    full = sum(i * ch(s, k) * (-1) ** (5 - k) * ch(t, 5 - k)
               for (s, t), i in inter.items() for k in range(6))
    # products only: X_k = sum n_a ch_k, Y_k = sum m_a ch_k, with X_0 = Y_0 = 0
    xs = [sum(cyc[s][0] * ch(s, k) for s in f) for k in range(6)]
    ys = [sum(cyc[s][1] * ch(s, k) for s in f) for k in range(6)]
    assert xs[0] == ys[0] == 0
    fact = sum((-1) ** (5 - k) * xs[k] * ys[5 - k] for k in range(1, 5))
    assert full == fact != 0
    print("   ten-form anomaly = sum of products X_k Y_(5-k), k = 1..4:", full == fact)
    left = {"triplets": 2 * inter["a", "b"], "antitriplets": -(inter["a", "c"] + inter["a", "d"])}
    print("   left", left, "; antiquarks with weak force: 0; one angle at each crossing: tachyon")
    assert left == {"triplets": 2, "antitriplets": 2}


# ---------------------------------------------------------------- 4. dilaton linear in time
def dilaton():
    print("4. dilaton linear in time: a ~ t, strength ~ t^-(D-2) (Hellerman-Swanson 2.41-2.47)")
    age, clock = 13.8e9, 2.1e-18  # years; |central value| + one sigma of 1.0(1.1)e-18 per year
    for d in (4, 8):
        rate = (d - 2) / age
        print(f"   D = {d}: |d alpha/dt|/alpha = {rate:.1e} per year, "
              f"{rate / clock:.0e} times the clock limit")


if __name__ == "__main__":
    identity()
    su16()
    branes()
    dilaton()
    print("carriers of a side of 12, 3 (10 - D):", {d: 3 * (10 - d) for d in (9, 8, 6, 4)})
