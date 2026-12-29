"""CORE-3: the operator of order three behind 1/72 and 1/144 (report core-order3.md).

Exact fractions only, one chiral side, light cone. Run: python core_order3.py  (a few seconds).
Real boson with modes a + Z: vacuum energy -B2(a)/4; real fermion +B2(a)/4; B2(a) = a^2 - a + 1/6.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd

H = F(1, 2)


def b2(a):
    a = a % 1
    return a * a - a + F(1, 6)


def energy(a, fermion):
    """Vacuum energy of one real field."""
    return (b2(a) if fermion else -b2(a)) / 4


def plane(t):
    """NS energy of one plane (2 real bosons, 2 real fermions) turned by t."""
    return 2 * energy(t, False) + 2 * energy(t + H, True)


# 1. One rule for the steps: turn by 1/p AND change statistics divides the energy by p.
def rule_of_primes():
    start = {(F(0), False)}
    s2 = start | {(a + H, not f) for a, f in start}
    s3 = s2 | {((a + F(1, 3)) % 1, not f) for a, f in s2}
    out = []
    for s in (start, s2, s3):
        out.append(sum(energy(a, f) for a, f in s))
    assert out == [F(-1, 24), F(-1, 16), F(-1, 12)]
    for a, f in s2:  # each single term is divided by 3 exactly, with either sense of the turn
        for k in (1, 2):
            assert energy(a + F(k, 3), not f) == energy(a, f) / 3
    # which p do it turn by turn, and which only on average over k = 1..p-1
    single = {}
    for p in (2, 3, 5, 7):
        pts = [F(0)] if p == 2 else [F(0), H]
        vals = [[energy(a + F(k, p), True) / energy(a, False) for k in range(1, p)] for a in pts]
        single[p] = all(v == F(1, p) for r in vals for v in r)
        assert all(sum(r) / (p - 1) == F(1, p) for r in vals)
    assert single == {2: True, 3: True, 5: False, 7: False}
    # a second use of the 2, or the wrong statistics, spoils it
    assert energy(F(1, 4), False) != energy(H, True) / 2
    assert energy(F(1, 3), False) == F(1, 72) and energy(F(1, 6), True) == F(1, 144)
    return s3


# 2. The block: spacetime plane and its image; what each number of directions needs.
def blocks():
    assert plane(F(0)) == F(-1, 8) and plane(F(1, 6)) == F(-1, 24)
    # the element of order six acts on (X0, psi0, X1, psi1) with these fractions of a turn
    gamma = [F(0), H, F(1, 6), (H + F(1, 6)) % 1]
    assert sorted(min(x, 1 - x) for x in gamma) == [0, F(1, 6), F(1, 3), H]
    rows = []
    for n in (2, 4):  # transverse directions; the image needs conjugate pairs, so n is even
        e = F(n, 2) * (plane(F(0)) + plane(F(1, 6)))
        rows.append((n + 2, e, 3 * n, 12 - 3 * n))
    assert rows == [(4, F(-1, 6), 6, 6), (6, F(-1, 3), 12, 0)]
    # D = 6: the block's own fermion mode 1/3 is massless. D = 4: 1/6 is only the image's boson.
    # rest of zero energy: -1/8+t/2 -1/8+u/2 = 0  <=>  u = 1/2 - t; odd state at 1/6 -> 1/3.
    sols = [(F(i, 24), F(j, 24)) for i in range(12) for j in range(i, 12)
            if plane(F(i, 24)) + plane(F(j, 24)) == 0]
    assert all(t + u == H for t, u in sols)
    assert [s for s in sols if H - s[1] == F(1, 6)] == [(F(1, 6), F(1, 3))]
    return rows


# 3. Cross-plane supercurrents S_ij = psi_i dXbar_j + psibar_j dX_i in the sector (0,1/6,1/6,1/3).
def currents():
    t = [F(0), F(1, 6), F(1, 6), F(1, 3)]
    res = {}
    for i in range(4):
        for j in range(i, 4):
            for sg in (1, -1):  # -1: plane j read with the opposite orientation
                # both terms carry the same phase: t_i - sg t_j, plus the antiperiodic half
                res[i, j, sg] = (t[i] - sg * t[j] + H) % 1
    assert res[0, 1, 1] in (F(1, 3), F(2, 3))  # third-moded: the map 1/24->1/72, 1/48->1/144
    assert res[1, 3, -1] == 0 and res[2, 3, -1] == 0  # zero mode: Q^2 = L0 - c/24 on (1/6, 1/3)
    # N = 2 with c = 6: flow by 1/6 takes the twisted vacuum to a chiral primary h = |q|/2
    t1, c = F(1, 6), 6
    h = t1 * (1 - t1) / 2 + t1 * t1 / 2
    q, eta = t1, -F(1, 6)
    h0, q0 = h + eta * q + eta**2 * F(c, 6), q + eta * F(c, 3)
    assert h == F(1, 12) and h0 == abs(q0) / 2
    return res


# 4. Triality of SO(8).
def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def triality():
    vec = [tuple(F(s) if k == i else F(0) for k in range(4)) for i in range(4) for s in (1, -1)]
    spin = [tuple(H * s for s in e) for e in product((1, -1), repeat=4)]
    s8 = [w for w in spin if sum(x < 0 for x in w) % 2 == 0]
    c8 = [w for w in spin if sum(x < 0 for x in w) % 2 == 1]
    # simple roots a1, a2 (centre), a3, a4; triality: a1 -> a3 -> a4 -> a1
    a1, a2, a3, a4 = (1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)

    def solve(basis, x):  # coordinates of x in the basis, exact Gauss
        m = [[F(basis[c][r]) for c in range(4)] + [F(x[r])] for r in range(4)]
        for c in range(4):
            p = next(r for r in range(c, 4) if m[r][c] != 0)
            m[c], m[p] = m[p], m[c]
            m[c] = [v / m[c][c] for v in m[c]]
            for r in range(4):
                if r != c:
                    m[r] = [u - m[r][c] * v for u, v in zip(m[r], m[c], strict=True)]
        return [m[r][4] for r in range(4)]

    def sig(x):
        k = solve([a1, a2, a3, a4], x)
        return tuple(sum(k[i] * F(b[r]) for i, b in enumerate((a3, a2, a4, a1))) for r in range(4))

    img = lambda ws: {sig(w) for w in ws}  # noqa: E731
    assert img(vec) in (set(s8), set(c8)) and img(vec) != set(vec)
    assert {tuple(sig(sig(sig(w)))) for w in vec} == set(vec)
    # a turn fixed by triality has the same angles on 8v, 8s, 8c; it leaves one plane still
    turn = (F(0), F(1, 6), F(1, 6), F(-1, 3))
    ang = [Counter(dot(turn, w) % 1 for w in ws) for ws in (vec, s8, c8)]
    assert ang[0] == ang[1] == ang[2] and ang[0][F(0)] == 2
    still = [w for w in permutations((F(0), F(1, 6), F(1, 6), F(1, 3))) if sig(w) == w]
    assert set(still) == {(F(1, 3), F(1, 6), F(1, 6), F(0))}  # largest = a + b
    # the spacetime rotation is not fixed: spins 0, 1 on the vector, 1/2 on both spinors
    rot = (F(1), F(0), F(0), F(0))
    assert [sorted({abs(dot(rot, w)) for w in ws}) for ws in (vec, s8)] == [[0, 1], [H]]
    assert sig(rot) != rot
    # the signs (-1)^F, (-1)^S, (-1)^C: rows act on classes O, V, S, C; triality permutes them
    signs = {"F": (1, -1, 1, -1), "S": (1, 1, -1, -1), "C": (1, -1, -1, 1)}
    cyc = lambda s: (s[0], s[3], s[1], s[2])  # V -> S -> C -> V  # noqa: E731
    assert {cyc(s) for s in signs.values()} == set(signs.values())
    # group on the four classes with signs: (Z2 x Z2) : Z3, orders of its elements
    e = ((0, 1, 2, 3), (1, 1, 1, 1))

    def mul(g, h):
        perm = tuple(g[0][h[0][i]] for i in range(4))
        return perm, tuple(h[1][i] * g[1][h[0][i]] for i in range(4))

    def gen(gs):
        grp, new = {e}, {e}
        while new:
            new = {mul(g, x) for g in gs for x in new} - grp
            grp |= new
        return grp

    def order(g):
        n, x = 1, g
        while x != e:
            x, n = mul(g, x), n + 1
        return n

    s, f = ((0, 2, 3, 1), (1, 1, 1, 1)), ((0, 1, 2, 3), signs["F"])
    a_four = gen([s, f])
    swap = ((0, 2, 1, 3), (1, 1, 1, 1))  # exchanges V and S
    s_four, s_three = gen([s, f, swap]), gen([s, swap])
    orders = [Counter(map(order, g)) for g in (a_four, s_four, s_three)]
    assert [len(g) for g in (a_four, s_four, s_three)] == [12, 24, 6]
    assert all(6 not in o for o in orders)
    # twisted sector: Cartan bosons have turns 0, 0, 1/3, 2/3 = one single + one 3-cycle
    e_tw = sum(energy(a, False) for a in (F(0), F(0), F(1, 3), F(2, 3)))
    assert e_tw == F(-1, 24) + F(-1, 72) == F(-1, 18) == 8 * F(-1, 144)
    # character theta_{A2}(q^(1/3)) / (eta(q) eta(q^(1/3))), in powers of q^(1/3)
    n = 7
    ser = [0] * n
    for x in range(-9, 10):
        for y in range(-9, 10):
            k = x * x - x * y + y * y
            if k < n:
                ser[k] += 1
    for step in (1, 3):
        for m in range(step, n, step):
            for k in range(m, n):
                ser[k] += ser[k - m]
    assert ser[:2] == [1, 7]
    return {"orders": orders, "h twist": e_tw + F(4, 24),
            "with 8 untwisted bosons": F(-8, 24) + e_tw, "levels q^(k/3)": ser}


# 5. Literal reading: the image carries the spacetime index (possible only for two directions).
def helicity(nmax=6):
    """Helicity content of (0, image) with the image fields turning with the spacetime plane."""
    unit = 6
    res = {}
    for sector in (1, -1):
        modes = []  # (energy in sixths, helicity, fermion)
        for hel in (1, -1):
            for a, f in ((F(0), 0), (H, 1), (F(hel * sector, 6), 0), (H + F(hel * sector, 6), 1)):
                k = int((a % 1) * unit) or unit
                while k <= nmax:
                    modes.append((k, hel, f))
                    k += unit
        st = Counter({(0, 0, 0): 1})  # level, helicity, parity
        for k, hel, f in modes:
            new = Counter()
            for (lv, h, p), c in st.items():
                for m in range(0, (1 if f else nmax) + 1):
                    if lv + m * k > nmax:
                        break
                    new[lv + m * k, h + m * hel, (p + m * f) % 2] += c
            st = new
        res[sector] = st
    out = {}
    for par in (0, 1):
        for lv in range(nmax + 1):
            c = Counter()
            for st in res.values():
                for (a, h, p), m in st.items():
                    if a == lv and p == par:  # both senses of the turn together
                        c[h] += m
            top = max(map(abs, c), default=0)
            ok = all(c[h] >= c[h + 1] for h in range(top + 1))
            word = "massive, full spins" if ok else "massive, NOT full spins"
            out[par, lv] = (dict(sorted(c.items(), reverse=True)), word if lv > 1 else "m^2 <= 0")
    return out


# 6. Central charges: ghosts of a spin-s constraint, and the number each algebra asks for.
def ghosts(spins):
    """spins: (s, fermionic current?) ; commuting ghosts for fermionic currents."""
    return -sum((-1 if f else 1) * 2 * (6 * s * s - 6 * s + 1) for s, f in spins)


def charges():
    g = {"Virasoro": [(2, 0)], "N=1": [(2, 0), (F(3, 2), 1)],
         "N=2": [(2, 0), (F(3, 2), 1), (F(3, 2), 1), (1, 0)], "W3": [(2, 0), (3, 0)]}
    c = {k: -ghosts(v) for k, v in g.items()}
    assert c == {"Virasoro": 26, "N=1": 15, "N=2": 6, "W3": 100}
    # Argyres-Tye count D = 2 + 24 v / c0, c_crit = D c0 (their eqs. 6-8)
    fss = {k: (F(2, k + 2), F(3 * k, k + 2)) for k in (2, 4, 8)}
    c["FSS (K, v, c0, D, Dc0)"] = [(k, v, c0, 2 + 24 * v / c0, (2 + 24 * v / c0) * c0)
                                   for k, (v, c0) in fss.items()]
    v, c0 = F(1, 6), 2
    c["prime step 3"] = (v, c0, 2 + 24 * v / c0, (2 + 24 * v / c0) * c0)
    # G = eps.dX closes on T alone only if the T-coefficients agree: 2 h/c_eps = 2 (eps of c_eps)
    c["closure 2h/c, needs 2"] = {"free fermion": 2 * H / H, "cubic N=2, h=1/6, c=1": 2 * F(1, 6)}
    # spin of an order-3 current (simple current): r (N-1)/(2N) mod 1
    c["spins mod 1, order 3"] = sorted({F(r * 2, 6) % 1 for r in range(3)})
    return c


# 7. Order three never changes statistics: homomorphisms Z_n -> {+1, -1}
def statistics():
    return {n: [s for s in (1, -1) if s**n == 1] for n in (2, 3, 6)}


# 8. Test asked by core-mode: do ghosts give -1/3 in class W and 0 in A, Abar?
def class_ghosts():
    """Two conjugate constraints of order-3 charge: modes a in W, a +- 1/3 in A and Abar.

    A ghost pair costs +B2(a)/2 (bosonic current) or -B2(a)/2 (fermionic current).
    """
    rows = {}
    for name, a, sign in (("boson current", F(0), 1), ("fermion current", H, -1)):
        w = 2 * sign * b2(a) / 2
        m = sign * (b2(a + F(1, 3)) + b2(a - F(1, 3))) / 2
        assert m == -w / 3 and w > 0
        rows[name] = (w, m)
    # x from charged ghosts, s from neutral ones: x + s = -1/3 and -x/3 + s = 0
    x = F(-1, 3) / (1 + F(1, 3))
    s = x / 3
    assert (x, s) == (F(-1, 4), F(-1, 12))  # x < 0: impossible with ghosts, x is always >= 0
    # matter instead: 6 units that feel the order 3 and 2 that do not
    units = (-24 * x, -24 * s)
    assert units == (6, 2)
    # current of spin 1/3 mod 1: its modes do not treat A and Abar alike
    frac = [b2(F(1, 3) + F(k, 3)) for k in (0, 1, 2)]
    assert frac[1] != frac[2]
    # the order 3 of W, A, Abar adds charges; triality permutes O, V, S, C with V + V = O
    auts = [q for q in permutations(range(3))
            if all(q[(i + j) % 3] == (q[i] + q[j]) % 3 for i in range(3) for j in range(3))]
    assert len(auts) == 2  # only A <-> Abar: no order-3 exchange among W, A, Abar
    return rows, (x, s), units


if __name__ == "__main__":
    assert gcd(2, 3) == 1
    print("1 rule of primes", sorted(map(str, rule_of_primes())))
    print("2 blocks (D, E, c used, c left)", [tuple(map(str, r)) for r in blocks()])
    print("3 modings", {k: str(v) for k, v in currents().items()})
    for k, v in triality().items():
        print("4", k, v)
    for k, v in helicity().items():
        print("5 parity, level/6", k, v)
    for k, v in charges().items():
        print("6", k, v)
    print("7", statistics())
    print("8", class_ghosts())
