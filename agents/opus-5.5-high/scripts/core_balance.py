# ruff: noqa: E501
"""core-balance (R15400-R15419): is 'as many left quarks as left antiquarks' needed in D = 8?

STATUS: symbolic (1-4), numerical (5).  No scans of strings: only the content of R8224 is used.
Conventions of core_d8check: one left-handed fermion gives F^5/120 - p1 F^3/144 + F (7 p1^2 - 4 p2)/5760.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/core_balance.py
"""

from fractions import Fraction as Fr
from itertools import combinations, product

import numpy as np
import sympy as sp
from core_d8check import C3, c2, c3, p1, p2, ten_form, w, w2, y
from origin2_breaking import gens, null, three


def sums():
    """1. N (3,2) + n (3,1), no U(1): the whole ten-form and the single payment."""
    n, m, k2 = sp.symbols("N n k2")
    b = 2 * n + m
    ten = ten_form([(n, "3", 2, 0), (m, "3", 1, 0)])
    assert sp.expand(ten - c3 * (b * (c2 - p1) / 144 + n * w2 / 12)) == 0
    assert sp.expand((ten - c3 * b / 144 * (c2 + k2 * w2 - p1)).subs(m, 12 * n / k2 - 2 * n)) == 0
    print("1. whole ten-form = c3 [ b (c2 - p1)/144 + N w2/12 ]; paid iff k3 = 1 and b k2 = 12 N: True")
    for f in (1, 3):
        rows = [(12 * f // b, b, b - 2 * f) for b in range(12 * f, 0, -1) if 12 * f % b == 0]
        print(f"   N = {f}: (k2, b, n = net single triplets):", rows)
        for k, b, _ in rows:
            room = 2 + Fr(3 * k, k + 2)
            cost = Fr(1, 3) + Fr(3, 4) / (k + 2)
            assert room <= 18 and cost <= 1 and b > 0
    top = max(2 + Fr(3 * k, k + 2) for k in range(1, 37))
    print("2. room used by colour (level 1) and weak force, at most", top, "of 18; quark costs at most",
          Fr(1, 3) + Fr(1, 4), "of 1")


def theta(a, nq, nl):
    """Odd theta function theta(a z)/ (q^(1/8)) as {(n, l): c}; l counts zeta^(1/2)."""
    out = {}
    for r in range(-40, 40):
        n = r * (r + 1) // 2
        if n <= nq:
            out[n, a * (2 * r + 1)] = -1 if r % 2 else 1
    return {k: v for k, v in out.items() if abs(k[1]) <= nl}


def mul(f, g, nq):
    out = {}
    for (a, i), x in f.items():
        for (b, j), z in g.items():
            if a + b <= nq:
                out[a + b, i + j] = out.get((a + b, i + j), 0) + x * z
    return {k: v for k, v in out.items() if v}


def div(f, g, nq):
    """Exact division f/g of Laurent polynomials in zeta^(1/2), order by order in q."""
    out = {}
    for n in range(nq + 1):
        r = {j: v for (a, j), v in f.items() if a == n}
        for (a, i), x in out.items():
            for (b, j), z in g.items():
                if a + b == n:
                    r[i + j] = r.get(i + j, 0) - x * z
        lead = max(j for (b, j) in g if b == 0)
        lc = g[0, lead]
        while any(r.values()):
            t = max(j for j, v in r.items() if v)
            c = Fr(r[t], lc)
            assert c.denominator == 1 and t - lead > -400  # exact, no remainder
            out[n, t - lead] = int(c)
            for (b, j), z in g.items():
                if b == 0:
                    r[t - lead + j] = r.get(t - lead + j, 0) - int(c) * z
    return {k: v for k, v in out.items() if v}


def tower(nq=6):
    """3. The count of one-handed states of the whole tower, (theta_3 - theta_3bar) eta^16 h_k2(q, zeta).

    h must be a weak Jacobi form of weight 0 and index k2 with first term zeta + n + 1/zeta.
    Six exact ones; condition: charge energy 1/3 + l^2/(4 k2) not above the energy 1 + power of q."""
    t = {a: theta(a, nq, 4000) for a in (1, 2, 3, 4, 6)}
    quot = {
        4: (t[3], t[1]),
        6: (t[4], t[2]),
        12: (mul(t[6], t[1], nq), mul(t[2], t[3], nq)),
    }
    print("3. whole-tower count for N = 1: index k2, first term (powers of zeta), integer, energy test")
    for k, (f, g) in quot.items():
        h = div(f, g, nq)
        first = {j // 2: v for (n, j), v in h.items() if n == 0}
        ok = all(Fr(1, 3) + Fr((j // 2) ** 2, 4 * k) <= 1 + n for (n, j) in h)
        n0 = first.get(0, 0)
        assert n0 == 12 // k - 2 and first[1] == first[-1] == 1
        print(f"   k2 = {k:2d}: {dict(sorted(first.items()))}  n = {n0}  energy test {ok}")
    # index 1, 2, 3: from the squares of the three even thetas and products (Gritsenko): first terms only
    print("   k2 = 1, 2, 3: zeta + 10, 4, 2 + 1/zeta (known generators); k2 = 1 is what SU(9)^2 gives, times 3")


def hypercharge(lim=60):
    """4. Known coloured kinds with their hypercharge: a_Q (3,2)_1/6, a_u (3bar,1)_-2/3, a_d (3bar,1)_1/3.

    Colour-free matter is arbitrary: it enters only through W (sum of the hypercharges of its weak
    doublets) and through terms without colour, which are left out.  Y stays massless, so only the
    two-index field pays, with X4 = k3 c2 + k2 w2 + kap y^2 - p1 and X6 = al c3 + y (be c2 + ga w2 + de y^2 + ep p1)."""
    aq, au, ad, lw, k3, k2, kap, al, be, ga, de = sp.symbols("aQ au ad W k3 k2 kap al be ga de")
    r = sp.Rational
    ten = ten_form([(aq, "3", 2, r(1, 6)), (au, "3b", 1, r(-2, 3)), (ad, "3b", 1, r(1, 3))])
    # colour-free doublets, summed charge W: terms linear in y only
    for v in (w, -w):
        ten += lw * y * (5 * v**4 / 120 - p1 * 3 * v**2 / 144)
    # p1^2 y and p2 y carry the sum of all Y: ep = 0
    x4 = k3 * c2 + k2 * w2 + kap * y**2 - p1
    x6 = al * c3 + y * (be * c2 + ga * w2 + de * y**2)
    diff = sp.Poly(sp.expand(ten - x4 * x6), C3[0], C3[1], w, y, p1, p2)
    eqs = []
    for (i, j, m, n, _u, _t), c in diff.terms():
        if i + j > 0 or (m > 0 and n == 1):  # colour terms, and w^4 y, p1 w^2 y
            eqs.append(sp.factor(c))
    b = 2 * aq - au - ad
    t1 = r(1, 3) * (aq - 2 * au + ad)
    base = {al: b / 144, be: t1 / 48, ga: (aq + 2 * lw) / 96, k3: 1}
    left = {sp.factor(e.subs(base)) for e in eqs} - {0}
    print("4. known coloured kinds with hypercharge, any colour-free matter; b =", b)
    for e in sorted(left, key=sp.count_ops):
        print("     0 =", e)
    # ga (k2 - 1) = 0, k2 = 12 aQ/b, kap = 12 U2/b > 0; the last condition only fixes de
    test = [sp.lambdify((aq, au, ad, lw, k2, kap), e, "math") for e in left if not e.has(de)]
    free, seen = [], []
    for q, u, d in product(range(1, lim + 1), range(-lim, lim + 1), range(-lim, lim + 1)):
        bb = 2 * q - u - d
        if bb <= 0 or q - 8 * u - 2 * d <= 0 or 12 * q % bb:
            continue
        lev, kk = 12 * q // bb, Fr(2 * (q - 8 * u - 2 * d), 3 * bb)
        # W = -aQ/2, or free if k2 = 1 (then the colour^2 weak^2 Y equation gives it)
        for ww in {Fr(-q, 2), Fr(9 * q - lev * (2 * q + 2 * d - 4 * u), 6)}:
            if all(t(q, u, d, ww, lev, kk) == 0 for t in test):
                free.append((q, u, d, lev, 2 * kk))
                if u >= 0 and d >= 0:
                    seen.append((q, u, d, lev, str(2 * kk)))
    print(f"   whole solutions with |numbers| <= {lim}: {len(free)}; levels k2 seen:", sorted({x[3] for x in free}))
    print("   without a surplus of wrong-handed kinds (au, ad >= 0): all of the form (N, 0, 0), k2 = 6, kY = 2/3:",
          all(x[1:] == (0, 0, 6, "2/3") for x in seen), len(seen))
    print("   case k2 = 1: au + ad =", sp.factor(sp.solve(b - 12 * aq, au)[0] + ad))
    print("   case W = -aQ/2: au - ad =", sp.factor(sp.solve(b - 6 * t1, au)[0] - ad),
          "; then k2 = 6 aQ/(aQ - m), and U2 > 0 asks 10 m < aQ")


def su9():
    """5. The stored string R8224: (84,1) + (1,84) + 3 (9,9), colour and weak force inside the first SU(9)."""
    nine = [*C3, w, -w, 0, 0, 0, 0]
    ws = [sum(t) for t in combinations(nine, 3)] + 27 * nine
    ten = sp.expand(sum(f**5 / 120 - p1 * f**3 / 144 + f * (7 * p1**2 - 4 * p2) / 5760 for f in ws))
    print("5. SU(9)^2: ten-form = (36/144) c3 (c2 + w2 - p1):", sp.expand(ten - c3 * (c2 + w2 - p1) / 4) == 0)

    idx = list(combinations(range(9), 3))
    pos = {c: i for i, c in enumerate(idx)}

    def wedge(phi):
        """Mass matrix psi psi phi on 84: antisymmetric, as D = 8 asks."""
        m = np.zeros((84, 84))
        for a, b in product(idx, idx):
            if set(a) & set(b):
                continue
            c = tuple(sorted(set(range(9)) - set(a) - set(b)))
            s = np.linalg.det(np.eye(9)[list(a + b + c)])
            m[pos[a], pos[b]] = s * phi[c]
        assert np.allclose(m, -m.T)
        return m

    def rank(m):
        return int(np.linalg.matrix_rank(m, tol=1e-8))

    def stab(tensors, bis):
        cols = []
        for g in gens(9):
            # g and its transpose: the unitary group, not its complex form
            cols.append(np.concatenate([three(h, t).ravel() for h in (g, g.T) for t in tensors]
                                       + [(h @ b).ravel() for h in (g, g.T) for b in bis]))
        m = np.array(cols).T
        return len(null(m)) + max(0, m.shape[1] - m.shape[0])

    def tensor(phi):
        t = np.zeros((9, 9, 9))
        for c in idx:
            for q in product(range(3), repeat=3):
                if len(set(q)) == 3:
                    t[c[q[0]], c[q[1]], c[q[2]]] = np.linalg.det(np.eye(3)[list(q)]) * phi[c]
        return t

    # a. flat direction e123 + e456 + e789
    flat = dict.fromkeys(idx, 0.0)
    for c in ((0, 1, 2), (3, 4, 5), (6, 7, 8)):
        flat[c] = 1.0
    m = wedge(flat)
    in_333 = [pos[c] for c in idx if c[0] < 3 <= c[1] < 6 <= c[2]]
    print("   a. flat direction: forces left", stab([tensor(flat)], []), "(SU(3)^3 = 24); 84 states get mass:",
          rank(m), "; (3,3,3) untouched:", not m[in_333].any())
    # b. generic singlets of SU(3) x SU(2): 9 = 3 + 2 + 4
    rng = np.random.default_rng(1)
    phi = {}
    for c in idx:
        col, wk = sum(i < 3 for i in c), sum(3 <= i < 5 for i in c)
        phi[c] = rng.normal() if col in (0, 3) and wk in (0, 2) else 0.0
    bi = np.zeros((9, 27))
    bi[5:] = rng.normal(size=(4, 27))
    m = wedge(phi)

    def block(col, wk):
        return [pos[c] for c in idx if sum(i < 3 for i in c) == col and sum(3 <= i < 5 for i in c) == wk]

    q, qb = block(1, 1), block(2, 1)
    print("   b. generic singlets of SU(3) x SU(2), group theory only: forces left inside this SU(9)",
          stab([tensor(phi)], [bi]), "(8 + 3 = 11)")
    print("      (3,2) states", len(q), ", (3bar,2) states", len(qb), ", (3bar,2) that get mass with a (3,2):",
          rank(m[np.ix_(qb, q)]), "-> light doublets", (len(q) - rank(m[np.ix_(qb, q)])) // 6)
    s, sb = block(1, 0) + block(1, 2), block(2, 0)
    print("      single antitriplets", len(sb) // 3, "; that get mass within the 84:", rank(m[np.ix_(sb, s)]) // 3,
          "; single triplets", len(s) // 3, "+ 27; net", len(s) // 3 + 27 - len(sb) // 3)


if __name__ == "__main__":
    sums()
    tower()
    hypercharge()
    su9()
