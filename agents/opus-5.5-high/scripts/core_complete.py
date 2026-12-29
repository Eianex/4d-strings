# ruff: noqa: E501
"""CORE-5: what completes the third step (report core-complete.md, R10780-R10793).

Exact fractions; the two modular checks marked 'numeric' use complex floats (error < 1e-12).
Conventions as in core_order3.py: real boson with modes a + Z has vacuum energy -B2(a)/4, real fermion +B2(a)/4.
Run: python core_complete.py  (a few seconds).
"""
from __future__ import annotations

import cmath
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import gcd

import numpy as np
import sympy as sp

H = F(1, 2)


def e(x):
    return cmath.exp(2j * cmath.pi * float(x))


def b2(a):
    a %= 1
    return a * a - a + F(1, 6)


# 1. The rule: turn by k/p (gcd = 1), change the type, energy divided by p:  B2(a + k/p) = -B2(a)/p.
def rule(nmax=400):
    p = sp.symbols("p")
    pol = [sp.factor(6 * p**2 * (sp.Rational(1) / p**2 - 1 / p + sp.Rational(1, 6) + sp.Rational(1, 6) / p)),
           sp.factor(12 * p**2 * (1 / p**2 - sp.Rational(1, 12) - sp.Rational(1, 12) / p))]
    edges = defaultdict(set)
    for a in (F(0), H, F(1, 3), F(1, 6)):
        for q in range(2, nmax):
            for k in range(1, q):
                if gcd(k, q) == 1 and b2(a + F(k, q)) == -b2(a) / q:
                    t = (a + F(k, q)) % 1
                    edges[str(a)].add((q, str(min(t, 1 - t))))
    assert dict(edges) == {"0": {(2, "1/2"), (3, "1/3")}, "1/2": {(3, "1/6")}, "1/3": {(2, "1/6")}}
    # mean over the primitive turns of order d is mu(d)/(6 d) for squarefree d; every turn alone only if phi(d) <= 2
    alone = []
    for d in range(1, 60):
        prim = [b2(F(k, d)) for k in range(d) if gcd(k, d) == 1]
        if sp.mobius(d):
            assert sum(prim) / len(prim) == F(int(sp.mobius(d)), 6 * d)
        if all(v == F(int(sp.mobius(d)), 6 * d) for v in prim):
            alone.append(d)
    assert alone == [1, 2, 3, 6]
    # a further prime p >= 5 in the count: D - 2 = 2 / (1 + p) < 1
    return pol, dict(edges), alone, [F(24, 12 * (1 + q)) for q in (5, 7)]


# 2. V8 - S8 = W chi_1 + A chi_3 + Abar chi_3bar: block (helicity h, common charge q of m planes) x SU(m) part.
def split(m, top=3):
    """Lattice vectors (h; y) of 8v (+) and 8s (-) with weight <= top. n = 8 - 2m transverse directions."""
    s = (8 - 2 * m) // 2
    rng = [F(k, 2) for k in range(-6, 7)]
    fib = defaultdict(list)
    for half in (0, 1):
        vals = [x for x in rng if (x.denominator == 2) == bool(half)]
        for v in product(vals, repeat=4):
            w = sum(x * x for x in v) / 2
            if w > top or (sum(v) % 2 != (0 if half else 1)):
                continue
            hel, y = v[:s], v[s:]
            q = sum(y)
            fib[hel, q].append(tuple(x - q / m for x in y))
    return fib


def su3_split(top=3):
    fib = split(3, top)
    coset = {}
    for c in range(3):  # A2 weights of class c with their norm/2
        rep = {0: (0, 0, 0), 1: (F(2, 3), F(-1, 3), F(-1, 3)), 2: (F(1, 3), F(1, 3), F(-2, 3))}[c]
        coset[c] = [w for a, b in product(range(-6, 7), repeat=2)
                    for w in [(rep[0] + a, rep[1] + b, rep[2] - a - b)]]
    low = {}
    for (hel, q), ys in fib.items():
        room = top - hel[0] ** 2 / 2 - q * q / 6
        c = next(c for c in range(3) if ys[0] in coset[c])
        full = [w for w in coset[c] if sum(x * x for x in w) / 2 <= room]
        assert sorted(ys) == sorted(full)  # the block label (h, q) comes with a complete SU(3) class
        low.setdefault(c, []).append((hel[0] ** 2 / 2 + q * q / 6 - F(1, 6), hel[0], q, "F" if hel[0].denominator == 2 else "B"))
    out = {}
    for c, name in ((0, "W"), (1, "A"), (2, "Abar")):
        e0 = min(low[c])[0]
        out[name] = (e0, sorted((str(h), str(q), t) for x, h, q, t in low[c] if x == e0))
    assert [out[k][0] for k in ("W", "A", "Abar")] == [F(1, 3), 0, 0]
    return out


# 3. One-sided completion: g = f * eta^n of weight 0, n extra continuous directions.
def one_sided():
    """f must be dual to (W, A, Abar): S = S3, T = diag(e(-1/3), 1, 1). Relation (S T)^3 = S^2 for weight 0."""
    w = e(F(1, 3))
    s3 = np.array([[1, 1, 1], [1, w, w**2], [1, w**2, w]]) / 3**.5
    conj = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    ok = []
    for n in range(0, 31):
        t = np.diag([e(F(-1, 3) + F(n, 24)), e(F(n, 24)), e(F(n, 24))])
        if np.allclose(np.linalg.matrix_power(s3 @ t, 3), conj):
            # valence bound for the independent pair (g_W, g_A): sum of leading powers <= 1/6
            ok.append((n, F(-1, 3) + F(2 * n, 24) <= F(1, 6)))
    assert ok == [(6, True), (14, False), (22, False), (30, False)]
    # n = 6: exponents -1/12, 1/4 = SU(3) level one; second solution would need sum >= 11/12 + 1/4 > 1/6
    # numeric check of W, A, Abar and of the SU(3) characters under tau -> -1/tau, with helicity z
    tau, z = .13 + .9j, .21 + .05j

    def block(c, t, zz):
        r = 0
        for h2 in range(-40, 41):
            for q2 in range(-60, 61):
                if (h2 - q2) % 2:
                    continue
                h, q = h2 / 2, q2 / 2
                if h2 % 2 == 0:
                    if (h2 // 2 + q2 // 2) % 2 == 0:
                        continue
                    sg, cl = 1, (q2 // 2) % 3
                else:
                    if ((h2 + q2) // 2) % 2:
                        continue
                    sg, cl = -1, ((q2 - 3) // 2) % 3
                if cl == c:
                    r += sg * cmath.exp(1j * cmath.pi * t * (h * h + q * q / 3) + 2j * cmath.pi * zz * h)
        return r
    a = np.array([block(c, -1 / tau, z / tau) for c in range(3)]) / (cmath.exp(1j * cmath.pi * z * z / tau) * (-1j * tau))
    b = np.array([block(c, tau, z) for c in range(3)])
    err = abs(a - s3.conj() @ b).max()

    def eta_theta1(t, zz):
        q = cmath.exp(2j * cmath.pi * t)
        et = cmath.exp(2j * cmath.pi * t / 24) * np.prod([1 - q**k for k in range(1, 60)])
        th = sum((-1) ** k * cmath.exp(1j * cmath.pi * t * (k + .5) ** 2 + 2j * cmath.pi * zz * (k + .5)) for k in range(-30, 30))
        return et * th
    ratio = (b[1] - b[2]) / eta_theta1(tau, z)   # matter minus antimatter counts helicity only
    err2 = max(abs(ratio - round(ratio.real)),
               abs((block(1, tau, .4) - block(2, tau, .4)) / eta_theta1(tau, .4) - ratio))
    assert err < 1e-12 and err2 < 1e-12
    return ok, float(err), float(err2), round(ratio.real)


# 4. The block alone: n directions with partners (3n/2) and the common charge of m planes (1).
def block_balance():
    x = sp.symbols("m")
    crit = sp.factor(sp.together(1 / (2 * x) - (13 - 3 * x) / 24) * 24 * x)
    crit_f = sp.factor(sp.together((x / 2 - 1) ** 2 / (2 * x) - sp.Rational(1, 24)) * 24 * x)
    rows = {}
    for m in (1, 2, 3, 4):
        fib = split(m, 3)
        k = [min(sum((h * h for h in hel), F(0)) / 2 + q * q / (2 * m) for (hel, q), ys in fib.items()
                 if min(sum((v * v for v in y), F(0)) for y in ys) == mm) for mm in (F(0), F(m - 1, m))]
        c = F(13 - 3 * m)
        rows[f"D = {10 - 2 * m}, m = {m}"] = [str(v - c / 24) for v in k]
    assert rows["D = 4, m = 3"] == ["1/3", "0"]
    # n and m free, criticality not used: matter scalar 1/(2m) = (3n/2 + 1)/24
    free = [(n, m) for m in range(1, 40) for n in range(1, 40) if F(1, 2 * m) == (F(3 * n, 2) + 1) / 24]
    assert free == [(2, 3)]
    return crit, crit_f, rows, free


def cubic_matter():
    """Common charges of the lightest matter (one plane excited): scalar +-1, fermion +-(m/2 - 1).

    Two matter fermions and one matter scalar can meet only if the charges add to zero.
    """
    res = {}
    for m in (1, 2, 3):
        fib = split(m, 1)
        lab = [(hel, q) for (hel, q), ys in fib.items() if any(sum((v * v for v in y), F(0)) == F(m - 1, m) for y in ys)]
        bos = {q for hel, q in lab if hel[0].denominator == 1 and q}
        fer = {q for hel, q in lab if hel[0].denominator == 2 and abs(q) == abs(F(m, 2) - 1)}
        res[f"D = {10 - 2 * m}"] = (sorted(map(str, bos)), sorted(map(str, fer)), any(a + b + c == 0 for a in fer for b in fer for c in bos))
    # m = 1 has a single class: its scalars belong to the force multiplet, so that coupling is a gauge one
    assert not res["D = 6"][2] and res["D = 4"][2]
    return res


# 5. The six sectors of the turn (1/6, 1/6, -1/3): it lies in SU(3), so it moves only f and never W, A, Abar.
def sectors():
    out = {}
    cls = {"W": (F(0),) * 3, "A": (F(2, 3), F(-1, 3), F(-1, 3)), "Abar": (F(1, 3), F(1, 3), F(-2, 3))}
    top = {"W": F(1, 3), "A": F(0), "Abar": F(0)}
    for k in range(6):
        v = (F(k, 6), F(k, 6), F(-2 * k, 6))
        x6 = sum(-b2(t) / 2 for t in v)
        row = {}
        for name, r in cls.items():
            mn = min(sum(c * c for c in (r[0] + a + v[0], r[1] + b + v[1], r[2] - a - b + v[2])) / 2
                     for a, b in product(range(-4, 5), repeat=2))
            row[name] = (x6 - F(1, 12) + mn, top[name] + x6 - F(1, 12) + mn)
        out[k] = {n: tuple(map(str, p)) for n, p in row.items()}
    assert out[0]["W"] == ("-1/3", "0") and [k for k in out if out[k]["W"][1] == "0"] == [0]
    assert all(any(out[k][n][1] == "0" for n in ("A", "Abar")) for k in out)
    return out


# 6. A turn of the right side only: (1 - g) R* lies in R, so |R*/R| divides det(1 - g).
def det1(angles):
    r = 1
    for t in angles:
        r *= abs(1 - e(t)) ** 2
    assert abs(r - round(r)) < 1e-9
    return round(r)


def rational(angles):
    """The set of +-angles is closed under all units: the turn can preserve a lattice."""
    c = Counter(x % 1 for t in angles for x in (t, -t))
    n = int(np.lcm.reduce([t.denominator for t in angles]))
    return all(c == _mul(c, u) for u in range(1, n + 1) if gcd(u, n) == 1)


def _mul(c, u):
    r = Counter()
    for k, v in c.items():
        r[(k * u) % 1] += v
    return r


def minimal_classes():
    """Smallest number of classes shared by both sides: discriminant form of signature 26 - D mod 8."""
    forms = [("1", [F(0)])]
    forms += [("Z2", [F(0), F(a, 2)]) for a in (1, 3)]
    forms += [("Z3", [F(0), F(a, 3), F(a, 3)]) for a in (2, 4)]
    forms += [("Z4", [F(a * x * x, 4) for x in range(4)]) for a in (1, 3, 5, 7)]
    forms += [("Z2xZ2", [F(0), F(a, 2), F(b, 2), F(a + b, 2)]) for a, b in ((1, 1), (1, 3), (3, 3))]
    forms += [("Z2xZ2", [F(0), F(0), F(0), F(1)]), ("Z2xZ2", [F(0), F(1), F(1), F(1)])]
    best = {}
    for name, q in forms:
        g = sum(e(x / 2) for x in q) / len(q) ** .5
        sig = round(cmath.phase(g) / (2 * cmath.pi) * 8) % 8
        assert abs(g - e(F(sig, 8))) < 1e-9
        if sig not in best or len(q) < best[sig][0]:
            best[sig] = (len(q), {name})
        elif len(q) == best[sig][0]:
            best[sig][1].add(name)
    return {d: best[(26 - d) % 8] for d in (10, 8, 6, 4)}


def closure(gens):
    key = lambda m: m.tobytes()  # noqa: E731
    one = np.eye(len(gens[0]), dtype=np.int64)
    seen, new = {key(one): one}, [one]
    while new:
        nxt = []
        for x in new:
            for g in gens:
                y = g @ x
                if key(y) not in seen:
                    seen[key(y)] = y
                    nxt.append(y)
        new = nxt
    return list(seen.values())


def reflections(gram):
    n = len(gram)
    out = []
    for i in range(n):  # s_i(a_j) = a_j - C_ij a_i, columns = images
        m = np.eye(n, dtype=np.int64)
        m[i] -= gram[i]
        out.append(m)
    return out


def lattices():
    e6 = 2 * np.eye(6, dtype=np.int64)
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        e6[i, j] = e6[j, i] = -1
    d4 = 2 * np.eye(4, dtype=np.int64)
    for i in (1, 2, 3):
        d4[0, i] = d4[i, 0] = -1
    x = sp.symbols("x")
    phi6, phi3 = x**2 - x + 1, x**2 + x + 1

    def coeffs(p):
        return tuple(int(c) for c in sp.Poly(sp.expand(p), x).all_coeffs())

    def charpoly(m):
        return tuple(int(round(c)) for c in np.poly(m))

    def trivial(m, gram):  # (1 - g) G^{-1} integral
        a = (np.eye(len(m)) - m) @ np.linalg.inv(gram)
        return np.allclose(a, np.round(a))
    # E6: walk through the Weyl group until 200 elements of the class Phi6^2 Phi3 are met
    rng, refl, m, hit = np.random.default_rng(1), reflections(e6), np.eye(6, dtype=np.int64), 0
    want = coeffs(phi6**2 * phi3)
    for _ in range(40000):
        m = refl[rng.integers(6)] @ m
        if charpoly(m) == want:
            assert trivial(m, e6) and (m.T @ e6 @ m == e6).all()
            hit += 1
            if hit == 200:
                break
    assert hit == 200 and round(np.linalg.det(e6)) == 3
    # D4: all 1152 automorphisms; those with angles (1/6, 1/6) always permute the classes V, S, C
    perms = [np.eye(4, dtype=np.int64)[:, [0, *p]] for p in permutations((1, 2, 3))]
    group = closure(reflections(d4) + perms)
    sel = [g for g in group if charpoly(g) == coeffs(phi6**2)]
    assert len(group) == 1152 and sel and not any(trivial(g, d4) for g in sel)
    # D = 6 turns with one supersymmetry (t, t); D = 4 turns a + b = c with an angle 1/6
    six = {str(t): det1((t, t)) for t in {F(k, n) for n in range(2, 31) for k in range(1, n // 2 + 1)} if rational((t, t))}
    assert six == {"1/2": 16, "1/3": 9, "1/4": 4, "1/6": 1}
    ang = sorted({F(k, n) for n in range(2, 31) for k in range(1, n // 2 + 1)})
    four = {}
    for s, t in combinations_with_replacement(ang, 2):
        a = sorted((F(1, 6), s, t))
        if (a[0] + a[1] == a[2] or sum(a) == 1) and rational(a):
            four[tuple(map(str, a))] = (det1(a), str(-H + sum(a) / 2))
    assert four == {("1/6", "1/6", "1/3"): (3, "-1/6"), ("1/6", "1/3", "1/2"): (12, "0")}
    # rank 6, |R*/R| = 3, signature 6: E6. The unturned left lattice has rank 22 and the same three classes.
    return {"E6 elements checked": hit, "D4 elements with (1/6,1/6)": len(sel), "D = 6 det(1 - g)": six, "D = 4": four}


if __name__ == "__main__":
    pol, edges, alone, extra = rule()
    print("1 from 0:", pol[0], "| from 1/2:", pol[1])
    print("1 moves (factor, new turn):", edges, "| orders with every turn alone:", alone, "| a further 5 or 7 leaves", *map(str, extra), "directions")
    print("2", {k: (str(v[0]), v[1]) for k, v in su3_split().items()})
    print("3 (n extra translations, bound), numeric errors, (A - Abar)/(eta theta1):", one_sided())
    print("4", block_balance())
    print("4 charges of scalar, fermion, cubic coupling:", cubic_matter())
    for k, row in sectors().items():
        print("5 sector", k, "class: (energy of f, total)", row)
    print("6 shared classes, minimum:", minimal_classes())
    print("6", lattices())
