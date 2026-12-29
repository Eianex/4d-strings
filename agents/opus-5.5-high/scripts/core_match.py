# ruff: noqa: B023, E501, E741, E731
r"""CORE-22: is the 2 of the third step the two directions of space?  (report core-match.md, R11120 to R11139)

  nodes     the nine elements of E8 that leave only non-abelian forces of full rank: trace on the 248, count of the charge class, free towers if any
  pairs     the 45 pairs of them: net number of towers of step 1 = 8 + trace + trace, lowest left energy
  powers    the string exp(2 pi i Y) in both E8: the same number for each power of its own element
  poles     the four lowest energies fix the four numbers of towers (inverse of the 4 x 4 matrix)
  strands   positive cycle shapes of 24 strands with lowest energy -1/N
  strings   stored D = 4 strings: trace of the element on the left currents and space, against 2
  sextets   sector 1 of exp(2 pi i Y): states by the kind of vibration, levels 0 to 4
Exact fractions, except strings (doubles, tolerance 1e-5).  Stored rows only, no search.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_match.py nodes | ... | all
"""
import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm, pi
from pathlib import Path

import numpy as np
from core_invariant import e8_roots, product_form, towers

# simple roots of E8, Bourbaki numbering; marks of the highest root
_h = F(1, 2)
SIMPLE = [(_h, *[-_h] * 6, _h), (1, 1, 0, 0, 0, 0, 0, 0), *[tuple(-1 if j == i else 1 if j == i + 1 else 0 for j in range(8)) for i in range(6)]]
MARKS = (2, 3, 4, 6, 5, 4, 3, 2)
FORCES = ("SO(16)", "SU(9)", "SU(8) x SU(2)", "SU(6) x SU(3) x SU(2)", "SU(5) x SU(5)", "SO(10) x SU(4)", "E6 x SU(3)", "E7 x SU(2)")
dot = lambda a, b: sum(x * y for x, y in zip(a, b, strict=True))


def weights():
    import sympy as sp
    A = sp.Matrix([[sp.Rational(F(x).numerator, F(x).denominator) for x in r] for r in SIMPLE])
    W = A.inv().T                                                           # rows: fundamental coweights
    return [tuple(F(int(x.p), int(x.q)) for x in W[i, :]) for i in range(8)]


def theta(v, top):
    """{norm/2: number of vectors} of E8 + v up to `top`"""
    den, tot = 2 * (2 * lcm(*[F(x).denominator for x in v]))**2, Counter()
    for sh in (F(0), _h):
        poly = {(0, 0): 1}
        for a in v:
            c = [(int((n + a + sh)**2 / 2 * den), n % 2) for n in range(-9, 10) if (n + a + sh)**2 / 2 <= top]
            new = Counter()
            for (x, p), m in poly.items():
                for e, n in c:
                    if x + e <= top * den:
                        new[x + e, p ^ n] += m
            poly = new
        for (x, p), m in poly.items():
            if p == 0:
                tot[F(x, den)] += m
    return dict(sorted(tot.items()))


def series(v, top):
    """the same with eight free vibrations"""
    osc = [1] + [0] * int(top + 1)
    for _ in range(8):
        for m in range(1, len(osc)):
            for n in range(m, len(osc)):
                osc[n] += osc[n - m]
    out = Counter()
    for x, m in theta(v, top).items():
        for n, k in enumerate(osc):
            if x + n <= top:
                out[x + n] += m * k
    return dict(sorted(out.items()))


def trace(v, R, extra=8):
    """trace of exp(2 pi i v) on roots + `extra` neutral ones, exact: numbers by phase, rational by Galois"""
    n = Counter(dot(r, v) % 1 for r in R)
    N = lcm(*[x.denominator for x in n])
    t, by = F(extra), {}
    for x, m in n.items():
        by.setdefault(x.denominator, Counter())[x] = m
    for d, c in by.items():                                                 # all primitive d-th roots have the same number: their sum is mu(d)
        prim = [F(k, d) for k in range(d) if gcd(k, d) == 1] if d > 1 else [F(0)]
        assert len({c[p] for p in prim}) == 1 and len(c) == len(prim)
        mu = {1: 1, 2: -1, 3: -1, 4: 0, 5: -1, 6: 1}[d]
        t += c[prim[0]] * mu
    return t, n[F(0)] + extra, N


def table():
    R, W = e8_roots(), weights()
    out = [("E8", 1, (F(0),) * 8)] + sorted(((f, m, tuple(x / m for x in w)) for f, m, w in zip(FORCES, MARKS, W, strict=True)), key=lambda z: (z[1], z[0]))
    return [(f, m, v, *trace(v, R)[:2]) for f, m, v in out]


DIM = {"E8": 248, "SO(16)": 120, "SU(9)": 80, "SU(8) x SU(2)": 66, "SU(6) x SU(3) x SU(2)": 46, "SU(5) x SU(5)": 48, "SO(10) x SU(4)": 60, "E6 x SU(3)": 86, "E7 x SU(2)": 136}


def nodes():
    print("   forces left | order | simple forces | trace on the 248 | lowest energy added by the block | towers by step, one block")
    res = {}
    for f, m, v, t, d in table():
        assert d == DIM[f]
        s = series(v, F(5) if m > 1 else F(6))
        e0 = min(s)
        top = int((max(s) - e0) * m)
        c, e0, a = product_form(s, F(1, m), top)
        try:
            tw = {str(k): x for k, x in towers(a, m).items() if x}
            assert top >= 2 * m and towers(a, m).get(F(1), 0) == t           # the step-1 number IS the trace
            assert -sum(F(k) * x for k, x in tw.items()) / 24 == e0 - F(8, 24)
            shape = f"{c} x free towers {tw}"
        except AssertionError:
            tw, shape = None, "no product of free towers; first exponents " + str([str(x) for x in a[:2 * m]][:12])
        res[f] = m, t, e0, tw
        print(f"   {f} | {m} | {f.count(' x ') + 1} | {t} | {e0} | {shape}")
    return res


def pairs():
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        res = nodes()
    print("   net number of step 1 = 8 + trace + trace.  Pairs with 24, 8 or 2, and pairs with lowest energy -1/(order):")
    for a, b in itertools.combinations_with_replacement(res, 2):
        (m, t, e, x), (n, u, f, y) = res[a], res[b]
        N, net, low = lcm(m, n), 8 + t + u, -1 + e + f
        free = x is not None and y is not None
        if net in (24, 8, 2) or low == -F(1, N):
            tot = Counter({F(1): 8})
            if free:
                for z in (x, y):
                    for k, q in z.items():
                        tot[F(k)] += q
            print(f"     {a} + {b}: net {net}, lowest left energy {low}, order {N}, left alone matches levels: {(low * N).denominator == 1}, towers", {str(k): v for k, v in sorted(tot.items(), reverse=True) if v} if free else "not free")


def powers():
    R = e8_roots()
    Y = next(v for f, m, v, *_ in table() if m == 6)
    for k in range(1, 7):
        v = tuple(k * x for x in Y)
        t, d, _ = trace(v, R)
        s = min(series(v, F(2)))
        print(f"   power {k}: forces left per block {d}, trace per block {t}, 8 + 2 x trace = {8 + 2 * t}, lowest left energy {-1 + 2 * s}; directions of space: 2 in every power (D = 4)")


def poles():
    import sympy as sp
    D = (1, 2, 3, 6)
    # tower of step 1/d inserted in the power k: vibration turned by k/d ..; lowest energy of the power k of a cycle d is -gcd(k,d)^2/(24 d)
    M = sp.Matrix([[sp.Rational(gcd(6 // w, d) ** 2, 24 * d) for d in D] for w in (1, 2, 3, 6)])
    low = [sp.Rational(1, w) for w in (1, 2, 3, 6)]
    print("   powers 6, 3, 2, 1 with lowest energies", [str(-x) for x in low], "-> numbers of towers of steps 1, 1/2, 1/3, 1/6:", list(M.inv() * sp.Matrix(low)), "; determinant", M.det())
    print("   modular weight of the class: 8 charges per block, minus 12 for 24 vibrations = -4 = -(number of towers)/2: D does not enter")


def strands():
    print("   cycle lengths dividing N, numbers >= 0, 24 strands in all, lowest energy -1/N:")
    for N in range(1, 13):
        D = [d for d in range(1, N + 1) if N % d == 0]
        sol = []

        def rec(i, left, en, x):
            if i == len(D):
                if left == 0 and en == 0 and (N == 1 or x[-1]):
                    sol.append(dict(zip(D, x, strict=True)))
                return
            d = D[i]
            for k in range(left // d + 1):
                if en - F(k, d) >= 0:
                    rec(i + 1, left - k * d, en - F(k, d), [*x, k])
        rec(0, 24, F(24, N), [])
        print(f"     N = {N}:", [{k: v for k, v in s.items() if v} for s in sol])


def comps(r):
    G, todo, out = np.abs(r @ r.T) > .5, set(range(len(r))), []
    while todo:
        c, new = set(), {todo.pop()}
        while new:
            c |= new
            new = {j for i in new for j in np.flatnonzero(G[i])} - c
        todo -= c
        out.append(sorted(c))
    return out


def show(name, r, V, low, space=2, rank=22):
    """r = roots of the left lattice (rank 22), V = element; low = {lowest left energies: numbers of states} of the class L + V"""
    assert np.linalg.matrix_rank(r, tol=1e-6) <= rank and np.abs((r * r).sum(1) - 2).max() < 1e-4
    z = r @ V
    full = space + rank + float(np.cos(2 * pi * z).sum())
    still = [c for c in comps(r) if np.abs(z[c] - np.round(z[c])).max() < 1e-4]
    cut = full - sum(len(c) for c in still)
    e = sorted(low)
    print(f"   {name}: currents {len(r) + rank}, trace on them and space {full:.4f}; without the charges of forces the element does not touch ({', '.join(str(len(c)) + ' roots' for c in still) or 'none'}): {cut:.4f}; class of the element: levels", {str(F(x).limit_denominator(72)): low[x] for x in e[:4]})
    return cut


def strings():
    import sixth_lattices_engine as Q
    from core_families_h import e6_elements
    from core_families_model import CHOICE
    from core_families_states import build
    from nosusy_e6_engine import vec
    from nosusy_e6_engine import vectors as part
    E6, D4, A4 = "E6E6E6A2A2", "D4^5", "A4^5"
    for name, lat, sh in [("M30", E6, (0, 23, 37, 3, 15)), ("M31", E6, (0, 18, 23, 8, 15)), ("M36", D4, (17, 0, 9, 54, 26, 1)), ("M43", D4, (18, 0, 52, 34, 51, 2)),
                          ("M44", D4, (17, 0, 43, 23, 72, 3)), ("M41", A4, (10, 0, 108, 24, 162, 1)), ("M42", A4, (15, 0, 175, 112, 102, 6))]:
        L = Q.E.Left(lat)
        V = vec(L, sh)
        zero = [w for w, j in L.star if j == 0]

        def coset(a):
            out = []
            for w in zero:
                y, no = np.zeros((1, 0)), np.zeros(1)
                for t, i, g in zip(L.types, sh, w, strict=True):
                    x, n, _ = part(t, i, g, a)
                    p, q = np.nonzero(no[:, None] + n[None] < 2 + 1e-6)
                    y, no = np.c_[y[p], x[q]], no[p] + n[q]
                out.append(y)
            return np.vstack(out)
        r = coset(0)
        r = r[np.abs((r * r).sum(1) - 2) < 1e-5]
        n = Counter(np.round((coset(1)**2).sum(1) / 2 - 1, 5).tolist())
        show(name, r, V, n)
    X = {k[2]: k for k in e6_elements()}
    data = Path(__file__).resolve().parent.parent / "data"
    row = json.loads((data / "core_families_h.json").read_text())[271]
    for name, (k1, k2, x, t, *_) in (("M48", CHOICE["two and one"]), ("M49", CHOICE["two copies"]), ("M51", (*map(tuple, row["h"][:2]), row["h"][2][2], row["t"]))):
        S = build(k1, k2, X[x], t)
        r = S.points(0, 0, 2)
        r = r[np.abs((r * r).sum(1) - 2) < 1e-5]
        n = Counter()
        p = S.points(1, 0, 2, exact=False)
        n.update(np.round((p * p).sum(1) / 2 - 1, 5).tolist())
        show(name, r, S.v, n)
    from asym_planes_lattice import NIEMEIER, code, vectors
    d = json.loads((data / "asym_planes.json").read_text())["model k_Y 8/3, vacuum of the rule"]
    x = [np.round(18 * np.array(v)) / 18 for v in d["x"]]
    m20(d["case"].split()[0], 4, x, NIEMEIER, code, vectors)
    print("   M50 (turned torus on the left): 2 of space - 3 of torus + 1 + 1 of the blocks =", 2 - 3 + sum(int(trace(X8(), e8_roots())[0]) for _ in range(2)), "(R11065: towers 1, -2, -3, 6)")


def X8():
    from core_invariant import X8 as x
    return x


def m20(name, cut, x, NIEMEIER, code, vectors):
    types, off = NIEMEIER[name][0], np.cumsum([0, *[len(v) for v in x]])
    V = np.concatenate(x) / 3

    def coset(a):
        out = []
        for w in code(name):
            y, no = np.zeros((1, 0)), np.zeros(1)
            for i, g in enumerate(w):
                v, n = vectors(types[i], g, a * x[i] / 3, 2., None)
                p, q = np.nonzero(no[:, None] + n[None] < 2 + 1e-6)
                y, no = np.c_[y[p], v[q]], no[p] + n[q]
            out.append(y)
        return np.vstack(out)
    e = np.zeros((2, off[-1]))
    e[0, off[cut]:off[cut] + 3], e[1, off[cut]:off[cut] + 3] = (1, -1, 0), (0, 1, -1)
    assert np.abs(e @ V).max() < 1e-6                                       # the removed A2 is untouched
    r, s = coset(0), coset(1)
    r = r[(np.abs((r * r).sum(1) - 2) < 1e-6) & (np.abs(r @ e.T).max(1) < 1e-6)]
    s = s[np.abs(s @ e.T).max(1) < 1e-6]
    n = Counter(np.round((s * s).sum(1) / 2 - 1, 5).tolist())
    show("M20", r, V, n)


def sextets():
    """list of the class with a weight u_d for every quantum of a tower of step d/6: which vibrations fill each level"""
    top = 4
    poly = {(0, ()): 1}
    modes = [(d * n, d) for d in (1, 2, 3, 6) for n in range(1, top // d + 1)]
    for lev, d in modes:
        for _ in range(2):
            new = Counter()
            for (x, q), m in poly.items():
                k = 0
                while x + k * lev <= top:
                    new[x + k * lev, tuple(sorted(q + (f"1/{6 // d}",) * k))] += m
                    k += 1
            poly = new
    for x in range(top + 1):
        c = {" + ".join(q) or "none": m for (y, q), m in sorted(poly.items()) if y == x}
        print(f"   level {x} (left energy {F(x - 1, 6)}): {sum(c.values())} x 36 = {36 * sum(c.values())}; quanta by tower {c}; a physical state needs right energy {F(x - 1, 6)} + whole number >= 0; mass^2 in units 4/alpha' at least {F(x - 1, 6) if x else F(5, 6)}")


if __name__ == "__main__":
    what = sys.argv[1]
    for f in (nodes, pairs, powers, poles, strands, sextets, strings) if what == "all" else (globals()[what],):
        print("==", f.__name__, flush=True)
        f()
