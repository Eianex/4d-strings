# ruff: noqa: E501, I001
"""Is the passage 10 -> 4 the same operation as 26 -> 10?  Freezing test (task core-mode, R10710-R10714).  Exact.

26 -> 10 (Casher, Englert, Nicolai, Taormina; hep-th/0203098 eq. 3-7): 12 internal bosons are frozen in a zero mode of
weight 1/2 = 12/24.  What is left is invariant under the modular group: V8 - S8.
Same operation once more: freeze c = 8 in a state of weight 1/3 = 8/24.  What is left has c = 4 and first weight 1/6 = 4/24.
Test on 2 X + 2 psi + one cubic field (N = 2 minimal model with W = Phi^3, c = 1, weight 1/6).
A charge x = (H, n): weight H^2/2 + n^2/24.  Spacetime supersymmetry = extension by a charge g of weight 1/2 with sign -1.
Run: python core_mode_freeze.py
"""
import cmath
from fractions import Fraction as F
from itertools import product

import numpy as np
import sympy as sp

H = F(1, 2)


def orbits(classes, dot, add, g, c):
    """Signed orbits of g: list of [(x, sign)], only x with x.g = 1/2 mod 1; exact T (energies) and S matrix."""
    left, orb = [x for x in classes if (dot(x, g) - H).denominator == 1], []
    while left:
        x, o, s = left[0], [], 1
        while x in left:
            o.append((x, s))
            left.remove(x)
            x, s = add(x, g), -s
        assert x == o[0][0] and s == 1
        orb.append(o)
    e = lambda q: sp.exp(-2 * sp.pi * sp.I * sp.Rational(q.numerator, q.denominator))   # noqa: E731
    S = sp.zeros(len(orb))
    for i, a in enumerate(orb):                       # S of a signed orbit = signed orbits again
        for j, b in enumerate(orb):
            col = [sp.nsimplify(sp.simplify(sum(s * e(dot(x, y)) for x, s in a) * t)) for y, t in b]
            assert all(sp.simplify(v - col[0]) == 0 for v in col)
            S[i, j] = sp.simplify(sp.expand_complex(col[0] / sp.sqrt(len(classes))))
    T = [{(dot(x, x) / 2 - F(c, 24)) % 1 for x, _ in o} for o in orb]
    assert all(len(t) == 1 for t in T)
    return orb, [t.pop() for t in T], S


def invariants(T, S):
    """Combinations with T = 1 that S sends to a multiple of themselves."""
    z = [i for i, t in enumerate(T) if t == 0]
    out = []
    for val, _, vec in S.T.eigenvects():
        a = sp.symbols(f"a:{len(vec)}")
        v = sum((x * w for x, w in zip(a, vec, strict=True)), sp.zeros(len(T), 1))
        sol = sp.linsolve([sp.simplify(v[i]) for i in range(len(T)) if i not in z], a)
        for s in sol:
            w = sp.simplify(v.subs(dict(zip(a, s, strict=True))))
            if any(sp.simplify(x) != 0 for x in w):
                out.append((sp.simplify(val), [sp.simplify(x) for x in w]))
    return out


def step2():
    """SO(8): 2 X-type classes O, V, S, C as vectors of the weight lattice modulo the root lattice."""
    rep = {"O": (F(0),) * 4, "V": (F(1), F(0), F(0), F(0)), "S": (H,) * 4, "C": (H, H, H, -H)}

    def name(x):
        half = x[0].denominator == 2
        n = sum(a - (H if half else 0) for a in x) % 2
        return ("C" if n else "S") if half else ("V" if n else "O")
    dot = lambda a, b: sum(x * y for x, y in zip(rep[a], rep[b], strict=True))                       # noqa: E731
    add = lambda a, b: name(tuple(x + y for x, y in zip(rep[a], rep[b], strict=True)))               # noqa: E731
    return orbits(list(rep), dot, add, "C", 12)


def step3():
    cl = [(F(h, 2), n) for h in range(4) for n in range(12) if (h + n) % 2 == 0] + [(F(h, 2), n) for h in range(4) for n in range(12) if (h + n) % 2]
    dot = lambda a, b: a[0] * b[0] + F(a[1] * b[1], 12)                                              # noqa: E731
    add = lambda a, b: ((a[0] + b[0]) % 2, (a[1] + b[1]) % 12)                                       # noqa: E731
    return orbits(cl, dot, add, (H, 3), 4)


def content(orb, top):
    """Lightest states (weight, helicity, n, sign) of a signed orbit."""
    out = []
    for (h, n), s in orb:
        for a, b in product(range(-2, 3), repeat=2):
            x, m = h + 2 * a, n + 12 * b
            w = x * x / 2 + F(m * m, 24)
            if w <= top:
                out.append((w, x, m, s))
    return sorted(out)


def theta(orb, tau, z):
    """Lattice sum with a chemical potential z for the helicity."""
    t = 0
    for (h, n), s in orb:
        x = np.arange(-40, 41) * 2 + float(h)
        m = np.arange(-40, 41) * 12 + n
        t += s * np.exp(1j * np.pi * tau * x ** 2 + 2j * np.pi * z * x).sum() * np.exp(1j * np.pi * tau * m ** 2 / 12).sum()
    return t


if __name__ == "__main__":
    for title, f in (("26 -> 10, SO(8)", step2), ("10 -> 4, 2 psi + one cubic field", step3)):
        orb, T, S = f()
        print(title, "| orbits", len(orb), "| energies mod 1", *map(str, T))
        sp.pprint(S)
        for val, v in invariants(T, S):
            print("   invariant combination", v, "S eigenvalue", val)
    names = {}
    for o in orb:
        c = content(o, F(1, 2))
        lo = [x for x in c if x[0] == c[0][0]]
        names[id(o)] = lo
        print("   lightest states: weight", lo[0][0], "energy", lo[0][0] - F(1, 6), "(helicity, n, sign)", [(str(x), m, s) for _, x, m, s in lo])
    tau, z = .13 + .9j, .21 + .05j
    M = np.array(S.evalf(20)).astype(complex)
    a = np.array([theta(o, -1 / tau, z / tau) for o in orb]) / (cmath.exp(1j * cmath.pi * z * z / tau) * (-1j * tau))
    b = M @ np.array([theta(o, tau, z) for o in orb])
    print("   numerical S transformation, largest error", abs(a - b).max())
    print("\ncontent c = 3n/2 + m, n directions with fermion + m cubic fields, first weight j/6 = c/24:")
    for j in (1, 2, 3):
        print("  ", f"{j}/6: c = {4 * j}:", [(n, m) for n in range(1, 25) for m in range(25) if 3 * n + 2 * m == 8 * j], "(n, m)")
