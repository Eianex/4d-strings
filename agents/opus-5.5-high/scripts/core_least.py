# ruff: noqa: E501, E741
r"""Is "every turned class starts at zero" the same as "the fewest forces survive"?  (report core-least.md)

Left block of a string with D - 2 = s space vibrations: F = q^-1 (1 + T q + ...), weight -s/2; T = trace of the operation on the first left level.  F times an Eisenstein series H of weight 2 + s/2 has
weight 2, so the constant terms at all cusps add up to zero.  H = 1 at the cusp of the unturned string and 0 at the others: T = (number fixed by s and the order) + sum over the left states below zero.

  exact    coefficients of H at every cusp for orders 1, 2, 3, 2 x 3, as fractions: what one state below zero adds to the forces
  ten      step 2: the known D = 10 strings with the sign, forces = 240 + 8 n
  stored   step 3: the 705 stored classes, state by state, and the same classes as one Wilson line
  two      the 112 stored strings with two Wilson lines (/tmp/core-m50/two_out.json, or data/core_m50.json)
  lattice  any left lattice L: Eisenstein series of the Weil representation of L; exp(2 pi i Y), M30, M51, M48, M49
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_least.py [exact|ten|stored|two|lattice]
"""
import json
import os
import sys
from collections import Counter
from fractions import Fraction as Q

import numpy as np

e = lambda x: np.exp(2j * np.pi * x)   # noqa: E731
whole = lambda z: np.abs(z - np.round(z)) < 1e-6   # noqa: E731
chi = lambda d: (0, 1, -1)[d % 3]   # noqa: E731
divs = lambda n: [d for d in range(1, n + 1) if n % d == 0]   # noqa: E731
sig = lambda k, n: sum(d**k for d in divs(n))   # noqa: E731
BERN = {4: Q(-1, 30), 6: Q(1, 42), 10: Q(5, 66), 14: Q(7, 6)}


# ---------------------------------------------------------------- exact coefficients
def alone(s):
    """no operation: T = 2k / B_k with k = 2 + s/2"""
    k = 2 + s // 2
    return Q(2 * k) / BERN[k]


def half(j):
    """order 2, s = 8, weight 6: what a state at -j/2 in the sign class adds to the trace T of the sign.  H = (64 E(2t) - E(t))/63 with E = 1 - 504 sum sigma5(n) q^n;
    at the other cusp H = (E(t/2) - E(t))/63 up to the factor of the change; width 2"""
    return 2 * Q(504, 63) * (sig(5, j) - (sig(5, j // 2) if j % 2 == 0 else 0))


B3 = lambda n: sum(chi(n // d) * d * d for d in divs(n))   # noqa: E731  eta(3t)^9 / eta(t)^3 = sum B3(n) q^n
A3 = lambda n: -9 * sum(chi(d) * d * d for d in divs(n))   # noqa: E731  eta(t)^9 / eta(3t)^3 = 1 + sum A3(n) q^n


def third(j):
    """order 3, s = 2, weight 3: a state at -j/3 (per fixed point, 27 points) adds this to the trace of the third.  H = A3 series, zero at the other cusp"""
    return 81 * B3(j)


def both(cls, j):
    """order 6, H = (A3(t) + 8 A3(2t))/9.  cls 1: state at -j/6 in the class sign x third; cls 2: state at -j/3 in the class of the third, times its sign;
    cls 3: state at -j/2 in the class of the sign, times the real part of its phase under the third.  Checked at each cusp with the eta products in exact()"""
    if cls == 1:
        return 18 * (B3(j) + (B3(j // 2) if j % 2 == 0 else 0))
    if cls == 2:
        return 9 * (B3(j) - (8 * B3(j // 2) if j % 2 == 0 else 0))
    return {1: -2, 2: 8}[j]                                                # the sign itself is -1 on states at -1/2


def etaq(r, t):
    """product of eta(m t)^r_m"""
    import core_share as S
    out = 1
    for m, k in r.items():
        out = out * S.eta(m * np.asarray(t))**k
    return out


def series(f, width, top):
    """coefficients of q^(j/width), j = 0..top, of a function holomorphic at the cusp (by a discrete transform high in the half plane)"""
    n = 256
    t = width * (np.arange(n) / n) + 1j * width * .35
    c = np.fft.fft(f(t)) / n
    y = np.exp(2 * np.pi * .35 * np.arange(top + 1))
    return c[:top + 1] * y


def exact():
    print("no operation: T = 24, 264, 504 for s = 24, 16, 8, so forces T - s =", [str(alone(s) - s) for s in (24, 16, 8)], "in D = 26, 18, 10")
    print("order 2, s = 8: T(sign) = -8 +", [str(half(j)) for j in (1, 2)], "for a state at -1/2, -1")
    print("   forces = (504 + T)/2 - 8 = 240 +", str(half(1) / 2), "per state at -1/2")
    print("order 3, s = 2: T(third) = 9 +", [third(j) for j in (1, 2, 3)], "for a state at -1/3, -2/3, -1 (each of the 27 points)")
    # order 6: numerical expansion of H at the four cusps, compared with the residue weights
    A = {1: 9, 3: -3}
    H = lambda t: (etaq(A, t) + 8 * etaq(A, 2 * np.asarray(t))) / 9   # noqa: E731
    F0 = {2: 2, 3: 3, 1: -1, 6: -6}                                       # the block with one pole only
    out = {}
    for name, (a, b, c, d), w in (("unturned", (1, 0, 0, 1), 1), ("sign x third", (0, -1, 1, 0), 6), ("third", (1, 0, 2, 1), 3), ("sign", (1, 0, 3, 1), 2)):
        h = series(lambda t: H((a * t + b) / (c * t + d)) * (c * t + d)**-3., w, 6)    # noqa: B023
        f = series(lambda t: etaq(F0, (a * t + b) / (c * t + d)) * (c * t + d)**1. * e(t / w * (w == 1)), w, 3)   # noqa: B023
        out[name] = h, w
        print(f"  cusp {name} (width {w}): H =", np.round(h / (h[1] if abs(h[0]) < 1e-6 else 1), 6), " first coefficient", np.round(h[1], 6), "; the string with nothing below zero:", np.round(f, 5))
    print("  T(sign x third) with nothing below zero:", -out["unturned"][0][1].real)
    return out


def excess():
    """forces added by one state: cls 1 (sign x third, -j/6), cls 2 (third, -j/3, sign +-1), cls 3 (sign, -1/2, third phase 1 or not)"""
    one = {j: Q(2 * both(1, j), 6) for j in range(1, 6)}
    two_ = {(j, s): Q(2 * third(j) + 2 * s * both(2, j), 6) for j in (1, 2) for s in (1, -1)}
    three = {(j, r): Q(half(j) + 2 * both(3, j) * (1 if r else Q(-1, 2)), 6) for j in (1, 2) for r in (1, 0)}
    return one, two_, three


def add_up(b):
    one, two_, three = excess()
    return sum((one[j] if k == 1 else (two_ if k == 2 else three)[j, s]) * m for (k, j, s), m in b.items())


# ---------------------------------------------------------------- step 2
def ten():
    print("strings of D = 10 with the sign: forces, left states at -1/2 (tachyons), 240 + 8 n")
    import turn_theorem_spectrum as T
    R = T.L8.R
    H, O, Z8 = np.array([.5, .5, 0, 0, 0, 0, 0, 0]), np.array([1., 0, 0, 0, 0, 0, 0, 0]), np.zeros(8)
    X = T.L8.X
    n2 = (X * X).sum(1)
    theta = lambda v: Counter(np.round(((X[n2 < 9] + v)**2).sum(1), 6).tolist())   # noqa: E731
    for name, a, b in (("SO(16) x SO(16)", O, O), ("(E7 x SU(2))^2", H, H), ("SO(16) x E8", O, Z8)):
        f = sum(int(whole(R @ v).sum()) + 8 for v in (a, b))
        ta, tb = theta(a), theta(b)
        n = sum(x * y for p, x in ta.items() for q, y in tb.items() if abs(p + q - 1) < 1e-6)
        assert not any(p + q < 1 - 1e-6 for p in ta for q in tb) and f == 240 + 8 * n
        print("  ", name, f, n)
    dim = lambda k: k * (k - 1) // 2   # noqa: E731
    for name, f, n in (("SO(32)", dim(32), 32), ("SO(24) x SO(8)", dim(24) + dim(8), 8), ("U(16)", 256, 2), ("E8 at level 2", 248, 1)):
        assert f == 240 + 8 * n
        print("  ", name, f, n, "(n by hand: vectors of norm 1 in the shifted lattice; the exchange of two E8 has one vacuum at -1 + 8/16)")


# ---------------------------------------------------------------- step 3, the stored lists
OSC = {0: 1, 1: 3, 2: 9}                                                    # states of three planes turned a third, by energy in thirds


def below(w):
    """states below zero at one fixed point with local shift w: {(class, j, sign)}: number; class 1: energy -j/6; class 2: -j/3"""
    import core_one as C
    v = np.ravel(w)
    out = Counter()
    for k in (1, 2):
        for o, m in OSC.items():
            for j in range(1, 5):
                E = Q(j, 6 if k == 1 else 3)
                norm = 2 * (Q(2, 3) - Q(o, 3) - E)
                if norm < 0:
                    continue
                P = C.left_vectors(w, k, float(norm))
                if len(P):
                    z = 2 * (3 * P @ v - 3 * k * (v @ v) / 2)
                    assert whole(z).all()
                    for s, c in Counter((np.round(z).astype(int) % 2).tolist()).items():
                        out[k, j, 1 if k == 1 else (-1)**s] += m * c
    for j in (1, 2):                                                        # class of the sign; last entry 1: no phase under the third
        P = C.left_vectors(w, 3, 2. - j)
        z = 4 * P @ v - 6 * (v @ v)
        assert whole(3 * z).all()
        for s, c in Counter(whole(z).astype(int).tolist()).items():
            out[3, j, s] += c
    return out


def sixty_four():
    """all pairs of elements of order 6 of E8 with the turn (2, 2, 2)/6, the sign included"""
    import core_tension as T
    cl = T.classes(6)
    need = Q(12, 72)
    rows = []
    for i, a in enumerate(cl):
        for b in cl[i:]:
            if (6 * (Q(int(a[1] @ a[1] + b[1] @ b[1]), 288) - need)).denominator != 1:
                continue
            w = np.array([a[1], b[1]]) / 12
            x = below(w)
            f = a[3] + b[3] + 16
            rows.append((f, f == 84 + add_up(x), sum(m for (k, *_), m in x.items() if k == 3), len(x) == 0))
    print("pairs of order 6 with the turn (2, 2, 2)/6:", len(rows), "; forces = 84 + sum in", sum(r[1] for r in rows), "; with states below zero in the class of the sign", sum(r[2] > 0 for r in rows), "; nothing below zero", sum(r[3] for r in rows), "; with 84 forces", sum(r[0] == 84 for r in rows))
    print("   failures", [r for r in rows if not r[1]][:10])


def stored():
    import core_m50 as M
    one, two_, three = excess()
    print("forces added by one state below zero at every fixed point: sign x third at -j/6:", {j: str(x) for j, x in one.items()}, "; third at -j/3 with sign:", {k: str(x) for k, x in two_.items()}, "; sign at -j/2, no phase under the third or some:", {k: str(x) for k, x in three.items()})
    sixty_four()
    orb, prs = M.lines()
    tab, res = Counter(), []
    n = ok = clean = 0
    for i, j in prs:
        A = np.array([orb[i][0], orb[j][0]]) / 3
        loc = []
        for w in M.shifts_of([A]):
            b = below(w)
            loc.append((int(whole(M.R16 @ w.ravel()).sum()) + 16, 84 + add_up(b), tuple(sorted(b.items()))))
        f, pred, b = loc[1]
        n += 1
        ok += f == pred
        clean += not b
        assert (f == 84) == (not b), (f, b)
        tab[f, b] += 1
        # the same class as a Wilson line: parent = sign alone with the line
        root = whole(M.R16 @ A.ravel())
        kept = int((root & whole(M.R16 @ M.V.ravel())).sum()) + 16
        parent = int((root & whole(M.R16 @ (3 * M.V).ravel())).sum()) + 16
        mean = Q(sum(x[0] for x in loc), 3)
        assert kept == Q(parent - 240, 3) + mean, (kept, parent, mean)
        res.append((kept, parent, kept == Q(parent + 12, 3), not any(x[2] for x in loc)))
    print("classes", n, "; forces = 84 + sum over states below zero in", ok, "; with none below zero", clean)
    for (f, b), m in sorted(tab.items(), key=str):
        print("   forces", f, "states (class, j, sign): number", dict(b), "classes", m)
    print("as one Wilson line: forces = (parent + 12)/3 + mean over fixed points of the added ones, in all", len(res))
    print("   equal to (parent + 12)/3 <=> nothing below zero at any fixed point:", all(a == b for *_, a, b in res), "; strings with nothing below zero:", sum(r[3] for r in res),
          "; their forces from", min(r[0] for r in res if r[3]), "to", max(r[0] for r in res if r[3]), "; fewest of all", min(r[0] for r in res), "with nothing below:", [r[3] for r in res if r[0] == min(x[0] for x in res)])


def two():
    import core_m50 as M
    p = "/tmp/core-m50/two_out.json"
    L = json.load(open(p)) if os.path.exists(p) else json.load(open("../data/core_m50.json"))["two lines"]
    L = [r for r in L if any(z["n"] == 3 for z in r["readings"])] if "readings" in L[0] else L
    out = Counter()
    for r in L:
        As = [np.array(a) / 3 for a in r["A"]]
        root = np.ones(480, bool)
        for a in As:
            root &= whole(M.R16 @ a.ravel())
        f = int((root & whole(M.R16 @ M.V.ravel())).sum()) + 16
        P = int((root & whole(M.R16 @ (3 * M.V).ravel())).sum()) + 16
        b = sum(sum(below(w).values()) for w in M.shifts_of(As))
        assert b == 0 and f == Q(P + 12, 3)
        out[f, P, r["forces"]] += 1
    print("two-line strings with three families:", len(L), "; nothing below zero and forces = (parent + 12)/3 in all; (forces, parent, group): strings")
    for k, m in sorted(out.items()):
        print("  ", k, m)


# ---------------------------------------------------------------- any left lattice
class Weil:
    """blocks theta_(L + g) / eta^24 for a left lattice of rank 22; reps = one vector of each class of L*/L"""

    def __init__(self, reps):
        self.n = len(reps)
        G = reps @ reps.T
        self.q = np.diag(G) / 2
        self.S = 1j / np.sqrt(self.n) * e(-G)
        assert np.abs(self.S @ self.S.conj().T - np.eye(self.n)).max() < 1e-6
        ST = self.S * e(self.q)
        assert np.abs(ST @ ST @ ST - self.S @ self.S).max() < 1e-6, "relation of the torus group"
        self.memo = {}

    def row(self, c, d):
        """first row of the matrix of any change with lower entries (c, d)"""
        if c == 0:
            v = np.zeros(self.n, complex)
            v[0] = d
            return v
        r = d % c
        if (c, r) not in self.memo:
            m = -(-r // c)
            self.memo[c, r] = (self.row(m * c - r, c) @ self.S) * e(m * self.q)
        return self.memo[c, r] * e((d - r) // c * self.q)

    def coefficient(self, n, top=300):
        """array over the classes: coefficient of q^n of the Eisenstein series of weight 3 (n fits the class or the value is meaningless)"""
        out = np.zeros(self.n, complex)
        for c in range(1, top + 1):
            for d in range(c):
                if np.gcd(c, d) == 1:
                    out += self.row(c, d) * e(n * d / c) / c**3
        return (-2j * np.pi)**3 * n**2 / 2 * out


def lattice():
    from core_families import YY, ZERO, Net
    from core_families_h import common, e6_elements  # noqa: F401
    from core_families_states import build
    from nosusy_e6_engine import Left, combine, vec
    X = {k[2]: k for k in e6_elements()}
    d = json.load(open("../data/core_families_h.json"))[271]
    cases = {"exp(2 pi i Y)": Net(np.array([YY, YY, ZERO])), "M51": build(tuple(d["h"][0]), tuple(d["h"][1]), X[d["h"][2][2]], d["t"])}
    E6 = Left("E6E6E6A2A2")
    sets = {}
    for name, S in cases.items():
        sets[name] = S.v, {(a, c): S.points(a, c, 2.7, False) for a in range(6) for c in range(3)}
    for name, V in (("M30", (0, 23, 37, 3, 15)), ("M31", (0, 18, 23, 8, 15))):
        pts = {}
        for a in range(6):
            for w, j in E6.star:
                for k in range(0, 50):
                    p = combine(E6, V, w, a, k / 18)[0]
                    if len(p):
                        pts.setdefault((a, j), []).append(p)
        sets[name] = vec(E6, V), {k: np.vstack(v) for k, v in pts.items()}
    for name, (v, pts) in sets.items():
        lab = lambda p: int(np.round(36 * (p @ v))) % 36   # noqa: B023, E731
        step = {lab(p): p for p in pts[0, 0]}
        assert len(step) == 6
        glue = [0 * v, pts[0, 1][0], pts[0, 2][0]]
        reps = {(a, c, lab(p)): p if (a, c, j) != (0, 0, 0) else 0 * v for a in range(6) for c in range(3) for j, r in step.items() for p in [a * v + glue[c] + r]}
        assert len(reps) == 108
        cnt = Counter()
        for (a, c), p in pts.items():
            n = np.round((p * p).sum(1), 6)
            for x, m in zip(np.round(36 * (p @ v)).astype(int) % 36, n, strict=True):
                k = (a, c, int(x))
                if m < 2 - 1e-6 or (m < 2 + 1e-6 and k == (0, 0, 0)):
                    cnt[k, float(m)] += 1
        keys = sorted(reps)
        assert keys[0] == (0, 0, 0)
        roots = cnt[(0, 0, 0), 2.]
        print(f"{name}: classes of charge {len(keys)}, forces {roots + 22}")
        W = Weil(np.array([reps[k] for k in keys]))
        co, worst = {}, -9.
        for h in sorted({round(1 - round(x % 1, 6) % 1, 6) for x in W.q}):
            co[h] = W.coefficient(h)
            fit = whole(W.q + h)
            worst = max(worst, co[h][fit].real.max())
            assert np.abs(co[h][fit].imag).max() < 1e-2
        base = -co[1.][0].real
        add, tot = Counter(), base
        for (k, m), z in cnt.items():
            if k != (0, 0, 0):
                x = -co[round(1 - m / 2, 6)][keys.index(k)].real
                add[k[0], str(Q(m / 2 - 1).limit_denominator(36)), round(x, 2)] += z
                tot += x * z
        print(f"   largest coefficient of the series (must not be positive): {worst:.4f}; bound without states below zero: {base - 2:.3f} forces; sum of all: {tot - 2:.3f}")
        by = Counter()
        for (a, _E, x), z in add.items():
            by[a] += x * z
        print("   forces added, by power of the operation:", {a: round(x, 2) for a, x in sorted(by.items())})
        print("   (power, left energy, forces added by each): states", dict(sorted(add.items())))


if __name__ == "__main__":
    for k in sys.argv[1:] or ["exact", "ten", "stored", "two", "lattice"]:
        print("==", k, flush=True)
        globals()[k]()
