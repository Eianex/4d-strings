# ruff: noqa: E501, E741
"""core-samethree: one single three for colour and for the turn (report core-samethree.md, R14060 to R14079)

One operation V on E8 x E8 x (L* | L*), right-only turn of order 3 or 6. Purely left vectors:
    N = {x in E8 + E8 + L : x.V whole},   N* = E8 + E8 + L* + Z V   (no turned sector is purely left).
A colour A2 with simple roots a, b is LINKED when every x in N has triality 0, that is w = (2a + b)/3 lies in N*:
w = g + m V. The number m modulo 3 is the sector of the partner of w: m = 0, colour is tied to the momentum of the
torus; m = 1, 2, colour is tied to the turn. Lists of core_four.py, no new string is built.

  classes   by hand made exact: triality of every massless handed right class for E6 and A2 + A2 + A2
  lists     every linked colour of the stored lists: kind, partners, net handed matter with and without colour
  shadows NAME FILE   the exact copies that a linked colour brings: every other charge X against its opposite, state by state
  states    the twelve-order control of Astra (R8398) and the lightest state that carries colour and nothing else
"""

import itertools
import sys
from collections import Counter, defaultdict

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
import core_four as cf  # noqa: E402
import core_short as cs  # noqa: E402
from core_check import S8, components  # noqa: E402


def classes():
    """discriminant form modulo 3: q = s.c^2 + k r, with s = -1 and one c for E6, s = +1 and three c for A2^3"""
    for name, s, n in (("E6", -1, 1), ("A2+A2+A2", 1, 3)):
        D = list(itertools.product(range(3), repeat=n + 2))

        def q(x, s=s):
            return (s * sum(c * c for c in x[2:]) + x[0] * x[1]) % 3

        def b(x, y, q=q):
            return (q([i + j for i, j in zip(x, y, strict=True)]) - q(x) - q(y)) % 3

        U = (0, 1, *[0] * n)
        T = [x for x in D if x[0] == 1 and q(x) == 0]
        kinds = defaultdict(Counter)
        for J in D:
            if q(J) != 1:  # level one: weight 1/3 modulo 1
                continue
            iso = sum(any(x) and b(J, x) == 0 and q(x) == 0 for x in D)
            t = Counter(b(J, x) for x in T)
            kinds["turn" if J[0] else "torus"][f"triality of the unturned class {b(J, U)}; turned classes with triality 0, 1, 2: {t[0]}, {t[1]}, {t[2]}; colourless classes of whole weight {iso}"] += 1
        print(f"{name}: {len(D)} classes, {len(T)} massless turned classes")
        for k, c in kinds.items():
            for x, m in sorted(c.items()):
                print(f"   tied to the {k:5s} ({m:3d} partners): {x}")


def basis(case):
    B = np.zeros((22, 16 + case.S.shape[1]))
    B[:8, :8] = B[8:16, 8:16] = S8
    B[16:, 16:] = case.S
    return B


def whole(x):
    return bool(np.all(abs(x - np.round(x)) < 1e-6))


def linked(case, st, roots):
    """[(a, b, m)] for the simple factors A2 without purely left triality; asserts that every other A2 of roots has it"""
    V = np.r_[cs.element(st[0])[0], cs.element(st[1])[0], st[2]]
    B, out = basis(case), []
    for f in cs.factors(roots):
        a = f[0]
        for b in [x for x in f if abs(a @ x + 1) < 1e-6]:
            w = (2 * a + b) / 3
            m = [k for k in range(case.n) if whole((w - k * V) @ B.T)]
            if m:
                assert len(f) == 2, "a linked colour is always a whole simple factor"
                assert abs(np.round(roots @ (a - b)) % 3).max() < 1e-6
                out.append((a, b, m[0]))
                break
    return out


def lists():
    for name in ("E6-3", "A222-3", "E6-6"):
        case, n, seen = cf.Case(name), 0, Counter()
        for st in case.strings():
            roots, chir = case.spectrum(*st)
            L = linked(case, st, roots) if len(roots) else []
            if not L:
                continue
            n += 1
            P = np.array(list(chir))
            m = np.array([x[0] - x[1] for x in chir.values()])
            rows = Counter()
            for a, b, k in L:
                t = np.round(P @ (a - b)).astype(int) % 3
                k3 = k % 3 if case.n == 3 else (k // 2) % 3 if k % 2 == 0 else -1
                c = tuple(int(m[(t == x) & (m > 0)].sum()) for x in range(3))
                rows[f"m = {k} ({'torus' if k3 == 0 else 'turn'}): net handed colourless {c[0]}, colour {c[1]} / {c[2]}"] += 1
                seen["torus" if k3 == 0 else "turn", c[0] > 0] += 1
            print(f"{name} {n}: {label(case, st)} | {' x '.join(components(roots))}")
            for r, c in rows.items():
                print(f"      {c} colours, {r}")
        print(f"== {name}: strings with a linked colour {n}; (tied to, has handed colourless matter): {dict(seen)}", flush=True)


def label(case, st):
    return f"{st[0]} {st[1]} {np.round(case.S @ st[2] * case.n).astype(int)}"


def shadows(name, done):
    """tied to the torus: (3, X) and (3bar, X) come together.  Tied to the turn: one of the two triplet sets is equal
    to its own X -> -X; on E6 both are, on A2 + A2 + A2 the other set is 3 A + (opposite of A) + rest"""
    case, seen = cf.Case(name), Counter()
    text = "\n".join(x for x in open(done).read().split("\n") if x.startswith(name + " "))  # output of `lists`: only the strings with a linked colour are built again
    todo = [st for st in case.strings() if label(case, st) + ' |' in text]
    for st in todo:
        roots, chir = case.spectrum(*st)
        for a, b, k in linked(case, st, roots):
            kind = "torus" if (k if case.n == 3 else k // 2 * (k % 2 == 0) + k % 2) % 3 == 0 else "turn"
            Pc = np.linalg.pinv(np.array([a, b])) @ np.array([a, b])
            X = {1: Counter(), 2: Counter()}
            for p, (l, r) in chir.items():
                p = np.array(p)
                t = round(p @ (a - b)) % 3
                if l > r and t and abs(abs(p @ a) + abs(p @ b) - 1) < 1e-6 and min(p @ a, p @ b) > -1e-6:  # one weight of the triplet
                    X[t][tuple(np.round(p - Pc @ p, 5) + 0.0)] += l - r
            opp = {t: Counter({tuple(np.round(-np.array(x), 5) + 0.0): c for x, c in X[t].items()}) for t in X}
            seen[kind, "3 and 3bar with the same X" if X[1] == X[2] else "different", f"sets equal to their opposite: {sum(X[t] == opp[t] for t in X)}", "empty" if not X[1] else ""] += 1
    print(name, "strings", len(todo), dict(seen), flush=True)


def states():
    from fractions import Fraction as F
    T, D = [2, 2, 2, -3, -3, 0, 0, 0], [8, 3, 2, 2, 1, 1, 1, 0]
    J, W = [0, 0, -1, 1, 0, 0, 0, 0], [F(x, 2) for x in (1, 1, -1, -1, 1, 1, 1, 1)]
    c = [F(x, 6) for x in (2, 2, -4, 3, -3, 0, 0, 0)]

    def dot(x, y):
        return sum(F(i) * F(j) for i, j in zip(x, y, strict=True))

    print("R8398: (J, W).V =", (dot(J, T) + dot(W, D)) / 12, "| norm", dot(J, J) + dot(W, W), "| J alone", dot(J, T) / 12)
    print("   colour triality of J:", dot(J, [1, -1, 0, 0, 0, 0, 0, 0]) % 3, "with a = e1 - e2;", (dot(J, [1, -1, 0, 0, 0, 0, 0, 0]) - dot(J, [0, 1, -1, 0, 0, 0, 0, 0])) % 3, "= a - b: not 0, so colour closes on the left and is NOT linked")
    print("   J is centre plus hypercharge:", [x - y for x, y in zip(J, c, strict=True)])
    print("state with colour and nothing else: left weight 1/3 + 1 = 4/3, a' M^2 / 4 = 4/3 - 1 = 1/3; M =", round((4 / 3) ** 0.5, 4), "/ sqrt(a')")


if __name__ == "__main__":
    {"classes": classes, "lists": lists, "shadows": shadows, "states": states}[ARGS[0]](*ARGS[1:])
