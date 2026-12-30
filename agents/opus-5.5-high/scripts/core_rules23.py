# ruff: noqa: E501, E731, E741
r"""core-rules23: what is the count by threes of M1 (551D40AD725A)?  (report core-rules23.md, R13860 to R13879)

J_k = phase of a field, in thirds, when ONE right plane k is turned by a third: J_k = -(right charge)_k / 6 - (class of the right momentum)_k.  Every term of W has J_k = 1 modulo 3 for each k.
origin  : is the class of the 128 neutral fields (kernel of the selection rules, fields on = 0 except 60.0) a gauge charge, the turned sector, or needs J ?  Which planes?  The same for matter parity.
table   : J_k on every non-zero coefficient of the exact table of W to four fields (independent of the rules)
anomaly : fermion phases of the bare turn of one plane, and of the class, summed for colour, weak force and the two hidden groups (2 T normalisation, gauginos included), modulo 3
twos    : sign of the turned sector (half turn) and matter parity: gauge phases?  Largest order of a phase that can turn W on the neutral fields
data/core_rules23_labels.json: state -> [matter parity, class modulo 3], from Label of core_rulepoint.py (branch core-rulepoint @ e5c8d288); octet 12.0 and triplet 13.0 have class 2 because their masses are allowed
hand    : the same sums by hand: three families, classes of the light states; N families
Run: LABELS=/tmp/m1-joint/L.pkl (raw labels of task m1-joint) PYTHONPATH=../../../src:. python core_rules23.py origin twos table anomaly hand       (about a minute)
"""
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
PLANES = [n for n in itertools.product(range(3), repeat=3)]


def labels():
    import core_review1_terms as t
    x = t.PR
    s = [[F(int(a + b), t.UR) for a, b in x[:, 2 * i:2 * i + 2]] for i in (0, 1)] + [[F(-int(a + b), t.UR) for a, b in x[:, 4:]]]
    J = [[F(-int(t.RB[j, k]), 6) - s[k][j] for k in range(3)] for j in range(len(t.C))]
    return t, J


def kernel_mod(rows, mods):
    """integer v with rows . v = 0 modulo mods (0: exactly)"""
    from core_m1scale import kernel
    n, e = len(rows[0]), [i for i, m in enumerate(mods) if m]
    full = [[int(a) for a in r] + [mods[i] if i == q else 0 for q in e] for i, r in enumerate(rows)]
    return [v[:n] for v in kernel(full)]


def solve(M, c, mods):
    """is there a phase  c_j = sum_i u_i M_ij  modulo 1 (u_i free if mods = 0, a multiple of 1/mods otherwise)?  Yes iff every relation v (M v = 0) has v . c whole"""
    return all(sum(a * b for a, b in zip(v, c, strict=True)).denominator == 1 for v in kernel_mod(M, mods))


def classes(t):
    """class modulo 3 and parity of the neutral fields, read again from the kernel of the rules"""
    from core_m1scale import kernel, system
    neu = list(t.NEU)
    K = [v[:len(neu)] for v in kernel(system(neu)[0])]
    old = json.loads((DATA / "core_m1scale.json").read_text())["power"]["classes"]
    c = {**{t.NAME[j]: int(t.NAME[j] == "60.0") for j in t.ON}, **{n: int(k) for k, v in old.items() for n in v}}
    c = [c[t.NAME[j]] for j in neu]
    assert all(sum(a * b for a, b in zip(c, v, strict=True)) % 3 == 0 for v in K)
    return neu, c


def system_of(t, J, js, use):
    rows, mods = [], []
    if "gauge" in use:
        rows += [[int(v) for v in t.P[js, k]] for k in range(22)]
        mods += [0] * 22
    if "sector" in use:
        rows += [[int(v) for v in t.SEC[js, 0]], [int(v) for v in t.SEC[js, 1]]]
        mods += [6, 3]
    return rows, mods


def origin():
    t, J = labels()
    neu, c = classes(t)
    print("M1: neutral fields", len(neu), "| by class", dict(sorted(Counter(c).items())), "| sectors by class", {k: dict(sorted(Counter(tuple(t.SEC[j].tolist()) for j, q in zip(neu, c, strict=True) if q == k).items())) for k in range(3)})
    print("J_k = turn of plane k alone; values met", sorted({str(v % 3) for z in J for v in z}))
    for use in (("gauge",), ("sector",), ("gauge", "sector")):
        M, mods = system_of(t, J, neu, use)
        good = [n for n in PLANES if solve(M, [F(q, 3) - sum(a * b for a, b in zip(n, J[j], strict=True)) / 3 for j, q in zip(neu, c, strict=True)], mods)]
        print("class = combination of", " + ".join(use), "plus (n1 J1 + n2 J2 + n3 J3)/3 : works for", good or "none", "| n1 + n2 + n3 modulo 3:", sorted({sum(n) % 3 for n in good}))
    M, mods = system_of(t, J, neu, ("gauge", "sector"))
    for n in ((1, 2, 0), (1, 1, 1), (0, 0, 1), (0, 0, 2)):
        print("   turn", n, "thirds of the planes: the same as a gauge phase and a sector phase on every neutral field?", solve(M, [sum(a * b for a, b in zip(n, J[j], strict=True)) / 3 for j in neu], mods))
    # second half of the statement: which part is not fixed by the class of the fields that are on
    on = set(t.ON)
    print("fields on:", len(on), "| class of the fields on", dict(Counter(q for j, q in zip(neu, c, strict=True) if j in on)))
    lab = json.loads((DATA / "core_rules23_labels.json").read_text()) if (DATA / "core_rules23_labels.json").exists() else None
    if lab:
        p = [lab[t.NAME[j]][0] for j in neu]
        for use in (("gauge",), ("sector",), ("gauge", "sector")):
            M, mods = system_of(t, J, neu, use)
            print("matter parity of the neutral fields (odd:", sum(p), ") = combination of", " + ".join(use), ":", solve(M, [F(q, 2) for q in p], mods))
        print("   odd neutral fields by sector power modulo 2", dict(Counter((int(t.SEC[j, 0]) % 2, q) for j, q in zip(neu, p, strict=True))))


def twos():
    """the half turn: is the turned-sector sign (power of A modulo 2) a gauge phase, is it matter parity, and do the fields that are on keep it?"""
    t, J = labels()
    lab = json.loads((DATA / "core_rules23_labels.json").read_text())
    neu, _ = classes(t)
    a = [int(t.SEC[j, 0]) % 2 for j in neu]
    M, mods = system_of(t, J, neu, ("gauge",))
    p = [lab[t.NAME[j]][0] for j in neu]
    ok = lambda c: solve(M, [F(q, 2) for q in c], mods)                                                        # noqa: E731
    print("sector sign of the half turn, neutral fields odd:", sum(a), "| a gauge phase:", ok(a), "| matter parity a gauge phase:", ok(p), "| fields on that are odd for the sector sign", sum(int(t.SEC[j, 0]) % 2 for j in t.ON), "of", len(t.ON), "; for matter parity", sum(lab[t.NAME[j]][0] for j in t.ON))
    from core_m1scale import kernel, system
    K = [v[:len(neu)] for v in kernel(system(neu)[0])]
    v0 = particular(t, neu)
    # a phase of order n can turn W iff n divides the least k such that k products are equivalent to none
    print("   relations between products:", len(K), "| least number k with k products equivalent to none (1: no R rule possible, 3: only thirds, 6: thirds and signs):", order(K, v0))


def particular(t, js):
    """one product of W as whole powers (negative powers allowed)"""
    from core_m1scale import system
    rows, rhs = system(js)
    aug = [r + [-b] for r, b in zip(rows, rhs, strict=True)]
    from core_m1scale import kernel
    K = kernel(aug)
    g, acc = 0, [0] * len(K[0])
    for v in K:                                                     # combination whose last entry is 1
        q = v[-1]
        if q == 0:
            continue
        if g == 0:
            g, acc = q, list(v)
            continue
        x, y, d = egcd(g, q)
        acc, g = [x * p + y * r for p, r in zip(acc, v, strict=True)], d
    assert abs(g) == 1
    return [g * v for v in acc[:len(js)]]


def egcd(a, b):
    if b == 0:
        return (1, 0, a) if a > 0 else (-1, 0, -a)
    x, y, d = egcd(b, a % b)
    return y, x - (a // b) * y, d


def order(K, v0):
    """order of the class of W modulo the neutral combinations of the fields: the largest n such that a phase of order n can turn W"""
    base = [list(map(int, r)) for r in echelon(K)]
    for k in range(1, 73):
        r = [k * v for v in v0]
        for b in base:
            i = next(i for i, x in enumerate(b) if x)
            q = r[i] // b[i]
            r = [x - q * y for x, y in zip(r, b, strict=True)]
        if not any(r):
            return k
    return None


def echelon(K):
    K = [list(v) for v in K]
    out, n = [], len(K[0])
    for i in range(n):
        while True:
            z = sorted((v for v in K if v[i]), key=lambda v: abs(v[i]))
            if len(z) < 2:
                break
            for v in z[1:]:
                q = v[i] // z[0][i]
                v[:] = [a - q * b for a, b in zip(v, z[0], strict=True)]
        if z:
            p = z[0]
            K = [v for v in K if v is not p]
            out.append([-x for x in p] if p[i] < 0 else p)
    return out


def table():
    """from the two stored files alone, not from the rules: every state of the 272 with its own right labels"""
    J = []
    for f in json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]:
        x = f["pr"]
        J.append([F(f["r"][k], 6) - F(v, 12) for k, v in enumerate((x[0] + x[1], x[2] + x[3], -x[4] - x[5]))])
    q, n, bad = json.loads((DATA / "chosen_551d_quartic.json").read_text()), Counter(), 0
    for key in ("C3", "lambda"):
        for term, x in q[key]:
            if abs(x) > 1e-6:
                s = [sum(J[i][k] for i in term) % 3 for k in range(3)]
                n[len(term)] += 1
                bad += s != [1, 1, 1]
    print("states", len(J), "| non-zero coefficients of the exact table by number of fields", dict(n), "| with J1, J2 or J3 not adding to 1 modulo 3:", bad)


def index(t, w):
    """2 T of each multiplet component under colour, weak force and the hidden roots, summed over the visible weights;  w: list of (name, coroot) for hidden"""
    vis = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8}
    out = []
    for j in range(len(t.C)):
        a, b, l = (int(v) for v in t.LS[j])
        d3, d2 = vis[a, b], l + 1
        c2 = {1: 0, 3: 1, 8: 6}[d3]
        out.append({"colour": c2 * d2, "weak": d3 * l * (l + 1) * (l + 2) // 6} | {n: F(d3 * d2 * int(2 * (t.W[j] @ t.G @ r)) ** 2, 2 * int(r @ t.G @ r) ** 2) for n, r in w})
    return out


def hidden_roots(t):
    R = [np.array(r) for r, _ in t.c1.Q4["generators"] if not any(r[6:])]
    comp = []
    for r in R:                                                     # simple factors: connected roots
        near = [c for c in comp if any(r @ t.G @ s for s in c)]
        comp = [c for c in comp if not any(c is n for n in near)] + [sum(near, []) + [r]]
    return comp


def anomaly():
    t, J = labels()
    comp = hidden_roots(t)
    cox = {2: 2, 1: 2, 6: 3, 3: 3}
    w = [(f"hidden {i}", c[0]) for i, c in enumerate(comp)]
    T = index(t, w)
    print("norm of the long roots: colour", int(t.SM[0] @ t.G @ t.SM[0]), "weak", int(t.SM[2] @ t.G @ t.SM[2]), "hidden", [int(c[0] @ t.G @ c[0]) for c in comp], "| hidden factors: number of roots", [len(c) for c in comp], "| 2 T of all matter", {k: str(sum(z[k] for z in T)) for k in T[0]})
    C = {"colour": 3, "weak": 2} | {n: cox[len(c)] for (n, _), c in zip(w, comp, strict=True)}
    # W = 1 = 2 q(theta) modulo 3: q(theta) = 1/2 -> fermion phase J - 1/2, gaugino 1/2;  sums read modulo 3 after doubling away the half (order two is fermion number)
    th = F(1, 2)
    for k in range(3):
        A = {n: (2 * C[n] * th + sum(z[n] * (J[j][k] - th) for j, z in enumerate(T))) for n in C}
        print(f"turn of plane {k + 1} alone: anomaly {{group: sum, modulo 3}}", {n: (str(a), str(a % 3)) for n, a in A.items()})
    lab = json.loads((DATA / "core_rules23_labels.json").read_text())
    A = {n: 2 * C[n] * th + sum(z[n] * (lab[t.NAME[j]][1] - th) for j, z in enumerate(T)) for n in ("colour", "weak")}
    print("class by threes of the point with 60.0 off, whole spectrum:", {n: (str(a), str(a % 3)) for n, a in A.items()})
    by = defaultdict(Counter)
    for j in range(len(t.C)):
        by[t.TYPE[j]][lab[t.NAME[j]][1]] += 1
    print("   classes of the charged states", {k: dict(sorted(v.items())) for k, v in by.items()})


def hand():
    cl = {"Q": (0, 0, 1), "u": (0, 1, 1), "d": (0, 0, 1), "L": (0, 0, 1), "e": (1, 2, 2)}
    hu, hd = 1, 2
    S = {k: sum(v) for k, v in cl.items()}
    m = 2                                                            # q(theta) = 2 modulo 3, since 2 x 2 = 4 = 1
    a3 = 2 * 3 * m + 2 * (S["Q"] - 3 * m) + S["u"] - 3 * m + S["d"] - 3 * m
    a2 = 2 * 2 * m + 3 * (S["Q"] - 3 * m) + S["L"] - 3 * m + hu + hd - 2 * m
    du, dd, de = S["Q"] + S["u"] + 3 * hu - 3, S["Q"] + S["d"] + 3 * hd - 3, S["L"] + S["e"] + 3 * hd - 3
    print("light states of M1, 60.0 off: colour", a3 % 3, "weak", a2 % 3, "| holes (sum of the classes of three masses minus 3, modulo 3): up", du % 3, "down", dd % 3, "leptons", de % 3, "| mu", (hu + hd) % 3, "= 4 + down - leptons =", (4 + dd - de) % 3)
    bad = 0
    for N in range(1, 7):                                            # one class per kind, W = 1, every mass allowed
        col = defaultdict(set)
        for Q, h1, h2, L in itertools.product(range(3), repeat=4):
            u, d = (1 - Q - h1) % 3, (1 - Q - h2) % 3
            A3 = (12 + N * (2 * (Q - 2) + u - 2 + d - 2)) % 3
            A2 = (8 + N * (3 * (Q - 2) + L - 2) + h1 + h2 - 4) % 3
            bad += A3 != -N * (h1 + h2) % 3
            col[(h1 + h2) % 3].add((A3, A2 == A3))
        print("families", N, "| colour anomaly for mu class 0, 1, 2 (1 = Higgs mass allowed):", [sorted({a for a, _ in col[h]}) for h in range(3)])
    print("colour anomaly = -(families) x (class of Hu Hd): failures", bad)
    print("SU(5)-like classes, W = 2, theta = 1 (mu = 4 from colour = weak): colour anomaly 6 - 4 N for N = 1..6:", [6 - 4 * N for N in range(1, 7)])


if __name__ == "__main__":
    for a in sys.argv[1:]:
        print("==", a)
        globals()[a]()
