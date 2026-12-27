# ruff: noqa: B023, UP031
"""One-loop couplings of the four surviving Z3 x Z6 models, own code (task skeptic).

Content: counted here from the stored fields (A6, A6 (1, 2), A8) or, for A6 (1, 1), the table.
1/alpha_a(M_Z) = k_a x + [b_a^SM L_Z + b_a^susy L_S + sum_j db_a^j L_j] / 2 pi, L = ln(M_s / mass),
x = 1/alpha_st, M_s = 5.27e17 GeV sqrt(4 pi / x), L_S = ln(M_s / M_susy).
Rules of the claim: common superpartner mass 1-10 TeV, x >= 5, fractional pairs >= 1e12 GeV, and
coloured pairs of ordinary charge >= 1e16 GeV, others >= 1 TeV; a light weak triplet <= 0.3^k M_s.
`rules`    least miss with 0, 1, 2 free types, for each model; and with shifts (+-0.5) or two loops
`triplet`  A6 with the weak triplet at a fixed mass
`natural`  masses from random coefficients at random D-flat points instead of free ones (heuristic)
Run: python FILE FIELDS.json TABLE.json MODE
"""
import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

MZ, AEM, S2, A3 = 91.1876, 127.951, .23122, .118
LOW = np.array([1 / A3, AEM * S2, AEM * (1 - S2)])                  # SU(3), SU(2), Y with Y(e) = 1
SM = np.array([-11 + 4, -22 / 3 + 4 + 1 / 6, 20 / 3 + 1 / 6])
MSSM = np.array([-9 + 6, -6 + 6 + 1, 10 + 1.])
SCALE = 5.27e17


def beta(w, unit, n):
    """(db3, db2, dbY) of n vector-like pairs (n multiplets if real) of highest weight w."""
    p, q, t, y = w
    dim3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}[p, q]
    ind3 = {1: 0, 3: Fr(1, 2), 8: 3, 6: Fr(5, 2)}[dim3]
    dim2, ind2 = t + 1, Fr(t * (t + 1) * (t + 2), 12)
    two = 1 if p == q and y == 0 and t % 2 == 0 else 2
    return np.array([float(two * n * x) for x in (ind3 * dim2, ind2 * dim3,
                                                 dim3 * dim2 * Fr(y, unit)**2)])


def content(d):
    """{type: pairs} beyond three families and one Higgs pair, from the fields of a model."""
    c = Counter(tuple(f["SM weight (l1, l2, 2T3, 6Y)"]) for f in d["fields"])
    fam = {(0, 1, 1, 1): 3, (1, 0, 0, -4): 3, (1, 0, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}
    if c[0, 1, 1, 1] < 3 or c[0, 1, 1, 1] - c[1, 0, 1, -1] != 3:
        fam = {(a, b, t, -y) if (a, b) == (0, 0) else (b, a, t, -y): n
               for (a, b, t, y), n in fam.items()}
    out = {}
    for w in list(c):
        if min(w[:3]) < 0 or w[0] and w[1] or not any(w):
            continue
        bar = (w[1], w[0], w[2], -w[3])
        if w == bar:
            if w[2] == 2:
                out[w] = c[w]
            elif w[2] == 1:
                out[w] = Fr(c[w], 2)
            continue
        if w < bar:
            continue
        a, b = c[w] - fam.get(w, 0), c[bar] - fam.get(bar, 0)
        if w == (1, 1, 0, 0):
            continue
        assert a == b, (w, a, b)
        n = a - (w[2] == 1 and w[:2] == (0, 0) and abs(w[3]) == 3)
        if n:
            out[w] = n
    return out


def kind(w, unit):
    y = Fr(w[3], unit)
    tri = (w[0] - w[1]) % 3
    q = y + Fr(w[2], 2)                      # electric charge of the top component
    if w[0] == w[1]:
        good = q % 1 == 0
    else:
        good = (q - (Fr(1, 3) if tri == 1 else Fr(2, 3))) % 1 == 0
    return "f" if not good else "c" if w[0] or w[1] else "n"


def target(x, k, shift=0., loops=None):
    m = SCALE * sqrt(4 * pi / x)
    r = LOW - np.array(k) * x - SM * log(m / MZ) / 2 / pi - shift
    return (r if loops is None else r - loops), m


def least(k, fixed, free, x, shift=0., loops=None):
    """min over the masses of the largest |miss|: fixed = [(db, lo, hi) of L], free the same."""
    r, m = target(x, k, shift, loops)
    cols = [(MSSM - SM, log(m / 1e4), log(m / 1e3)), *fixed(m), *free(m)]
    a = np.array([c[0] for c in cols]).T / 2 / pi
    n = a.shape[1]
    s = linprog(np.r_[np.zeros(n), 1], np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]],
                np.r_[r, -r], bounds=[*((c[1], c[2]) for c in cols), (0, None)], method="highs")
    return s.x[-1], s.x[:-1], m


FLOOR = {"f": 1e12, "c": 1e16, "n": 1e3}


def best(k, types, unit, light, tuned, shift=0., loops=None, xs=None):
    xs = np.arange(5, 24, .25) if xs is None else xs
    def fixed(m):
        return [(beta(w, unit, types[w]), -lk * log(.3), max(-lk * log(.3), log(m / 1e3)))
                for w, lk in light.items()]

    def free(m):
        return [(beta(w, unit, types[w]), 0, log(m / FLOOR[kind(w, unit)])) for w in tuned]
    out = min(((*least(k, fixed, free, x, shift, loops), x) for x in xs), key=lambda t: t[0])
    return out[0], out[3], ["%.1e" % (out[2] * np.exp(-t)) for t in out[1]]


def two_loop(x):
    """Size of the MSSM two-loop term from 2 TeV to M_s, gauge part only, integrated along the
    one-loop running (an estimate: extra matter and Yukawas left out)."""
    b2 = np.array([[14, 9, 11 / 3], [24, 25, 3], [88 / 3, 9, 199 / 9]])  # Y(e) = 1: b_aY for a_Y
    m = SCALE * sqrt(4 * pi / x)
    n, t = 400, log(m / 2e3)
    a = LOW - SM * log(2e3 / MZ) / 2 / pi
    tot = np.zeros(3)
    for _ in range(n):
        tot += b2 @ (1 / a) * t / n / 8 / pi**2
        a = a - MSSM * t / n / 2 / pi
    return tot


def cases(fields, table):
    d = json.load(open(fields, encoding="utf8"))
    rows = json.load(open(table, encoding="utf8"))["rows"]
    out = {}
    for name, lt in (("A6", {(0, 0, 2, 0): 7}), ("A6_t1_l2", {}), ("A8_t2_l1", {})):
        out[name] = ((2, 2, 10 / 3), content(d[name]), 6, lt)
    r = next(r for r in rows if r["model"] == ["A6", 1, 1] and abs(r["kY"] - 13 / 3) < 1e-3
             and not r["fails"])
    ty = {tuple(int(t) for t in s.strip("()").split(",")): n for s, n in r["pairs"].items()}
    u = r["charge unit"]
    ty = {w: n - (w[:3] == (0, 0, 1) and 2 * abs(w[3]) == u) for w, n in ty.items()}
    out["A6_t1_l1"] = ((*r["levels"], 13 / 3), {w: n for w, n in ty.items() if n}, u, {})
    return out, {("A6", 0, 0): "A6", ("A6", 1, 2): "A6_t1_l2", ("A8", 2, 1): "A8_t2_l1",
                 ("A6", 1, 1): "A6_t1_l1"}, rows


def rules(fields, table):
    cs, names, rows = cases(fields, table)
    for name, (k, ty, u, light) in cs.items():
        st = next(r for r in rows if names.get(tuple(r["model"])) == name and not r["fails"]
                  and abs(r["kY"] - k[2]) < 1e-3)
        print(name, "k", [round(float(t), 3) for t in k], "pairs",
              {str(w): f"{n} {kind(w, u)}" for w, n in ty.items()}, "extras",
              float(sum(ty.values())))
        print("   stored:", {n: (v["miss"], v["subsets within 0.5"], v["of"])
                             for n, v in st["forces"]["tuned"].items()})
        for lab, sh, lp in [("one loop", np.zeros(3), 0),
                            ("two loops, estimate", np.zeros(3), 1)] + [
                (f"threshold {s} on {'321'[a]}", s * np.eye(3)[a], 0) for a in range(3)
                for s in (.5, -.5)]:
            line = []
            for n in range(3):
                res = []
                for c in itertools.combinations([w for w in ty if w not in light], n):
                    m = best(k, ty, u, light, c, sh, two_loop(12.) if lp else None,
                             np.arange(5, 24, 1. if n else .25))
                    if n and m[0] < 1.2:
                        m = best(k, ty, u, light, c, sh, two_loop(12.) if lp else None,
                                 np.arange(max(5, m[1] - 1), m[1] + 1, .1))
                    res.append((m[0], c, m[1], m[2]))
                res.sort(key=lambda t: t[0])
                if n and res[0][0] >= 1.2 and lab == "one loop":
                    c = res[0][1]
                    m = best(k, ty, u, light, c, sh, None, np.arange(res[0][2] - 1,
                                                                    res[0][2] + 1, .05))
                    res[0] = (m[0], c, m[1], m[2])
                line.append(f"{n}: {res[0][0]:.2f} ({sum(t[0] <= .5 for t in res)} of {len(res)})"
                            + (f" {res[0][1]} x {res[0][2]:.1f} {res[0][3]}" if lab == "one loop"
                               else ""))
                if res[0][0] <= .5:
                    break
            print("  ", lab, "|", " | ".join(line), flush=True)


def triplet(fields, table):
    cs, _, _ = cases(fields, table)
    for name in ("A6", "A6_t1_l2"):
        k, ty, u, _ = cs[name]
        t3 = (0, 0, 2, 0)
        for mass in (1e3, 1e6, 1e10, 1e12, 1e15):
            def fix(m, mass=mass):
                return [(beta(t3, u, 1), log(m / mass), log(m / mass))]
            out = []
            for n in (0, 1, 2):
                res = []
                for c in itertools.combinations([w for w in ty if w != t3], n):
                    def free(m, c=c):
                        return [(beta(w, u, ty[w]), 0, log(m / FLOOR[kind(w, u)])) for w in c]
                    res.append(min((least(k, fix, free, x)[0], x) for x in np.arange(5, 24, .5))
                               + (c,))
                out.append(min(res, key=lambda t: t[0]))
            print(name, "%.0e" % mass, [(round(float(a), 2), float(x), c) for a, x, c in out])


if __name__ == "__main__":
    {"rules": rules, "triplet": triplet}[sys.argv[3]](*sys.argv[1:3])
