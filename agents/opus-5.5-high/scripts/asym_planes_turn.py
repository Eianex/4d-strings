# ruff: noqa: E501, E741
r"""Exact half turns that keep a hypercharge, and what they do to the families at the fixed points  (task asym-planes, part 3)

s = left part of the half turn: s x = x mod 3 L, s w = w (hypercharge), s = 1 on the A_n of colour and weak SU(2), s = -1 on the A2 that was removed.
On the points the right half turn acts on the three copies with signs (+, +, -) (the reflection of the 3-dimensional representation of the Heisenberg group), so a kind p with s p = p gives 2 + 1 and a pair p, s p gives 3 + 3.
For every species: `fixed` = signed number of kinds with s p = p, `pairs` = kinds exchanged.
Run: python FILE SCAN.json OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_lattice import NIEMEIER, states
from asym_planes_scan import colour

PATTERN = {"A5^4D4 a": ("+", "-", ("s", 3, -1), None, "odd"), "A5^4D4 b": ("+", "-", ("s", 3, -1), None, "A2"), "A5^4D4 c": ("+", "+", "+", "+", "A2 odd"),
           "A7^2D5^2 a": ("+", "+", "A2 odd", "+"), "A7^2D5^2 b": ("+", "+", "+", "A2 odd"), "A7^2D5^2 c": ("+", "-", ("d", 3), None),
           "A9^2D6": ("+", "+", "A2 odd"), "A11D7E6": ("+", "A2 odd", "+"), "A15D9": ("+", "A2 odd")}


def m3(x):
    return round(float(x) % 3, 3) % 3


def match(a, b):
    """All-in-one matching: permutation P with a[P[j]] = b[j] (an involution when b is the image of a under an involution)."""
    n, P, used = len(a), [None] * len(a), set()
    for j in range(n):
        if P[j] is not None:
            continue
        for i in [j, *range(n)]:
            if i not in used and a[i] == b[j]:
                P[j] = i
                used.add(i)
                if i != j and P[i] is None and j not in used and a[j] == b[i]:
                    P[i] = j
                    used.add(j)
                break
        else:
            return None
    return P


def reflection(x, w, S):
    """A reflection of the coordinates S that keeps x mod 3 and w."""
    n = len(x)
    M = np.eye(n)
    for i in S:
        if m3(x[i]) == 0 and abs(w[i]) < 1e-3:
            M[i, i] = -1
            return M
    for i, j in itertools.combinations(S, 2):
        for s in (1, -1):
            if m3(x[i] - s * x[j]) == 0 and abs(w[i] - s * w[j]) < 1e-3:
                M[i, i] = M[j, j] = 0
                M[i, j] = M[j, i] = s
                return M
    return None


def half_turn(case, x, w):
    """Matrix of s, or None."""
    types = NIEMEIER[case.split()[0]][0]
    i2 = {"a": 1, "b": 4, "c": 4}[case[-1]] if case.startswith("A5") else {"A7^2D5^2 a": 2, "A7^2D5^2 b": 3, "A7^2D5^2 c": 1, "A9^2D6": 2, "A11D7E6": 1, "A15D9": 1}[case]
    off = np.cumsum([0, *[len(v) for v in x]])
    M = np.zeros((off[-1], off[-1]))
    ws = [np.array(w[off[i]:off[i + 1]]) for i in range(len(x))]
    for i, p in enumerate(PATTERN[case]):
        a = slice(off[i], off[i + 1])
        n = len(x[i])
        key = lambda u, v, s=1, k=0.: [(m3(s * u[j] + k), round(s * float(v[j]), 3) + 0.) for j in range(len(u))]
        if p is None:
            continue
        if p == "+":
            M[a, a] = np.eye(n)
        elif p == "-":
            ok = False
            for k in range(n):
                kap = 3 * k / n
                A, B = key(x[i], ws[i]), key(x[i], ws[i], -1, kap)
                if i == i2:
                    if np.abs(ws[i][:3]).max() > 1e-3 or k:            # the A2 sits on the first three numbers, turned by -1; the A5 without them
                        continue
                    A, B = [("A2", j) if j < 3 else z for j, z in enumerate(A)], [("A2", j) if j < 3 else z for j, z in enumerate(B)]
                if k:
                    continue                                           # a shift by a weight would have to be cancelled by another component
                P = match(A, B)
                if P is not None:
                    for j in range(n):
                        M[off[i] + P[j], off[i] + j] = -1
                    ok = True
                    break
            if not ok:
                return None
        elif p[0] in "sd" and isinstance(p, tuple):
            j2 = p[1]
            b = slice(off[j2], off[j2 + 1])
            if p[0] == "s":
                P = match(key(x[j2], ws[j2]), key(x[i], ws[i], -1))
                if P is None:
                    return None
                U = np.zeros((n, n))
                for j in range(n):
                    U[P[j], j] = -1
            else:
                U = signed(x[i], ws[i], x[j2], ws[j2])
                if U is None:
                    return None
            M[b, a] = U
            M[a, b] = U.T
        else:
            U = np.eye(n)
            if "A2" in p:
                if np.abs(ws[i][:3]).max() > 1e-3:
                    return None
                U[:3, :3] *= -1
            if "odd" in p:
                R = reflection(x[i], ws[i], range(3 if "A2" in p else 0, n))
                if R is None:
                    return None
                U = U @ R
            M[a, a] = U
    assert np.abs(M @ M - np.eye(len(M))).max() < 1e-9 and np.abs(M @ w - w).max() < 1e-2
    return M


def signed(x, w, y, v):
    """Signed permutation of even type with U x = y mod 3, U w = v."""
    n = len(x)
    for P in itertools.permutations(range(n)):
        ch = []
        for i in range(n):
            ch.append([s for s in (1, -1) if m3(y[i] - s * x[P[i]]) == 0 and abs(v[i] - s * w[P[i]]) < 1e-3])
        if all(ch):
            for s in itertools.product(*ch):
                if np.prod(s) > 0:
                    U = np.zeros((n, n))
                    U[range(n), P] = s
                    return U
    return None


SPECIES = {("(3,2)", 1): "Q", ("(3b,1)", -4): "u", ("(3b,1)", 2): "d", ("(1,2)", -3): "L or H_d", ("(1,1)", 6): "e", ("(1,2)", 3): "H_u", ("(1,1)", 0): "N"}
CONJ = {"(3,2)": "(3b,2)", "(3b,2)": "(3,2)", "(3,1)": "(3b,1)", "(3b,1)": "(3,1)", "(1,2)": "(1,2)", "(1,1)": "(1,1)"}


def species(P, c, w2, w):
    """Name of every left-handed state (the charge vector is that of the conjugate), with a tilde for mirror partners; highest weights only."""
    Y = w - (c[0] + 2 * c[1]) / 3 - w2 / 2
    a, b, y = np.round(P @ c.T).astype(int), np.round(P @ w2).astype(int), np.round(-6 * P @ Y, 2)
    out = []
    for i in range(len(P)):
        rep = {(1, 0, 1): "(3,2)", (0, 1, 1): "(3b,2)", (1, 0, 0): "(3,1)", (0, 1, 0): "(3b,1)", (0, 0, 1): "(1,2)", (0, 0, 0): "(1,1)"}.get((*a[i], b[i]))
        if rep is None:
            out.append(None)
            continue
        k = (CONJ[rep], y[i])
        out.append(SPECIES[k] if k in SPECIES else "~" + SPECIES[CONJ[k[0]], -k[1]] if (CONJ[k[0]], -k[1]) in SPECIES else f"{k[0]} {k[1]}")
    return out


def study(case, s):
    name = case.split()[0]
    out = []
    x = [np.array(v) for v in s["x"]]
    i2 = {"a": 1, "b": 4, "c": 4}[case[-1]] if case.startswith("A5") else {"A7^2D5^2 a": 2, "A7^2D5^2 b": 3, "A7^2D5^2 c": 1, "A9^2D6": 2, "A11D7E6": 1, "A15D9": 1}[case]
    st = None
    for z in s["sol"]:
        if z["miss"]:
            continue
        w = np.array(z["w"])
        M = half_turn(case, x, w)
        if M is None:
            out.append({"kY": z["kY"], "half turn": False})
            continue
        st = st or states(name, i2, x)
        r, k, T = st
        c, w2 = colour(name)
        res = {"kY": z["kY"], "half turn": True, "w": z["w"]}
        for lab, P in (("planes", r[k == 1]), ("points", T)):
            sp = species(P, c, w2, w)
            keys = {tuple(np.round(p, 3) + 0.) for p in P}
            assert all(tuple(np.round(p, 3) + 0.) in keys for p in P @ M.T)
            fx = np.abs(P @ M.T - P).max(1) < 1e-6
            n = Counter((a, bool(f)) for a, f in zip(sp, fx, strict=True) if a)
            res[lab] = {a: [n[a, True], n[a, False]] for a in sorted({q for q, _ in n})}
        out.append(res)
    return out


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    out = {}
    for case, kinds in d.items():
        for j, s in enumerate(kinds):
            for z in study(case, s):
                out.setdefault(case, []).append({"kind": j, "algebra": s["algebra"], **z})
        o = out.get(case, [])
        print(case, "kinds", len(kinds), "exact hypercharges", len(o), "kept by a half turn", sum(z["half turn"] for z in o), dict(Counter(z["kY"] for z in o if z["half turn"])))
        for z in o:
            if z["half turn"]:
                print("  ", z["kind"], z["algebra"], z["kY"], "planes [fixed, moved]", z["planes"], "points", z["points"])
    with open(sys.argv[2], "w") as f:
        json.dump(out, f)
