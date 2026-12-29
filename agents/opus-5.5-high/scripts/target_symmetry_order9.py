# ruff: noqa: E501, E741
r"""A test with order 3 twists only: do the open models of w-minus have the order 9 symmetry with W in the class 1/3?  (task target-symmetry, part 4)

Symmetric Z3 orbifolds of E8 x E8 with two Wilson lines (R8571).  The turn of ONE plane by 1/3 is exact in all of them: it keeps every fixed point, and W has the class 3 (units 1/9).
Classes (units 1/9) before the charges: untwisted field of plane i: 3 if i is the plane that turns, else 0;  twisted 1;  twisted with an oscillator of plane i: 1 + s 3 if i is that plane, else 1 (sign s fixed by the anomalies).
To this add x(P), any character of order 9 of the charges that commutes with colour and the weak force, and the characters of order 3 of the two fixed-point labels.
Asked: one class for each of Q, u, d, L, e; all other charged pairs massive from W (classes c + c' = 3); one Higgs pair with classes of sum 0; Q u Hu, Q d Hd, L e Hd, L L Hu Hu of class 3.
RULE (extends R8570 from the half turn to the 1/3 turn): twisted fields come as three equal copies, an untwisted triple as c + 3, c, c.  A kind with one single untwisted triple (counting its conjugates), no swallowed pair and no light Higgs cannot have three equal families: the count at class c is 2 mod 3.
The models are those of wminus_open.json with a cubic top, D = 0 able to break the extra bosons and k_Y = 2 or 3 (target_symmetry_hyper.json, made with wminus_hyper_all.py on models 16, 18, 19, 27, 28, 30, 31).
Run: python FILE anomaly | python FILE scan [seconds]
"""

import json
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import origin3_quarks as qk
import wminus_break as Bk
import wminus_charges as C
import wminus_hyper_all as HA
import z3

MODELS = Path(__file__).parents[1] / "data/wminus_open.json"
NAMES = {(1, 0, 1, 1): "Q", (0, 1, 1, -1): "-Q", (0, 1, 0, -4): "u", (1, 0, 0, 4): "-u", (0, 1, 0, 2): "d", (1, 0, 0, -2): "-d", (0, 0, 1, -3): "L", (0, 0, 1, 3): "-L", (0, 0, 0, 6): "e", (0, 0, 0, -6): "-e"}
SIGN = -1


def bases(t, sign=SIGN):
    """Classes of the copies of a field: untwisted 3 planes; twisted 3 points of the plane without line; with oscillator 3 planes x 3 points."""
    return {0: [3, 0, 0], 1: [1] * 3, 2: [1 + 3 * sign, 1, 1] * 3}[t]


def factors(w):
    """Simple factors of the gauge group: list of (roots, rank)."""
    R = qk.fam.e8_roots()
    R = R[(np.rint(R @ w.T).astype(int) % 3 == 0).all(1)]
    left, out = list(range(len(R))), []
    G = np.abs(R @ R.T) > 1e-9
    while left:
        comp, new = {left[0]}, {left[0]}
        while new:
            new = {j for i in new for j in np.flatnonzero(G[i])} - comp
            comp |= new
        left = [i for i in left if i not in comp]
        out.append((R[sorted(comp)], np.linalg.matrix_rank(R[sorted(comp)])))
    return out


def anomaly():
    """The turn alone: the mixed anomaly with every simple factor, for both signs of the oscillator."""
    tab = Counter()
    for e in json.loads(MODELS.read_text()):
        w, p, _, tw, _ = HA.fields(e)
        for sign in (1, -1):
            v = []
            for r, rk in factors(w):
                T = ((p @ r.T) ** 2).sum(1) / (2 * len(r) / rk) / rk                             # sum over the weights gives twice the index of the representation, adjoint 2 h
                v.append((len(r) / rk * 3 + sum(T[i] * sum(b - 1.5 for b in bases(tw[i], sign)) for i in range(len(p)))) / 9)
            tab[sign, bool(max(abs((x - v[0] + 0.5) % 1 - 0.5) for x in v) < 1e-6)] += 1
    print({f"sign {s}, equal anomalies {ok}": n for (s, ok), n in tab.items()})


def problem(e, kinds=("Q", "u", "d", "L", "e"), neutral=True, majorana=True):
    """The whole-number problem modulo 9; 0 <= class <= 8.  The options leave conditions out, to see which one fails."""
    w, p, _, tw, f = HA.fields(e)
    y = np.array([float(F(v)) for v in e["Y"]])
    q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0, 6 * p @ y] * 1000).astype(int)
    S, x = z3.Solver(), [z3.Int(f"x{i}") for i in range(18)]
    S.add([z3.And(v >= 0, v < 9) for v in x[:16]] + [z3.And(v >= 0, v < 3) for v in x[16:]])

    def cls(v, name):
        """Class 0..8 of a whole combination."""
        v = [int(k) % 9 for k in v]
        if not any(v):
            return z3.IntVal(0)
        c, k = z3.Int("c" + name), z3.Int("k" + name)
        S.add(c >= 0, c < 9, k >= 0, z3.Sum([a * b for a, b in zip(v, x, strict=True) if a]) == c + 9 * k)
        return c

    for i, a in enumerate((C.A1, C.A2, C.B0)):
        S.add(cls([*np.rint(3 * np.r_[a, np.zeros(8)] @ Bk.S16.T).astype(int), 0, 0], f"g{i}") == 0)
    fields, odd = [], Counter()
    for i in range(len(p)):
        k = tuple(q[i].tolist())
        if min(k[:3]) < 0:
            continue
        name = {tuple(1000 * z for z in a): b for a, b in NAMES.items()}.get(k)
        if name is None:
            odd[k] += len(bases(tw[i]))
            if k == (0, 0, 0, 0):
                continue
        fields.append((name or k, cls([*np.rint(3 * p[i] @ Bk.S16.T).astype(int), 3 * int(f[i][0]) if tw[i] else 0, 3 * int(f[i][1]) if tw[i] else 0], str(i)), Counter(b % 9 for b in bases(tw[i]))))
    fam = {k: z3.Int("f" + k) for k in ("Q", "u", "d", "L", "e", "Hu", "Hd")}
    S.add([z3.And(v >= 0, v < 9) for v in fam.values()])
    for t in (("Q", "u", "Hu"), ("Q", "d", "Hd"), ("L", "e", "Hd"), ("L", "L", "Hu", "Hu"))[:4 if majorana else 3]:
        S.add(z3.Or([z3.Sum([fam[k] for k in t]) == 3 + 9 * j for j in range(4)]))
    if neutral:
        S.add(z3.Or(fam["Hu"] + fam["Hd"] == 0, fam["Hu"] + fam["Hd"] == 9))
    R = qk.fam.e8_roots()                                                                          # broken charged gauge bosons take a pair of fields: classes c and -c
    R = R[(np.rint(R @ w.T).astype(int) % 3 == 0).all(1)]
    eaten = []
    for i, b in enumerate(R):
        k = NAMES.get(tuple(np.rint([b[:8] @ C.A1, b[:8] @ C.A2, b[:8] @ C.B0, 6 * b @ y]).astype(int)))
        if k and k[0] != "-" and np.abs(b[:8] @ np.array([C.A1, C.A2, C.B0]).T).max() + abs(b @ y) > 1e-9:
            eaten.append((k, cls([*np.rint(3 * b @ Bk.S16.T).astype(int), 0, 0], f"b{i}")))
    at = lambda c, b, v: z3.Or(c == (v - b) % 9)                                                  # noqa: E731
    for kd in kinds:
        for v in range(9):
            s = [z3.If(at(c, b, v), n, 0) for k, c, cp in fields if k == kd for b, n in cp.items()]
            s += [z3.If(at(c, b, (3 - v) % 9), -n, 0) for k, c, cp in fields if k == "-" + kd for b, n in cp.items()]
            for k, c in eaten:
                if k == kd:
                    s += [z3.If(c == v, -1, 0), z3.If(c == (v - 3) % 9, 1, 0)]                      # the swallowed pair has c and -c; the counting of pairs uses 3 - v
            if kd == "L":
                s += [z3.If(fam["Hd"] == v, -1, 0), z3.If(fam["Hu"] == (3 - v) % 9, 1, 0)]
            S.add(z3.Sum([*s, z3.IntVal(0)]) == z3.If(fam[kd] == v, 3, 0))
    return S, fam, x


def lone(e):
    """Kinds closed by the rule."""
    w, p, _, tw, _ = HA.fields(e)
    sm = np.array([*[np.r_[z, np.zeros(8)] for z in (C.A1, C.A2, C.B0)], 6 * np.array([float(F(v)) for v in e["Y"]])])
    name = lambda v: NAMES.get(tuple(np.rint(1000 * v @ sm.T).astype(int) // 1000), "") if np.abs(v @ sm.T - np.rint(v @ sm.T)).max() < 1e-6 else ""   # noqa: E731
    R = qk.fam.e8_roots()
    R = R[(np.rint(R @ w.T).astype(int) % 3 == 0).all(1)]
    eaten = Counter(name(b).strip("-") for b in R)
    n = Counter(name(v).strip("-") for v, t in zip(p, tw, strict=True) if t == 0)
    return [k for k in ("Q", "u", "d", "e") if n[k] == 1 and not eaten[k]]


if __name__ == "__main__":
    if sys.argv[1] == "anomaly":
        anomaly()
        sys.exit()
    limit, out = float(sys.argv[2]) if len(sys.argv) > 2 else 60, []
    for e in json.loads((MODELS.parent / "target_symmetry_hyper.json").read_text()):
        S, fam, x = problem(e)
        S.set("timeout", int(1000 * limit))
        r = str(S.check())
        o = {"model": e["model"], "k_Y": e["k_Y"], "whole charges": e["whole"], "closed by the rule in": lone(e), "whole-number problem": r}
        if r == "sat":
            m = S.model()
            o |= {"classes x 9": {k: m.eval(v, True).as_long() for k, v in fam.items()}, "x": [m.eval(v, True).as_long() for v in x]}
        out.append(o)
        print(o, flush=True)
    (MODELS.parent / "target_symmetry_order9.json").write_text(json.dumps(out, separators=(",", ":")))
