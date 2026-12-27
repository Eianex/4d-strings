# ruff: noqa: E501, E741
r"""The hypotheses of R8284 in the models with the one-plane half turn (task w-minus), as one whole-number problem.
g = half turn of plane 1 x lift of r x a character x of the charges with values in Z_8 (only the part of order 2^k matters; W has class 4).
  a weight P with r P = P: class x(P) + base;  a pair (P, r P): classes c and c + 4, 2 c = 2 x(P) + 4 (sum of P.alpha over the flipped roots) + 2 base
  base: untwisted field of plane 1, 2, 3: 4, 0, 0;  twisted 4;  twisted with an oscillator of plane i: 4 + (4, 0, 0)_i.   Then UUU and TTT have class 4 = W.
Asked: for each kind and class, fields minus conjugates of class 4 - c = 3 at one single class (so all other charged fields can pair to class 4 = W); one pair of Higgs left, with the sum of classes 0; Q u Hu, Q d Hd, L e Hd and L L Hu Hu of class 4;
D = 0 (Cartan part) with vevs of class 0 only, which break every extra charged gauge boson.
Run: python FILE HALL.json OUT.json [first solution index ...]
"""

import json
import sys
from collections import Counter
from fractions import Fraction as F

import numpy as np
import origin3_quarks as qk
import wminus_break as Bk
import wminus_charges as C
import wminus_flags as W
import wminus_hyper as H
import wminus_hyper_all as HA
import z3

BASE_U, BASE_O = (4, 0, 0), (0, 4, 4)


def flips(r):
    """Orthogonal roots whose reflections multiply to the involution r (row action on 16 components)."""
    roots = qk.fam.e8_roots()
    odd = roots[np.abs(roots @ r + roots).max(1) < 1e-9]

    def go(left, need):
        if need == 0:
            return []
        for a in left[:40]:
            s = go(left[np.rint(left @ a) == 0], need - 1)
            if s is not None:
                return [a, *s]
        return None

    n = int(round((16 - np.trace(r)) / 2))
    out = go(odd, n)
    assert out is not None and len(out) == n
    out = np.array(out).reshape(-1, 16)
    chk = np.eye(16) - out.T @ out
    assert np.abs(chk - r).max() < 1e-9
    return out


def items(e, sec):
    """Fields up to the symmetry: (kind, sign of the kind, weight 3P in simple products, r-fixed, list of classes offsets, lift, label, 16-vector used in D = 0)."""
    _, p, n, tw, f = HA.fields(e)
    y = np.array([float(F(v)) for v in e["Y"]])
    r = np.block([[H.weyl_first(e["r"]), np.zeros((8, 8))], [np.zeros((8, 8)), sec[tuple(e["second"])]]])
    if np.abs(r @ r - np.eye(16)).max() > 1e-9:
        return None, r, y
    fl = flips(r)
    q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0, 6 * p @ y] * 1000).astype(int)
    names = {(0, 0, 0, 0): "0"} | {tuple(1000 * x for x in k): v for k, v in {(1, 0, 1, 1): "Q", (0, 1, 1, -1): "-Q", (0, 1, 0, -4): "u", (1, 0, 0, 4): "-u", (0, 1, 0, 2): "d", (1, 0, 0, -2): "-d", (0, 0, 1, -3): "L", (0, 0, 1, 3): "-L", (0, 0, 0, 6): "e", (0, 0, 0, -6): "-e"}.items()}
    out, done, other = [], set(), Counter()
    for a, k, t, ff in zip(p, map(tuple, q.tolist()), tw.tolist(), f.tolist(), strict=True):
        if min(k[:3]) < 0:
            continue
        key = (tuple(np.rint(6 * a).astype(int)), t, *ff)
        if key in done:
            continue
        b = a @ r
        kb = (tuple(np.rint(6 * b).astype(int)), t, -ff[0] % 3, ff[1])
        done |= {key, kb}
        if k not in names:
            other[k] += 1
            continue
        fixed = key == kb
        lift = int(np.rint(3 * (fl @ a)).sum()) % 2 if len(fl) else 0
        P = np.rint(3 * a @ Bk.S16.T).astype(int)
        base = {0: BASE_U, 1: (4,), 2: tuple(4 + x for x in BASE_U)}[t]
        out.append({"kind": names[k], "P": P, "D": P if fixed else P + np.rint(3 * b @ Bk.S16.T).astype(int), "fixed": fixed, "lift": 0 if fixed else 2 * lift, "base": base, "copies": 1 if t == 0 else 3, "at": "U" if t == 0 else f"{'to'[t - 1]}{ff[0]}{ff[1]}"})
    return out, r, y, other


def setup(e, sec):
    """Fields, trace vector, extra charged gauge bosons (P-products) of a model."""
    it, r, y, other = items(e, sec)
    w, p, n, tw, _ = HA.fields(e)
    t = (np.where(tw > 0, 3 * n, 3)[:, None] * np.rint(3 * p @ Bk.S16.T).astype(int)).sum(0)
    R = qk.fam.e8_roots()
    R = R[(np.rint(R @ w.T).astype(int) % 3 == 0).all(1)]
    sm = np.array([*[np.r_[z, np.zeros(8)] for z in (C.A1, C.A2, C.B0)], y])
    ex = [b for b in R if np.abs(sm @ b).max() > 1e-9 and np.linalg.matrix_rank(np.r_[sm[:3], b[None]]) == 4]
    G1 = np.linalg.inv(Bk.S16 @ Bk.S16.T)
    ex = [(np.rint(b @ Bk.S16.T @ G1).astype(int), np.rint(b @ r @ Bk.S16.T @ G1).astype(int)) for b in ex]
    rs = np.rint(Bk.S16 @ r @ np.linalg.inv(Bk.S16)).astype(int)
    eaten, done = [], set()                                                                  # broken charged gauge bosons take one pair of fields each, with classes c and -c
    for b in R:
        q = tuple(np.rint([b[:8] @ C.A1, b[:8] @ C.A2, b[:8] @ C.B0, 6 * b @ y]).astype(int))
        key = tuple(np.rint(2 * b).astype(int))
        if min(q[:3]) < 0 or np.linalg.matrix_rank(np.r_[sm[:3], b[None]]) == 3 or key in done or np.abs(sm @ b).max() < 1e-9:
            continue
        rb = b @ r
        done |= {key, tuple(np.rint(2 * rb).astype(int))}
        fixed = np.abs(rb - b).max() < 1e-9
        kd = {(1, 0, 1, 1): "Q", (0, 1, 0, -4): "u", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}.get(q)
        if kd and fixed:                                                                      # a swapped pair of bosons adds nothing: classes c and c + 4
            eaten.append((kd, np.rint(3 * b @ Bk.S16.T).astype(int)))
        elif kd is None and tuple(-v for v in (q[1], q[0], -q[2], q[3])) not in {(1, 0, 1, 1), (0, 1, 0, -4), (0, 1, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)}:
            other["boson", q] += 1
    return it, t, ex, rs, other, eaten


def build(data, ask, fast=None):
    """z3 problem; classes are 3-bit words, so the sums are modulo 8 by themselves."""
    it, t, ex, rs, _, eaten = data
    S = z3.Solver()
    bv = lambda k: z3.BitVecVal(int(k) % 8, 3)                                                 # noqa: E731
    x = [z3.BitVec(f"x{i}", 3) for i in range(16)]

    def lin(v):
        s = bv(0)
        for i, k in enumerate(np.asarray(v) % 8):
            if k:
                s = s + bv(k) * x[i]
        return s

    for a in (C.A1, C.A2, C.B0):
        S.add(lin(np.rint(3 * np.r_[a, np.zeros(8)] @ Bk.S16.T).astype(int)) == 0)
    for i in range(16):                                                                       # x(P) = sum_i x_i 3P.r_i ;  3(rP).r_i = sum_j rs_ij 3P.r_j
        S.add(sum((bv(rs[j, i]) * x[j] for j in range(16)), bv(0)) == x[i])
    for k, a in enumerate(it):
        a["c"] = z3.BitVec(f"c{k}", 3)
        S.add(a["c"] == lin(a["P"]) + bv(a["lift"]))
        a["entries"] = [(b % 8, a["copies"]) for b in a["base"]] if a["fixed"] else [((b + s) % 8, a["copies"]) for b in a["base"] for s in (0, 4)]
    if "D" in ask:
        eq = [[] for _ in range(16)]
        scale = max(1, int(np.abs(t).max()))
        for k, a in enumerate(it):
            a.pop("w", None)
            if a["kind"] != "0" or not a["D"].any():
                continue
            w = z3.Real(f"w{k}")
            a["w"] = w
            S.add(w >= 0, z3.Implies(w > 0, z3.Or([a["c"] + bv(o) == 0 for o in sorted({o for o, _ in a["entries"]})])))
            for i, v in enumerate(a["D"]):
                if v:
                    eq[i].append(int(v) * w)
        for i in range(16):
            S.add(z3.Sum(eq[i]) == z3.Q(-int(t[i]), scale) if eq[i] else z3.BoolVal(int(t[i]) == 0))
        for pb, rb in ex:
            S.add(z3.Or([a["w"] > 0 for a in it if "w" in a and (a["P"] @ pb or a["P"] @ rb)]))
    fam = {}
    if "families" in ask:
        fam = {k: z3.BitVec("f_" + k, 3) for k in ("Q", "u", "d", "L", "e", "Hu", "Hd")}
        h, hd = fam["Hu"], fam["Hd"]
        S.add(fam["Q"] + fam["u"] + h == 4, fam["Q"] + fam["d"] + hd == 4, fam["L"] + fam["e"] + hd == 4)
        if "mu free" not in ask:
            S.add(h + hd == 0)
        if "neutrino" in ask:
            S.add(fam["L"] + fam["L"] + h + h == 4)
        for kd in ("Q", "u", "d", "L", "e"):
            for c in range(8):
                pos = [z3.If(a["c"] + bv(o) == c, n, 0) for a in it if a["kind"] == kd for o, n in a["entries"]]
                neg = [z3.If(a["c"] + bv(o) == bv(4 - c), n, 0) for a in it if a["kind"] == "-" + kd for o, n in a["entries"]]
                want = z3.If(fam[kd] == c, 3, 0)
                if kd == "L":
                    want = want + z3.If(hd == c, 1, 0) - z3.If(h == bv(4 - c), 1, 0)
                for k, v in eaten:
                    if k == kd:
                        want = want + z3.If(lin(v) == c, 1, 0) - z3.If(lin(v) + 4 == c, 1, 0)
                S.add(z3.Sum(pos + [z3.IntVal(0)]) - z3.Sum(neg + [z3.IntVal(0)]) == want)
    return S, x, fam


def report(e, sec, limit=100):
    data = setup(e, sec)
    out = {}
    for name, ask in (("D", {"D"}), ("families", {"families"}), ("families + neutrino", {"families", "neutrino"}), ("families + D", {"families", "D"}), ("all", {"families", "neutrino", "D"})):
        S, x, fam = build(data, ask)
        S.set("timeout", 1000 * limit)
        r = str(S.check())
        out[name] = {"sat": "yes", "unsat": "no"}.get(r, "time")
        if r == "sat":
            m = S.model()
            out["last"] = {"ask": name, "x": [m.eval(v, True).as_long() for v in x], "classes": {k: m.eval(v, True).as_long() for k, v in fam.items()}, "vevs": [[a["at"], a["P"].tolist(), str(m.eval(a["w"], True)), a["fixed"]] for a in data[0] if "w" in a and "D" in ask and m.eval(a["w"] > 0, True)]}
        if out[name] == "no" and name in ("D", "families"):
            break
    return out, data[4]


if __name__ == "__main__":
    o = W.orbits()
    sec = {t: m for v in C.second(o, "B").values() for t, m in v}
    L = [e for e in json.load(open(sys.argv[1])) if e["whole"] and e["top"] and e["D"] == "fine"]
    L.sort(key=lambda e: (F(e["k_Y"]), e["model"]))
    pick = [int(a) for a in sys.argv[3:]] or range(len(L))
    res = []
    for i in pick:
        e = L[i]
        if items(e, sec)[0] is None:
            print(i, "r is not of order 2: skipped")
            continue
        out, other = report(e, sec)
        last = out.pop("last", None)
        print(i, "model", e["model"], "k_Y", e["k_Y"], out, "| other charges", dict(other), flush=True)
        res.append({"i": i, "model": e["model"], "k_Y": e["k_Y"], "Y": e["Y"], **out, "last": last})
        json.dump(res, open(sys.argv[2], "w"))
