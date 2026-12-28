# ruff: noqa: E501, E741
r"""Hypercharge and content of the three-family strings of nosusy_z3_class  (task nosusy-z3).

For every pair (SU(3), SU(2)) with index of (3, 2) = +-3: all Y inside the U(1) factors (orthogonal to every root) such that the net chiral spectrum is exactly three families
Q 1/6, u -2/3, d 1/3, L -1/2, e 1.  Solutions come from linear equations on the charges, not from draws.  k_Y = 2 y^2 is reported, not used.
Run: python FILE SCAN.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_z3_class import algebra
from nosusy_z3_model import Model

NEED = {"Q": {1 / 6: 3}, "x": {-2 / 3: 3, 1 / 3: 3}, "L": {-.5: 3}, "e": {1.: 3}}


def kinds(p, c, w):
    x, y = np.round(p @ c.T).astype(int), np.round(p @ w[0]).astype(int)
    a = {(1, 0): 0, (0, 1): 1, (0, 0): 2}
    return np.array([a.get(tuple(t), 9) for t in x]), y


def net(p, c, w, B):
    """{kind: {U(1) charges: net number}} with kind Q, x = antitriplets, L, e (the last two up to conjugation)."""
    col, wk = kinds(p, c, w)
    q = np.round(p @ B, 5) + 0.
    out = {k: Counter() for k in "QxLe"}
    for i, (a, b) in enumerate(zip(col, wk, strict=True)):
        k = tuple(q[i])
        m = tuple(-q[i] + 0.)
        if b == 1:
            if a == 0:
                out["Q"][k] += 1
            elif a == 1:
                out["Q"][m] -= 1
            elif a == 2:
                out["L"][k] += 1
                out["L"][m] -= 1
        elif b == 0:
            if a == 1:
                out["x"][k] += 1
            elif a == 0:
                out["x"][m] -= 1
            elif a == 2:
                out["e"][k] += 1
                out["e"][m] -= 1
    return {k: {a: b for a, b in v.items() if b} for k, v in out.items()}


def good(n, y):
    for k, need in NEED.items():
        got = Counter()
        for c, m in n[k].items():
            got[round(float(np.dot(c, y)), 4) + 0.] += m
        if k in "Le":
            got = {a: b for a, b in got.items() if (a < -1e-6 if k == "L" else a > 1e-6)} | ({0.: 1} if k == "L" and False else {})
        got = {a: b for a, b in got.items() if b}
        if got != {round(a, 4): b for a, b in need.items()}:
            return False
    return True


def solve(n):
    """All hypercharges; [(y, free directions)]."""
    pos = {k: [c for c, m in v.items() if m > 0] for k, v in n.items()}
    part = [((), ())]
    sols = {}

    def key(A, b):
        if not A:
            return ()
        m = np.c_[np.array(A), b]
        # reduced form
        m = m.copy()
        r = 0
        for j in range(m.shape[1] - 1):
            i = r + int(np.abs(m[r:, j]).argmax()) if r < len(m) else r
            if r >= len(m) or abs(m[i, j]) < 1e-6:
                continue
            m[[r, i]] = m[[i, r]]
            m[r] /= m[r, j]
            for t in range(len(m)):
                if t != r:
                    m[t] -= m[t, j] * m[r]
            r += 1
        if np.abs(m[r:]).size and np.abs(m[r:]).max() > 1e-4:
            return None
        return tuple(map(tuple, np.round(m[:r], 4) + 0.))
    part = {()}
    for k, val in (("Q", 1 / 6), ("x", -2 / 3), ("x", 1 / 3), ("L", -.5), ("e", 1.)):
        new = set()
        for rows in part:
            for c in pos[k]:
                m = np.array([*rows, (*c, val)])
                z = key([list(x[:-1]) for x in m], m[:, -1])
                if z is not None:
                    new.add(z)
        part = new
        if len(part) > 60000:
            return None
    for rows in part:
        m = np.array(rows)
        y = np.linalg.lstsq(m[:, :-1], m[:, -1], rcond=None)[0]
        if np.abs(m[:, :-1] @ y - m[:, -1]).max() < 1e-3 and good(n, y):
            sols[tuple(np.round(y, 4))] = (y, len(y) - len(m))
    return list(sols.values())




if __name__ == "__main__":
    scan, out = json.loads(open(sys.argv[1]).read()), []
    many = 0
    for i, s in enumerate(scan):
        if s["tachyons"] or 3 not in [abs(x) for x in s["index"].values()]:
            continue
        st = Model("E", s["v"], s["delta"]).massless()
        al = algebra(st["roots"])
        a, p, r = st["fe"]
        p = p[r[:, 0] > 0]
        J = np.eye(25)
        for k in range(3):
            J[16 + 3 * k:19 + 3 * k, 16 + 3 * k:19 + 3 * k] -= 1 / 3
        S = np.vstack([x[1] for x in al] + [np.eye(25) - J])
        u, d, vt = np.linalg.svd(S)
        B = vt[(np.abs(d) > 1e-8).sum():].T
        for k, x in s["index"].items():
            if abs(x) != 3:
                continue
            ci, wi = (int(t) for t in k.split(","))
            n = net(p if x > 0 else -p, al[ci][1], al[wi][1], B)
            sol = solve(n)
            if sol is None:
                many += 1
                continue
            for y, free in sol:
                out.append({"scan": i, "pair": [ci, wi], "sign": 1 if x > 0 else -1, "algebra": s["algebra"], "n": s["n"], "u1": B.shape[1], "free": free, "kY": round(float(2 * y @ y), 4),
                            "Y": (B @ y).round(6).tolist(), "v": s["v"], "delta": s["delta"], "kac": s["kac"]})
        if i % 100 == 0:
            print(i, len(out), flush=True)
    print("solutions", len(out), "models", len({x["scan"] for x in out}), "not solved", many)
    print(Counter(x["kY"] for x in out).most_common(20))
    with open(sys.argv[2], "w") as f:
        json.dump(out, f)
