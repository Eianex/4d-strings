"""Test 2 of z3xz6-siblings on every (model, hypercharge) of z3xz6_sib_hyper.py: is there a D-flat
direction of Standard Model singlets, sum |v|^2 q = - c Tr q with c > 0, that leaves no U(1) but Y?

Necessary condition, exact: average D = 0 over the Weyl group of the hidden factors; only the U(1)
charges u_M of the multiplets M remain: sum x_M u_M = - Tr u, x >= 0. Solved with fractions (phase-1
simplex, Bland's rule): a solution, or a Farkas vector f with f.u_M >= 0 for all M and f.Tr u > 0.
The set of multiplets that can be nonzero together is the union of the supports (the solutions are
convex); if it leaves a U(1) besides Y, that is a failure too ("extra U(1)").
Survivors go to the non-abelian test of z3xz6_sib_deep.py.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE SPECTRA HYPER OUT
"""

import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import gcd

import numpy as np
import z3xz6_check_spectrum as z
import z3xz6_sib_hyper as hy

G18 = np.zeros((18, 18), np.int64)
G18[:6, :6], G18[6:12, 6:12], G18[12:, 12:] = 2 * z.C, z.C, z.C


def nullspace(rows, n):
    """Integer basis of {x : rows x = 0}, exact."""
    m, piv = rref([[Fr(int(a)) for a in r] for r in rows])
    free = [j for j in range(n) if j not in piv]
    out = []
    for j in free:
        x = [Fr(0)] * n
        x[j] = Fr(1)
        for r, p in enumerate(piv):
            x[p] = -m[r][j]
        out.append(integer(x))
    return out


def integer(x):
    d = 1
    for a in x:
        d = d * a.denominator // gcd(d, a.denominator)
    y = [int(a * d) for a in x]
    g = 0
    for a in y:
        g = gcd(g, a)
    return [a // g for a in y] if g else y


def rref(m):
    m, piv, r = [list(x) for x in m], [], 0
    if not m:
        return [], []
    for c in range(len(m[0])):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        k = m[r][c]
        m[r] = [a / k for a in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                k = m[i][c]
                m[i] = [a - k * b for a, b in zip(m[i], m[r], strict=True)]
        piv.append(c)
        r += 1
        if r == len(m):
            break
    return m[:r], piv


def simplex(cols, b):
    """x >= 0 with sum x_j cols[j] = b: ("yes", {j: x_j}) or ("no", f) with f.cols[j] >= 0 for all
    j and f.b < 0. Integers in, fractions out."""
    m, n = len(b), len(cols)
    sg = [1 if v >= 0 else -1 for v in b]
    t = [
        [Fr(sg[i] * cols[j][i]) for j in range(n)]
        + [Fr(int(i == k)) for k in range(m)]
        + [Fr(sg[i] * b[i])]
        for i in range(m)
    ]
    base = [n + i for i in range(m)]
    cost = [-sum(t[i][j] for i in range(m)) for j in range(n)] + [Fr(0)] * m
    cost.append(-sum(t[i][-1] for i in range(m)))
    while True:
        j = next((j for j in range(n) if cost[j] < 0), None)
        if j is None:
            break
        rat = [(t[i][-1] / t[i][j], base[i], i) for i in range(m) if t[i][j] > 0]
        _, _, r = min(rat)
        k = t[r][j]
        t[r] = [a / k for a in t[r]]
        for row in [*(t[i] for i in range(m) if i != r), cost]:
            k = row[j]
            if k:
                for q, a in enumerate(t[r]):
                    if a:
                        row[q] -= k * a
        base[r] = j
    if cost[-1] == 0:
        x = {base[i]: t[i][-1] for i in range(m) if base[i] < n and t[i][-1]}
        assert all(sum(v * cols[j][i] for j, v in x.items()) == b[i] for i in range(m))
        return "yes", x
    # duals: the reduced cost of artificial k is 1 - pi_k, of column j it is - pi.A_j
    f = [sg[i] * (cost[n + i] - 1) for i in range(m)]
    assert all(sum(a * c for a, c in zip(f, col, strict=True)) >= 0 for col in cols)
    assert sum(a * c for a, c in zip(f, b, strict=True)) < 0
    return "no", f


def rank(rows):
    return len(rref([[Fr(int(a)) for a in r] for r in rows])[1]) if len(rows) else 0


class Exact(hy.Spec):
    """Adds integer U(1) charges: u = q18 G t_k for integer generators t_k orthogonal to all
    roots."""

    def __init__(self, d):
        super().__init__(d)
        self.qi = np.array([x[3:] for x in d["fermions"]], np.int64)
        ro = np.array([v[2:] for v in d["vectors"]], np.int64)
        span = np.vstack([self.qi, ro])
        # generators: inside the span of the charges, orthogonal to the roots
        _, piv = rref([[Fr(int(a)) for a in r] for r in span.T])
        b = span[piv]
        ker = nullspace((ro @ G18 @ b.T).tolist(), len(b))
        self.t = np.array(
            [[int(sum(k * int(a) for k, a in zip(x, c, strict=True))) for c in b.T] for x in ker],
            dtype=object,
        )
        self.t = np.array([integer([Fr(a) for a in x]) for x in self.t], dtype=object)
        assert len(self.t) == len(self.u), (len(self.t), len(self.u))
        self.ui = self.qi.astype(object) @ G18.astype(object) @ self.t.T
        g = np.array([gcd(*map(int, c)) for c in self.ui.T], dtype=object)
        self.ui = np.array(
            [[int(a) // int(k) for a, k in zip(r, g, strict=True)] for r in self.ui], dtype=object
        )
        self.gen = self.t, g
        self.tr = [int(a) for a in (self.n.astype(object) @ self.ui)]
        self.x = self.q @ self.u.T  # float U(1) coordinates, same rows


def rational(spec, y, co):
    """Y as exact coefficients c_k with Y.q = sum c_k ui_k, from the float vector."""
    v = spec.q @ y
    a = spec.ui.astype(float)
    c = np.linalg.lstsq(a / np.abs(a).max(0), v, rcond=None)[0] / np.abs(a).max(0)
    assert np.abs(a @ c - v).max() < 1e-6
    # values are multiples of 1/D: find D (then allow the rounding of the search, 3e-4), solve
    # exactly on pivots and check every field exactly
    _, piv = rref([[Fr(int(a)) for a in r] for r in spec.ui.T])
    for den, tol in [(d, 1e-6 * d) for d in range(6, 6 * 721, 6)] + [
        (d, 3e-4 * d) for d in (6, 12, 24, 30, 36)
    ]:
        if np.abs(v * den - np.round(v * den)).max() > tol:
            continue
        val = [Fr(int(round(t * den)), den) for t in v]
        s, p = rref([[Fr(int(a)) for a in spec.ui[i]] + [val[i]] for i in piv])
        assert p == list(range(len(piv)))
        c = [r[-1] for r in s]
        if all(
            sum(a * int(b) for a, b in zip(c, r, strict=True)) == w
            for r, w in zip(spec.ui, val, strict=True)
        ):
            return c, val, den
    return None


def multiplets(spec, lab, ok):
    """Singlet components grouped by U(1) charge: {u: components}."""
    by = defaultdict(int)
    for i in np.flatnonzero(ok):
        by[tuple(int(a) for a in spec.ui[i])] += int(spec.n[i])
    return by


def vertices(spec, y, dirs, neutral):
    """Points of the affine family y + dirs where singlets fix Y (hyperplanes u.Y = 0)."""
    pts, seen, todo = [], set(), [(y @ spec.u.T, dirs @ spec.u.T)]
    cand = np.unique(np.round(spec.x[neutral], 6), axis=0)
    while todo:
        s = todo.pop()
        key = (
            np.round(np.r_[s[0], (s[1].T @ s[1]).ravel()] * 1e4 + 0.137).astype(np.int64).tobytes()
        )
        if key in seen:
            continue
        seen.add(key)
        if not len(s[1]):
            pts.append(s[0] @ spec.u)
            continue
        assert len(seen) < 20000
        for u in cand:
            if np.abs(s[1] @ u).max() > 1e-4:
                t = hy.Search.cut(s, u, 0.0)
                if t:
                    todo.append(t)
    return pts


def largest(cols, b):
    """Union of the supports of all the solutions, and one solution with that support."""
    ans, x = simplex(cols, b)
    if ans == "no":
        return ans, x
    have, sols = set(x), [x]
    for j in range(len(cols)):
        if j in have:
            continue
        # is x_j > 0 possible?  -b column joined: sum x cols - s b = -cols_j, s >= 0
        a, w = simplex([*cols, [-v for v in b]], [-v for v in cols[j]])
        if a == "yes":
            s = w.pop(len(cols), Fr(0))
            w[j] = w.get(j, Fr(0)) + 1
            # if s = 0, w is a flat direction of the homogeneous system: add it to x
            sol = (
                {k: v / s for k, v in w.items()}
                if s
                else {k: w.get(k, 0) + x.get(k, 0) for k in {*w, *x}}
            )
            sols.append(sol)
            have |= {k for k, v in sol.items() if v}
    tot = defaultdict(Fr)
    for s in sols:
        for k, v in s.items():
            tot[k] += v / len(sols)
    tot = {k: v for k, v in tot.items() if v}
    assert all(sum(v * cols[j][i] for j, v in tot.items()) == b[i] for i in range(len(b)))
    return "yes", tot


def test(spec, y, co):
    lab = np.abs(spec.q @ np.column_stack([*co])).max(1)
    neutral = lab < 1e-5
    # remove the zero weights of colour octets and weak triplets: components whose partner
    # charge + root of the Standard Model exists
    have = Counter(map(tuple, spec.qi.tolist()))
    vec = np.array([v[2:] for v in spec.d["vectors"]])
    smr = vec[(np.abs(spec.root @ np.column_stack([*co])).max(1) > 1e-5)]
    for i in np.flatnonzero(neutral):
        if any(tuple(spec.qi[i] + r) in have for r in smr):
            neutral[i] = False
    r = rational(spec, y, co)
    if r is None:
        return {"result": "irrational Y"}
    c, val, den = r
    ok = neutral & np.array([v == 0 for v in val])
    by = multiplets(spec, None, ok)
    us = [u for u in by if any(u)]
    fl = np.linalg.lstsq(spec.x, np.array([float(t) for t in val]), rcond=None)[0] @ spec.u
    out = {
        "Y": fl.tolist(),
        "singlets": int(spec.n[ok].sum()),
        "charge unit": den,
        "U(1) charges": len(us),
    }
    d = len(spec.tr)
    if not any(spec.tr):
        ans, x = "yes", {j: Fr(1) for j in range(len(us))}
        out["no anomalous U(1)"] = True
        a, w = simplex([list(u) for u in us], [-sum(u[k] for u in us) for k in range(d)])
        if a == "no":
            return {**out, "result": "undecided, no Tr q"}
    else:
        ans, x = largest([list(u) for u in us], [-t for t in spec.tr])
    if ans == "no":
        return {
            **out,
            "result": "no",
            "farkas": [str(a) for a in x],
            "opposite sign": simplex([list(u) for u in us], list(spec.tr))[0],
        }
    rk = rank([us[j] for j in x])
    out["U(1)s left"] = d - rk
    out["support"] = len(x)
    out["result"] = "yes" if d - rk == 1 else "extra U(1)"
    return out


def sign_check(spec, co):
    """Sum over left-handed fields of (index of colour, weak) x q along Tr q, divided by level:
    must be the same positive multiple of |Tr q|^2 for both factors (Green-Schwarz)."""
    t = spec.n @ spec.q
    t = t @ spec.u.T
    out = []
    for c in (co[0], co[2]):
        lev = c @ c / 2  # coroot norm 2 k
        v = spec.n * (spec.q @ c) ** 2 @ spec.x
        out.append(float(v @ t / (t @ t) / lev) if t @ t > 1e-9 else 0.0)
    return out


def main(spectra, hyper, out):
    ys = defaultdict(list)
    for line in open(hyper, encoding="utf8"):
        r = json.loads(line)
        ys[tuple(r["model"])].append(r)
    stat, ratio, t0 = Counter(), [], time.time()
    for line in open(spectra, encoding="utf8"):
        d = json.loads(line)
        name = d["name"], d["torsion"], d["lift"]
        if not any(r["Y"] for r in ys.get(name, ())):
            continue
        spec = Exact(d)
        for r in ys[name]:
            co = [np.array(c) for c in r["co"]]
            ratio.append(sign_check(spec, co))
            pts = []
            for s in r["Y"]:
                y, dirs = np.array(s["y"]), np.array(s["dirs"]).reshape(-1, 18)
                if len(dirs):
                    neutral = np.abs(spec.q @ np.column_stack(co)).max(1) < 1e-5
                    v = vertices(spec, y, dirs, neutral)
                    stat["families of Y"] += 1
                    pts += v
                else:
                    pts.append(y)
            seen = set()
            for y in sorted(pts, key=lambda y: y @ y):
                k = tuple(np.round(y * 1e4 + 0.123).astype(int))
                if k in seen:
                    continue
                seen.add(k)
                res = test(spec, y, co)
                stat[res["result"]] += 1
                row = {
                    "model": name,
                    "group": r["group"],
                    "frame": r["frame"],
                    "levels": r["levels"],
                    "co": r["co"],
                    "Y": y.tolist(),
                    "kY": round(2 * float(y @ y), 5),
                    "complete": r["full"],
                    **res,
                }
                row["kY"] = round(2 * float(np.dot(row["Y"], row["Y"])), 5)
                with open(out, "a", encoding="utf8") as f:
                    f.write(json.dumps(row) + "\n")
                print(
                    name,
                    r["group"],
                    "kY",
                    row["kY"],
                    {k: v for k, v in res.items() if k not in ("farkas", "Y")},
                    flush=True,
                )
    print(dict(stat), round(time.time() - t0), "s")
    ratio = np.array(ratio)
    print("mixed anomaly / (level x Tr q): min, max", ratio.min(), ratio.max())


if __name__ == "__main__":
    main(*sys.argv[1:])
