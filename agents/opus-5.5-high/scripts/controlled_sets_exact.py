# ruff: noqa: E501
r"""The zero that holds at every degree: what is in F, a second proof that nothing else ever is, masses, Yukawas and proton couplings between light states (task controlled-sets, part 3).

Proof: a field j has no product of the set in F_j if there are whole numbers l (free for the charges, not negative for the three rotation bounds) with l.A >= 0 for every field on and l.b < 0 (Farkas); found by a
linear programme, rounded and checked with whole numbers.  Where the obstruction is one of divisibility and not of sign, no such l exists and only the integer programme of controlled_sets_point.first says "never".
Run: python FILE LABELS.pkl SETS.jsonl LINE POINTS.json POINT DRAW VEVS OUT.json
"""

import json
import sys
from fractions import Fraction

import controlled_sets_point as cp
import controlled_sets_zero as cz
import m1_m4_physics as ph
import m1_m4_vacuum as mv
import numpy as np
from generic_count_lib import reduce
from scipy.optimize import linprog


def system(m, on, fields):
    """Whole numbers (A, b, equalities): products of ON with the FIELDS: A n = b in the plain charges (those with a modulus get a slack column), A n <= b in the rotations."""
    c, mod = m.c, np.array(m.mod)
    k = np.flatnonzero(mod > 0)
    a = np.zeros((len(mod) + 3, len(on) + 2 * len(k)))
    a[: len(mod), : len(on)] = np.array(m.x[on]).T
    for q, i in enumerate(k):
        a[i, len(on) + 2 * q], a[i, len(on) + 2 * q + 1] = mod[i], -mod[i]
    a[len(mod) :, : len(on)] = c.r[on].T
    b = np.r_[(m.t - m.x[list(fields)].sum(0)).astype(float), -6 - c.r[list(fields)].sum(0)]
    return a, b, len(mod)


def farkas(a, b, eq):
    """Whole numbers l with l.A >= 0, l.b < 0 (l >= 0 for the inequalities), checked exactly; None if there is none of moderate size."""
    n = a.shape[0]
    s = linprog(b, A_ub=-a.T, b_ub=np.zeros(a.shape[1]), bounds=[(-1, 1)] * eq + [(0, 1)] * (n - eq), method="highs-ds")
    if s.x is None or s.fun > -1e-9:
        return None
    f = [Fraction(v).limit_denominator(5000) for v in s.x]
    d = int(np.lcm.reduce([q.denominator for q in f]))
    v = [int(q * d) for q in f]
    ia, ib = np.rint(a * 6).astype(int).tolist(), np.rint(b * 6).astype(int).tolist()
    assert np.abs(a * 6 - np.rint(a * 6)).max() < 1e-9
    ok = all(sum(x * r[i] for x, r in zip(v, ia, strict=True)) >= 0 for i in range(a.shape[1])) and sum(x * y for x, y in zip(v, ib, strict=True)) < 0 and all(x >= 0 for x in v[eq:])
    return v if ok else None


def main(labels, sets, line, points, point, draw, vevs, out):
    rec, pts = [json.loads(x) for x in open(sets)][int(line)], json.load(open(points))
    p = cz.Zero(labels, rec["on"], pts["degree"], 1 + pts["seed"], use=False)
    m, c, n = p.ct.m, p.t.c, p.t.n
    b = m.lattice(p.t.on)
    y = np.array(pts["points"][int(point)]["vevs"]).T.ravel()
    res = {"key": rec["key"], "on": rec["on"], "F": {}, "proofs": {}, "certificates": {}}
    _, y = p.sharp(y)
    with open(out.replace("facts", "check"), "w") as h:
        json.dump(mv.export(p, p.last), h)
    w = np.exp(p.e @ (y[:n] + 1j * y[n:])) * p.val
    for i in range(len(p.k)):
        res["F"].setdefault(c.name[p.rows[p.r[i]]], []).append([int(p.k[i]), {c.name[p.t.on[q]]: int(e) for q, e in enumerate(p.e[i]) if e}, float(f"{abs(w[i]):.2g}")])
    for j in map(int, p.ct.neu):
        if j in p.rows:
            continue
        if reduce(b, m.x[j]) != reduce(b, m.t):
            res["proofs"][c.name[j]] = "charge classes"
            continue
        sy = system(m, p.t.on, [j])
        v = farkas(*sy)
        if v:
            res["certificates"][c.name[j]] = {"A": np.rint(sy[0] * 6).astype(int).tolist(), "b": np.rint(sy[1] * 6).astype(int).tolist(), "equalities": sy[2], "l": v}
        res["proofs"][c.name[j]] = "whole numbers" if v else "integer programme: " + str(cp.first(m, p.t.on, [j]))
    v = farkas(*system(m, p.t.on, []))
    res["W on the set"] = "charge classes" if reduce(b, m.t) != reduce(b, 0 * m.t) else "whole numbers" if v else str(cp.first(m, p.t.on, []))
    q = ph.Physics(None, None, None, int(draw), False, p)
    q.x = np.exp(y[:n] + 1j * y[n:])
    o = ph.look(q, 7, int(vevs))
    res["masses"], res["light"], res["yukawas"], res["least vevs"] = o["masses"], o["light"], o["yukawas"], o["couplings by classes, least number of vevs"]
    st = {k: [j for j, t in enumerate(c.type) if t == k] for k in "QudeLH"}
    li = {}
    for r, s in p.ct.blocks.values():                          # light states of each side, all classes together
        z = q.tensor((r, s), 7, b).sum(0)
        li[m.type[r[0]]], li[m.type[s[0]]] = ph.null(z.T, 1e-12), ph.null(z, 1e-12)
    for k in "QudeLH":
        li.setdefault(k, np.eye(len(st[k])))
    res["couplings of light states, singular values with one index alone"] = {}
    for a in ("QdL", "LLe", "udd"):
        if any(x not in li for x in a):
            continue
        t = q.tensor(tuple(st[x] for x in a), int(vevs), b).sum(0)
        t = np.einsum("abc,ai,bj,ck->ijk", t, *(li[x] for x in a))
        res["couplings of light states, singular values with one index alone"][a] = [ph.numbers(np.moveaxis(t, i, 0).reshape(t.shape[i], -1)) for i in range(3)]
    print({k: v for k, v in res.items() if k not in ("yukawas", "certificates")})
    for z in res["yukawas"]:
        print("H_u", z["H_u"], z["up"], z["up by vevs"], *[(h["L"], h["down"], h["leptons"]) for h in z["H_d"]])
    json.dump(res, open(out, "w"), indent=0, default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])
