# ruff: noqa: E501
"""Certificate of one set of vevs (task e62f-set): D = 0 (Cartan) in fractions, one explicit product for each matrix entry, the F equations by number of terms.

Run: python FILE LABELS.pkl TERMS.pkl CHAR DEGREE SETS.jsonl OUT.json AMP.pkl RULE.json
"""

import json
import sys
from fractions import Fraction as Fr

import numpy as np
from e62f_set_full import Full
from e62f_set_rules import Half, guard
from e62f_set_search import Problem
from scipy.optimize import linprog


def solve(a, b):
    """Exact solution of a square system in fractions."""
    m = [[*map(Fr, r), Fr(z)] for r, z in zip(a, b, strict=True)]
    n = len(m)
    for i in range(n):
        k = next(k for k in range(i, n) if m[k][i])
        m[i], m[k] = m[k], m[i]
        m[i] = [x / m[i][i] for x in m[i]]
        for k in range(n):
            if k != i and m[k][i]:
                m[k] = [x - m[k][i] * y for x, y in zip(m[k], m[i], strict=True)]
    return [r[-1] for r in m]


def dflat(p, on):
    """|v|^2 in units of XI with every one positive and sum |v|^2 q = - Tr q in all 22 directions, checked in fractions."""
    c = p.c
    q = c.q[[c.v[i] for i in on]]
    tr = [Fr(float(x)).limit_denominator(1000) for x in c.d["trace"]]
    assert max(abs(float(a) - b) for a, b in zip(tr, c.d["trace"], strict=True)) < 1e-9
    n = len(on)
    r = linprog(np.ones(n), A_eq=p.a[:, on], b_eq=p.b, bounds=[(1, None)] * n)
    assert r.status == 0, r.message
    x = r.x[:n]
    piv, rows = [], []
    for j in np.argsort(-x):  # independent fields, then independent equations
        if np.linalg.matrix_rank(q[[*piv, j]].astype(float)) > len(piv):
            piv.append(int(j))
    for k in range(22):
        if np.linalg.matrix_rank(q[piv][:, [*rows, k]].astype(float)) > len(rows):
            rows.append(k)
    v = [Fr(float(z)).limit_denominator(60) for z in x]
    rest = [j for j in range(n) if j not in piv]
    rhs = [-tr[k] - sum(v[j] * int(q[j, k]) for j in rest) for k in rows]
    for j, z in zip(piv, solve([[int(q[j, k]) for j in piv] for k in rows], rhs), strict=True):
        v[j] = z
    assert min(v) > 0 and all(sum(z * int(q[j, k]) for j, z in enumerate(v)) == -tr[k] for k in range(22))
    return v, tr, len(piv)


def main(labels, terms, char, deg, sets, out, amp, rule):
    guard()
    p = Problem(labels, terms, int(char), int(deg))
    c, half = p.c, Half(p.c, amp, rule)
    r = next(r for r in map(json.loads, open(sets, encoding="utf8")) if r["char"] == int(char) and r.get("set") and r["deg"] == int(deg))
    on = [c.of[p.pos(n)] for n in r["set"]]
    bits = np.isin(np.arange(p.n), on)
    v, tr, rank = dflat(p, on)
    name = lambda y: " ".join(c.name[c.v[j]] for j in y)  # noqa: E731
    ent = {}
    for k, z in {**p.blocks, **p.yuk}.items():
        for f in np.ndindex(tuple(map(len, z))):
            f = tuple(b[j] for b, j in zip(z, f, strict=True))
            if sum(c.phase[j] for j in f) % 3:
                continue
            for n in range(9):
                t = c.terms(f, n)
                t = half.keep(half.sign(f, t[0]), t) if len(t) else t
                t = t[bits[t].all(1)] if n else t
                if len(t):
                    assert c.allowed([*f, *(c.v[j] for j in t[0])])
                    ent.setdefault(k, {})[" ".join(c.name[j] for j in f)] = [n, name(t[0])]
                    break
    s = np.uint64(sum(1 << i for i in on))
    use = ((p.bm & ~s) == 0) & ~bits[p.bz]
    eq = {c.name[c.v[z]]: int((use & (p.bz == z)).sum()) for z in np.unique(p.bz[use])}
    full = Full(p, 1.0)
    count = full.count(bits, np.random.default_rng(2))
    res = {"char": int(char), "field phases": c.char["chi"], "degree of W": int(deg), "|v|^2 / XI": {c.name[c.v[i]]: str(z) for i, z in zip(on, v, strict=True)}, "Tr q": [str(x) for x in tr], "independent charges": rank,
           "terms of W fully on": int(((p.wm & ~s) == 0).sum()), "F equations: terms": eq, "independent equations, solvable": count, "matter": {k: str(z) for k, z in p.matter(s, bits).items()}, "least product of each entry": ent}  # fmt: skip
    with open(out, "w", encoding="utf8", newline="\n") as h:
        json.dump(res, h, indent=1)
    print({k: z for k, z in res.items() if k not in ("least product of each entry", "field phases")})
    print({k: {a: b[0] for a, b in z.items()} for k, z in ent.items()})


if __name__ == "__main__":
    main(*sys.argv[1:])
