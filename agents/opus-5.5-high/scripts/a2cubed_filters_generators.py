# ruff: noqa: E501
"""D = 0 for ALL generators of the extra group, and the group that a set of vevs leaves (a2cubed-filters-91).

Every hidden generator is written as a matrix on the invariant hidden components: Cartan part from the charges, root vectors from the simple steps and
their commutators. The Fayet-Iliopoulos term uses all massless states (the octet has two of zero weight). Real generators i H, E - E^T, i (E + E^T)
acting on v: their rank is the number of broken directions; what is missing from dim G is unbroken.
Extra vectors with Standard Model charge are listed apart: heavy if their root has a product with the charge of some field that is on (their D is zero by charge).
Run: python FILE KEY PROGRAM.json|WALKS.json [how many]
"""

import json
import sys

import a2cubed_filters_second as se
import numpy as np
from scipy.optimize import linprog


def check(c, v):
    """v: {(multiplet, component): complex, units 1/sqrt(alpha')}. Largest |D| (Cartan, roots), broken directions, dim of the extra group."""
    keys = [(k, i) for k, i in c.neutral]
    w = np.array([v.get(tuple(k), 0) for k, _ in keys], complex)
    ids, n = [i for _, i in keys], len(keys)
    a, g, q = c.a[ids], c.m.f.lat.gram, c.q[ids]
    d = a.T @ abs(w) ** 2 + c.t / 48 / np.pi**2
    free = lambda r: all(abs(r @ g @ x) < 1e-6 for x in c.m.f.sm)  # noqa: E731
    y = lambda r: abs(float(6 * (r @ g @ np.asarray(c.m.f.y, float)) / 432)) > 1e-3  # noqa: E731
    hid = [r.astype(int) for r in c.m.f.roots if free(r) and not y(r)]
    sm = [r.astype(int) for r in c.m.f.roots if not free(r) and max(abs(r @ g @ x) for x in q) < 1e-6 and not y(r)]
    link = [r.astype(int) for r in c.m.f.roots if tuple(r.astype(int)) not in {tuple(z) for z in (*hid, *sm)}]
    heavy = sum(max((abs(r @ g @ x) for x, z in zip(q, w, strict=True) if abs(z) > 1e-4 * abs(w).max()), default=0) > 1e-6 for r in link)   # charged vectors: E_r v is not zero
    side = np.random.default_rng(5).normal(size=22)
    pos = [r for r in hid if r @ side > 0]
    key = {tuple(r) for r in pos}
    simple = [r for r in pos if not any(tuple(r - x) in key for x in pos)]
    ops = {tuple(r): np.array([[float(keys[i][0][0] == keys[j][0][0] and np.array_equal(q[i], q[j] + r)) for j in range(n)] for i in range(n)]) for r in simple}
    while len(ops) < len(pos):
        for r in pos:
            for x in simple:
                k = tuple(r - x)
                if tuple(r) not in ops and k in ops:
                    ops[tuple(r)] = ops[tuple(x)] @ ops[k] - ops[k] @ ops[tuple(x)]
    off = [abs(w.conj() @ o @ w) for o in ops.values()]
    t = np.array([*(1j * z * w for z in a.T), *((o - o.T) @ w for o in ops.values()), *(1j * (o + o.T) @ w for o in ops.values())])
    s = np.linalg.svd(np.c_[t.real, t.imag], compute_uv=False)
    return {"largest Cartan D": float(np.abs(d).max()), "size of the FI term": float(np.abs(c.t).max() / 48 / np.pi**2), "largest root D": float(max(off, default=0)), "broken": int((s > 1e-6 * s[0]).sum()), "dim of the extra group": c.rk - 4 + 2 * len(pos),
            "Standard Model roots": len(sm), "charged extra vectors": len(link), "of them heavy": heavy,
            "smallest over largest": float(s[c.rk - 4 + 2 * len(pos) - 1] / s[0]) if len(s) >= c.rk - 4 + 2 * len(pos) else 0.0}


def main(key, src, most=99):
    c = se.case(key)[0]
    d = json.load(open(src, encoding="utf8"))
    print(key, "states", c.states, "FI term against the exact trace", f"{c.trace_error:.0e}")
    if "sets" in d:
        at, rows = {tuple(k): i for k, i in c.neutral}, []
        for i, s in enumerate(d["sets"]):                              # the vevs of a2cubed_filters_vacuum.py, draw 0
            a, n = c.a[[at[tuple(k)] for k in s["set"]]].T, len(s["set"])
            r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[a, np.zeros(len(a))], b_eq=-c.t / 48 / np.pi**2, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=(0, 1), method="highs")
            if r.x is None:
                print("   set", i, "has no D-flat point")
                continue
            rows.append((f"set {i}", {tuple(k): np.sqrt(x) for k, x in zip(s["set"], r.x[:n], strict=True)}, s))
    else:
        rows = [(n, {tuple(k): complex(*z) for k, z in zip(s["on"], s["v"], strict=True)}, s) for n, s in d.items() if s["key"] == key]
    for n, v, _ in rows[:int(most)]:
        print("  ", n, check(c, v), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
