"""Vacuum programme of z3xz6_units.py for each choice of the light H_u that carries the top
(task z3xz6-yukawas). Same necessary conditions; one line for each H_u copy.
The other six H_u pairs get masses with <= KH vevs: without that, the lightest H_u is the copy with the
smallest entries, not the one asked for.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KEY WHICH COPIES KW KM NEED LIMIT KH MODE
"""

import itertools
import sys
import time

import numpy as np
import z3xz6_units as un
import z3xz6_vacua as vc


def dependent(p, on):
    """Fewest F equations (at most 3) whose leading terms fix fewer independent ratios of monomials
    than there are equations: no solution for generic coefficients. [(field, terms on, others)]."""
    names, eq = {u: i for i, u in enumerate(p.names)}, []
    s = set(on)
    for u, ts in p.leading(on).items():
        ts = [t for t in ts if t[2] <= ts[0][2] + 1 and not (
            u[0] == "s" and len(t[1]) == 2 and t[1][0] == t[1][1])]
        v = np.zeros((len(ts), len(names)), int)
        for i, (a, b, _) in enumerate(ts):
            for x in a:
                v[i, names["s", x]] += 1
            for x in b:
                v[i, names["d", x]] += 1
        if len(ts) > 1:
            low = ts[0][2] + 1
            eq.append((u, v[1:] - v[0], ts, [t for t in p.terms[u] if t[2] <= low and t not in ts]))
    for n in (1, 2, 3):
        for c in itertools.combinations(eq, n):
            if np.linalg.matrix_rank(np.vstack([x[1] for x in c])) < n:
                return [(x[0], x[2], x[3]) for x in c], s
    return None, s


def cut(p, dep):
    """At least one of the terms of the dependent equations is off, or another leading term is on."""
    def lits(t):
        return {p.var["s", i] for i in t[0]} | {p.var["d", k] for k in t[1]}

    on = set().union(*(lits(t) for _, ts, _ in dep for t in ts))
    more = {p.product(lits(t)) for _, _, o in dep for t in o if not lits(t) <= on}
    p.add([(x, 1) for x in on] + [(x, -1) for x in more], -np.inf, len(on) - 1)


def main(key, which, copies, kw=10, km=10, need="D d=4;E e=6", limit=250, kh=5, mode="weak"):
    t0, (_, par) = time.time(), (c := vc.parities(key))
    e = vc.Even(c[0], par[int(which)], int(kw), 1)
    e.mo = vc.Monomials(e.m, (max(int(kw), int(km)) + 1) // 2, e.ids)
    p = un.Units(e, int(kw), int(km), mode, kh=int(kh))
    base = len(p.rows)
    print(key, which, "rows", base, round(time.time() - t0), "s", flush=True)
    q = p.charge / 432
    for h in map(int, copies.split(",")):
        del p.rows[base:]
        p.top(h)
        while True:
            msg, r = p.solve(need, float(limit))
            print("H_u", h, msg[-30:], r and r[2:], round(time.time() - t0), "s", flush=True)
            if r is None:
                break
            sel = [p.names.index(u) for u in r[0]]
            _, s, vh = np.linalg.svd(q[sel])
            if (s > 1e-8).sum() == p.rank:
                print("  positions", p.positions(r[0]), flush=True)
                dep, _ = dependent(p, r[0])
                if dep is None:
                    break
                print("  dependent F equations", [(u, ts) for u, ts, _ in dep], flush=True)
                cut(p, dep)
                continue
            null = vh[int((s > 1e-8).sum()):]                # a force is left: break it
            null = null[np.abs(q @ null.T).max(0) > 1e-8]
            off = [u for u, x in zip(p.names, q, strict=True) if np.abs(null @ x).max() > 1e-8]
            p.add([(p.var[u], 1) for u in off], 1, np.inf)


if __name__ == "__main__":
    main(*sys.argv[1:])
