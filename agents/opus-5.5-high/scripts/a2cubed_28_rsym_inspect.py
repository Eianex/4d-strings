# ruff: noqa: E501
"""Full inspection of one vacuum set of content 28 (a2cubed-28-rsym): F equations, masses, Yukawas, proton.

`on` = positions in Data.ids (67 even components). All orders for W, mu and the F equations (certificates), up to KMAX
vevs for the rest. Solvable: generic rank of the ratios of terms of the F equations = their number, inside D = 0.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE "[positions]" [KMAX]
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_28_rsym_program as pr
import a2cubed_orders as ao
import numpy as np


def flat(d, on):
    """(charge rank, D = 0 possible with every vev of `on` non-zero)."""
    from scipy.optimize import linprog

    q = d.q[:, on]
    r = linprog(np.r_[np.zeros(len(on)), -1], A_eq=np.c_[q, np.zeros(len(q))], b_eq=d.t, bounds=[(0, None)] * len(on) + [(0, 1)],
                A_ub=np.c_[-np.eye(len(on)), np.ones(len(on))], b_ub=np.zeros(len(on)), method="highs")
    return int(np.linalg.matrix_rank(q, 1e-7)), r.status == 0 and r.x[-1] > 1e-6


def ffield(d, on, kmax, draws=5, seed=0):
    """F equations of the fields outside `on`: {position: {vevs: terms}}, generic rank, (possible at some order)."""
    mo, rng = ao.Monomials(d.e.m, (kmax + 1) // 2, [d.ids[i] for i in on]), np.random.default_rng(seed)
    out, rows = {}, []
    for i in range(d.n):
        if i in on:
            continue
        t = [r for k in range(2, kmax + 1) for r in mo.find((d.ids[i],), k).tolist() if mo.present((d.ids[i],), r)]
        if t:
            out[i] = dict(Counter(len(r) for r in t))
            rows.append(np.array([np.bincount(r, minlength=len(on)) for r in t], float))
    rk = max((np.linalg.matrix_rank(np.array([rng.normal(size=len(x)) @ (x - x[0]) if len(x) > 1 else 0 * x[0] for x in rows]))
              for _ in range(draws)), default=0) if rows else 0
    ids = [d.ids[i] for i in on]
    ever = [i for i in range(d.n) if i not in on and d.r.certificate(ids, (d.ids[i],)) is None and d.r.finite(ids, (d.ids[i],))]
    single = [i for i in out if sum(out[i].values()) == 1]
    return out, int(rk), ever, single, mo


def matrices(d, mo, kmax):
    out = {}
    for t in d.rows:
        a = np.full((len(d.rows[t]), len(d.cols[t])), 99)
        for (i, x), (j, y) in itertools.product(enumerate(d.rows[t]), enumerate(d.cols[t])):
            r = mo.lowest((x, y), kmax)
            if r:
                a[i, j] = r[0]
        out[t] = a
    return out


def assign(a):
    from scipy.optimize import linear_sum_assignment

    i, j = linear_sum_assignment(a)
    return sorted(a[i, j].tolist())


def main(on, kmax=8, yuk=5, full=""):
    t0, d, kmax = time.time(), pr.Data(4, 1), int(kmax)
    on = sorted(json.loads(on)) if isinstance(on, str) else sorted(on)
    return inspect(d, on, kmax, int(yuk), t0, bool(full))


def inspect(d, on, kmax=8, yuk=5, t0=None, full=False):
    t0 = t0 or time.time()
    ids = [d.ids[i] for i in on]
    a = d.rows["H H"][d.top]
    print("A", on, "| size", len(on), "rank, flat", flat(d, on), "| moduli", len(on) - 11, "| clash", [c for c in d.clash if set(c) <= set(on)])
    print("W = 0 at all orders: one-sided R", d.r.certificate(ids) is not None, "discrete R", not d.r.finite(ids))
    print("mu(top H_u, H_d copy) = 0 at all orders:", [bool(d.r.certificate(ids, (a, b))) or not d.r.finite(ids, (a, b)) for b in d.cols["H H"]])
    f, rk, ever, single, mo = ffield(d, on, kmax)
    print("F equations up to", kmax, "vevs", f, "\n   number", len(f), "independent", rk, "single-term", single, "| possible at some order", len(ever), ever, round(time.time() - t0), "s", flush=True)
    m = matrices(d, mo, kmax)
    for t, x in m.items():
        print("  ", t, "orders of the pairs", assign(x), ("row of H_u top " + str(x[d.top].tolist())) if t == "H H" else "")
    g = d.e.m.sets()
    up = [[(r[0] if (r := mo.lowest((q, u, g["Hu-"][d.e.hu[d.top]]), yuk)) else 99) for u in g["u"]] for q in g["Q"]]
    print("   up", up, round(time.time() - t0), "s", flush=True)
    if not full:
        return m
    for j in range(len(d.cols["H H"])):
        h = d.cols["H H"][j]
        dn = [[(r[0] if (r := mo.lowest((q, x, h), yuk)) else 99) for x in g["d"]] for q in g["Q"]]
        lp = [i for k, i in enumerate(g["L+"]) if k not in d.e.hd]
        le = [[(r[0] if (r := mo.lowest((q, x, h), yuk)) else 99) for x in g["e"]] for q in lp]
        print("   H_d copy", j, "masses", m["H H"][:, j].tolist(), "down", dn, "lepton", le, round(time.time() - t0), "s", flush=True)
    return m


if __name__ == "__main__":
    main(*sys.argv[1:])
