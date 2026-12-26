# ruff: noqa: E501
"""Coefficients of degree 6 with two twist fields of 0D0A9B9832EE (task m2-redo, section 2): one point integrated exactly, the other two by the closed form of degree 5.

Integrand of an amplitude in covariant form (coefficient_rule_pictures.full): prod (z_i - z_j)^E, every row sum -2, left and right. A point with three neighbours a, b, c is integrated with
   int d2z (z - a)^A (z - b)^B (z - c)^C x c.c. = S  (a - b)^(-1-C) (b - c)^(-1-A) (a - c)^(-1-B) x c.c.,   S from the three-point integral (coefficient_rule.triangle).
Five points are left: higher_couplings_five.plane2 with a small regulator, two directions.
closed LABELS TERMS FIELDS MAP "NAMES" [...]          value in every ordering where some point has three neighbours
mc     LABELS TERMS FIELDS MAP OUT.jsonl SEED BLOCKS SIZE ORDERINGS "NAMES" [...]    direct Monte Carlo (coefficient_rule_mc) in that many orderings
"""

import json
import sys
import time

import numpy as np


def get(labels, terms, fields, mapp):
    import m2_redo_w as mw
    import real_w as rw

    p, ex = mw.setup(labels, terms, mapp)
    amp, *_ = rw.load(fields)
    return p, ex, amp


def star(a, b, v):
    """Integrate point v out of the matrices a, b (units 1/6): (exact number, new a, new b without v), or None."""
    from fractions import Fraction as Fr

    import coefficient_rule as cr

    nb = [j for j in range(len(a)) if j != v and (a[v, j] or b[v, j])]
    if len(nb) > 3:
        return None
    while len(nb) < 3:
        nb.append(next(j for j in range(len(a)) if j != v and j not in nb))
    e, f = [int(a[v, j]) for j in nb], [int(b[v, j]) for j in nb]
    t = cr.triangle(Fr(e[0], 6), Fr(e[1], 6), Fr(f[0], 6), Fr(f[1], 6))       # a = 0, b = 1, c = oo, with z^A (1 - z)^B
    d = [(x - y) // 6 for x, y in zip(e, f, strict=True)]
    # left side: (z - 1)^B gives (-1)^d1, (z - c)^C gives (-c)^C; right side: (0 - 1)^(-1-C), (1 - c)^(-1-A) (0 - c)^(-1-B) -> (-c)^C : only (a - b) = -1 is left, with difference -d2
    sg = (-1) ** ((d[1] + d[2]) % 2)
    x, y = a.copy(), b.copy()
    for m, g in ((x, e), (y, f)):
        for (i, j), k in (((0, 1), 2), ((1, 2), 0), ((0, 2), 1)):
            m[nb[i], nb[j]] += -6 - g[k]
            m[nb[j], nb[i]] = m[nb[i], nb[j]]
    # orientation: the matrices mean prod over i < j of (z_i - z_j)
    for i, j in ((0, 1), (1, 2), (0, 2)):
        if nb[i] > nb[j]:
            k = {(0, 1): 2, (1, 2): 0, (0, 2): 1}[i, j]
            sg *= (-1) ** (d[k] % 2)
    for j, q in zip(nb, d, strict=True):
        if v > j:
            continue
        sg *= (-1) ** (q % 2)                                                  # stored (z_v - z_j) with v < j is what star uses; v > j is stored as (z_j - z_v)
    sg *= (-1) ** (sum(d) % 2)
    o = [i for i in range(len(a)) if i != v]
    return sg * cr.number(t), x[np.ix_(o, o)], y[np.ix_(o, o)]


def last(a, b, dps=30, eps="1e-9"):
    """int over two of five points; mean and spread over two directions of the regulator."""
    import higher_couplings_five as hf
    import mpmath as mp

    # points 0 = x, 1 = y integrated, 2 = 0, 3 = 1, 4 = oo
    sg = 1
    dd = (a - b) // 6
    out = []
    # |z23 z34 z24|^2 times the integrand; pairs (0, 2): x^a1; (0, 3): (x - 1) -> (1 - x); (1, 2), (1, 3) the same; (0, 1): (x - y) -> (y - x); with oo: (z - oo) -> (-oo)^e
    sg *= (-1) ** (int(dd[0, 3] + dd[1, 3] + dd[0, 1]) % 2)
    sg *= (-1) ** (int(dd[2, 3]) % 2)                                          # (0 - 1)^e
    sg *= (-1) ** (int(dd[:4, 4].sum()) % 2)                                   # each (z - oo)
    pairs = [(0, 2), (0, 3), (1, 2), (1, 3), (0, 1)]
    with mp.workdps(dps):
        for dirs in (("1", "0.6180339", "-0.3819", "0.7548776", "0.5698"), ("0.31", "-0.83", "0.77", "0.2718", "-0.44")):
            tot = mp.mpc(0)
            for s in (1, -1):
                e = [s * mp.mpf(d) * mp.mpf(eps) for d in dirs]
                tot += hf.plane2([mp.mpf(int(a[q])) / 6 + d for q, d in zip(pairs, e, strict=True)], [mp.mpf(int(b[q])) / 6 + d for q, d in zip(pairs, e, strict=True)]) / 2
            out.append(tot)
        return sg * complex(out[0]), float(abs(out[0] - out[1]))


def closed(labels, terms, fields, mapp, *names):
    import coefficient_rule as cr
    import coefficient_rule_pictures as cp
    import coefficient_rule_zero as cz

    p, ex, amp = get(labels, terms, fields, mapp)
    for m in names:
        k = ex.expand([p.c.name.index(x) for x in m.split()])[0]
        seen = set()
        for o in cp.assignments(amp, k):
            f, n = cz.forms(amp, o)
            tot, err, bad = 0, 0, False
            key = tuple(sorted(o[:2])) + o[2:3]
            if n != 3 or key in seen:
                continue
            seen.add(key)
            for w, x, y in f:
                a, b, s = cp.full(x, y, n)
                r = next((r for v in range(6) if (r := star(a, b, v)) is not None), None)
                if r is None:
                    bad = True
                    break
                z, e = last(r[1], r[2])
                tot += w * s * r[0] * z
                err += abs(w * r[0]) * e
            if not bad:
                z = tot / (2 * np.pi) ** 3
                print(m, o, "mu", f"{z.real:.12f} {z.imag:.1e}", "spread", f"{err:.1e}", "r", f"{abs(z) / float(cr.lam()) ** 3:.10f}", flush=True)


def mc(labels, terms, fields, mapp, out, seed, blocks, size, many, *names):
    import coefficient_rule as cr
    import coefficient_rule_mc as cm

    p, ex, amp = get(labels, terms, fields, mapp)
    for m in names:
        k = ex.expand([p.c.name.index(x) for x in m.split()])[0]
        tw = [i for i in k if amp.al.tw[i]]
        for o in cr.orders(amp, [*tw, *(i for i in k if not amp.al.tw[i])])[: int(many)]:
            t = time.time()
            z, e, a = cm.run(amp, o, int(seed), int(blocks), int(size))
            q = np.median([x.mean() for x in np.array_split(a, 9)])
            r = {"names": m, "ids": [int(i) for i in o], "seed": int(seed), "samples": int(blocks) * int(size), "mu": z, "error": e, "median of nine averages": float(q), "seconds": round(time.time() - t)}
            print(r, flush=True)
            with open(out, "a") as h:
                h.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    {"closed": closed, "mc": mc}[sys.argv[1]](*sys.argv[2:])
