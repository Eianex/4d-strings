# ruff: noqa: E501
r"""Sizes forced by whole numbers in the sets that pass hidden_index_count.py: least number of vevs in the masses of the hidden doublets, and what that does to the scale and the forces (task hidden-index, question 3).

W_np of SU(N) carries (product of the masses of its N_f pairs)^(1/N).  Every mass is a product of vevs; the least total number K of vevs in that product comes from the cheapest full matching
(Degrees and matching of relations4_minors: real terms by the selection rules, any degree).  With vevs of size v, P = v^(K / N) at most (couplings of order one), and the visible pairs have
sum ln(M_s / m) = K_kind ln(1 / v).  Then x is scanned: m_S = scale(x, P), error of the three 1/alpha with these masses, one loop.  v is one number; it is not chosen but scanned.
Run: python FILE LABELDIR COUNT.json OUT.json
"""

import json
import sys
from math import log, log10, pi

import high_scale_forces as f
import numpy as np
from e62f_set_rules import bar
from generic_count_lib import Model
from hidden_index_count import factors
from hidden_index_scale import scale
from relations4_minors import BIG, Degrees, matching, rank


def doublets(m, on, lab, n):
    """(pairs, total vevs, cheapest) of the hidden fundamentals: highest weight against the opposite weight, by kind; the pairs that stay light are left out."""
    g, pairs, tot, low = Degrees(m, on), 0, 0, []
    top = tuple(int(i == 0) for i in range(n - 1))
    for t in sorted(set(m.type)):
        a = [j for j, z in enumerate(m.type) if z == t and tuple(lab[j]) == top]
        b = [j for j, z in enumerate(m.type) if z == ("1" if t == "1" else bar(t)) and tuple(lab[j]) == tuple(-z for z in top)]
        if a and b and n == 2 and t == "1" and len(a) % 2 == 0:
            of = lambda j: m.c.comp[j][0]  # noqa: E731
            b = sorted(b, key=lambda j: [of(i) for i in a].index(of(j)))
            z = pfaffian(np.array([[g(i, j) for j in b] for i in a], float))
            if z is None:
                return None
            pairs, tot = pairs + len(a) // 2, tot + z
            low.append((t, len(a), len(b), len(a), z))
        elif a and b:
            c = np.array([[g(i, j) for j in b] for i in a], float).reshape(len(a), len(b))
            k = rank(c)
            w = (0.5 if n == 2 else 1) * {"L": 2, "H": 2, "Q": 6, "Qb": 6, "1": 1, "e": 1, "eb": 1}.get(t, 3)
            pairs, tot = pairs + w * k, tot + w * float(matching(c, k))
            low.append((t, len(a), len(b), k, float(matching(c, k))))
    return pairs, tot, low


def pfaffian(c):
    """Least total of a perfect pairing of the doublets (even number), no doublet with itself: its mass is antisymmetric."""
    n, best = len(c), {0: 0.0}
    c = np.minimum(c, c.T)
    for _ in range(n // 2):
        new = {}
        for s, z in best.items():
            i = next(i for i in range(n) if not s >> i & 1)
            for j in range(i + 1, n):
                if not s >> j & 1 and c[i, j] < BIG:
                    q = s | 1 << i | 1 << j
                    if z + c[i, j] < new.get(q, BIG):
                        new[q] = z + c[i, j]
        best = new
    return best.get((1 << n) - 1)


def line(k_vis, n, units, tot, v, light="Q"):
    """Best (error, x, log10 m_S) along the curve with every pair at its least power of v."""
    p, best = v ** (tot / n), None
    q0 = f.left(light)
    for i, x in enumerate(f.X):
        if x < 3:
            continue
        j = log10(scale(x, 1, n, units, 1.0, p=p))
        if not f.LOGS[0] <= j <= f.LOGS[-1]:
            continue
        q = np.array([np.interp(j, f.LOGS, q0[:, i, a]) for a in range(3)])
        for kind, (_, s) in k_vis.items():
            q = q - f.beta(kind) * s * log(1 / v) / 2 / pi
        e = float(np.abs(q).max())
        if best is None or e < best[0]:
            best = (round(e, 2), round(float(x), 1), round(j, 1))
    return best


def main(labels, count, out):
    res = []
    for r in json.load(open(count))["sets with C_eff = 2"]:
        v = r.get("visible light", {})
        if not r["D = 0"] or r["margin"] < 0 or v.get("d") != 3 or v.get("db") or None in sum((r["families"][k] for k in ("up", "down", "lepton")), []):
            continue
        m = Model(f"{labels}/L_{r['key']}.pkl")
        pos = int(r["factor"].split()[0])
        _, n, lab = next(z for z in factors(m.c) if z[0] == pos)
        on = [m.c.name.index(a) for a in r["on"]]
        z = doublets(m, on, lab, n)
        if z is None:
            print(r["key"], "no pairing of the doublets")
            continue
        pairs, tot, low = z
        vis = {k: z for k, z in r["families"]["pairs with mass from W, vevs"].items() if z[0]}
        row = {"key": r["key"], "factor": r["factor"], "vevs on": len(on), "margin": r["margin"], "hidden pairs with mass, total vevs": [pairs, tot], "by kind (fields, partners, rank, vevs)": low, "visible pairs, vevs": vis, "Yukawas, vevs": {k: r["families"][k] for k in ("up", "down", "lepton")}}
        for s in (0.2, 0.3, 0.4, 0.5):
            row[f"v = {s}"] = {"log10 P": round(tot / n * log10(s), 1), "log10 m_S at x = 8": round(log10(scale(8, 1, n, n - 2, 1.0, p=s ** (tot / n))), 1), "forces (error, x, log10 m_S)": line(vis, n, n - 2, tot, s)}
        if row not in res:
            res.append(row)
            print(row, flush=True)
    json.dump(res, open(out, "w"), indent=0, default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])
