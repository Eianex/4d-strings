# ruff: noqa: E501
r"""Task a2cubed-37, part 2: a walked vacuum with the next degree of W (several random draws), and its forces at one loop.
Run: python FILE next FIELDS TERMS VACUA.jsonl OUT.jsonl LINE DRAW [NUMBER OF DRAWS = 6]
     python FILE forces VACUA.jsonl DELTA3 DELTA2 DELTAY [LINE ...]        (lines of a2cubed_37_walk.py; Delta/k of the string thresholds)
     python FILE orders DELTA3 DELTA2 DELTAY        (the 39-vev set: natural masses U eps^k with the orders of a2cubed_37_neutral.py)
One loop: 1/alpha_a(M_Z) = k_a x + k_a Delta_a / 4 pi + running; M_s = 5.27e17 g_st GeV, vevs in U = 1.22e18 g_st GeV; the scalars of a pair weigh max(M, m_S).
"""

import itertools
import json
import sys
from math import log, pi

import numpy as np

K = np.array([2, 2, 10 / 3])
SM, MSSM = np.array([-7, -19 / 6, 41 / 6]), np.array([-3.0, 1, 11])
PAIR = {"Q": np.array([2, 3, 1 / 3]), "u": np.array([1, 0, 8 / 3]), "d": np.array([1, 0, 2 / 3]), "e": np.array([0, 0, 2.0]), "L": np.array([0, 1, 1.0])}
INV = np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
ORDERS = {"Q": (2,), "u": (1, 4), "d": (1, 2, 5, 5, 6), "L": (1, 1, 1, 3, 6, 6), "e": (1, 1, 1, 1, 1, 1, 1, 2, 3, 4, 4, 4)}
FLOOR = {"Q": 2.5e3, "u": 2.5e3, "d": 2.5e3, "L": 1e3, "e": 1e3}


def base(x, lms, delta):
    """k x + thresholds + running of the MSSM above m_S minus the measured values, and ln M_s."""
    g = np.sqrt(4 * pi / x)
    end = np.log(5.27e17 * g)
    z = np.multiply.outer(x, K) + K * delta / 4 / pi - INV + np.multiply.outer(end - lms, MSSM) / 2 / pi + np.multiply.outer(lms - log(91.19), SM) / 2 / pi
    return z, end


def part(t, lm, lms, end):
    lm = np.minimum(lm, end)
    return np.multiply.outer(2 / 3 * (end - lm) + 1 / 3 * (end - np.minimum(np.maximum(lm, lms), end)), PAIR[t]) / 2 / pi


def fit(groups, eps_free, delta, chosen, most=1e12):
    """Least miss over x, m_S, (eps) and the chosen masses. groups: [(type, order or mass over U)]."""
    xs, ls = np.linspace(4 * pi / 1.5**2, 22, 24), np.log(10.0 ** np.arange(3, log(most, 10) + 0.5))
    es = np.log(np.linspace(0.05, 0.5, 10)) if eps_free else np.zeros(1)
    X, S, E = (a.ravel() for a in np.meshgrid(xs, ls, es, indexing="ij"))
    f, end = base(X, S, delta)
    lu = np.log(1.22e18 * np.sqrt(4 * pi / X))
    for t, k in groups:
        f = f + part(t, lu + (E * k if eps_free else log(max(k, 1e-30))), S, end)
    if not chosen:
        m = np.abs(f).max(1)
        i = int(np.argmin(m))
        return float(m[i]), (X[i], S[i], E[i], ())
    grid = np.linspace(0, 1, 25)
    best = (9e9, None)
    for u in itertools.product(grid, repeat=len(chosen)):
        z = f
        for t, a in zip(chosen, u, strict=True):
            lo = log(FLOOR[t])
            z = z + part(t, lo + a * (end - lo), S, end)
        m = np.abs(z).max(1)
        i = int(np.argmin(m))
        if m[i] < best[0]:
            best = float(m[i]), (X[i], S[i], E[i], tuple(np.exp(log(FLOOR[t]) + a * (end[i] - log(FLOOR[t]))) for t, a in zip(chosen, u, strict=True)))
    return best


def show(r):
    m, (x, s, e, c) = r
    return f"miss {m:.2f} at 1/alpha_st {x:.1f}, m_S {np.exp(s):.0e}, eps {np.exp(e):.2f}, chosen masses " + str([f"{z:.0e}" for z in c])


def count(groups, eps_free, delta, most=2, free=()):
    """free: types of the pairs without mass, always chosen; then 0, 1, 2 more copies."""
    for n in range(most + 1):
        seen, best = set(), None
        for c in itertools.combinations(range(len(groups)), n):
            k = tuple(sorted(groups[i] for i in c))
            if k in seen:
                continue
            seen.add(k)
            r = fit([g for i, g in enumerate(groups) if i not in c], eps_free, delta, list(free) + [t for t, _ in k])
            if best is None or r[0] < best[0][0]:
                best = r, k
        print("  without mass", list(free), "+ chosen copies", n, "from", [(t, float(f"{x:.2g}")) for t, x in best[1]], show(best[0]), flush=True)
        if best[0][0] <= 0.5:
            break


def nxt(fields, terms, vacua, out, line, draw, number=6):
    from a2cubed_37_walk import Vac, short

    r = [json.loads(x) for x in open(vacua, encoding="utf8")][int(line)]
    y0, kw = np.array(r["y"]), r["KW"]
    a = Vac(fields, terms, kw, int(draw))
    print("line", line, "KW", kw, "residual there", f"{np.abs(a.eq(y0, False)).max():.0e}", short(a.study(y0, 1)))
    for d in range(int(number)):
        b = Vac(fields, terms, kw + 1, int(draw))
        t, c = b.w[kw + 1]
        q = np.random.default_rng(5000 + d)
        g = b.z[f"W{kw + 1} g"]
        b.w[kw + 1] = t, b.z[f"W{kw + 1} c"] * (q.uniform(0.5, 1.5, g.max() + 1) * np.exp(2j * pi * q.random(g.max() + 1)))[g]
        del c
        start = float(np.abs(b.eq(y0, False)).max())
        y, res = b.newton(y0.copy(), 60)
        if res > 1e-10:
            y, res = b.solve(y0[: b.n] + 1j * y0[b.n:])
        v0, v = (z[: b.n] + 1j * z[b.n:] for z in (y0, y))
        s = b.study(y, 1)
        rec = {"line": int(line), "KW": kw + 1, "draw of the new degree": d, "residual before": start, "after": res, "moved, relative": float(np.linalg.norm(abs(v) - abs(v0)) / np.linalg.norm(v0)), "study": s}
        print("  draw", d, "residual", f"{start:.0e} -> {res:.0e}", "moduli moved", round(rec["moved, relative"], 3), short(s), flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as f:
            f.write(json.dumps(rec) + "\n")


def main(mode, *a):
    if mode == "next":
        return nxt(*a)
    if mode == "orders":
        delta = np.array([float(x) for x in a[:3]])
        return count([(t, k) for t, o in ORDERS.items() for k in o], True, delta)
    delta, recs = np.array([float(x) for x in a[1:4]]), [json.loads(x) for x in open(a[0], encoding="utf8")]
    for i in map(int, a[4:]):
        m = recs[i]["study"]["masses"]
        g = [(n, z) for o, n, k in (("Qb Q", "Q", 1), ("ub u", "u", 2), ("db d", "d", 5), ("eb e", "e", 12), ("H L", "L", 6)) for z in sorted(m[o], reverse=True)[:k]]
        print("vacuum", i, "with its own masses; the pairs without mass (under 1e-9) are chosen quantities")
        count([x for x in g if x[1] >= 1e-9], False, delta, 1, [t for t, z in g if z < 1e-9])


if __name__ == "__main__":
    main(*sys.argv[1:])
