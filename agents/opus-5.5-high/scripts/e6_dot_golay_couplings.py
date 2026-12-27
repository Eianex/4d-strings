"""Gauge-invariant products of two and three multiplets of the N = 1 models golay (2,1) and
1010 (1,2) under the whole gauge group (all U(1)s included), and extra tests of the
one-loop couplings.
Gauge invariance only: no string selection rule and no coefficient is computed.
Run (with the scripts of local-dot-bridge on PYTHONPATH): python FILE
"""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement as cwr

import e6_dot_golay_flavour as gf
import e6_dot_three_forces as f1
import e6_dot_three_forces2 as f2
import numpy as np

LOWER = {(2, 0): {(0, 1): 1}, (0, 2): {(1, 0): 1}, (1, 1): {(0, 0): 2}, (2,): {(0,): 1}}


def orbit(w, a):
    out, todo = {tuple(w)}, [tuple(w)]
    while todo:
        u = todo.pop()
        for i in range(len(a)):
            v = tuple(int(t) for t in np.array(u) - u[i] * a[i])
            if v not in out:
                out.add(v)
                todo.append(v)
    return out


def signed(a):
    """{rho - w rho: sign}."""
    rho = (1,) * len(a)
    sg, todo = {rho: 1}, [rho]
    while todo:
        u = todo.pop()
        for i in range(len(a)):
            v = tuple(int(t) for t in np.array(u) - u[i] * a[i])
            if v not in sg:
                sg[v] = -sg[u]
                todo.append(v)
    return {tuple(1 - t for t in w): s for w, s in sg.items()}


def weights(lab, a):
    c = Counter(orbit(lab, a))
    for low, m in LOWER.get(lab, {}).items():
        for u in orbit(low, a):
            c[u] += m
    return c


def singlets(labs, a, memo={}):  # noqa: B006
    key = tuple(sorted(labs)), a.tobytes()
    if key not in memo:
        tot = Counter({(0,) * len(a): 1})
        for z in labs:
            new = Counter()
            for u, m in tot.items():
                for v, k in weights(z, a).items():
                    new[tuple(p + q for p, q in zip(u, v, strict=True))] += m * k
            tot = new
        memo[key] = sum(s * tot[w] for w, s in signed(a).items())
    return memo[key]


def multiplets(name):
    reps, cut, sim, y, yp, u, _ = gf.load(name)
    car = [np.round(2 * s @ s.T / (s**2).sum(1)[:, None]).astype(int) for s in sim]
    out = []
    for lab, p, s, k, dim in reps:
        lb = [tuple(int(t) for t in lab[a:b]) for a, b in zip(cut, cut[1:], strict=False)]
        d = np.prod([weights(z, c).total() for z, c in zip(lb, car, strict=True)])
        assert d == dim, (lb, d, dim)
        out.append((lb, np.round(u @ p).astype(int), int(s), int(k),
                    " ".join("".join(map(str, z)) for z in lb)
                    + f" [{-round(6 * float(p @ y))},{-round(6 * float(p @ yp))}]"))
    return out, car


def products(name):
    m, car = multiplets(name)
    print("==", name, "(signs of Y flipped: Q has +1; [6Y, 6Y'] of the highest weight)")
    for n in (2, 3):
        got = defaultdict(int)
        for t in cwr(range(len(m)), n):
            if sum(m[i][1] for i in t).any():
                continue
            k = np.prod([singlets([m[i][0][j] for i in t], car[j]) for j in range(len(car))])
            if k:
                got[t] = int(k)
        print(f" {n} fields: {len(got)} gauge-invariant products of distinct types")
        for t, k in got.items():
            if n == 3 and all(not any(m[i][0][0]) and not any(m[i][0][1]) for i in t):
                continue           # no colour and no weak charge
            print("   ", "  *  ".join(f"{m[i][4]} (th{m[i][2]}, x{m[i][3]})" for i in t),
                  "" if k == 1 else f"[{k} invariants]")


def extra_forces():
    print("== golay, tests of the light set (one loop, miss with sign)")

    def best(name, level, edit, hi=1e12):
        out = (9e9,)
        for x in np.arange(5, 30, .02):
            names, g, lo, up, r = f1.setup(name, x, level, susy_hi=hi)
            names, g, lo, up = edit(list(names), list(g), list(lo), list(up))
            s = f1.facet(g, np.array(lo), np.array(up), r, NRM.setdefault(
                (name, tuple(g)), f1.normals(g)))[0]
            out = min(out, (s, x))
        return f"{out[0]:+.2f} at x = {out[1]:.1f}"

    def tie(n, g, lo, up):
        """The three pairs of colour triplets as light as the two extra doublet pairs."""
        i, j = n.index("d"), n.index("L")
        tot = 9 if name == "golay 13/3" else 3
        g[j] = tuple(a + b * f1.Fr(3, tot) for a, b in zip(g[j], g[i], strict=True))
        g[i] = tuple(b * f1.Fr(tot - 3, tot) for b in g[i])
        return n, g, lo, up

    def count(k):
        def edit(n, g, lo, up):
            j = n.index("W")
            g[j] = tuple(a * f1.Fr(k, 3) for a in g[j])
            return n, g, lo, up
        return edit

    def pairs(k):
        def edit(n, g, lo, up):
            j = n.index("L")
            g[j] = tuple(a * f1.Fr(k, 2) for a in g[j])
            return n, g, lo, up
        return edit
    for name in ("golay 13/3", "golay 5/3"):
        for hi in (1e12, 1e4):
            print(f" {name}, superpartners up to {hi:.0e}: all free "
                  f"{best(name, 'B', pairs(2), hi)};"
                  f" one extra doublet pair {best(name, 'B', pairs(1), hi)}; none "
                  f"{best(name, 'B', pairs(0), hi)}; three triplet pairs as light as the doublets "
                  f"{best(name, 'B', tie, hi)}")
    for k in (3, 2, 1, 0):
        print(f" golay 13/3 with {k} light pairs of charged vectors: free",
              best("golay 13/3", "B", count(k)), "| superpartners 1-10 TeV",
              best("golay 13/3", "B", count(k), 1e4))
    print(" golay, two loops, extra doublets not lighter than M_L: least miss over x")
    for name in ("golay 13/3", "golay 5/3"):
        for hi in (1e12, 1e4):
            res = {}
            for ml in (1e3, 1e4, 1e5, 1e6, 1e8, 1e10, 1e12):
                kk = np.array(f1.CASES[name][0], float)
                low = 9.
                for x in np.arange(10, 24, .5):
                    names, g, lo, up, r = f1.setup(name, x, "B", susy_hi=hi)
                    up[names.index("L")] = np.log(f1.ms(x) / ml) / 2 / np.pi
                    d = np.zeros(3)
                    for _ in range(4):
                        _, t = f1.lp(g, lo, up, r + d)
                        inv, _ = f2.run(name, names, f1.ms(x) * np.exp(-2 * np.pi * t), f1.ms(x))
                        low = min(low, np.abs(inv - kk * x).max())
                        d = inv - kk * x - (r - np.array(g, float).T @ t)
                res[f"{ml:.0e}"] = round(float(low), 2)
            print(f"   {name}, superpartners up to {hi:.0e}:", res, flush=True)


NRM = {}
if __name__ == "__main__":
    for c in ("golay 21 susy", "1010 12 susy"):
        products(c)
    extra_forces()
