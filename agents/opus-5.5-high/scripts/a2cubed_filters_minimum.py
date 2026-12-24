# ruff: noqa: E501
"""Minimum of V = sum |dW/dphi|^2 + (1/2) sum D^2 over the neutral fields that a kept symmetry leaves invariant (a2cubed-filters).

Units 1/sqrt(alpha'), g = 1; D = 0 is sum |v|^2 q = - Tr q / 48 pi^2. W = every term of 3 to K fields among those components that the rules of
a2cubed_51_check_rules.py allow, coefficients random of modulus 0.5 to 1.5 (the cubic ones too). One component per hidden multiplet can be
on at the start (a D = 0 point); the others start at zero but are free. D terms of hidden roots are included through their step operators
only if the content has any acting on these fields (then their coefficients in W are not made invariant: marked).
Prints V, the vevs, how many U(1) are broken, and which vevs went below 1e-3 of the largest one.
With KM the pair masses, the Yukawas and the one-loop forces at that minimum, with terms of up to KM vevs.
Run: python FILE KEY PROTECT.json INDEX K DRAWS [KM]
"""

import ast
import itertools
import json
import sys
from math import log, pi

import a2cubed_16_18_light as li
import a2cubed_51_check_rules as ru
import a2cubed_filters_natural as na
import a2cubed_filters_second as se
import mpmath as mp
import numpy as np
from scipy.optimize import least_squares, linprog


def spectrum(con, s, vev, k):
    """Pair masses and Yukawas at the vevs {component: |v|} with terms of up to k vevs (random coefficients, medians of 7)."""
    mp.mp.dps = 60
    x = {ast.literal_eval(p): q for p, q in s["phases"].items()}
    return li.run(con, x, 0, s["p"], list(vev), k, x[tuple(s["H_u"])], vev)


def forces(m, low):
    """Fewest masses to choose, the others at the computed value (own one-loop code)."""
    pairs = []
    for o, z in m.items():
        z = list(z)
        if o == "mu":
            continue
        if o == "H L":
            z.remove(min(z, key=lambda t: abs(t - m["mu"][0])))
        pairs += [("W3 W3" if o == "W3" else o, t) for t in z]
    pairs = [(o, max(t, 1e-15)) for o, t in pairs]                     # 1 TeV and below: must be chosen anyway
    for extra in range(6):
        best = []
        for ms in (1e3, 1e6, 1e9, 1e12):
            seen = set()
            for c in itertools.combinations(range(len(pairs)), extra):
                t = tuple(pairs[i] for i in c)
                if t in seen or any(p[1] <= 1e-15 and p[0] in ("db d", "ub u", "Qb Q") for i, p in enumerate(pairs) if i not in c):
                    continue
                seen.add(t)
                f, w, a = na.miss([(o, log(v) / log(0.5)) for i, (o, v) in enumerate(pairs) if i not in c], [p[0] for p in t], 0.5, ms, low)
                best.append((round(f, 2), ms, [(p[0], z) for p, z in zip(t, w, strict=True)], round(a, 1)))
        if best and min(best)[0] <= 0.5:
            break
    return (extra, *min(best)) if best else "more than 5"


def main(key, src, index, k, draws, km=0):
    c, _ = se.case(key)
    s = json.load(open(src, encoding="utf8"))["sets"][int(index)]
    x = c.co @ np.array(s["chi"]) % s["p"]
    even = [(a, i) for a, i in c.neutral if not x[i]]
    n, ids = len(even), [i for _, i in even]
    con = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
    comps = [con.neutral[a] for a, _ in even]
    ix = {j: m for m, j in enumerate(comps)}
    f = ru.Finder(con, comps, (int(k) + 1) // 2)
    terms = {m: np.array([[ix[j] for j in t] for t in f.terms([], m)], int).reshape(-1, m) for m in range(3, int(k) + 1)}
    print(key, "invariant fields", n, "terms of W by degree", {m: len(t) for m, t in terms.items()}, flush=True)
    u, z, _ = np.linalg.svd(np.c_[c.a[ids].T, c.t], full_matrices=False)
    u = u[:, z > 1e-8 * z[0]]
    a, b = u.T @ c.a[ids].T, -(u.T @ c.t) / 48 / pi**2
    on = [m for m, (h, _) in enumerate(even) if list(h) in s["set"]]
    steps = sum(any(np.array_equal(c.q[i] - c.q[j], r) for r in c.m.f.roots) for (h, i) in even for (g, j) in even if h[0] == g[0])
    print("pairs of components of one multiplet joined by a hidden root:", steps)
    rng = np.random.default_rng(0)
    for d in range(int(draws)):
        co = {m: rng.uniform(0.5, 1.5, len(t)) * np.exp(2j * pi * rng.random(len(t))) for m, t in terms.items()}
        r = linprog(np.r_[rng.normal(size=len(on)), -30], A_eq=np.c_[a[:, on], np.zeros(len(a))], b_eq=b, A_ub=np.c_[-np.eye(len(on)), np.ones(len(on))], b_ub=np.zeros(len(on)), bounds=(0, 20 * np.abs(b).max()), method="highs")
        v0 = np.zeros(n)
        if r.x is None:
            print("no start")
            return
        v0[on] = np.sqrt(np.maximum(r.x[:-1], 0))

        def parts(y, co=co):
            v = y[:n] + 1j * y[n:]
            g = np.zeros(n, complex)
            for m, t in terms.items():
                for leg in range(m):
                    rest = np.delete(t, leg, 1)
                    np.add.at(g, t[:, leg], co[m] * v[rest].prod(1))
            return v, g, a @ abs(v) ** 2 - b

        def fun(y):
            _, g, dd = parts(y)
            return np.r_[g.real, g.imag, dd / np.sqrt(2)] * 1e3
        v, g, dd = parts(np.r_[v0, 0 * v0])
        start = float((abs(g) ** 2).sum())
        y = least_squares(fun, np.r_[v0, 0 * v0] + 1e-3 * rng.normal(size=2 * n), max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
        v, g, dd = parts(y)
        w = np.sort(abs(v))[::-1]
        big = np.flatnonzero(abs(v) > 1e-3 * w[0])
        print(f"draw {d}: V at the start {start:.1e} (largest vev {v0.max():.2f}); at the minimum {(abs(g) ** 2).sum() + (dd**2).sum() / 2:.1e}; largest vev {w[0]:.2f}, median {np.median(w):.1e};",
              f"fields above 1e-3 of it: {len(big)}, above 0.1: {(w > 0.1 * w[0]).sum()}; U(1) broken by the first {np.linalg.matrix_rank(c.a[[ids[m] for m in big]], 1e-7)} of {c.rk - 4}", flush=True)
        if int(km):
            r = spectrum(con, s, {comps[m]: float(abs(v[m])) for m in np.flatnonzero(abs(v) > 3e-3)}, int(km))
            print("   masses", r["masses, medians"], "\n   Yukawas", r["Yukawas, medians"], "phases", r["phases"], flush=True)
            for low in (2.5e3, 1e16):
                print("   forces, triplets above", f"{low:.1e}:", forces(r["masses, medians"], low), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
