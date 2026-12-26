# ruff: noqa: E501
r"""F = D = 0 in a Z4^R set, and a walk along the solutions (task a2cubed-28-z4r).

Solve: least squares from D-flat points of the sets (vevs may run to zero), Newton steps until V < 1e-30, all neutral fields
included. The best solutions by the score below are kept.
Walk: random steps along the null directions of the Jacobian, projected back; accepted if the score falls:
  score = 6 max(0, max|v| - 0.35) x 10 + sum over the set of max(0, -1.5 - log10|a|) / 4 + physics (missing masses, light pairs).
Then the higher degrees are added one by one with the same coefficients.
Run: python FILE F28.pkl SYM.json TERMS.pkl HC LAB.pkl SETS1.json,SETS2.json TABLE.pkl K0 K1 DRAWS LOOK SECONDS OUT.json [SEED]
"""

import json
import sys
import time

import numpy as np
from a2cubed_28_z4r_follow import dflat
from a2cubed_28_z4r_physics import Physics, expand
from a2cubed_28_z4r_vacuum import Model, report


def null(M, y, k, cut=1e-9):
    _, s, vt = np.linalg.svd(M.residual(y, k)[1])
    r = int((s > cut * s[0]).sum())
    return vt[r:]


def newton(M, y, k, it=30, cut=1e-10, stop=1e-32):
    f, j = M.residual(y, k)
    V = f @ f
    for _ in range(it):
        z = y - np.linalg.lstsq(j, f, rcond=cut)[0]
        g, h = M.residual(z, k)
        if g @ g >= V:
            break
        y, f, j, V = z, g, h, g @ g
        if V < stop:
            break
    return y, float(V)


def score(P, M, y, on, seed=0):
    n = len(M.n0)
    a = np.abs(y[:n] + 1j * y[n:])
    c = 60 * max(0, a.max() - 0.35) + sum(max(0.0, -1.5 - np.log10(x + 1e-12)) for x in a[on]) / 4
    e = P.tensors(expand(P, M.n0, y), seed)
    sv = lambda m: np.log10(np.sort(np.linalg.svd(m, compute_uv=False)) + 1e-18)  # noqa: E731
    # pairs that the symmetry leaves massless or beyond 8 vevs: M 1, mE 1, mH 1
    pen = 0.0
    parts = {}
    for name, skip, aim in (("M", 1, -6), ("mo", 0, -6), ("mE", 1, -6), ("mL", 0, -6), ("mH", 2, -6)):
        z = sv(e[name])[skip:]
        parts[name] = np.round(z, 1).tolist()
        pen += np.maximum(0, aim - z).sum()
    z = np.log10(abs(e["six"][0, 0]) + 1e-18)
    parts["six"] = round(float(z), 1)
    pen += max(0, -9 - z)
    return c + 0.7 * pen, parts


def walk(P, M, y, on, k, seconds, rng):
    t0, best = time.time(), score(P, M, y, on)[0]
    step, seen, ok = 0.02, 0, 0
    n = len(M.n0)
    N = null(M, y, k)
    while time.time() - t0 < seconds:
        d = N.T @ rng.normal(size=len(N))
        if rng.random() < 0.6:                                 # stretch of single vevs instead of an equal step
            i = on[rng.integers(len(on))]
            g = np.zeros(2 * n)
            g[[i, n + i]] = y[[i, n + i]] * rng.choice([-1, 1])
            d = N.T @ (N @ g)
        d *= step * np.exp(rng.normal()) / max(np.linalg.norm(d), 1e-12)
        z, V = newton(M, y + d, k, 12)
        seen += 1
        if V > 1e-30:
            step = max(step * 0.98, 1e-4)
            continue
        c = score(P, M, z, on)[0]
        if c < best:
            y, best, ok = z, c, ok + 1
            N = null(M, y, k)
            step = min(step * 1.2, 0.2)
        else:
            step = max(step * 0.99, 1e-4)
    print("      walk: steps", seen, "accepted", ok, "score", round(best, 2), flush=True)
    return y


def sample(M, pool, at, rng, k):
    """A plain least-squares solution from a D-flat start; vevs may run to zero."""
    n = len(M.n0)
    on = np.array([at[i] for i in pool[rng.integers(len(pool))]]) if rng.random() < 0.7 else np.arange(n)
    a = np.zeros(n, complex)
    a[on] = np.sqrt(np.maximum(dflat(M, on, rng), 1e-4)) * np.exp(2j * np.pi * rng.random(len(on)))
    y, V = M.solve(np.r_[a.real, a.imag], k, 400)
    if 1e-30 < V < 1e-20:
        y, V = newton(M, y, k, 40, 1e-12)
    return y, V


def main(f28, sym, terms, hc, lab, sets, table, k0, k1, draws, look, seconds, out, seed=1):
    t0, k0, k1 = time.time(), int(k0), int(k1)
    M = Model(f28, sym, terms, hc, k1, lab)
    P = Physics(table, terms)
    at = {i: q for q, i in enumerate(M.n0)}
    pool = [s[1] for f in sets.split(",") for s in json.load(open(f))]
    rng, rows = np.random.default_rng(int(seed)), []
    n = len(M.n0)
    lit = lambda y: np.flatnonzero(np.abs(y[:n] + 1j * y[n:]) > 1e-6)  # noqa: E731
    print("ready", round(time.time() - t0), "s", flush=True)
    for d in range(int(draws)):
        M.draw(rng)
        got, tried, t1 = [], 0, time.time()
        while time.time() - t1 < float(look):
            y, V = sample(M, pool, at, rng, k0)
            tried += 1
            if V < 1e-30 and report(M, y, k0)["rank"] == 11:
                got.append((score(P, M, y, lit(y))[0], y, V))
        got.sort(key=lambda g: g[0])
        print("draw", d, "solved", len(got), "of", tried, "scores", [round(g[0], 1) for g in got[:6]], round(time.time() - t0), "s", flush=True)
        for _, y, V in got[:2]:
            print("   start", score(P, M, y, lit(y)))
            y = walk(P, M, y, lit(y), k0, float(seconds), rng)
            V = float((M.residual(y, k0)[0] ** 2).sum())
            c, parts = score(P, M, y, lit(y))
            chain = [{"k": k0, "V": V, **report(M, y, k0), "y": y.tolist()}]
            print("   k", k0, f"V {V:.0e}", "score", round(c, 1), {q: chain[-1][q] for q in ("on", "max", "small", "rank", "moduli", "off")}, parts, flush=True)
            for k in range(k0 + 1, k1 + 1):
                z, V = newton(M, y, k, 60)
                if V > 1e-30:
                    z, V = M.solve(z, k, 1500)
                if 1e-30 < V < 1e-18:
                    z, V = newton(M, z, k, 60, 1e-12)
                m = lambda u: np.abs(u[:n] + 1j * u[n:])  # noqa: E731
                chain.append({"k": k, "V": V, "shift": float(np.abs(m(z) - m(y)).max()), **report(M, z, k), "y": z.tolist()})
                y = z
                c, parts = score(P, M, y, lit(y))
                print("   k", k, f"V {V:.0e}", "shift", round(chain[-1]["shift"], 5), "score", round(c, 1), {q: chain[-1][q] for q in ("on", "max", "small", "rank", "moduli")}, parts, round(time.time() - t0), "s", flush=True)
                if V > 1e-30:
                    break
            rows.append({"draw": d, "chain": chain})
        json.dump({"n0": M.n0, "k": [k0, k1], "seed": int(seed), "rows": rows}, open(out, "w"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
