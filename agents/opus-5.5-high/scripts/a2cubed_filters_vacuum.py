# ruff: noqa: E501
"""Masses, Yukawas and one-loop forces at one set of a2cubed_filters_program.py, with the D-flat vevs in units 1/sqrt(alpha') (g = 1), and fewest chosen masses.

The set has F = 0 term by term, so its vevs are free along the D-flat directions: draws at random among them (each vev at least a share of the largest
possible smallest one). A mass that no term up to KM vevs gives is 'open'. Chosen masses may go down from their computed value, not up: a pair that must
be lighter than computed needs a cancellation or a smaller coefficient, and is counted.
Run: python FILE KEY PROGRAM.json INDEX KM DRAWS [FLOOR = 1e16] [SCALE of all vevs]
"""

import itertools
import json
import sys
from math import log, pi

import a2cubed_51_check_rules as ru
import a2cubed_filters_minimum as mi
import a2cubed_filters_natural as na
import a2cubed_filters_second as se
import numpy as np
from scipy.optimize import linprog


def forces(m, floor, most=4):
    """Fewest pairs taken below their computed mass; open pairs are free from the start."""
    pairs = []
    for o, z in m.items():
        z = sorted(z)
        if o == "mu":
            continue
        if o == "H L":
            z.remove(min(z, key=lambda t: abs(t - m["mu"][0])))
        pairs += [("W3 W3" if o == "W3" else o, t) for t in z]
    free = [o for o, t in pairs if t < 1e-13]
    pairs = [p for p in pairs if p[1] >= 1e-13]
    low = lambda o, t: na.TYPE[o][1:3] == (3, 1) and t * na.U < floor  # noqa: E731
    bad = [p for p in pairs if low(*p)]
    for extra in range(most + 1):
        best, seen = [], set()
        for c in itertools.combinations(range(len(pairs)), extra):
            t = tuple(sorted(pairs[i][0] for i in c))
            if t in seen:                                              # the lightest of each type first: they are the ones taken
                continue
            seen.add(t)
            for ms in (3e3, 1e6, 1e9, 1e12):
                f, w, a = na.miss([(o, log(max(v, 1e-15)) / log(0.5)) for i, (o, v) in enumerate(pairs) if i not in c], free + [pairs[i][0] for i in c], 0.5, ms, floor)
                best.append((round(f, 2), ms, list(zip(free + [pairs[i][0] for i in c], w, strict=True)), round(a, 1)))
        if min(best)[0] <= 0.5:
            break
    return {"open": free, "triplets below the floor": bad, "taken below their mass": extra, "miss, m_S, masses, 1/alpha_st": min(best)}


def main(key, src, index, km, draws, floor=1e16, scale=1.0):
    c, _ = se.case(key)
    s = json.load(open(src, encoding="utf8"))["sets"][int(index)]
    con = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
    at = {tuple(k): i for k, i in c.neutral}
    ids = [at[tuple(k)] for k in s["set"]]
    comps = [con.neutral[tuple(k)] for k in s["set"]]
    u, z, _ = np.linalg.svd(np.c_[c.a[ids].T, c.t], full_matrices=False)
    u = u[:, z > 1e-8 * z[0]]
    a, b = u.T @ c.a[ids].T, -(u.T @ c.t) / 48 / pi**2
    n = len(ids)
    r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[a, np.zeros(len(a))], b_eq=b, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=(0, 1.0), method="highs")
    r2 = linprog(np.r_[np.zeros(n), 1], A_eq=np.c_[a, np.zeros(len(a))], b_eq=b, A_ub=np.c_[np.eye(n), -np.ones(n)], b_ub=np.zeros(n), bounds=[*[(1e-3, None)] * n, (0, None)], method="highs")
    top = float(r2.x[-1])
    print("smallest possible largest |v| (every |v| above 0.03)", round(top**0.5, 3), "| ", end="")
    print(key, s["symmetry"], "H_u", s["H_u"], "vevs", n, "U(1) broken", np.linalg.matrix_rank(c.a[ids], 1e-7), "of", c.rk - 4, "| largest smallest |v|", round(float(r.x[-1]) ** 0.5, 3), flush=True)
    rng = np.random.default_rng(0)
    for d in range(int(draws)):
        w = r.x[:-1] if not d else linprog(rng.normal(size=n), A_eq=a, b_eq=b, bounds=(1e-3 if d > 1 else 1e-2, 1.2 * top), method="highs").x
        if w is None:
            print("no draw with every |v| above 0.1 and the largest near its minimum")
            continue
        v = np.sqrt(w) * float(scale)
        x = mi.spectrum(con, s, dict(zip(comps, v.tolist(), strict=True)), int(km))
        m = x["masses, medians"]
        print(f"draw {d}: |v| {v.min():.2f} to {v.max():.2f}\n   masses", m, "\n   Yukawas", x["Yukawas, medians"], "phases", x["phases"], "\n   forces", forces(m, float(floor)), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
