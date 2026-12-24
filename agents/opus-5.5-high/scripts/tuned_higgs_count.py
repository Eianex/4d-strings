# ruff: noqa: E501
r"""Task tuned-higgs: how many pair masses must be chosen by hand for the three forces (two loops, x free), with superpartners at 1e9, 1e9.75 and 1e10.5 GeV.

Masses: those of the draws of tuned_higgs_draws.py. Two cases: vevs at their Fayet-Iliopoulos size; or all vevs multiplied by a free common factor t in [0.1, 1.6]
(same coefficients, masses and tuning computed again for each t; values of t where the tuning is not possible are left out). Below its mass a copy adds a linear amount lambda to the inverse couplings, so for given x, m_S, t the
least miss is a small linear programme over the chosen copies; two loops enter as the shift F_2 - F_1 at the natural masses.
Run: python FILE TERMS.npz DRAWS OUT.json [MOST = 3] [DELTA]
"""

import itertools
import json
import sys
from math import log, pi

import numpy as np
import tuned_higgs_draws as td
from a2cubed_37_model import memory
from b8_forces import FLOOR, LU, XMIN, Tower
from scipy.optimize import linprog


def polytope(f, s, top):
    """min over 0 <= l <= top of max |f - s l|; f (3), s (3, n), top (n)."""
    n = s.shape[1]
    if not n:
        return float(np.abs(f).max())
    r = linprog(np.r_[np.zeros(n), 1], np.block([[-s, -np.ones((3, 1))], [s, -np.ones((3, 1))]]), np.r_[-f, f], bounds=[*((0, v) for v in top), (0, None)], method="highs")
    return float(r.fun)


def least(masses, delta, most, goal=0.5):
    """[(miss, chosen types, x, m_S, t)] for n = 0 .. most, stopping at `goal`. masses: {t: {type: sorted masses}}."""
    ts = np.array(sorted(masses))
    m0 = masses[ts[0]]
    ty = sorted(t for t in m0 if len(m0[t]))
    gr = [(t, 1) for t in ty for _ in m0[t]]
    lm = {z: np.log(np.maximum([m for t in ty for m in sorted(masses[z][t])], 1e-18)) for z in ts}
    one, two = Tower(gr, delta, 1), Tower(gr, delta, 2)
    ng = len(gr)
    ind = one.b[1 : 1 + ng] * 3 / 2 / 2 / pi  # fermions give 2/3 of the index
    xs = np.linspace(XMIN, 14, 12)
    pts = [(x, ms, t) for x in xs for ms in td.MS for t in ts]
    x, ms, t = (np.array(c) for c in zip(*pts, strict=True))
    end = one.end(x)
    fl = np.log([FLOOR.get(q, 1e3) for q, _ in gr])
    nat = np.clip(end[:, None] + LU + np.array([lm[z] for z in t]), 0, end[:, None])
    f = two.at(x, np.log(ms), nat)
    lam = lambda m: 2 / 3 * (end[:, None] - m) + 1 / 3 * (end[:, None] - np.maximum(m, np.log(ms)[:, None]))  # noqa: E731
    now, top = lam(nat), lam(np.repeat(fl[None], len(x), 0))
    # a heavier copy lowers its lambda: F(l) = f - ind (l - now)
    out = []
    for n in range(most + 1):
        best = (np.inf,)
        for c in itertools.combinations(range(ng), n):
            idx = list(c)
            if any(i - 1 not in c and gr[i - 1][0] == gr[i][0] and n > 2 for i in idx if i):  # with three copies, only the lightest of each type
                continue
            base = f + now[:, idx] @ ind[idx]
            # bound: least squares free of limits is not used; quick filter by the corners
            crude = np.min([np.abs(base - (np.array(z) * top[:, idx]) @ ind[idx]).max(1) for z in itertools.product((0, 0.33, 0.67, 1), repeat=n)], 0) if n else np.abs(base).max(1)
            for i in np.argsort(crude)[:6] if n else np.argsort(crude)[:1]:
                v = polytope(base[i], ind[idx].T, top[i, idx])
                if v < best[0]:
                    best = v, [gr[j][0] for j in idx], round(float(x[i]), 2), float(ms[i]), round(float(t[i]), 2)
        out.append(best)
        if best[0] <= goal:
            break
    return out


def main(path, draws, out, most=3, delta=None):
    s = td.Set(path)
    delta = tuple(map(float, delta.split(","))) if delta else td.B8
    rng = np.random.default_rng(7321)
    pts, res, i = s.points(int(draws), rng), {"FI size": [], "common size free": []}, 0
    while len(res["FI size"]) < int(draws) and i < 40 * int(draws):
        i += 1
        m = {}
        for t in (1.0, *np.geomspace(0.1, 1.6, 10)):
            r = td.draw(s, pts[i % len(pts)] * t * t, np.random.default_rng([7321, i]), delta, with_forces=False)
            if r["tunable"]:
                m[float(t)] = {q: np.array(v) / 1.22e18 / 1.12 for q, v in r["masses (GeV)"].items()}
            elif t == 1:
                break
        if 1.0 not in m:
            continue
        for name, z in (("FI size", {1.0: m[1.0]}), ("common size free", m)):
            res[name].append(least(z, delta, int(most)))
        memory()
    sm = {}
    for name, v in res.items():
        n = [next((j for j, b in enumerate(z) if b[0] <= 0.5), 99) for z in v]
        sm[name] = {"copies needed: number of draws": {str(k): n.count(k) for k in sorted(set(n))}, "median miss with 0, 1, 2, 3 copies": [round(float(np.median([z[j][0] if j < len(z) else z[-1][0] for z in v])), 2) for j in range(int(most) + 1)],
                    "examples": [z[-1] for z in v[:4]]}
    json.dump(sm, open(out, "w", encoding="utf8", newline="\n"), indent=1)
    print("==", path, json.dumps(sm), memory(), "MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
