# ruff: noqa: E501, E741
r"""D = 6, two half turns: one-loop masses of all scalars of the 34 tachyon-free strings found by  origin22_six.py 60 D4^6 E6^4 A5^4D4 A7^2D5^2 A9^2D6  (task origin-23).

The strings were not stored: the same seed and order give them back (34, same numbers of twisted scalars).  Run: python FILE OUT.json
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from origin22_half import TOL, Model, components, factors, frames, solve_mod, summary
from origin23_torus import Integrator, Torus, scalar_masses

NAMES = ["D4D4D4D4D4D4", "E6E6E6E6", "A5A5A5A5D4", "A7A7D5D5", "A9A9D6"]


def model(L, v, d):
    return Model(L, [(v, [.5, .5, 0, 0], [0, 0, .5, .5]), (d, [0] * 4, [1, 0, 0, 0])], [2, 2])


def strings(tries=60):
    """The sample of origin22_six.run, one string after the other."""
    rng = np.random.default_rng(0)
    for name in NAMES:
        for L in frames(name, 4).values():
            R = L.roots
            for _ in range(tries):
                x = rng.integers(0, 2, len(L.L))
                d = x @ L.L / 2
                if not x.any() or abs(d @ d - round(d @ d)) > 1e-6:
                    continue
                even = R[np.abs(R @ d - np.round(R @ d)) < 1e-6]
                S = np.concatenate(components(even)) if len(even) else np.zeros((0, R.shape[1]))
                D = np.round(L.L @ S.T).astype(int)
                y = solve_mod(D.T, np.zeros(len(S), int), 2, rng) if len(S) else rng.integers(0, 2, len(L.L))
                if y is None or not (y % 2).any():
                    continue
                v = y @ L.L / 2
                if abs(v @ v - round(v @ v)) > 1e-6 or abs(v @ d - round(v @ d)) > 1e-6:
                    continue
                M = model(L, v, d)
                if not any(z[3] and z[5] < -TOL for a in ((0, 1), (1, 0), (1, 1)) for z in M.sector(a)):
                    yield name, L, v, d, M


if __name__ == "__main__":
    path, out, I = Path(sys.argv[1]), [], Integrator()
    for name, L, v, d, M in strings():
        s = summary(M)
        ro = np.unique(np.round(np.array([w for _, w in s["vec"]]), 6), axis=0) if s["vec"] else np.zeros((0, 24))
        rows, T = scalar_masses(M, I)
        ms = [(x[0], float(np.mean(x[3])), x[2]) for x in rows]
        cub = max(max(x[8]) for x in rows)                             # > 0: a cubic coupling at tree level
        n = Counter()
        for a, _, k in ms:
            n[a] += k
        assert sum(n.values()) == len(s["scalars"]), (n, len(s["scalars"]))
        lo = min(ms, key=lambda x: x[1]) if ms else None
        r = {"lattice": name, "roots": len(L.roots), "frame": L.f.tolist(), "v": v.round(9).tolist(), "d": d.round(9).tolist(), "group": "+".join(x for x, _ in factors(ro)), "neutral": s["neutral"],
             "scalars": {str(a): k for a, k in n.items()}, "lowest": lo and [str(lo[0]), round(lo[1], 3)], "masses": sorted([str(a), round(m, 3), k] for a, m, k in ms),
             "cubic": round(float(cub), 1), "susy": bool(all(not len(H) for H in T.cache.values())), "errors": [float(max(x[j] for x in rows)) for j in (5, 6, 7)] if rows else None}
        out.append(r)
        path.write_text(json.dumps(out))
        print(len(out), name, r["group"], "neutral", s["neutral"], r["scalars"], "lowest", r["lowest"], "highest", round(max(x[1] for x in ms), 2), "positive scalars", sum(k for _, m, k in ms if m > 0), "cubic", r["cubic"], "susy", r["susy"], r["errors"], flush=True)
