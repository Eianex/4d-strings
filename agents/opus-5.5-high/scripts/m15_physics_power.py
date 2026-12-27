# ruff: noqa: E501
r"""Redoes R8626 (and R8623) with the right power of 2.5: m15_physics_sizes.py measured a coupling of n charged fields with k vevs as 2.5^(k-1), the rule for masses; its docstring says 2.5^(k+n-3).

The couplings of W with three charged fields were short of one power and those with four of two (found by the task d-couplings); the terms of K were right.  Same points, draws and programme otherwise.  Added in integration 31.
Run: python FILE LABELS.pkl OUT.json DRAWS
"""

import itertools
import json
import sys

import numpy as np
from m15_physics_sizes import Point, one, points

BOUND = 5.9e33


class Fixed(Point):
    def tensor(self, kinds, rng, kah=False):
        sh = [self.g[k] for k in kinds]
        out = np.zeros([len(s) for s in sh], complex)
        for ix in itertools.product(*(range(len(s)) for s in sh)):
            v = self.size([s[i] for s, i in zip(sh, ix, strict=True)], kah)
            if v:
                out[ix] = min(np.exp(v[0]) * 2.5 ** (0 if kah else len(sh) - 2), 1.0) * rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random())
        return out


def main(labels, out, draws):
    res = []
    for name, on, logs, x, ms in points():
        p = Fixed(labels, on, logs)
        rows = [one(p, s, x, ms) for s in range(int(draws))]
        y = np.median([r["years, p to nu K, nu pi"] for r in rows], 0)
        o = {"point": name, "m_S": ms, "median years, p to nu K": float(f"{y[0]:.2g}"), "least m_S for that channel, GeV": float(f"{ms * (BOUND / y[0]) ** 0.25:.2g}"),
             "median life of the scalar X, s": float(f"{np.median([r['life of the scalar X, s'] for r in rows]):.2g}")}
        res.append(o)
        print(o, flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
