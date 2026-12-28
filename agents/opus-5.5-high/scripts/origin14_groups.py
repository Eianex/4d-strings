# ruff: noqa: E501
"""Gauge factors and net matter of the three tachyon-free strings of origin14_four (task origin-14).

For every simple factor: (roots, rank) and Counter{(norm of the weight, net multiplicity): weights}, all sectors together; then the same for sector 0 alone.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
from collections import Counter

import numpy as np
import origin14_four as o

SHIFTS = ([-2, -1, -1, -1, -1, 0, 0, 0, -3, -1, -1, -1, 0, 0, 0, 0], [-2, -1, -1, -1, -1, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0], [-2, -1, -1, 0, 0, 0, 0, 0, -3, -1, -1, -1, -1, -1, 0, 0])


def factors(r):
    link, lab, n = np.abs(r @ r.T) > 0.1, -np.ones(len(r), int), 0
    for i in range(len(r)):
        if lab[i] < 0:
            todo, lab[i] = [i], n
            while todo:
                for k in np.nonzero(link[todo.pop()] & (lab < 0))[0]:
                    lab[k] = n
                    todo.append(k)
            n += 1
    return [r[lab == c] for c in range(n)]


def net(ms, f):
    b = np.linalg.svd(f, full_matrices=False)[2][:np.linalg.matrix_rank(f)]
    c = Counter()
    for p, m in ms:
        for x in p @ b.T:
            c[tuple(np.round(x, 3) + 0.0)] += m
    d = {x: v - c.get(tuple(-np.array(x) + 0.0), 0) for x, v in c.items()}
    return dict(Counter((round(float(np.dot(x, x)), 2), v) for x, v in d.items() if v > 0))


if __name__ == "__main__":
    for s in SHIFTS:
        v = np.array(s) / 4
        _, r, d = o.model(v[:8], v[8:])
        print("4V =", s, "tachyons", d["tachyons"])
        for f in factors(r):
            print("  factor", (len(f), int(np.linalg.matrix_rank(f))), "net:", net(o.matter(d, -1, 1), f), "sector 0:", net([(d["sector 0"], 4)], f), "sector 2:", net([(d["sector 2"], 4)], f), "sector 1:", net([(d["sector 1"], -64)], f))
