# ruff: noqa: E501
"""What the isometries of det192_filters_mirror.py do to colour, weak, Y, the anomalous trace and the
characters kept in the masses file (on the gauge roots only; field phases are not computed).
Run: PYTHONPATH=<repo>/src:. python FILE DIR MIRROR.jsonl MASSES.jsonl
"""

import json
import pickle
import sys
from pathlib import Path

import det192_filters_fields as ff
import det192_filters_scan as fs
import det192_tests_rules as ru
import index_audit_y as iy
import numpy as np

EPS = 1e-5


def matrix(gi):
    lift = iy.Hit.lift
    b = (lift.big @ lift.proj22) * iy.FLAT
    g = np.linalg.solve(b, np.array(gi) @ b).T
    assert np.abs(g @ g.T - np.eye(22)).max() < EPS
    return g


def move(g, h, a, c):
    return "fixed" if np.abs(g @ h[a] - h[a]).max() < EPS else (
        "exchanged" if np.abs(g @ h[a] - h[c]).max() < EPS else "other")


if __name__ == "__main__":
    d, mirror, masses = sys.argv[1:4]
    right, es = ru.Right(), ff.entries()
    kept = {z["entry"]: z for z in map(json.loads, open(masses))}
    for r in map(json.loads, open(mirror)):
        i = r["entry"]
        if not r["g"]:
            continue
        f = ff.fields(right, es[i])
        g, out = matrix(r["g"][0]), []
        order = next(n for n in range(1, 50)
                     if np.abs(np.linalg.matrix_power(g, n) - np.eye(22)).max() < EPS)
        if i in kept:
            gr = fs.Group(pickle.load((Path(d) / f"{i}.pkl").open("rb")))
            im = [int(np.abs(f.roots - g @ x).max(1).argmin()) for x in f.roots]
            lab = np.array([gr.to([*map(int, x), *[0] * 9]) for x in gr.rec["roots"]], dtype=object)
            for c in kept[i]["characters"]:
                same = True
                for p, on, chi in c["chi"]:
                    q = np.array([int(a) % p for a in lab[:, on] @ np.array(chi, dtype=object)])
                    same &= bool((q == q[im]).all())
                if c["chi"]:
                    out.append([c["class"], same])
        print(json.dumps({"entry": i, "name": r["name"], "order": order,
                          "colour": move(g, f.halves, 0, 2), "weak": move(g, f.halves, 4, 5),
                          "Y fixed": bool(np.abs(g @ f.y - f.y).max() < EPS),
                          "trace fixed": bool(np.abs(g @ f.trace - f.trace).max() < 1e-4),
                          "reversed directions": int(round((22 - np.trace(g)) / 2)),
                          "characters kept": out}), flush=True)
