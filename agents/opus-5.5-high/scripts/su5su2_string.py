"""The SU(5)_3 x SU(2)_3 strings of the list of 891: fields with exact right momentum, and names.

SU(5) x SU(2) x U(1)_X sits in the diagonal E6 as  27 = 10 + (5b, 2) + 5 + (1, 2).
Names: T 10, t 10b, Q (10, 2), q (10b, 2), P 5, p 5b, D (5, 2), d (5b, 2), E (1, 2), N singlet,
A 24, W (1, 3), Z with hidden colour.  Suffix 0+-: class of the first right plane.
Run: python su5su2_string.py SHIFT T1,T2
"""

import pickle
import sys
from collections import Counter
from pathlib import Path

import four_planes_cycle as cy
import four_planes_cycle_scan as scan
import four_planes_spectrum as sp
import m26_sweep as sw
import numpy as np

CACHE = Path("/tmp/su5su2")
KIND = {(10, 1): "T", (10, 2): "Q", (5, 1): "P", (5, 2): "D", (1, 2): "E", (1, 1): "N"}
KIND |= {(24, 1): "A", (1, 3): "W"}
FIRST = (
    (np.array([1, 0, 0, 0, 0, 0]) / 3, scan.ZERO2, scan.ZERO2),
    (np.zeros(6), scan.ZERO2, scan.ZERO2),
)


def chain(cartan):
    """Nodes of an A_n diagram in order."""
    links = (cartan < 0).sum(1)
    path = [int(np.nonzero(links == 1)[0][0])]
    while len(path) < len(cartan):
        path.append(next(int(j) for j in np.nonzero(cartan[path[-1]] < 0)[0] if j not in path))
    return path


def string(shift, torsion):
    """(algebra, fields, exact cubic terms as triples of names, model)."""
    path = CACHE / f"string{shift}_{torsion[0]}_{torsion[1]}.pkl"
    if path.exists():
        with open(path, "rb") as f:
            return pickle.load(f)
    model = scan.shifts()[shift]
    alg, sec = sp.spectrum(model, cy.table(FIRST), torsion)
    fields = sw.resolve(model, alg, sp.fields(model, alg, sec))
    a, b, h = (
        next(i for i, n in enumerate(alg.names) if n == x)
        for x in ("SU(5)_3", "SU(2)_3", "SU(3)_1")
    )
    count, groups = Counter(), {}
    line = chain(alg.cartan[np.ix_(alg.blocks[a], alg.blocks[a])])
    tens = [f for f in fields if f.dims[a] == 10]
    net = sum(f.dims[b] * (1 if f.labels[a][line[1]] else -1) for f in tens)
    line = line if net > 0 else line[::-1]
    for f in fields:
        dims = f.dims[a], f.dims[b]
        f.five = tuple(f.labels[a][i] for i in line)  # 5 = (1, 0, 0, 0), 10 = (0, 1, 0, 0)
        low = f.five in ((0, 1, 0, 0), (1, 0, 0, 0)) or dims[0] in (1, 24)
        kind = "Z" if f.dims[h] != 1 else KIND[dims] if low else KIND[dims].lower()
        f.visible = dims
        groups.setdefault((kind, f.g, f.h, f.labels, tuple(np.round(f.free, 3))), []).append(f)
    for key, same in groups.items():
        count[key[0]] += 1
        for i, f in enumerate(same):
            c = f.right[0]
            f.name = f"{key[0]}{count[key[0]]}" + (
                "" if len(same) == 1 else "0+-"[c[1]] if c else "abc"[i]
            )
    assert len({f.name for f in fields}) == len(fields)
    _, cubic = sw.cubic(fields, sp.Invariants(alg))
    out = alg, fields, [tuple(fields[i].name for i in t) for t in cubic], model
    CACHE.mkdir(exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump(out, f)
    return out


def main(shift, torsion):
    alg, fields, cubic, model = string(shift, torsion)
    print(
        alg.names, "neutral", alg.neutral, [[np.round(3 * x, 3).tolist() for x in y] for y in model]
    )
    for b in alg.blocks:
        print("simple roots", alg.simple[b].tolist())
    q = np.array([f.free for f in fields])
    print("charge space rank", np.linalg.matrix_rank(q, tol=1e-2))
    for f in sorted(fields, key=lambda f: f.name):
        r = "/".join("." if x is None else ("+" if x[0] > 0 else "-") + str(x[1]) for x in f.right)
        print(
            f"{f.name:5s} {f.g} {f.visible} H{f.h} {r:9s}",
            np.round(np.array(f.free) * 36, 2).tolist(),
        )
    print(len(cubic))
    for t in cubic:
        print("  ", *t)


if __name__ == "__main__":
    main(int(sys.argv[1]), tuple(map(int, sys.argv[2].split(","))))
