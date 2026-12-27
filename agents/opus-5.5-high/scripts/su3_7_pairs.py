# ruff: noqa: E501
"""Lowest degree of every mass term and Yukawa coupling on a support of su3_7_supports.py (task su3-7-vacuum).

All components of all fields in weight components of the 12 Cartan generators, sorted by Standard Model charge (reading CNcNNW).
For a support S each entry of a mass matrix is the lowest degree of an allowed monomial (two charged fields and vevs on S).
Allowed by the rules is necessary, not sufficient.  Rank up to a degree = largest matching of the entries (upper bound of the rank).
Run: python FILE SUPPORTS.jsonl [SECTORS]
"""

import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import su3_7_embed as se
import su3_7_rules as ru
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

DATA = Path(__file__).parent.parent / "data"
EPS3 = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
Y1V, Y3V = (4, -2, -2), (-1, -1, 2)  # 6Y on X1 and X3
MODS = 14  # 7 charges, 6 trialities, sector


def components():
    """[(block, index tuple, 12 -> (7 commutant charges, colour weight, 2 T3, 6 Y))]."""
    out = []
    for name, _, f, n in se.fields():
        for c in range(n):
            nm = f"{name}{c + 1}" if n > 1 else name
            rng = []
            for r in f.values():
                rng.append([(i, j) for i in range(3) for j in range(3) if i != j] + ["h1", "h2"] if r == se.A8 else [0, 1, 2])
            for ix in itertools.product(*rng):
                w = np.zeros((6, 3), int)
                for (fac, r), i in zip(f.items(), ix, strict=True):
                    if r == se.A8:
                        if isinstance(i, tuple):
                            w[fac] += np.array(EPS3[i[0]]) - np.array(EPS3[i[1]])
                    else:
                        w[fac] += (1 if r == se.F3 else -1) * np.array(EPS3[i])
                sub = lambda v: (int(v[0] - v[1]), int(v[1] - v[2]))  # noqa: E731
                tor = (*sub(w[1]), *sub(w[3]), *sub(w[4]), int(w[5][0] + w[5][1] - 2 * w[5][2]))
                col = sub(w[0] - w[2])
                t3 = int(w[5][0] - w[5][1])
                y6 = int(w[3] @ np.array(Y1V) + w[5] @ np.array(Y3V))
                out.append((nm, ix, tor, col, t3, y6))
    return out


def row(nm, tor):
    h = ru.H[ru.kind(nm)]
    q1 = 1 if nm[0] in "EP" or nm == "B1" else 0
    q2 = 2 if nm in ("A", "B2", "B3") else (1 if nm[0] in "CPF" else 0)
    return np.array([*tor, *[ru.LEGS[nm].get(i, 0) for i in range(6)], ru.SECTOR[nm[0]], *[int(6 * x) for x in h], q1, q2], float)


class Pairs:
    def __init__(self):
        self.comp = components()
        self.by = defaultdict(list)
        for k, (_nm, _ix, _tor, col, t3, y6) in enumerate(self.comp):
            self.by[col, t3, y6].append(k)
        self.rows = np.array([row(c[0], c[2]) for c in self.comp])
        # neutral components used as vevs, one per (block, charges): colour singlet part of A
        self.classes = {}
        for key, ks in self.by.items():
            self.classes[key] = sorted({(self.comp[k][0], self.comp[k][2]) for k in ks})

    def types(self, key):
        """Multiplet copies seen through one weight: distinct (block, commutant charges) with multiplicity."""
        out = defaultdict(int)
        for k in self.by[key]:
            out[self.comp[k][0], self.comp[k][2]] += 1
        return out

    def lowest(self, vevs, offs, top=40, time_limit=20):
        """vevs: rows (n x 19) allowed any number of times; offs: rows used once each.  (degree, counts) or None."""
        n = len(vevs)
        m, o = np.array(vevs).reshape(n, 19).T, np.sum(offs, axis=0)
        ns = 12
        a = np.zeros((19, n + ns))
        a[:, :n] = m
        rhs = -o.astype(float)
        for i in range(6):
            a[7 + i, n + i] = -3
        a[13, n + 6] = -6
        for i in range(3):
            a[14 + i, n + 7 + i] = -6
            rhs[14 + i] += 6
        a[17, n + 10] = -3
        rhs[17] += 1
        a[18, n + 11] = -6
        rhs[18] += 4
        up = np.zeros((1, n + ns))
        up[0, n + 10], up[0, n + 7] = 1, -1
        cost = np.concatenate([np.ones(n), np.zeros(ns)])
        r = milp(cost, constraints=[LinearConstraint(a, rhs, rhs), LinearConstraint(up, -np.inf, 0)], integrality=np.ones(n + ns),
                 bounds=Bounds(np.concatenate([np.zeros(n), -200 * np.ones(7), np.zeros(5)]), np.concatenate([top * np.ones(n), 200 * np.ones(ns)])), options={"time_limit": time_limit})
        if r.x is None:
            if r.status != 2:
                raise RuntimeError(r.message)
            return None
        x = np.round(r.x[:n]).astype(int)
        return int(x.sum()) + len(offs), x

    def matrix(self, vevs, a, b, extra=()):
        """Degrees of the entries between the types of two weights (opposite Standard Model charges, minus those of extra fields)."""
        ta, tb = list(self.types(a).items()), list(self.types(b).items())
        out = np.full((len(ta), len(tb)), 99)
        for i, ((na, qa), _) in enumerate(ta):
            for j, ((nb, qb), _) in enumerate(tb):
                r = self.lowest(vevs, [row(na, qa), row(nb, qb), *extra])
                if r:
                    out[i, j] = r[0]
        return ta, tb, out


def matching(m, deg):
    g = csr_matrix((m <= deg).astype(int))
    return int((maximum_bipartite_matching(g, perm_type="column") >= 0).sum())


# one weight of each multiplet with its partner; colour as named by CNcNNW (Q is 3b of Y1)
KEYS = {"Q": ((-1, 0), 1, 1), "u": ((1, 0), 0, -4), "d": ((1, 0), 0, 2), "e": ((0, 0), 0, 6), "L": ((0, 0), 1, -3), "8": ((1, 1), 0, 0), "W": ((0, 0), 2, 0)}


def anti(k):
    return (-k[0][0], -k[0][1]), -k[1], -k[2]


def masses(p, vevs, which="QudeL8W"):
    """{sector: (rows, columns, degrees)}."""
    return {k: p.matrix(vevs, KEYS[k], anti(KEYS[k])) for k in which}


def summary(ms, degs=(3, 4, 5, 6, 7, 8, 40)):
    """Unpaired vector-like pairs at every degree: min(rows, columns) - matching."""
    out = {}
    for k, (_, _, m) in ms.items():
        need = {"Q": 1, "u": 1}.get(k, min(m.shape))
        out[k] = [min(m.shape) - matching(m, d) for d in degs]
        assert need <= min(m.shape)
    return out


def main(path):
    p = Pairs()
    for k, v in KEYS.items():
        print(k, sorted(p.types(v).items()), "||", sorted(p.types(anti(v)).items()))
    if not path:
        return
    neutral = json.loads((DATA / "su3_7_allorders_2.json").read_text())["fields"]
    best = {}
    for line in open(path):
        r = json.loads(line)
        if r["unbroken"] != [12, 1]:
            continue
        key = tuple(r["support"])
        if key in best:
            continue
        vevs = [row(neutral[i][0], neutral[i][1]) for i in key]
        ms = masses(p, vevs)
        best[key] = summary(ms)
        print(len(key), r["blocks"], best[key], flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
