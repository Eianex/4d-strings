# ruff: noqa: E501, E741
r"""Which right turns of D = 6 can be free of tachyons, for all left lattices at once: linear programs on the exact relations of origin24_modular  (task origin-24).

Unknown: the vector-valued modular form that counts the left vectors by coset; its coefficients are >= 0 (used up to norm about 12) and only the zero vector has norm 0.
The minimum of a count is a bound valid for every string of the class (floating point: no exact certificate was made).   Run: python FILE [NAME]
"""
import sys

import numpy as np
from origin24_modular import CLASSES, Class
from scipy.optimize import linprog


class Program:
    def __init__(self, name, C=None, J=9, use=7):
        self.C = C = C or Class(name)
        F, e = C.forms((26 - C.D) // 2, False, J)
        F = F * C.size[None, :, None]                                  # numbers in the whole block
        self.F, d = F, len(F)
        self.d = d
        self.eqA, self.eqb, rows = [], [], []
        z = C.col[C.zero]
        self.norm = {(b, j): 2 * (e[b] + j) for b in range(C.nb) for j in range(use)}
        self.tach, self.mass, self.at = np.zeros(d), {}, {}
        for (b, j), n in self.norm.items():
            v = F[:, b, j]
            if n < 1e-6:
                self.eqA.append(v)
                self.eqb.append(float(b == z))
                continue
            rows.append(v)
            for nr, kind in C.cont[C.first[b]]:
                if abs(nr + 1 - n) < 1e-5:
                    if nr < 1 - 1e-5:
                        assert kind == "S"
                        self.tach = self.tach + v
                    else:
                        k = C.cb[b][0], kind
                        self.mass[k] = self.mass.get(k, 0) + v
                        self.at.setdefault(k, []).append((b, j))
        self.rows = np.array(rows)

    def total(self, kind, sec=None):
        return sum((v for (s, k), v in self.mass.items() if k == kind and (sec is None or s in sec)), np.zeros(self.d))

    def solve(self, cost, zero=()):
        """min cost.x with every combination in zero = 0: (value, x) or None if there is no solution."""
        A, b = np.array(self.eqA + list(zero)), np.r_[self.eqb, np.zeros(len(zero))]
        s, r = 1 / np.maximum(np.abs(A).max(1), 1e-300), 1 / np.abs(self.rows).max(1)
        k = np.abs(A).max(1) > 1e-9
        x = linprog(cost, A_ub=-self.rows * r[:, None], b_ub=np.zeros(len(r)), A_eq=(A * s[:, None])[k], b_eq=(b * s)[k], bounds=(None, None), method="highs")
        return (x.fun, x.x) if x.status == 0 else None if x.status == 2 else (-np.inf, None) if x.status == 3 else x.message


if __name__ == "__main__":
    for name in sys.argv[1:] or CLASSES:
        P = Program(name)
        r = P.solve(P.tach)
        print(name, "| forms", P.d, "| least number of tachyons", None if r is None else round(r[0], 3), flush=True)
        if P.solve(0 * P.tach, [P.tach]) is None:
            continue
        U = P.total("S", {(0, 0), (0,)})
        r = P.solve(U, [P.tach])
        print("   without tachyons: possible; least number of charged untwisted scalars", round(r[0], 3))
        Z = [P.tach] + [U] * (r[0] < 1e-6)
        for sec in sorted({s for s, _ in P.mass}):
            print("   sector", sec, {k: [round(abs(x[0]), 2) for x in (P.solve(z * P.mass[sec, k], Z) for z in (1, -1))] for s, k in P.mass if s == sec}, flush=True)
