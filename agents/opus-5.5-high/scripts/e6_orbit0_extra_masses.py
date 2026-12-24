"""Orbit 0: can the vevs of the up-type Yukawa of #826 give mass to the extra matter? (R6405-R6407)

Labels of the 56 multiplets from e6_orbit5_labels.states(0). Reading of #826: colour C, weak B,
family A, Y below (Y(e^c) = 1). Background fields: the 65 neutral components (multiplet, family
weight, T8 of the weak factor). A mass A B V^n needs zero U(1)^8, family weight and weak T8, and
sector 0 mod 6, R3 = 1 mod 3, R6 = 4 mod 6 (R3 and R6 of e6_orbit5_labels.py). R6 holds only at the
rational point; "S" drops it (generic plane-3 torus). These conditions are necessary, so "never" is
strict and an order is a lower bound.
Method 1: `order`, an integer programme for the fewest vevs, n_i >= 0.
Method 2: `lattice`, exact Smith/Hermite membership in the integer lattice spanned by the vevs.
For a D-flat support both give the same yes or no, since the D relation makes any completion
nonnegative.
`search`: D-flat supports with one pair of vevs of the top where octets and triplets get a mass and
no neutral field has an F source of the same or a lower order. Cuts remove the sources found.
Run: PYTHONPATH="src;agents/opus-5.5-high/scripts" python FILE [labels.pkl]
"""

import json
import pickle
import sys
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import e6_orbit5_labels as lab
import e6_orbit_embeddings as em
import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, milp

Y = [Fr(x) for x in ("0 0 1/6 1/3 -2/3 2/3 -1 -1 1 -1 1").split()]
OUT = Path(__file__).resolve().parents[1] / "data" / "e6_orbit0_extra_masses.json"
CAP = 24
TOP = {"I": ((30, (-1, 0)), (53, (2, -1))), "II": ((30, (-1, 0)), (15, (2, -1)))}
RANK3 = ((30, (-1, 0)), (31, (0, 1)), (35, (-1, 0)))
SUPPORTS = {
    "rank 3, 53": (*RANK3, (53, (2, -1))), "rank 3, 15": (*RANK3, (15, (2, -1))),
    "rank 3, 53 + weak 54": (*RANK3, (53, (2, -1)), (54, (0, 0))),
    "rank 3, 15 + weak 16": (*RANK3, (15, (2, -1)), (16, (0, 0))),
    "rank 7": tuple(zip((10, 11, 27, 29, 30, 31, 32, 33, 35, 53, 54),
                        ((0, 0), (0, 0), (0, 1), (0, 1), (-1, 0), (0, 1), (-1, 0), (1, -1),
                         (-1, 0), (2, -1), (0, 0)), strict=True))}


class Model:
    def __init__(self, mult):
        self.m, self.comp = mult, {}
        for i, x in enumerate(mult):
            dyn = [tuple(x["dynkin"][j:j + 2]) for j in (0, 2, 4)]
            u = [Fr(t) for t in x["u1"]]
            for a, b, c in product(*(em.su3_weights(*d) for d in dyn)):
                q = (*a, b[0] + 2 * b[1], *u)
                y = sum(s * t for s, t in zip(q, Y, strict=True))
                self.comp.setdefault((c, b[0], y), {})[i, a, q[2]] = q
        full = {k: v for k, v in self.comp[(0, 0), 0, 0].items()}
        self.vev = [(i, a) for i, a, t in full if self.is_singlet(i, a, t)]
        self.q = {(i, a): q for (i, a, t), q in full.items() if (i, a) in set(self.vev)}

    def is_singlet(self, i, a, t):
        c, w = self.m[i]["dynkin"][4:], tuple(self.m[i]["dynkin"][2:4])
        weights = em.su3_weights(*w)
        b1 = Fr(t, 2)
        n = weights.get((0, int(b1)), 0) if b1.denominator == 1 else 0
        # singlets of SU(2): zero weights minus weights with Dynkin label 2 and the same T8
        up = sum(k for (x, y), k in weights.items() if x == 2 and x + 2 * y == t)
        return tuple(c) == (0, 0) and n - up > 0

    def lab(self, i, point):
        x = self.m[i]
        return [x["sector"], x["R3"], *([x["R6"]] if point else [])]

    def rhs(self, off, point):
        """off: [(multiplet, charge)]"""
        q = [-6 * sum(c[k] for _, c in off) for k in range(11)]
        t = [0, 1, 4][:2 + point]
        for i, _ in off:
            t = [a - b for a, b in zip(t, self.lab(i, point), strict=True)]
        return [int(v) for v in q] + t

    def matrix(self, on, point):
        cols = [[int(6 * v) for v in self.q[x]] + self.lab(x[0], point) for x in on]
        return np.array(cols).T

    def order(self, on, off, point=True):
        a = self.matrix(on, point)
        n, mod = len(on), [6, 3, 6][:2 + point]
        slack = np.zeros((a.shape[0], len(mod)))
        slack[-len(mod):] = np.diag(mod)
        r = np.array(self.rhs(off, point), float)
        s = milp(np.r_[np.ones(n), np.zeros(len(mod))], integrality=np.ones(n + len(mod)),
                 constraints=LinearConstraint(np.c_[a, slack], r, r),
                 bounds=Bounds(np.r_[np.zeros(n), np.full(len(mod), -200)],
                               np.r_[np.full(n, CAP), np.full(len(mod), 200)]))
        if s.x is None:
            return None, ()
        k = np.round(s.x).astype(int)
        assert (a @ k[:n] + slack @ k[n:] == r).all()
        return int(k[:n].sum()), tuple(j for j in range(n) if k[j])

    def lattice(self, on, off, point=True):
        a = sp.Matrix(self.matrix(on, point).tolist())
        mod = [6, 3, 6][:2 + point]
        slack = sp.zeros(a.rows, len(mod))
        slack[-len(mod):, :] = sp.diag(*mod)
        rows = [[int(v) for v in a.row_join(slack)[:, j]] for j in range(len(on) + len(mod))]
        h, _, r = lab.fa._int_row_reduce(rows)
        v = self.rhs(off, point)
        for row in h[:r]:
            j = next(j for j, t in enumerate(row) if t)
            if v[j] % row[j]:
                return False
            f = v[j] // row[j]
            v = [s - f * t for s, t in zip(v, row, strict=True)]
        return not any(v)

    def flat(self, on):
        a = np.array([[int(6 * v) for v in self.q[x]] for x in on], float).T
        ch = [j for j in range(len(on)) if a[:, j].any()]
        s = milp(np.ones(len(ch)), constraints=LinearConstraint(a[:, ch], 0, 0),
                 integrality=np.ones(len(ch)), bounds=Bounds(1, 50))
        return None if s.x is None else [round(v) for v in s.x]

    def pairs(self):
        """{type: [(A, B)]} with A, B = (multiplet, charge); one weight and its opposite."""
        c = self.comp

        def get(colour, t3, y):
            return [(i, q) for (i, _, _), q in c.get((colour, t3, Fr(y)), {}).items()]
        out = {"octets": (get((1, 1), 0, 0), get((-1, -1), 0, 0)),
               "triplets": (get((0, 0), 2, 0), get((0, 0), -2, 0)),
               "e pairs": (get((0, 0), 0, 1), get((0, 0), 0, -1))}
        # drop the T3 = 0 members of weak triplets or doublets: none has |Y| = 1
        return out


def matching(grid):
    """(largest matching using entries of order <= n, for each n that raises it)"""
    out, best = {}, 0
    for n in sorted({v for r in grid for v in r if v is not None}):
        x = sp.Matrix([[sp.prime(1 + 9 * i + j) if v is not None and v <= n else 0
                        for j, v in enumerate(r)] for i, r in enumerate(grid)])
        if x.rank() > best:
            best = x.rank()
            out[n] = best
    return out, (len(grid), len(grid[0]))


def analyse(mo, on, point):
    out = {"D": mo.flat(on)}
    assert out["D"]
    for name, (a, b) in mo.pairs().items():
        grid = [[mo.order(on, (x, y), point)[0] for y in b] for x in a]
        assert all((g is not None) == mo.lattice(on, (x, y), point)
                   for r, x in zip(grid, a, strict=True) for g, y in zip(r, b, strict=True))
        out[name] = matching(grid)
    src = {x: mo.order(on, ((x[0], mo.q[x]),), point)[0] for x in mo.vev}
    out["F"] = sorted((n, *x) for x, n in src.items() if n is not None)[:4]
    return out


def search(mo, top, point, rounds=400, ratio=20):
    """Smallest n for which some support gives the octets a mass at order n without F source <= n."""
    v, n = mo.vev, len(mo.vev)
    mod = [6, 3, 6][:2 + point]
    a = mo.matrix(v, point)
    rows, m = a.shape[0], len(mod)
    slack = np.zeros((rows, m))
    slack[-m:] = np.diag(mod)
    charge = a[:11].astype(float)
    # variables: n_i (monomial), z_i (on), w_i (|vev|^2), slacks
    octs = [x for x in product(*mo.pairs()["octets"])]
    best, log = None, []
    for off in octs:
        cuts = []
        r = np.array(mo.rhs(off, point), float)
        for step in range(rounds):
            size, i1, z0 = 3 * n + m, np.eye(n), np.zeros((n, n))
            cons = [LinearConstraint(np.c_[a, np.zeros((rows, 2 * n)), slack], r, r),
                    LinearConstraint(np.c_[np.zeros((11, 2 * n)), charge, np.zeros((11, m))], 0, 0),
                    LinearConstraint(np.c_[i1, -CAP * i1, z0, np.zeros((n, m))], -np.inf, 0),
                    LinearConstraint(np.c_[z0, i1, -i1, np.zeros((n, m))], -np.inf, 0),
                    LinearConstraint(np.c_[z0, -ratio * i1, i1, np.zeros((n, m))], -np.inf, 0)]
            for order, cut in cuts:
                # cut: the source uses these fields; it is harmless if its order exceeds n
                row = np.zeros(size)
                row[[n + j for j in cut]] = CAP * 3
                row[:n] = 1
                cons.append(LinearConstraint(row[None], -np.inf,
                                             CAP * 3 * len(cut) - .5 if order is None
                                             else CAP * 3 * len(cut) + order - 1))
                if order is not None:        # either one field is off, or n < order
                    pass
            lo, hi = np.zeros(size), np.r_[np.full(n, CAP), np.ones(n), np.full(n, ratio),
                                           np.full(m, 200)]
            lo[-m:] = -200
            for x in top:
                lo[n + v.index(x)] = 1
            s = milp(np.r_[np.ones(n), 1e-3 * np.ones(n), np.zeros(n + m)], constraints=cons,
                     integrality=np.r_[np.ones(2 * n), np.zeros(n), np.ones(m)],
                     bounds=Bounds(lo, hi), options={"time_limit": 60})
            if s.x is None:
                log.append((off[0][0], off[1][0], step, int(s.status), None))
                break
            k = int(round(s.x[:n].sum()))
            on = [v[j] for j in range(n) if s.x[n + j] > .5]
            new = []
            for x in v:
                o, used = mo.order(on, ((x[0], mo.q[x]),), point)
                if o is not None and o <= k:
                    new.append((o, tuple(v.index(on[j]) for j in used)))
            if not new:
                log.append((off[0][0], off[1][0], step, 0, k))
                if best is None or k < best[0]:
                    best = (k, off[0][0], off[1][0], on)
                break
            cuts += list(dict.fromkeys(new))
        else:
            log.append((off[0][0], off[1][0], rounds, "rounds", None))
        print("     ", log[-1], flush=True)
    return best, log


def main(path=None):
    mult = pickle.loads(Path(path).read_bytes())[2] if path else lab.multiplets(lab.states(0)[1])
    mo, out = Model(mult), {}
    assert len(mo.vev) == 65
    print({k: [[i for i, _ in s] for s in v] for k, v in mo.pairs().items()})
    for point in (True, False):
        for name, on in SUPPORTS.items():
            r = analyse(mo, list(on), point)
            out[f"{name}, {'rational point' if point else 'S'}"] = r
            print("rational" if point else "S", "|", name, r, flush=True)
        on = mo.vev
        print("all neutral components on (no D or F condition):",
              {k: matching([[mo.order(on, (x, y), point)[0] for y in b] for x in a])
               for k, (a, b) in mo.pairs().items()}, "W:", mo.order(on, (), point)[0], flush=True)
    for point in (True, False):
        for t, top in TOP.items():
            best, log = search(mo, top, point)
            out[f"search {t} {point}"] = [best, log]
            print("search", t, "rational" if point else "S", best, flush=True)
            if best:
                r = analyse(mo, best[3], point)
                out[f"search {t} {point} orders"] = r
                print("   ", r, flush=True)
    OUT.write_text(json.dumps(out, default=str) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
