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
no neutral field has an F source of the same or a lower order (``replaceable`` first removes the
fields for which this is impossible). Cuts remove the sources found.
Run: PYTHONPATH="src;agents/opus-5.5-high/scripts" python FILE [labels.pkl] [--controls]
"""

import json
import pickle
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations_with_replacement, product
from pathlib import Path

import e6_orbit5_labels as lab
import e6_orbit_embeddings as em
import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix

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
        return {"octets": (get((1, 1), 0, 0), get((-1, -1), 0, 0)),
               "triplets": (get((0, 0), 2, 0), get((0, 0), -2, 0)),
               "e pairs": (get((0, 0), 0, 1), get((0, 0), 0, -1))}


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


def replaceable(mo):
    """Fields that no octet mass monomial may contain if there is to be no F source of lower order.

    Rational point, mass 8_17 8_55 V^n: if x in V^n has a partner x' of equal charge, R3 and R6 with
    the sector moved by 3, then (V^n / x) x' has the labels of W: x' has an F source of order n - 1.
    The masses 17 17 and 55 55 have the labels of W themselves, so V^n / x is a source for x. On S
    (no R6) V^n times the modulus 14 or the neutral 47 is a source of order n for that field.
    """
    def key(x, ds):
        k, r3, r6 = mo.lab(x[0], True)
        return mo.q[x], (k + ds) % 6, r3, r6
    have = {key(x, 0) for x in mo.vev}
    return [x for x in mo.vev if key(x, 3) in have]


def small_sources(mo, top=4):
    """Minimal supports of the F sources of order <= top (rational point), by plain enumeration."""
    q = np.array([[int(6 * t) for t in mo.q[x]] + mo.lab(x[0], True) for x in mo.vev])
    out, n = [], len(q)
    bad = {(*(-q[i, :11]), -q[i, 11] % 6, (1 - q[i, 12]) % 3, (4 - q[i, 13]) % 6) for i in range(n)}
    code = np.random.default_rng(1).integers(-2**40, 2**40, 11)
    sig = np.array(sorted({int(np.dot(b[:11], code)) for b in bad}))
    for k in range(1, top + 1):
        c = np.array(list(combinations_with_replacement(range(n), k)), np.int8)
        for part in np.array_split(c, len(c) // 50000 + 1):
            tot = q[part].sum(1)
            for j in np.flatnonzero(np.isin(tot[:, :11] @ code, sig)):
                t = tot[j]
                if (*t[:11], t[11] % 6, t[12] % 3, t[13] % 6) in bad:
                    u = frozenset(part[j].tolist())
                    if not any(o <= u for o in out):
                        out.append(u)
    return out


def search(mo, top, seconds=2400, degree=12, ratio=20):
    """Smallest n <= degree for which a D-flat support with ``top`` on allows 8_17 8_55 V^n and no
    neutral component has an F source of order <= n. Returns (status, n, support, cuts)."""
    v, n, start = mo.vev, len(mo.vev), time.time()
    off = (mo.pairs()["octets"][0][0], mo.pairs()["octets"][1][1])
    assert (off[0][0], off[1][0]) == (17, 55)
    rest = [j for j, x in enumerate(v) if x not in set(replaceable(mo))]
    k, a = len(rest), mo.matrix(v, True)
    least = mo.order([v[j] for j in rest], off)[0]
    fixed = small_sources(mo, min(4, least - 1))
    print("   candidates", k, "least order", least, "small sources", len(fixed), flush=True)
    r = np.array(mo.rhs(off, True), float)
    slack = np.zeros((a.shape[0], 3))
    slack[-3:] = np.diag([6, 3, 6])
    size = k + 2 * n + 3                                    # n_i, z_j (on), |vev|^2, slacks
    one, pick = np.eye(n), np.zeros((k, n))
    pick[np.arange(k), rest] = 1
    zero = np.zeros
    base = [LinearConstraint(np.c_[a[:, rest], zero((len(a), 2 * n)), slack], r, r),
            LinearConstraint(np.c_[zero((11, k + n)), a[:11], zero((11, 3))], 0, 0),
            LinearConstraint(np.c_[np.eye(k), -degree * pick, zero((k, n + 3))], -np.inf, 0),
            LinearConstraint(np.c_[zero((n, k)), one, -one, zero((n, 3))], -np.inf, 0),
            LinearConstraint(np.c_[zero((n, k)), -ratio * one, one, zero((n, 3))], -np.inf, 0),
            LinearConstraint(np.r_[np.ones(k), zero(size - k)][None], least, degree)]
    rows, ups = [], []

    def cut(used, order):
        row = zero(size)
        big = 1 if order is None else degree
        row[[k + j for j in used]] = big
        if order is not None:
            row[:k] = 1
        rows.append(row)
        ups.append(len(used) - 1 if order is None else degree * len(used) + order - 1)
    for u in fixed:
        cut(u, None)
    lo, hi = zero(size), np.r_[np.full(k, degree), np.ones(n), np.full(n, ratio), np.full(3, 99)]
    lo[-3:] = -99
    for x in top:
        lo[k + v.index(x)] = 1
    done = set()
    while time.time() - start < seconds:
        s = milp(np.r_[np.ones(k), 1e-3 * np.ones(n), zero(n + 3)], integrality=np.r_[
            np.ones(k + n), zero(n), np.ones(3)], bounds=Bounds(lo, hi), constraints=[
                *base, LinearConstraint(csr_matrix(np.array(rows)), -np.inf, np.array(ups, float))],
            options={"time_limit": max(10, seconds - time.time() + start)})
        if s.x is None:
            return ("infeasible" if s.status == 2 else f"status {s.status}"), None, None, len(rows)
        deg = int(round(s.x[:k].sum()))
        on = [v[j] for j in range(n) if s.x[k + j] > .5]
        new = set()
        for x in v:
            o, used = mo.order(on, ((x[0], mo.q[x]),))
            if o is not None and o <= deg:
                new.add((tuple(v.index(on[j]) for j in used), o))
        print(f"   {time.time() - start:5.0f} s, cuts {len(rows)}, n {deg}, fields {len(on)}, "
              f"sources {len(new)}", flush=True)
        if not new:
            return "found", deg, on, len(rows)
        assert not new <= done
        for used, o in new - done:
            cut(used, None if o <= least else o)
        done |= new
    return "time", None, None, len(rows)


def controls(path):
    """After the fact: a larger degree with the top on, and no demand on the top at all."""
    mo = Model(pickle.loads(Path(path).read_bytes())[2])
    for t, top in TOP.items():
        print("degree 20,", t, search(mo, top, 540, 20), flush=True)
    best = search(mo, (), 540)
    print("no top demanded:", best, flush=True)
    if best[2]:
        print(analyse(mo, best[2], True))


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
    for t, top in TOP.items():
        best = search(mo, top)
        out[f"search {t}"] = best
        print("search", t, best, flush=True)
        if best[2]:
            out[f"search {t} orders"] = r = analyse(mo, best[2], True)
            print("   ", r, flush=True)
    OUT.write_text(json.dumps(out, default=str) + "\n")


if __name__ == "__main__":
    (controls if "--controls" in sys.argv else main)(*[x for x in sys.argv[1:] if x[0] != "-"])
