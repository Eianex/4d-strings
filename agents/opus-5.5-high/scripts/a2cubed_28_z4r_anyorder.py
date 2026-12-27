# ruff: noqa: E501
r"""No gamma of any finite order (or continuous family) gives content 28 the Z4^R of the MSSM with all extra pairs massive.

Exact search over matchings, no order fixed. Unknown: a character of (labels) / (SU(3) x SU(2) roots), times g0. Every
condition (sum of phases = phase of W) is a linear equation r.x = v mod 1 with an integer row r. A system is solvable iff the echelon form over
the integers has no row 0 = v with v not 0 mod 1. Conditions: up matrix (three Q equal and three u equal, or any of the six
matchings with the H_u of the cubic top), sextet, weak triplet, every D with some d, every E with some e, every H except H_u
with some L. Hypercharge is not fixed: all rows are neutral. Branch on the field with the fewest consistent partners.
Prints the solutions found (a coset of characters each) and what the leftover L do with H_u.
Run: python FILE LAB.pkl equal|free [SKIP]     SKIP = number of extra pairs per type that may stay light (default 0)
"""

import itertools
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_28_z4r_gamma as gm
import numpy as np


class System:
    """Echelon form over Z of rows with values mod 1 (values kept in units 1/12 x unknown denominators: Fractions)."""

    __slots__ = ("rows",)

    def __init__(self, rows=()):
        self.rows = list(rows)                                  # [(pivot, tuple row, Fraction)]

    def add(self, r, v):
        """New system, or None if inconsistent; the same object if the equation already holds."""
        r, v, rows, new = list(r), v, self.rows, None
        out = None
        k = 0
        while True:
            piv = next((i for i in range(k, len(r)) if r[i]), None)
            if piv is None:
                if v % 1:
                    return None
                return System(out) if out is not None else self
            pos = next((j for j, x in enumerate(out if out is not None else rows) if x[0] == piv), None)
            if pos is None:
                out = list(rows) if out is None else out
                out.append((piv, tuple(r), v % 1))
                out.sort()
                return System(out)
            cur = (out if out is not None else rows)[pos]
            a, b = cur[1][piv], r[piv]
            if b % a == 0:
                q = b // a
                r = [x - q * y for x, y in zip(r, cur[1], strict=True)]
                v = v - q * cur[2]
            else:                                              # gcd step: replaces the pivot row
                out = list(rows) if out is None else out
                s, w = list(cur[1]), cur[2]
                while r[piv]:
                    q = s[piv] // r[piv]
                    s, r = r, [x - q * y for x, y in zip(s, r, strict=True)]
                    w, v = v, w - q * v
                out[pos] = (piv, tuple(s), w % 1)
            k = piv + 1
        return new


def main(lab, mode, skip="0"):
    skip = int(skip)
    G = gm.Group(lab)
    R, h = G.R, G.rep[G.top[2]]
    nt = len(G.tm)
    f = np.hstack([G.free[:, 1:], G.tor]).astype(int).tolist()
    eta = [Fr(int(e), 4) for e in G.eta]

    W = len(f) - 1

    def eq(plus, minus=(W,)):
        r = [sum(f[i][k] for i in plus) - sum(f[i][k] for i in minus) for k in range(len(f[0]))]
        return r, (sum(eta[i] for i in minus) - sum(eta[i] for i in plus)) % 1

    base = System()
    for k, m in enumerate(G.tm):
        r = [0] * len(f[0])
        r[len(f[0]) - nt + k] = m                              # torsion
        base = base.add(r, Fr(0))
    # W is left free: 1/2 times any cube root of 1
    base = base.add(*eq((R["W3"][0],) * 2)).add(*eq((R["six"][0], R["sixb"][0])))
    if mode == "equal":
        starts = [base]
        for a in "Qu":
            for i in (1, 2):
                starts = [s.add(*eq((R[a][0],), (R[a][i],))) for s in starts]
    else:
        starts = []
        for p in itertools.permutations(range(3)):
            s = base
            for i in range(3):
                s = s and s.add(*eq((R["Q"][i], R["u"][p[i]], h)))
            starts.append(s)
    print("starts that are consistent:", sum(s is not None for s in starts), "rank", [len(s.rows) for s in starts if s])
    sides = {"D": ("D", "d"), "E": ("E", "e"), "H": ("H", "L")}
    need = {k: [i for i in R[a] if i != h] for k, (a, _) in sides.items()}
    eqs = {(i, j): eq((i, j)) for k, (_, b) in sides.items() for i in need[k] for j in R[b]}
    label = {i: (tuple(f[i]), eta[i]) for i in range(len(f))}
    nodes, t0 = Counter(), time.time()
    sols = {}

    def walk(s, left, free, light):
        nodes["nodes"] += 1
        if nodes["nodes"] % 20000 == 0:
            print("   ", dict(nodes), "solutions", len(sols), round(time.time() - t0), "s", flush=True)
        todo = [(k, i) for k in left for i in left[k]]
        if not todo:
            key = tuple(s.rows)
            sols.setdefault(key, (s, {k: tuple(v) for k, v in free.items()}, tuple(light)))
            return
        best = None
        seen = set()
        for k, i in todo:
            if (k, label[i]) in seen:
                continue
            seen.add((k, label[i]))
            opts, had, sure = [], set(), False
            for j in free[k]:
                if label[j] in had:
                    continue
                had.add(label[j])
                z = s.add(*eqs[i, j])
                if z is s:
                    sure = True
                    opts = [(j, z)]
                    break
                if z is not None:
                    opts.append((j, z))
            if sure and not skip:                               # equal phases already forced: pair them, no choice lost
                best = 1, k, i, opts
                break
            if best is None or len(opts) < best[0]:
                best = len(opts), k, i, opts
                if not opts:
                    break
        _, k, i, opts = best
        rest = {a: [x for x in v if x != i] if a == k else v for a, v in left.items()}
        for j, z in opts:
            walk(z, rest, {a: [x for x in v if x != j] if a == k else v for a, v in free.items()}, light)
        if skip and sum(a == k for a, _ in light) < skip:
            walk(s, rest, free, [*light, (k, i)])

    for s in starts:
        if s:
            walk(s, need, {k: list(R[b]) for k, (_, b) in sides.items()}, [])
    print("finished", mode, dict(nodes), "cosets of solutions", len(sols), round(time.time() - t0), "s")
    out = Counter()
    for s, free, light in sols.values():
        mu = [s.add(*eq((h, j))) is s for j in free["H"]]
        out["free directions", len(f[0]) - len(s.rows), "leftover L that pair with H_u always", sum(mu), "light", len(light)] += 1
    for k, v in sorted(out.items()):
        print(v, *k)


if __name__ == "__main__":
    main(*sys.argv[1:])
