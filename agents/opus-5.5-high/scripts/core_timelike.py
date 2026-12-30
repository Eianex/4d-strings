"""core-timelike: which surface symmetries can remove the negative norms of time?

Part 1. Covariant Fock space of one side, momentum on the mass shell. For each choice of fields and
constraints it counts the physical states (killed by the positive modes) of negative norm.
Part 2. Two copies of the spin partners: the squares of the two supercurrents differ.
Part 3. Exact arithmetic for a general list of constraints: cost a, content 24a and the room 2 - 2a
left for the own spin.

Run: OPENBLAS_NUM_THREADS=1 python agents/opus-5.5-high/scripts/core_timelike.py
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement

import numpy as np

H = F(1, 2)
TOL = 1e-8


class Side:
    """Free fields: signs of the bosons, signs of the fermions, momentum of the bosons."""

    def __init__(self, bos, fer, a, currents):
        self.bos, self.fer, self.a, self.currents = bos, fer, a, currents
        self.p = [0.0] * len(bos)

    def shell(self, n):
        """p^2 = 2(a - n), rest frame when massive."""
        p2 = float(2 * (self.a - n))
        self.p = [0.0] * len(self.bos)
        if p2 < 0:
            self.p[0] = (-p2) ** 0.5
        elif p2 == 0:
            self.p[0] = self.p[1] = 1.0
        else:
            self.p[1] = p2**0.5

    def alpha(self, v, i, n):
        out = {}
        for (b, f), x in v.items():
            if n == 0:
                if self.p[i]:
                    out[b, f] = out.get((b, f), 0) + x * self.p[i]
            elif n < 0:
                k = (tuple(sorted((*b, (i, -n)))), f)
                out[k] = out.get(k, 0) + x
            elif (i, n) in b:
                m, lst = b.count((i, n)), list(b)
                lst.remove((i, n))
                k = (tuple(lst), f)
                out[k] = out.get(k, 0) + x * m * n * self.bos[i]
        return out

    def psi(self, v, i, r):
        out, key = {}, (i, abs(r))
        for (b, f), x in v.items():
            if (r < 0) == (key in f):
                continue
            s = sum(1 for k in f if k < key)
            new = tuple(sorted((*f, key))) if r < 0 else tuple(k for k in f if k != key)
            y = x * (-1) ** s * (1 if r < 0 else self.fer[i])
            out[b, new] = out.get((b, new), 0) + y
        return out

    def L(self, v, n, top):
        """L_n, n > 0, on states of level at most top."""
        out = {}
        for i, s in enumerate(self.bos):
            for m in range(n - int(top) - 1, int(top) + 2):
                lo, hi = sorted((m, n - m))
                acc(out, self.alpha(self.alpha(v, i, hi), i, lo), s / 2)
        for i, s in enumerate(self.fer):
            for j in range(-2 * int(top) - 3, 2 * int(top) + 4, 2):
                r = F(j, 2)
                if n - r > r:
                    acc(out, self.psi(self.psi(v, i, n - r), i, r), s * float(n / 2 - r))
        return out

    def G(self, v, r, cur, top):
        """cur = (pairs (boson, fermion), cubic terms (fermion, fermion, fermion, coefficient))."""
        out, reach = {}, int(top) + 2
        for i, j in cur[0]:
            for n in range(-reach, reach + 1):
                acc(out, self.alpha(self.psi(v, j, r - n), i, n), self.bos[i])
        halves = [F(j, 2) for j in range(-2 * reach - 1, 2 * reach + 2, 2)]
        for i, j, k, x in cur[1]:
            for s in halves:
                for t in halves:
                    w = v
                    # distinct fermions: any order is the normal order up to a sign
                    for q, m in ((k, r - s - t), (j, t), (i, s)):
                        w = self.psi(w, q, m)
                        if not w:
                            break
                    acc(out, w, x)
        return out

    def basis(self, n):
        modes = [((i, m), F(m)) for i in range(len(self.bos)) for m in range(1, int(n) + 1)]
        ferm = [
            ((i, F(j, 2)), F(j, 2))
            for i in range(len(self.fer))
            for j in range(1, int(2 * n) + 1, 2)
        ]
        out = []
        for nf in range(int(2 * n) + 1):
            for f in combinations(ferm, nf):
                left = n - sum(x[1] for x in f)
                if left < 0 or left.denominator > 1:
                    continue
                for nb in range(int(left) + 1):
                    for b in combinations_with_replacement(modes, nb):
                        if sum(x[1] for x in b) == left:
                            out.append(
                                (tuple(sorted(x[0] for x in b)), tuple(sorted(x[0] for x in f)))
                            )
        return out

    def norm(self, s):
        b, f = s
        x = 1.0
        for i, m in set(b):
            for c in range(1, b.count((i, m)) + 1):
                x *= c * m * self.bos[i]
        for i, _ in f:
            x *= self.fer[i]
        return x

    def count(self, n):
        """(states, physical, negative, null) at level n."""
        self.shell(n)
        base, rows = self.basis(n), {}
        cols = []
        for s in base:
            v, col = {s: 1.0}, {}
            for m in range(1, int(n) + 1):
                for t, x in self.L(v, m, n).items():
                    col["L", m, t] = x
            for c, cur in enumerate(self.currents):
                r = H
                while r <= n:
                    for t, x in self.G(v, r, cur, n).items():
                        col[c, r, t] = x
                    r += 1
            cols.append(col)
            for k in col:
                rows.setdefault(k, len(rows))
        a = np.zeros((max(1, len(rows)), len(base)))
        for j, col in enumerate(cols):
            for k, x in col.items():
                a[rows[k], j] = x
        _, sv, vh = np.linalg.svd(a)
        ker = vh[int((sv > TOL).sum()) :].T
        if ker.shape[1] == 0:
            return len(base), 0, 0, 0
        e = np.linalg.eigvalsh(ker.T @ (np.array([self.norm(s) for s in base])[:, None] * ker))
        return len(base), ker.shape[1], int((e < -TOL).sum()), int((abs(e) <= TOL).sum())


def acc(v, w, x=1.0):
    for s, y in w.items():
        z = v.get(s, 0) + x * y
        if abs(z) > 1e-13:
            v[s] = z
        else:
            v.pop(s, None)
    return v


def adjoint(start):
    """Six fermions chi^{mu nu} of so(1,3) and the cubic term f chi chi chi."""
    pairs = list(combinations(range(4), 2))
    sign = [-1 if 0 in p else 1 for p in pairs]
    cubic = []
    for t in combinations(range(4), 3):  # chi^{ab} chi^{bc} chi^{ca}
        x, y, z = t
        trio = [pairs.index(q) for q in ((x, y), (y, z), (x, z))]
        cubic.append((*(start + q for q in trio), 1.0))
    return sign, cubic


def part1():
    print("PART 1. physical states of one side: level: states / physical / NEGATIVE / null")
    t4, t10, t26 = [-1] + [1] * 3, [-1] + [1] * 9, [-1] + [1] * 25
    g10 = ([(i, i) for i in range(10)], [])
    g4 = ([(i, i) for i in range(4)], [])
    g4b = ([(i, 4 + i) for i in range(4)], [])
    sign, cubic = adjoint(4)
    all_ = [F(0), H, F(1), F(3, 2)]
    cases = [
        ("T; no own spin; 26 positions, a=1", Side(t26, [], F(1), []), [F(0), F(1), F(2)]),
        ("T alone; spin partner, k=1, D=4", Side(t4, t4, H, []), all_),
        ("T and G; k=1; 4 + 6 inner, a=1/2", Side(t10, t10, H, [g10]), all_),
        ("T and G; second copy of partners, k=2, D=4", Side(t4, t4 + t4, H, [g4]), all_),
        (
            "T, G and G2; same fields (does not close)",
            Side(t4, t4 + t4, H, [g4, g4b]),
            all_,
        ),
        (
            "T and G with cubic term; partners of the turns, k=1+2, D=4",
            Side(t4, t4 + sign, H, [(g4[0], cubic)]),
            all_[:3],
        ),
    ]
    for name, side, levels in cases:
        got = [f"{n}: {'/'.join(map(str, side.count(n)))}" for n in levels]
        print(f"   {name}\n      " + "   ".join(got), flush=True)


def part2():
    print("PART 2. squares of the two supercurrents on psi1^2_-1/2 |p> and psi2^2_-1/2 |p>")
    t4 = [-1, 1, 1, 1]
    cur = [([(i, i + 4 * c) for i in range(4)], []) for c in (0, 1)]
    side = Side(t4, t4 + t4, H, cur)
    side.shell(H)
    for c in (0, 1):
        s = ((), ((2 + 4 * c, H),))
        out = []
        for g in cur:
            v = {s: 1.0}
            w = acc(side.G(side.G(v, -H, g, 2), H, g, 2), side.G(side.G(v, H, g, 2), -H, g, 2))
            out.append(round(w.get(s, 0.0), 9))
        print(f"   copy {c + 1}: G1 gives {out[0]}, G2 gives {out[1]}; one energy needs them equal")


def part3():
    print("PART 3. constraints that act freely: cost a, content 24a, room 2-2a for own spin")
    lists = {
        "none beyond T": ([2], []),
        "T, G": ([2], [F(3, 2)]),
        "T, two G, J": ([2, 1], [F(3, 2)] * 2),
        "T, G, weight-1 current + partner 1/2": ([2, 1], [F(3, 2), H]),
        "T, weight 3": ([2, 3], []),
        "T, weight 4": ([2, 4], []),
        "T, G, 5/2, 3": ([2, 3], [F(3, 2), F(5, 2)]),
        "T, weight 5/2": ([2], [F(5, 2)]),
        "T, three G": ([2, 1, 1, 1], [F(3, 2)] * 3 + [H]),
    }
    for name, (bos, fer) in lists.items():
        bos, fer = [F(h) for h in bos], [F(h) for h in fer]
        a = sum(h * (h - 1) / 2 for h in bos) - sum((2 * h - 1) ** 2 / 8 for h in fer)
        matter = sum(2 * (6 * h * h - 6 * h + 1) for h in bos)
        matter -= sum(2 * (6 * h * h - 6 * h + 1) for h in fer)
        content = matter - 2 * len(bos) - len(fer)
        assert content == 24 * a
        room = 2 - 2 * a
        ok = a > 0 and room >= 0 and (room == 0 or (2 * a - 1) == 0)
        print(
            f"   {name}: total {matter}, a={a}, content={content}, room={room}: "
            + ("fits a graviton" if ok else "no graviton with positive norms")
        )


if __name__ == "__main__":
    part1()
    part2()
    part3()
