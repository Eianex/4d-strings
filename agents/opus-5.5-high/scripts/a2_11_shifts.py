# ruff: noqa: E501
"""Shifts of the 2.3.6 permutation models (task a2-11-build).

h = v / N with v in I = Gamma^g (g then has order N), classes modulo I* = P_I(Gamma); level matching in
the g sector: N h^2 / 2 integer (the rotation alone has vacuum -1/6 and matches).  A root r of cycle k
leaves an invariant vector in the untwisted sector iff r.h is in Z / k.

  count              all classes for N = 6, 12, 18 and the two lattices, grouped by untwisted algebra
  run RIGHT N KEPT [NUMBER]   engine run of class NUMBER (default 0) among those that keep KEPT roots
                     (three digits), stored in /tmp/a2-11-build/shift_RIGHT_N_KEPT_NUMBER.pkl
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE count | run ...
"""

import itertools
import pickle
import sys
import time
from collections import defaultdict
from fractions import Fraction as Fr

import a2_11_build as ab
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a29 as f29
from strings4d.leech import _int_row_reduce

CASES = {"A": (0, "Z3"), "B": (2, "Z6I-swap")}  # the two lattices (the shift does not see the right twist)
POS = [(1, 0), (0, 1), (1, 1)]


class Shifts:
    def __init__(self, ci, right, n):
        orb = ab.orbifold(ab.all_codes()[ci], right)
        self.n, self.orb = n, orb
        self.G = np.array(orb.I.G)
        self.adj = np.array((n * sp.Matrix(self.G.tolist()).inv()).tolist(), dtype=int)  # n I* in I
        h, _, _ = _int_row_reduce(self.adj.tolist())
        self.H = np.array(h)[:6]
        amb = orb.I.basis * orb.ambient
        self.dyn = []  # r.v for the simple roots of one block of each cycle
        at = 0
        for c in ab.CYCLES[11]:
            self.dyn.append(np.array((amb[:, 2 * at : 2 * at + 2] * ab.A2).tolist(), dtype=int))
            at += c

    def red(self, v):
        v = np.array(v)
        for row in self.H:
            p = np.nonzero(row)[0][0]
            v = v - (v[p] // row[p]) * row
        return tuple(int(x) for x in v)

    def classes(self):
        box = [range(abs(int(self.H[i][i]))) for i in range(6)]
        return sorted({self.red(v) for v in itertools.product(*box)})

    def matched(self, v):
        v = np.array(v)
        return int(v @ self.G @ v) % (2 * self.n) == 0

    def order(self, v):
        """Order of the shift itself modulo I*, and whether g has order exactly n."""
        x, k = np.array(v), 1
        while any(self.red(k * x)):
            k += 1
        return k

    def algebra(self, v):
        """Number of positive roots kept in the cycles 2, 3, 6 (3: SU(3), 1: SU(2) x U(1), 0: U(1)^2)."""
        out = []
        for d, k in zip(self.dyn, ab.CYCLES[11], strict=True):
            a = np.array(v) @ d
            out.append(sum((int(a[0]) * x + int(a[1]) * y) * k % self.n == 0 for x, y in POS))
        return tuple(out)


def run(right, n, kept, number=0):
    """Sectors 0 .. N/2 one by one (the rest are their CPT conjugates), cache cleared in between."""
    t0 = time.time()
    store = pickle.loads((ab.TMP / "shifts.pkl").read_bytes())
    name = "B" if "swap" in right else "A"
    v = store[name, n][tuple(int(x) for x in kept)][number]
    base = ab.orbifold(ab.all_codes()[CASES[name][0]], right)
    assert not any(f29.lift_obstruction(base)[0]) and not any(any(x) for x in f29.lift_characters(base).values())
    h = np.array(v) @ np.array(base.I.basis.tolist(), dtype=int)
    orb = fa.Orbifold(n, base.gram_l, base.gram_r, base.A, [Fr(int(x), n) for x in h], base.phiL, base.phiR, base.v)
    f = ab.TMP / f"shift_{right}_{n}_{kept}_{number}.pkl"
    res = {"right": right, "N": n, "v": v, "I": orb.I.basis * base.ambient, "spec": {}, "below": {}, "closure": {},
           "code": ab.all_codes()[CASES[name][0]]}
    print(right, "N", n, "v", v, f"[{time.time() - t0:.0f} s]", flush=True)
    for a in range(n // 2 + 1):
        orb._z = {}
        spec = orb.sector(a)
        low = defaultdict(complex)
        for b in range(n):
            for key, c in orb.expand(a, b, below=True).items():
                low[key] += c / n
        low = {k: round(c.real) for k, c in low.items() if abs(c) > 1e-6}
        # closure of this sector: T on every pair (a, b); S only where (b, -a) is in the sector (b = +-a)
        worst = 0.0
        for b in range(n):
            z = orb.Z(a, b)
            worst = max(worst, fa._distance(orb.apply(z, "T"), orb.Z(a, a + b)))
            if b in (a, (-a) % n):
                worst = max(worst, fa._distance(orb.apply(z, "S"), orb.Z(b, -a)) if b == a else 0.0)
        res["spec"][a], res["below"][a], res["closure"][a] = spec, low, worst
        orb._vec_cache = {}
        print("sector", a, "massless", sum(spec.values()), "below", sum(low.values()), f"T closure {worst:.1e}",
              f"[{time.time() - t0:.0f} s]", flush=True)
        f.write_bytes(pickle.dumps(res))


def main():
    out = {}
    for name, (ci, right) in CASES.items():
        for n in (6, 12, 18):
            s = Shifts(ci, right, n)
            cl = s.classes()
            faithful = [v for v in cl if n == 6 or any(x % (n // 6) for x in v)]
            good = [v for v in faithful if s.matched(v)]
            by = defaultdict(list)
            for v in good:
                by[s.algebra(v)].append(v)
            chir = {a: sum(s.red(-np.array(v)) != v for v in vs) for a, vs in by.items()}
            print(f"lattice {name} N = {n}: {len(cl)} classes, {len(faithful)} of order {n}, {len(good)} level matched")
            for a, vs in sorted(by.items(), reverse=True):
                print("   roots kept (2, 3, 6):", a, "classes", len(vs), "with h and -h inequivalent", chir[a])
            out[name, n] = dict(by)
    (ab.TMP / "shifts.pkl").write_bytes(pickle.dumps(out))


if __name__ == "__main__":
    if sys.argv[1] == "count":
        main()
    else:
        run(sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 0)
