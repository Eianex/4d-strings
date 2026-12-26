# ruff: noqa: E501
"""What the hidden SU(3)_Z with its chiral adjoint P_Z can do in the exact vacuum S = {A, B1, D2, E2} of the SU(3)^7 model (task su3-7-condensate).

Lattice tests of su3_7_lattice.py (allowed at some degree <=> target - charges in L(S)), plus the lowest degree by integer program.  No coefficient enters.
 1. powers P_Z^n S^m, alone and with one more neutral field;
 2. for every pair of charged fields (Goldstones out by number) the first power of u = tr P_Z^2 (r = 2, even) or v = tr P_Z^3 (r = 0, odd) that allows its mass;
 3. the same for the top coupling Q u Hu.
Run: python FILE     (writes data/su3_7_hidden.json)
"""

import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import su3_7_lattice as la
import su3_7_pairs as sp
from scipy.optimize import linear_sum_assignment

ON = [*range(9), *range(31, 46)]
PZ = sp.row("P1", (0,) * 7)  # P_Z has the sector, H-momentum and Cartan numbers of P_i and no charge under the other six SU(3)
# powers of Lambda (P_Z counts one): r and the sector fix the power modulo 6
INS = {"tree": 0, "P": 1, "u": 2, "v": 3, "u^2": 4, "u v": 5}
EATEN = {"e": 2, "L": 1, "8": 1}  # su3_7_unique.json


def tropical(c):
    """Orders of the singular values of a matrix with entries of order Lambda^c and generic coefficients: differences of the cheapest matchings (99 = zero)."""
    n = min(c.shape)
    best = [0]
    for k in range(1, n + 1):
        a = np.zeros((c.shape[0] + c.shape[1] - k,) * 2)
        a[: c.shape[0], : c.shape[1]] = c
        a[c.shape[0] :, c.shape[1] :] = 1e6
        i, j = linear_sum_assignment(a)
        best.append(int(a[i, j].sum()))
    return np.diff(best).tolist()


class Hidden:
    def __init__(self):
        s = la.Search()
        self.w, self.s = s.w, s
        self.b, bad = s.violations(np.array(ON))
        assert not bad
        self.p = sp.Pairs()
        self.vevs = [sp.row(self.w.tag[i], self.w.q[i]) for i in ON]

    def ok(self, *r):
        return la.coords(self.b, self.s.t - np.sum(r, axis=0).astype(int)) is not None

    def low(self, *r):
        """(number of vevs of S, their names) of the shortest allowed term."""
        z = None
        if any(x[13] in (1, 2) for x in r):
            z = self.p.lowest(self.vevs, list(r), time_limit=120)
            z = z and (z[0], z[1])
        else:  # rule R4: a term made only of U and g^3 fields does not count, so one D2 or E2 at least
            for i, v in enumerate(self.vevs):
                if v[13] == 2:
                    y = self.p.lowest(self.vevs, [*r, v], time_limit=120)
                    if y and (z is None or y[0] < z[0]):
                        c = y[1].copy()
                        c[i] += 1
                        z = y[0], c
        if z is None:
            return None
        return int(z[1].sum()), " ".join(f"{self.w.tag[ON[i]]}^{n}" for i, n in enumerate(z[1]) if n)


def main():
    h = Hidden()
    out = {"P_Z powers": {}, "P_Z^n X": {}, "pairs": {}, "top": {}}
    others = [f for f in json.loads((sp.DATA / "su3_7_spectrum.json").read_text())["fields"] if any(f[1][12:])]
    out["fields with hidden charge"] = others
    print("fields with hidden charge:", others)
    for n in range(1, 11):
        a = h.ok(*[PZ] * n)
        out["P_Z powers"][n] = h.low(*[PZ] * n) if a else None
        print("P_Z^", n, a, out["P_Z powers"][n], flush=True)
    for n in (1, 2, 3, 4):
        t = defaultdict(list)
        for x in range(64):
            if x not in ON:
                r = sp.row(h.w.tag[x], h.w.q[x])
                if h.ok(r, *[PZ] * n):
                    t[h.w.tag[x]].append(h.low(r, *[PZ] * n)[0])
        out["P_Z^n X"][n] = {k: [len(v), min(v)] for k, v in t.items()}
        print("neutral X with P_Z^", n, "X S^m:", out["P_Z^n X"][n], flush=True)
    odd = [x for x in range(64) if h.w.tag[x][0] in "CPF"]
    ro = {x: sp.row(h.w.tag[x], h.w.q[x]) for x in odd}
    m = np.array([[h.ok(ro[x], ro[y], PZ, PZ) for y in odd] for x in odd])
    out["odd neutrals"] = {"number": len(odd), "with u X X' (matching)": sp.matching(np.where(m, 1, 99), 1), "with X X'": int(sum(h.ok(ro[x], ro[y]) for x in odd for y in odd)), "X^4": [h.w.tag[x] for x in odd if h.ok(*[ro[x]] * 4)],
                           "X1 X2 X3 X4 allowed for every X": all(any(h.ok(ro[x], ro[y], ro[z], ro[z]) for y in odd for z in odd) for x in odd)}
    print(out["odd neutrals"], flush=True)
    for k, key in sp.KEYS.items():
        ta, tb = ([t for t, n in h.p.types(x).items() for _ in range(n)] for x in (key, sp.anti(key)))
        res = {}
        total = np.zeros((len(ta), len(tb)), bool)
        for name, n in INS.items():
            m = np.array([[h.ok(sp.row(*x), sp.row(*y), *[PZ] * n) for y in tb] for x in ta])
            if name in ("tree", "u", "u^2"):
                total |= m
            bl = {}
            for i, j in np.argwhere(m):
                q = f"{ta[i][0]} {tb[j][0]}"
                if q not in bl:
                    bl[q] = h.low(sp.row(*ta[i]), sp.row(*tb[j]), *[PZ] * n)
            res[name] = {"rank": sp.matching(np.where(m, 1, 99), 1), "blocks": bl}
            res[name]["rank up to here"] = sp.matching(np.where(total, 1, 99), 1)
            cost = np.where(m, np.minimum(cost, n), cost) if name != "tree" else np.where(m, 0, 99)
            even = np.where(m, np.minimum(even, n), even) if n % 2 == 0 and n else (np.where(m, 0, 99) if not n else even)
        out["pairs"][k] = {"copies": [len(ta), len(tb)], "eaten": EATEN.get(k, 0), "powers of Lambda, parity kept": tropical(even), "powers of Lambda, parity broken": tropical(cost), **res}
        print(k, len(ta), len(tb), flush=True)
        print({a: b for a, b in out["pairs"][k].items() if "powers" in a})
        for name in res:
            print("   ", name, res[name], flush=True)
    q, u, hu = ((-1, 0), 1, 1), ((1, 0), 0, -4), ((0, 0), -1, 3)
    for name, n in INS.items():
        t = {}
        for c in itertools.product(*[list(h.p.types(k)) for k in (q, u, hu)]):
            r = [sp.row(*x) for x in c]
            bl = " ".join(x[0] for x in c)
            if h.ok(*r, *[PZ] * n) and bl not in t:
                t[bl] = h.low(*r, *[PZ] * n)
        out["top"][name] = t
        print("top", name, t, flush=True)
    (Path(sp.DATA) / "su3_7_hidden.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    sys.exit(main())
