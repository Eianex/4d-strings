# ruff: noqa: E501, E741
"""core-needs3: where the three of colour lives when the right side is made of twos only (report core-needs3.md)

N = lattice of the purely left vectors of a string (right side empty). Exact statements tested here:
  (i)  if the right side is made of twos only, |N*/N| is a power of two;
  (ii) then every colour SU(3) of level 1 has purely left vectors with triality: its three closes on the left;
  (iii) with a third turn on the right (control) some colours have no such vector.
An A2 with simple roots a, b has no purely left vector with triality iff (2a + b)/3 lies in N*, that is
iff a and b have the same products mod 3 with a basis of N. Integer arithmetic; lattices from core_four.py.

  elements   the elements of finite order 2^k of SU(3) that keep a lattice of rank six, with their starting energies
  lists      (i), (ii), (iii) on the lists of core-four
  example    the string of R11263
"""
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations_with_replacement as cwr
from math import gcd, lcm
from pathlib import Path

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
import core_four as cf  # noqa: E402
import core_short as cs  # noqa: E402
from core_check import S8, components  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data" / "core_four.json"


def hnf(rows):
    """row echelon basis of the integer span"""
    rows, out = [list(r) for r in rows if any(r)], []
    for c in range(len(rows[0])):
        while True:
            nz = [r for r in rows if r[c]]
            if len(nz) < 2:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            for r in rows:
                if r is not p and r[c]:
                    q = r[c] // p[c]
                    r[:] = [x - q * y for x, y in zip(r, p, strict=True)]
            rows = [r for r in rows if any(r)]
        for r in rows:
            if r[c]:
                out.append(r)
                rows = [x for x in rows if x is not r and any(x)]
                break
    return out


def frac(x):
    f = Fr(float(x)).limit_denominator(5040)
    assert abs(float(f) - x) < 1e-6, x
    return f


class Pure:
    """N from the operations gens = [(vector s, order)], glue vectors and the starting lattice E8 + E8 + L"""

    def __init__(self, S, vectors):
        self.B = np.zeros((16 + len(S), 16 + S.shape[1]))
        E = S8
        self.B[:8, :8] = self.B[8:16, 8:16] = E
        self.B[16:, 16:] = S
        self.inv = np.linalg.pinv(self.B)
        co = [[frac(x) for x in v @ self.inv] for v in vectors]
        D = lcm(*[x.denominator for r in co for x in r])
        H = hnf([[int(x * D) for x in r] for r in co])
        assert len(H) == len(self.B)
        self.N = np.array(H, float) / D @ self.B
        G = self.N @ self.N.T
        assert abs(G - np.round(G)).max() < 1e-6 and not np.any(np.round(np.diag(G)).astype(int) % 2), "N must be even"
        d = Fr(1)
        for i, r in enumerate(H):
            d *= Fr(r[i], D)
        self.det = d * d * round(np.linalg.det(self.B @ self.B.T))
        assert self.det.denominator == 1
        self.det = abs(int(self.det))

    def without(self, roots):
        """pairs (a, b) spanning an A2 without purely left triality, and number of all A2 pairs"""
        res = np.round(roots @ self.N.T).astype(int) % 3
        key = np.unique(res, axis=0, return_inverse=True)[1].ravel()
        ip = np.round(roots @ roots.T).astype(int) == -1
        return int((ip & (key[:, None] == key[None])).sum()), int(ip.sum())


def kernel(B, V, n):
    """basis vectors of {x in span(B): x.V in Z}, with n x.V integral for every x"""
    p = np.round(n * (B @ V)).astype(int) % n
    assert abs(n * (B @ V) - np.round(n * (B @ V))).max() < 1e-6
    out, piv = [], None
    B, p = [b.copy() for b in B], [int(x) for x in p]
    for i in range(len(B)):  # euclid on the phases, one carrier at a time
        if not p[i]:
            out.append(B[i])
            continue
        if piv is None:
            piv = [B[i], p[i]]
            continue
        x, y = piv, [B[i], p[i]]
        while y[1]:
            q = x[1] // y[1]
            x, y = y, [x[0] - q * y[0], x[1] - q * y[1]]
        piv = x
        out.append(y[0])
    if piv:
        out.append(piv[0] * (n // gcd(piv[1], n)))
    return np.array(out), piv


def pure_one(case, st):
    """N of the string with one operation"""
    s1, s2, V3, G2 = st
    V = np.r_[cs.element(s1)[0], cs.element(s2)[0], V3]
    P = np.zeros((16 + len(case.S), 16 + case.S.shape[1]))
    P[:8, :8] = P[8:16, 8:16] = S8
    P[16:, 16:] = case.S
    m = case.n * 840  # phases of the glue vectors may be finer
    K, piv = kernel(P, V, case.n) if np.allclose(case.n * (P @ V), np.round(case.n * (P @ V))) else kernel(P, V, m)
    gens = list(K)
    for k, c in case.empty.items():
        if not k:
            continue
        i = [j for j, x in enumerate(case.D.c) if x == c][0]
        g = k * V + np.r_[np.zeros(16), case.D.y[i]]
        want = -(g @ V - k * G2 / 2)
        for t in range(m):
            f = (0 if piv is None else t * (piv[0] @ V)) - want
            if abs(f - round(f)) < 1e-6:
                gens.append(g + (0 if piv is None else t * piv[0]))
                break
            if piv is None or t > 60:
                g = None
                break
        if g is None:
            continue
    return Pure(case.S, gens)


def elements():
    print("angles (a, b, a + b) in turns; the characteristic polynomial over the six directions is integral and the order is a power of two")
    phi = {1: 1, 2: 1, 4: 2, 8: 4, 16: 8}
    for n in (2, 4, 8):
        seen = set()
        for a, b in cwr(range(n), 2):
            ang = sorted(min(x % n, -x % n) for x in (a, b, a + b))
            if not any(x % 2 for x in ang) and n > 1:
                continue
            c = Counter(Fr(x, n).denominator for y in (a, b, -a - b) for x in (y % n, -y % n))
            pr = Counter(Fr(x % n, n) for y in (a, b, -a - b) for x in (y, -y))
            if any(c[d] % phi[d] for d in c) or any(pr[Fr(j, d)] * phi[d] != c[d] for d in c for j in range(d) if gcd(j, d) == 1 or d == 1):
                continue
            if tuple(ang) in seen:
                continue
            seen.add(tuple(ang))
            t = [Fr(x, n) for x in ang]
            print(f"  order {n}: angles {', '.join(map(str, t))}; start of the turned class {-Fr(1, 2) + sum(t) / 2}; det(1 - g) = {np.prod([4 * np.sin(np.pi * float(x)) ** 2 for x in t]):.0f}")
    print("  order 16 needs", phi[16], "directions: more than six")


def lists():
    for name in cf.CASES:
        case, dets, bad, tot, n = cf.Case(name), Counter(), Counter(), 0, 0
        for st in case.strings():
            n += 1
            N = pure_one(case, st)
            dets[N.det] += 1
            roots, _ = case.spectrum(*st)
            if not len(roots):
                continue
            assert abs(roots @ np.linalg.pinv(N.N) - np.round(roots @ np.linalg.pinv(N.N))).max() < 1e-5  # every force lies in N
            w, a = N.without(roots)
            tot += 1
            bad["some colour without left triality" if w else "none"] += 1
            if w and "x" not in bad:
                bad["x"] = 1
                print("   first:", st[0], st[1], " x ".join(components(roots)), "| ordered root pairs of A2 without", w, "of", a)
        del bad["x"]
        print(f"{name}: strings {n}; |N*/N| {dict(sorted(dets.items()))}; {dict(bad)}", flush=True)


def example():
    import core_four_more as cm
    d = json.load(open(DATA))["one more left shift"]
    for name, x in d.items():
        rows = [r for r in x.get("rows", []) if "W" in r]
        if not rows:
            continue
        r, case, m = rows[-1], cf.Case(x["case"]), x["m"]
        V = (cs.element(x["base"][0])[0], cs.element(x["base"][1])[0], np.array(x["base"][2]))
        h = tuple(np.round(np.array(y) * 48) / 48 for y in r["h"])
        T, cache = cm.Two(case, V, h, m, r["t"]), {}
        P4 = T.pure4(cache)
        roots, _ = T.spectrum(cache)
        N = Pure(case.S, np.vstack([roots, P4]))
        a, b, c, W = (np.array(r[k]) for k in "abcW")
        Y = W - (2 * a + b) / 3 - c / 2
        w = W @ np.linalg.pinv(N.N)
        print(f"{name} | {x['case']} | {r['forces']}")
        print("   |N*/N| =", N.det, "| A2 pairs without left triality:", N.without(roots))
        print(f"   J = colour (2a + b)/3 + weak c/2 + Y: in N {bool(abs(w - np.round(w)).max() < 1e-5)}, norm {W @ W:.4f} = {2 / 3:.4f} + {1 / 2} + Y.Y {Y @ Y:.4f}; k_Y = {2 * (Y @ Y):.4f}; triality of J {round(W @ (a - b)) % 3}, weak parity {round(W @ c) % 2}")
        print("   orders: right turn", case.t, "| h", m, "| three divides any order:", (case.n * m) % 3 == 0)


if __name__ == "__main__":
    {"elements": elements, "lists": lists, "example": example}[ARGS[0]]()
