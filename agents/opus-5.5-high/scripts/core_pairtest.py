# ruff: noqa: E501
"""core-pairtest: do the equations with one or two products hold in M62 (8F71D8187AE6) and in P1, P2 of M1 (551D40AD725A)?  (report core-pairtest.md, R13440 to R13449)

point   : stored files only.  M62 with 23.0 off, 72.0 and 118.0 on: F and D to seven fields in 60 digits at the eight points, generators broken, and what is left of F(25.1)
fall    : the equations of the stored 33 values with exactly one product, and the integer programme "how many more fields must be on" (six fields: none; seven: 19)
swap    : sign of a coefficient when one hidden partner is changed for the other: is it a product of one sign per field?  Linear algebra mod 2 on the 20 couples
Run: python core_pairtest.py point | fall | swap        (each under a minute, except the 45 s clock of the second programme of fall)

Coefficients are those of the polynomial W: g = 1.12 and symmetry factors inside.  Swap couples with ratio of the integrals d^N W; core_pairtest.json has the runs.
core_pairtest_build/ keeps the programs that made the file, as they were run (WORK = scratch folder with 8F71D8187AE6.pkl of allorders_labels.py, M62.f.pkl and M62.quartic.json of real_w.py):
  st, a4, a6, c1 (integrals with four, or with two or no twist fields; control), b1, b3 (equations to seven fields), m2, m4, m5, m6 (masses that could absorb), full (small values in the off fields),
  comb, comb2, ip, ip2, rep (integer programmes, repairs of one field), fin, fin3, ref (solution and 70 digits), hl, hl2 (light pair, forces), par (signs), p1, p2 (P1 and P2 of M1), m61eq (M61), exp (this file).
"""
import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

D = json.loads((Path(__file__).resolve().parents[1] / "data" / "core_pairtest.json").read_text())


def point():
    import mpmath as mp
    mp.mp.dps = 60
    z = D["repaired"]
    on, tr = z["on"], [Fraction(q) for q in z["trace direction"]]
    n, q = len(on), z["charge x432"]
    print("fields on", n, "| equations", len(z["equations"]), "| with one product", [f for f, v in z["equations"].items() if len(v) == 1])
    for k, p in enumerate(z["points"]):
        y = [mp.mpf(v) for v in p["log values, phases"]]
        x = {a: mp.exp(y[i] + 1j * y[n + i]) for i, a in enumerate(on)}
        F = {f: [mp.mpf(c) * mp.fprod(x[a] for a in w) for c, w in v] for f, v in z["equations"].items()}
        d = [mp.fsum(mp.mpf(q[i][b]) / 432 * abs(x[a])**2 for i, a in enumerate(on)) - mp.mpf(t.numerator) / t.denominator * mp.mpf(z["trace size"]) for b, t in enumerate(tr)]
        r = [mp.fsum(c * mp.conj(x[a]) * x[b] for a, b, c in g if a in x and b in x) for g in z["generators"]]
        V = mp.fsum(abs(mp.fsum(v))**2 for f, v in F.items() if f != "25.1") + mp.fsum(t * t for t in d) / 2 + mp.fsum(abs(t)**2 for t in r) / 2
        name = sorted({a for g in z["generators"] for t in g for a in t[:2]} | set(on))
        ix, v = {a: i for i, a in enumerate(name)}, {a: complex(x[a]) for a in on}
        rows = []
        for b in range(len(tr)):
            w = np.zeros(len(name), complex)
            for i, a in enumerate(on):
                w[ix[a]] = 1j * q[i][b] / 432 * v[a]
            rows.append(w)
        for g in z["generators"]:
            u, t = np.zeros(len(name), complex), np.zeros(len(name), complex)
            for a, b, c in g:
                u[ix[a]] += c * v.get(b, 0)
                t[ix[b]] += c * v.get(a, 0)
            rows += [1j * (u + t), u - t]
        s = np.linalg.svd(np.array([np.r_[w.real, w.imag] for w in rows]), compute_uv=False)
        m = {a: abs(c) for a, c in v.items()}
        nine = 2 * 1.4831 * 2.1335 * np.prod([m[a] for a in "42.0 72.0 102.0 104.0 28.1 41.0 62.0 129.0".split()])
        small = [m.pop(a) for a in ("72.0", "118.0")]
        print(k, "V without F(25.1)", mp.nstr(V, 2), f"| the 32 others {min(m.values()):.1e} to {max(m.values()):.2f}, 72.0 {small[0]:.1e}, 118.0 {small[1]:.1e} | generators broken {int((s > 1e-9 * s[0]).sum())} | F(25.1) left {float(abs(mp.fsum(F['25.1']))):.1e}, one product of nine fields {nine:.1e}")


def programme(products, fields, fixed, secs, big=60.):
    """fields on or off (FIXED on); T_m = value of product m, sum_m n_im T_m = 0 for every field (x_i F_i = 0), |T_m| >= 1 if all its fields are on, else 0; no equation of an off field with exactly one product"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_array
    lo, up, whole, cost, rows, both = [], [], [], [], [], {}

    def var(a, b, w, c=0.):
        lo.append(a)
        up.append(b)
        whole.append(w)
        cost.append(c)
        return len(lo) - 1

    N = {a: var(float(a in fixed), 1., 1, 1.) for a in fields}

    def every(s):
        s = frozenset(s)
        if len(s) == 1:
            return N[next(iter(s))]
        if s not in both:
            w = both[s] = var(0, 1, 0)
            rows.extend(({w: 1., N[a]: -1.}, -np.inf, 0.) for a in s)
            rows.append(({w: 1.} | {N[a]: -1. for a in s}, 1. - len(s), np.inf))
        return both[s]

    eq = {a: {} for a in fields}
    for m in products:
        y, T, g = every(m), var(-big, big, 0), var(0, 1, 1)
        rows += [({T: 1., y: -big}, -np.inf, 0.), ({T: 1., y: big}, 0., np.inf), ({T: 1., g: -(big + 1), y: -1.}, -(big + 1), np.inf), ({T: 1., g: -(big + 1), y: 1.}, -np.inf, 0.)]
        for a in set(m):
            eq[a][T] = float(m.count(a))
    rows += [(v, 0., 0.) for v in eq.values() if v]
    for i in fields:
        z = [every(frozenset(m) - {i}) for m in products if m.count(i) == 1]
        for a in z:
            row = Counter(z)
            row[a] -= 2
            rows.append(({k: float(v) for k, v in row.items()} | {N[i]: 1.}, 0., np.inf))
    A = csr_array(([v for r, *_ in rows for v in r.values()], ([i for i, (r, *_) in enumerate(rows) for _ in r], [k for r, *_ in rows for k in r])), shape=(len(rows), len(lo)))
    o = milp(np.array(cost), constraints=LinearConstraint(A, [r[1] for r in rows], [r[2] for r in rows]), bounds=Bounds(lo, up), integrality=np.array(whole), options={"time_limit": secs})
    return o.message.split("(")[0], None if o.x is None else sorted(a for a in fields if o.x[N[a]] > .5 and a not in fixed), getattr(o, "mip_dual_bound", None)


def fall():
    on, M = set(D["stored on"]), D["products to seven fields"]
    for f in D["even fields"]:
        w = [m for m in M if f in m and all(a in on for a in m if a != f) and (f in on or m.count(f) == 1)]
        if len(w) == 1 and f not in on:
            print("F(" + f + ") has one product:", " ".join(a for a in w[0] if a != f))
    for top, secs in ((6, 20), (7, 45)):
        m, new, low = programme([m for m in M if len(m) <= top], D["even fields"], on, secs)
        print("to", top, "fields, the 33 on:", m, "| more fields needed", None if new is None else (len(new), new), "| lower bound", None if low is None else round(low - len(on), 2), flush=True)


def swap():
    z = D["swap couples"]
    name = sorted({a for r in z for a in r["fields"]})
    A = np.array([[r["fields"].count(a) % 2 for a in name] + [int(r["ratio"] < 0)] for r in z], np.uint8)
    n, k, M = len(z), len(name), np.hstack([A, np.eye(len(z), dtype=np.uint8)])
    r = 0
    for c in range(k):
        p = [i for i in range(r, n) if M[i, c]]
        if p:
            M[[r, p[0]]] = M[[p[0], r]]
            for i in range(n):
                if i != r and M[i, c]:
                    M[i] ^= M[r]
            r += 1
    print("couples", n, "| ratio -1:", int(A[:, k].sum()), "+1:", n - int(A[:, k].sum()), "| signs to fit", k, "rank", r, "| relations left to test", n - r, "| broken", int(M[r:, k].sum()))
    for v in M[r:]:
        print("  ", " || ".join(z[i]["product"] + f" ({z[i]['ratio']:+d})" for i in range(n) if v[k + 1 + i]))


if __name__ == "__main__":
    {"point": point, "fall": fall, "swap": swap}[sys.argv[1]]()
