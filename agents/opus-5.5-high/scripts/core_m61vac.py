# ruff: noqa: E501
"""core-m61vac: the vacuum of M61 (7FC8358B7819) with the products of five and six fields  (report core-m61vac.md, R13360 to R13366)

check  : stored files only.  (1) the point of core-m61 has D = F = 0 to four fields; (2) the two five-field products of the equations of 40.0 and 40.1 add there;
         (3) the point with 37.0 and 89.1 off is a zero of D and F to six fields (refined here in 60 digits) with 22 of 22 hidden generators broken
forces : miss of 1/alpha (function of core_m61) at both points, eight draws, same mass program; proton floors beside
Coefficients: mu = d^N W in units g^(N-3) Lambda^(N-3), g = 1.12, Lambda = 2.2352605.  "W40", "W38" are plain polynomials (couplings and symmetry factors already inside) with five and six fields.
Run: PYTHONPATH=../../../src:. python core_m61vac.py check | forces        (each under a minute)

core_m61vac_build/ keeps the programs that made the file, as they were run (X = scratch folder with L.pkl, f.pkl, raw.pkl of core_m61_build; PYTHONPATH = X, core_m61_build, src, this folder):
  ctl (control), lst, lst2 (products), am, mc1 (0 or 2 twist fields), four, r4, r6 (4 twist fields and their normalisation), flip (margin -1/3), r7, r8 (exact zero rule),
  part, drop, drop2, cone (repairs, D = 0), w6 (invariants), solA, solB, solC, solD (solutions), un4, un5 (mass products), ms, ru, msr, ctlA (masses), prD (proton).
"""
import json
import sys
from collections import defaultdict
from math import factorial

import core_m61 as c61
import numpy as np

N = json.loads((c61.D / "core_m61vac.json").read_text())
T, GST = c61.T, c61.GST
NAMES = T["names"]
IX = {a: i for i, a in enumerate(NAMES)}


def low():
    out = []
    for tab, g in ((T["C3"], 1.), (T["lam"], GST)):
        out += [(tuple(t), c * g / np.prod([factorial(t.count(i)) for i in set(t)])) for t, c in tab if abs(c) > 1e-6]
    return out


def high(key):
    return [(tuple(IX[a] for a in t), complex(re, im)) for t, re, im, *_ in N[key]]


def grad(terms, x, mp):
    f, parts = defaultdict(lambda: mp.mpc(0)), defaultdict(list)
    for t, c in terms:
        for i in set(t):
            r = list(t)
            r.remove(i)
            if all(j in x for j in r):
                v = mp.mpc(c) * t.count(i) * mp.fprod(x[j] for j in r)
                f[i] += v
                parts[i].append((" ".join(NAMES[j] for j in r), v))
    return f, parts


def dterms(x, mp):
    q, tr = T["charge"], T["trace"]
    d = [mp.fsum(q[j][k] * abs(v)**2 for j, v in x.items()) / 432 + mp.mpf(int(tr[k])) / T["U"] / (48 * mp.pi**2) for k in range(22)]
    return d, [mp.fsum(mp.mpf(z) * mp.conj(x[a]) * x[b] for a, b, z in g if a in x and b in x) for g in T["generators"]]


def broken(x):
    X = np.zeros(len(NAMES), complex)
    for i, v in x.items():
        X[i] = complex(v)
    m = [np.array(T["charge"])[:, k] / 432 * X for k in range(22)]
    for g in T["generators"]:
        for a, b in ((0, 1), (1, 0)):
            v = np.zeros(len(X), complex)
            for e in g:
                v[e[a]] += e[2] * X[e[b]]
            m.append(v)
    s = np.linalg.svd(np.array(m), compute_uv=False)
    k = int((s > 1e-9 * s[0]).sum())
    return k, round(s[k - 1] / s[0], 3)


def point(raw, logs, mp):
    return dict(zip(raw, (mp.exp(mp.mpc(a, b)) for a, b in logs), strict=True))


def refine(raw, logs, terms, mp):
    """Newton in the logarithms, least step; Jacobian by differences in 60 digits, solved in float64"""
    y = [mp.mpf(v) for ab in logs for v in ab]
    keys = sorted(grad(terms, point(raw, logs, mp), mp)[0])

    def res(y):
        x = point(raw, [y[k:k + 2] for k in range(0, len(y), 2)], mp)
        f, _ = grad(terms, x, mp)
        d, o = dterms(x, mp)
        return [*d, *(p for z in [*(f[k] for k in keys), *o] for p in (mp.re(z), mp.im(z)))]
    r, h = res(y), mp.mpf(10)**-25
    A = np.array([[float((b - a) / h) for a, b in zip(r, res([*y[:k], y[k] + h, *y[k + 1:]]), strict=True)] for k in range(len(y))]).T
    inv, start = np.linalg.pinv(A, rcond=1e-10), list(y)
    for _ in range(12):
        size = max(map(abs, r))
        if size < mp.mpf(10)**-40:
            break
        step = inv @ np.array([float(v / size) for v in r])
        y = [a - size * mp.mpf(float(b)) for a, b in zip(y, step, strict=True)]
        r = res(y)
    return [y[k:k + 2] for k in range(0, len(y), 2)], mp.fsum(v * v for v in r), max(abs(a - b) for a, b in zip(y, start, strict=True)), len(keys), int(np.linalg.matrix_rank(A, tol=1e-9))


def check():
    import mpmath as mp
    mp.mp.dps = 60
    x = point(c61.S["raw"], c61.S["log values"], mp)
    f, _ = grad(low(), x, mp)
    print("stored point, W to 4 fields: equations", len(f), "largest |F|", mp.nstr(max(map(abs, f.values())), 2), "| largest |D|", mp.nstr(max(abs(z) for d in dterms(x, mp) for z in d), 2))
    f, parts = grad([*low(), *(z for z in high("W40") if len(z[0]) == 5)], x, mp)
    print("  W to 5 fields: equations", len(f))
    for a in ("40.0", "40.1"):
        p = parts[IX[a]]
        print("  F(" + a + "):", *(f"{t} = {mp.nstr(v, 3)}" for t, v in p), "| ratio", mp.nstr(p[1][1] / p[0][1], 5), "| |sum| over sum of sizes", mp.nstr(abs(f[IX[a]]) / sum(abs(v) for _, v in p), 4))
        assert len(p) == 2 and mp.re(p[1][1] / p[0][1]) > .1 and abs(mp.im(p[1][1] / p[0][1])) < 1e-10
    raw = N["raw38"]
    y, V, moved, n, rank = refine(raw, N["log values 38"], [*low(), *high("W38")], mp)
    x = point(raw, y, mp)
    v = [abs(z) for z in x.values()]
    k, gap = broken(x)
    print("37.0 and 89.1 off, W to 6 fields: fields on", len(raw), "from", mp.nstr(min(v), 3), "to", mp.nstr(max(v), 3), "| equations", n, "| rank of all conditions", rank, "of", 2 * len(raw), "unknowns | V", mp.nstr(V, 3), "| refinement moved the logs by", mp.nstr(moved, 2), "| broken", k, "of 22, smallest / largest", gap)
    assert V < 1e-70 and k == 22


def forces():
    for n, key in (("stored point (falls at five fields)", "40"), ("37.0 and 89.1 off", "38")):
        d = N["draws " + key]
        r = [{**z, **{k: [max(q, 1e8) for q in z[k]] for k in "Qe"}} for z in d]
        print(n)
        for k in d[0]:
            print("  ", k, *(f"{min(z[k][i] for z in d):.0e}..{max(z[k][i] for z in d):.0e}" for i in range(len(d[0][k]))))
        for f in (1, 3):
            print("   miss, factor", f, [c61.miss(z, f) for z in r], flush=True)
        print("   proton floor, GeV", *(f"{z:.1e}" for z in N["proton floor " + key]))


if __name__ == "__main__":
    {"check": check, "forces": forces}[sys.argv[1]]()
