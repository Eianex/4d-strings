# ruff: noqa: E501
"""core-m61: M61 (7FC8358B7819) on the yardstick of M1  (report core-m61.md, R13320 to R13329)

check  : from the two stored files alone: D and F to four fields in 60 digits, hidden generators broken (exact charges, roots included), equations with one term
forces : miss of 1/alpha with the own masses of the stored point, eight draws, factors 1, 3, 10, and the factor that would be enough; M1 with the same function
Conventions of core_forces1: one loop, levels (10/3, 2, 2), scalars at m_S, gauginos and higgsinos at 3 TeV, miss = largest error of 1/alpha at M_Z, cut 0.5.  Octets and triplets are not tied to one mass.
Run: PYTHONPATH=../../../src:. python core_m61.py check | forces        (each under a minute)

core_m61_build/ keeps the programs that made the files, as they were run (X = scratch folder with the labels L.pkl of generic_count_labels.py; S = this folder; PYTHONPATH = build folder, src, this folder):
  par, rs (15 matter parities), epar, e62, w4, wk (lists), graph (octets), z3 (class mod 3), real_w.py fields/quartic/controls + tab, fmt (exact table), ip2 (integer programme), solve, refine (vacuum),
  mass, full, z4b, allz (masses), f, need (forces), pr (proton), phys nu (neutrinos), rl (exact zero rule).
"""
import json
import sys
from collections import defaultdict
from math import factorial
from pathlib import Path

import core_forces1 as cf
import numpy as np
from scipy.optimize import linprog

D = Path(__file__).resolve().parents[1] / "data"
T, S = (json.loads((D / f).read_text()) for f in ("core_m61_w.json", "core_m61.json"))
GST = 1.12


def check():
    import mpmath as mp
    mp.mp.dps = 60
    on = S["raw"]
    x = dict(zip(on, (mp.exp(mp.mpc(a, b)) for a, b in S["log values"]), strict=True))
    f, n = defaultdict(lambda: mp.mpc(0)), {3: defaultdict(int), 4: defaultdict(int)}
    for tab, g in ((T["C3"], 1.), (T["lam"], GST)):
        for t, c in tab:
            if abs(c) < 1e-6:
                continue
            c = c * g / np.prod([factorial(t.count(i)) for i in set(t)])
            for i in set(t):
                r = list(t)
                r.remove(i)
                if all(j in x for j in r):
                    f[i] += mp.mpf(float(c * t.count(i))) * mp.fprod(x[j] for j in r)
                    for k in range(len(t), 5):
                        n[k][i] += 1
    q, tr = T["charge"], T["trace"]
    d = [mp.fsum(q[j][k] * abs(v)**2 for j, v in x.items()) / 432 + mp.mpf(int(tr[k])) / T["U"] / (48 * mp.pi**2) for k in range(22)]
    o = [mp.fsum(mp.mpf(z) * mp.conj(x[a]) * x[b] for a, b, z in g if a in x and b in x) for g in T["generators"]]
    V = mp.fsum(abs(z)**2 for z in [*f.values(), *d, *o])
    print("fields on", len(on), "from", mp.nstr(min(map(abs, x.values())), 3), "to", mp.nstr(max(map(abs, x.values())), 3), "| V", mp.nstr(V, 3))
    for k in n:
        print("  W to", k, "fields: equations", len(n[k]), "with one term", sum(v == 1 for v in n[k].values()))
    X = np.zeros(len(q), complex)
    X[on] = [complex(x[i]) for i in on]
    m = [np.array(q)[:, k] / 432 * X for k in range(22)]
    for g in T["generators"]:
        for a, b in ((0, 1), (1, 0)):
            v = np.zeros(len(X), complex)
            for e in g:
                v[e[a]] += e[2] * X[e[b]]
            m.append(v)
    s = np.linalg.svd(np.array(m), compute_uv=False)
    k = int((s > 1e-9 * s[0]).sum())
    print("hidden generators broken", k, "of 22, smallest / largest", round(s[k - 1] / s[0], 3))
    assert V < 1e-70 and k == 22


def miss(r, f=1., ms=1e8, grid=None):
    """own masses, each free within the factor f"""
    p, best = [(k, q) for k in "QdeL8W" for q in r[k]], 9.
    P, m = np.array([cf.PUSH[k] for k, _ in p]).T, np.array([q for _, q in p])
    for x in np.arange(4, 20, .5) if grid is None else grid:
        a, top = cf.high(ms, 3e3, x)
        a = a - x * cf.K1
        lo, hi = (np.log(top / np.clip(q, ms, top)) / 2 / np.pi for q in (m * f, m / f))
        z = linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([P, -P]), -np.ones(6)], b_ub=np.r_[a, -a], bounds=[*zip(lo, hi, strict=True), (0, None)])
        best = min(best, z.fun)
    return round(best, 2)


def need(r):
    """least common factor that brings the miss to 0.5"""
    lo, hi = 0., np.log(300)
    for _ in range(7):
        c = (lo + hi) / 2
        lo, hi = (lo, c) if miss(r, np.exp(c), grid=np.arange(7, 15.)) <= .5 else (c, hi)
    return round(float(np.exp(hi)), 1)


def forces():
    m1 = json.loads((D / "core_fair1.json").read_text())["A"]["draws"]
    for n, d in (("M61", S["draws"]), ("M1", m1)):
        for f in (1, 3, 10):
            print(n, "factor", f, [miss(r, f) for r in d], flush=True)
        print(n, "factor needed", [need(r) for r in d], flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
