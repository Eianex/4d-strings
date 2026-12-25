# ruff: noqa: E501
"""lr-check, point 4: forces with the vevs that D = 0 imposes (Fayet-Iliopoulos), not with a chosen eps. Own code.

|v_i|^2 = c_i/(48 pi^2) in units of 1/alpha', c on the polytope sum c_i q_i = -T. Masses: singular values of the matrices with every allowed term up to
KMAX vevs, coefficient of modulus 1/3 to 3 and random phase, unit 1.22e18 g_st GeV. v_R and m_S stay free. Run: python FILE SETS.json MODEL SET DRAWS [CAP on c_i, 60]
"""

import json
import sys
from math import exp, pi

import lr_check_fields as lf
import lr_check_forces as fo
import lr_check_vacuum as lv
import numpy as np
from scipy.optimize import linprog

KMAX = 5
PAIRS = (("u", "ub"), ("d", "db"), ("L", "Lb"), ("e", "eb"))


def polytope(v):
    q = np.array([[v.m.dot(np.array(x[0]["q"]), b) for b in v.basis] for x in v.vevs], float)
    t = np.array([s["q"] for s in v.m.states], dtype=object).sum(0)
    t = np.array([v.m.dot(t, b) for b in v.basis], float)
    sc = np.abs(q).max()
    return q.T / sc, -t / sc


def ranges(a, b):
    n, out = a.shape[1], []
    for i in range(n):
        c = np.zeros(n)
        c[i] = 1
        lo = linprog(c, A_eq=a, b_eq=b, bounds=[(0, None)] * n, method="highs")
        hi = linprog(-c, A_eq=a, b_eq=b, bounds=[(0, None)] * n, method="highs")
        out.append((round(lo.fun, 2), round(-hi.fun, 2) if hi.status == 0 else None))
    return out


def draw(a, b, rng, cap):
    """An interior point: mean of random vertices with c_i <= cap."""
    n, x = a.shape[1], []
    for _ in range(n):
        r = linprog(rng.normal(size=n), A_eq=a, b_eq=b, bounds=[(0, cap)] * n, method="highs")
        assert r.status == 0
        x.append(r.x)
    w = rng.dirichlet(np.ones(n))
    return np.maximum(w @ np.array(x), 1e-9)


def common(a, b):
    """Largest c with all c_i >= c on the D-flat set, and with all c_i equal up to a factor 2."""
    n = a.shape[1]
    r = linprog([0] * n + [-1], A_eq=np.c_[a, np.zeros(len(a))], b_eq=b, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=[0] * n, bounds=[(0, None)] * (n + 1), method="highs")
    return -r.fun


def main(path, name, which, draws, cap=60.0):
    m = lf.Model(name)
    s = json.load(open(path, encoding="utf8"))[name]["sets"][int(which)]
    v = lv.Vacuum(m, s)
    nn = [v.find(s[k])[0] for k in ("N (other small vev, neutral member of its doublet)", "N' (its neutral partner)")]
    a, b = polytope(v)
    rg = ranges(a, b)
    print(name, which, "range of c_i on the D-flat set:", rg)
    top = common(a, b)
    print("largest eps with every vev >= eps:", round((top / (48 * pi**2)) ** 0.5, 3))
    print("largest value of the bounded vevs:", [round((h / (48 * pi**2)) ** 0.5, 2) for _, h in rg if h is not None])
    lowdim = a.shape[1] - np.linalg.matrix_rank(a)
    print("free directions", lowdim, "bounded" if all(h is not None for _, h in rg) else "NOT bounded")
    v.prepare(nn)
    v.tables(3)
    nv = len(v.vevs)
    terms = {}
    for x, y in PAIRS:
        ca, cb = [c for c in m.comp if c["name"] == x], [c for c in m.comp if c["name"] == y]
        if ca and cb:
            terms[x] = len(ca), len(cb), [(i, j, t) for i, p in enumerate(ca) for j, r in enumerate(cb) for k in range(1, KMAX + 1) for t in v.terms(p, r, k)]
    print({k: (*t[:2], len(t[2])) for k, t in terms.items()})
    # order in the large vevs of the pairs that need N or N' (cost 1000 for each of them)
    for x, (na, nb, ts) in terms.items():
        mat = [[None] * nb for _ in range(na)]
        for i, j, t in ts:
            c = sum(1000 if z >= nv else 1 for z in t)
            mat[i][j] = c if mat[i][j] is None else min(c, mat[i][j])
        print("  orders with N, N' at 1000:", x, lv.rank_orders(mat))
    rng = np.random.default_rng(7)
    need = {"847A0ABC2637": {"d": 5, "L": 3, "e": 6}, "0:2:1": {"u": 1, "d": 6, "L": 5, "e": 2}}[name]
    mod = fo.MODELS[name]
    res, eps, pert = [], [], []
    for n in range(int(draws)):
        c = np.array([float(x) for x in v.v2]) if n < int(draws) // 2 else draw(a, b, rng, float(cap))
        val = np.sqrt(np.concatenate([c, [0, 0]]) / (48 * pi**2))
        eps.append(exp(np.log(val[:-2]).mean()))
        pairs, masses = [], []
        for x, (na, nb, ts) in terms.items():
            mt = np.zeros((na, nb), complex)
            for i, j, t in ts:
                mt[i, j] += 3 ** rng.uniform(-1, 1) * np.exp(2j * pi * rng.random()) * np.prod(val[list(t)])
            rows = [m.mult[c["m"]]["dyn"][2][0] for c in m.comp if c["name"] == x]
            cols = [m.mult[c["m"]]["dyn"][2][0] for c in m.comp if c["name"] == dict(PAIRS)[x]]
            sv = []
            for tr in (0, 1):  # singlets and doublets of SU(2)_R do not mix before v_R
                b2 = mt[np.ix_([k for k, r in enumerate(rows) if r == tr], [k for k, r in enumerate(cols) if r == tr])]
                sv += [(float(z), tr) for z in np.linalg.svd(b2, compute_uv=False)] if b2.size else []
            sv = sorted(sv, reverse=True)[: need.get(x, 0)]
            for z, tr in sv:
                pairs.append((x, 0, tr))
                masses.append(z)
        mm = {"kR": mod["kR"], "light doublets": mod["light doublets"], "pairs": pairs, "low": mod["low"]}
        got, gor = [], []
        for x in np.arange(6, 18.01, 0.5):
            f = fo.fit(mm, x, float(np.exp(np.log(val[:-2]).mean())), masses=[max(z, 1e-30) * fo.scale(x)[1] for z in masses])
            if f:
                got.append((f[0], float(x), f[2]))
            f = fo.fit(mm, x, float(np.exp(np.log(val[:-2]).mean())), masses=[max(z, 1e-30) * fo.scale(x)[1] for z in masses], alpha=1.0) if mod["kR"] == 1 else f
            if f:
                gor.append(f[0])
        pert.append(min(gor) if gor else 99.0)
        res.append((*min(got), masses) if got else (99.0, 0, 0, masses))
    for lab, z, e, p in (("published |v|^2", res[: int(draws) // 2], eps[: int(draws) // 2], pert[: int(draws) // 2]), ("other points of the D-flat set", res[int(draws) // 2 :], eps[int(draws) // 2 :], pert[int(draws) // 2 :])):
        q = np.array([r[0] for r in z])
        print(lab, "| mean size of the vevs", round(float(np.median(e)), 3), "| miss: least", round(float(q.min()), 2), "median", round(float(np.median(q)), 2), "| share <= 0.5:", round(float((q <= 0.5).mean()), 2),
              "| with 1/alpha_R >= 1: least", round(min(p), 2), "median", round(float(np.median(p)), 2), "share", round(float((np.array(p) <= 0.5).mean()), 2), f"| v_R at the median draw: {sorted(z, key=lambda r: r[0])[len(z) // 2][2]:.1e} | lightest pair (median, GeV) {np.median([min(r[3]) for r in z]) * 1.22e18:.1e}", flush=True)  # fmt: skip



if __name__ == "__main__":
    main(*sys.argv[1:])
