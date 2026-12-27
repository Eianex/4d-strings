# ruff: noqa: E501
"""Exact D-flatness with the one-loop Fayet-Iliopoulos term for the a2cubed models (task a2cubed-check).

Fields that may get a vev: massless chiral components that are singlets of SU(3) x SU(2) x U(1)_Y. With
m^2 = +g^2 M_s^2/(48 pi^2) q Tr q the condition is sum_i |phi_i|^2 q_i = - c t, t = sum of the charges of all
left-handed fields, c > 0; scaled to c = 1. The sign does not depend on the chirality convention (q and t flip
together). Non-abelian hidden factors: only sets with no difference of two charges equal to a hidden root
are used, so the off-diagonal D-terms vanish identically (sufficient, not necessary).
Every answer is exact: a rational x >= 0 with sum x_i q_i = -t, or a rational y with y.q_i >= 0 for all i and
y.t > 0 (Farkas). The floating LP only proposes the support.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE DEFINITIONS.json a2cubed_check.jsonl ROWS OUT.jsonl [SEEDS]
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import numpy as np
import sympy as sp_
from scipy.optimize import linprog


def coordinates(spec):
    """Integer charges q.b_i for the basis b of I (times 12), exact."""
    b = np.round(6 * spec.lat.I).astype(int).astype(object)
    q = np.array(list(spec.chiral), dtype=object)
    x = q @ spec.gram @ b.T  # units 1/(6 U) = 1/2592
    return x, np.array(list(spec.chiral.values()), dtype=object), b


def singlets(spec, fr):
    """Indices of the charges neutral under the Standard Model; weight-0 parts of adjoints excluded."""
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    q = np.array(list(spec.chiral), float) / cm.U
    d = np.stack([spec.lat.ip(q, v) for v in (a, b, w, y)], 1)
    zero = np.flatnonzero(np.abs(d).max(1) < 1e-6)
    keys = list(spec.chiral)
    out = {}
    for i in zero:
        n = spec.chiral[keys[i]]
        for r in (a, b, w):  # members of non-trivial multiplets have the raised weight too
            up = tuple(int(v) for v in np.round((q[i] + r) * cm.U))
            n -= spec.chiral.get(up, 0)
        assert n >= 0
        if n > 0 and any(keys[i]):
            out[int(i)] = n
    return out


def exact(a, t, sup):
    """Rational x > 0 on the support with sum x_i a_i = -t, or None."""
    m = sp_.Matrix([[int(v) for v in a[i]] for i in sup]).T
    rhs = sp_.Matrix([-int(v) for v in t])
    try:
        sol, par = m.gauss_jordan_solve(rhs)
    except ValueError:
        return None
    if len(par) or any(v <= 0 for v in sol):
        return None
    return [Fr(int(v.p), int(v.q)) for v in sol]


def lp(a, t, idx, cost):
    m = np.array([[float(v) for v in a[i]] for i in idx]).T / 2592
    return linprog(
        cost, A_eq=m, b_eq=-np.array(t, float) / 2592, bounds=(0, None), method="highs-ds"
    )


def farkas(a, t, idx):
    """Rational y with y.a_i >= 0 and y.t > 0."""
    m = np.array([[float(v) for v in a[i]] for i in idx]) / 2592
    tt = np.array(t, float) / 2592
    r = linprog(-tt, A_ub=-m, b_ub=np.zeros(len(m)), bounds=(-1, 1), method="highs-ds")
    for den in (1, 2, 3, 4, 6, 12, 24, 60, 120, 360, 2520):
        y = [int(v) for v in np.round(r.x * den)]
        if all(sum(p * q for p, q in zip(y, a[i], strict=True)) >= 0 for i in idx) and (
            sum(p * q for p, q in zip(y, t, strict=True)) > 0
        ):
            return [str(Fr(v, den)) for v in y]
    return None


def leftover(spec, qs):
    """(rank, roots) of the gauge group that commutes with vevs of charges qs."""
    v = np.array(qs, float) / cm.U
    roots = cm.factors(spec)[1]
    keep = int((np.abs(spec.lat.ip(roots, v)).max(1, initial=0) < 1e-6).sum())
    return spec.lat.r - int(np.linalg.matrix_rank(v @ spec.lat.chol, tol=1e-6)), keep


def study(spec, fr, seeds=60):
    spec.lat.chol = np.linalg.cholesky(spec.lat.gram)
    a, n, _ = coordinates(spec)
    t = n @ a
    keys = list(spec.chiral)
    sing = singlets(spec, fr)
    idx = sorted(sing)
    out = {"singlet components": sum(sing.values()), "different charges": len(idx)}
    r = lp(a, t, idx, np.zeros(len(idx)))
    out["flat with the opposite sign of the term"] = lp(a, -t, idx, np.zeros(len(idx))).status == 0
    if r.status == 2:
        out["D-flat"] = False
        out["Farkas"] = farkas(a, t, idx)
        return out
    roots = [q for q in spec.gauge if any(q)]
    rs = set(roots)
    q = [np.array(keys[i]) for i in idx]
    clash = np.zeros((len(idx), len(idx)), bool)
    for i in range(len(idx)):
        for j in range(len(idx)):
            clash[i, j] = tuple(int(v) for v in q[i] - q[j]) in rs
    rng = np.random.default_rng(7)
    best = None
    for _ in range(seeds):
        order, use = rng.permutation(len(idx)), []
        for i in order:
            if not clash[i, use].any():
                use.append(i)
        sub = [idx[i] for i in use]
        parts = 0
        point = Counter()  # average of exact vertices, until the span of the charges stops growing
        for _ in range(4):
            r = lp(a, t, sub, rng.random(len(sub)))
            if r.status:
                break
            sup = [i for i, x in zip(sub, r.x, strict=True) if x > 1e-9]
            x = exact(a, t, sup)
            if x is None:
                continue
            old = leftover(spec, [keys[i] for i in point]) if point else (99, 99)
            new = Counter(point)
            for i, v in zip(sup, x, strict=True):
                new[i] += v
            now = leftover(spec, [keys[i] for i in new])
            if now < old:
                point, parts = new, parts + 1
        if not point:
            continue
        rank, left = leftover(spec, [keys[i] for i in point])
        score = (rank, left, len(point))
        if best is None or score < best[0]:
            best = (score, sorted(point), [point[i] / parts for i in sorted(point)])
    out["clashes with hidden roots"] = int(clash.sum()) // 2
    if best is None:
        out["D-flat"] = "Cartan only"
        return out
    (rank, left, _), sup, x = best
    # exact check, independent of the solver
    assert all(
        sum(xi * int(a[i][k]) for i, xi in zip(sup, x, strict=True)) == -t[k] for k in range(len(t))
    )
    out |= {
        "D-flat": True,
        "unbroken (rank, roots)": [rank, left],
        "vevs": len(sup),
        "solution": [
            {"charge over 432": [int(v) for v in keys[i]], "|phi|^2": str(v), "copies": sing[i]}
            for i, v in zip(sup, x, strict=True)
        ],
    }
    # singlets that can take part in some D-flat point (Cartan part)
    flat = 0
    for i in range(len(idx)):
        cost = np.zeros(len(idx))
        cost[i] = -1
        z = lp(a, t, idx, cost)
        if z.status == 3 or (z.status == 0 and z.x[i] > 1e-9):
            flat += 1
    out["charges that can be on"] = flat
    return out


def main(path, table, rows, out, seeds=60):
    done = [json.loads(x) for x in open(table, encoding="utf8")]
    todo = range(len(done)) if rows == "all" else map(int, rows.split(","))
    open(out, "w").close()
    for row in todo:
        if row == 28:  # belongs to the task a2cubed-flat
            continue
        for r in done[row]["models"]:
            if r["difference with the author's index, all charges"] != 0:
                continue
            o, tor = r["order"], r["torsion"]
            for _, _, mod, fr in cm.models(path, row, (o,), (tor,), (0,)):
                s = {
                    "row": row,
                    "order": o,
                    "torsion": tor,
                    **study(cm.Spectrum(mod), fr, int(seeds)),
                }
                with open(out, "a", encoding="utf8") as fo:
                    fo.write(json.dumps(s) + "\n")
                print(
                    {k: v for k, v in s.items() if k not in ("solution", "Farkas")},
                    round(cm.memory()),
                    "MB",
                    flush=True,
                )


if __name__ == "__main__":
    main(*sys.argv[1:])
