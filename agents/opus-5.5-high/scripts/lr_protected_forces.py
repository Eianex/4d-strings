# ruff: noqa: E501
"""One-loop forces with v_R for the characters of lr_protected_ceiling.py (task lr-protected).

Orders: with only the step-1 singlets on, the least total number of vevs of the r x r minors of each mass matrix; their differences are the effective orders
(least possible for any vacuum with this symmetry). One e pair (the charged partner of chi, chi') stays light and is eaten at v_R.
Above v_R: W_R (-6) and the chi pair (+2) in 6Y^2/6. 1/alpha_R follows the doublets of SU(2)_R that stay light in step 1 (weights of the null vectors).
Three questions: (a) natural orders with one eps; (b) the same with n masses chosen freely; (c) every mass free (no vacuum can do better).
Constants and conventions as in lr_check_forces.py of local-lr-check @ 546701dc (written again here). Superpartners 1 to 10 TeV, or free up to 1e12 GeV.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE WIDE2.json CEILING.json OUT.json K [NAME,..] [WORD of the symmetry]
"""

import itertools
import json
import sys
from math import log, pi

import a2cubed_51_check_rules as ru
import lr_protected_ceiling as ce
import lr_protected_survey as sv
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog

MZ, INV = 91.1876, np.array([(1 - 0.23122) * 127.951, 0.23122 * 127.951, 1 / 0.1180])
K, SM, MSSM = np.array([10 / 3, 2, 2]), np.array([41 / 6, -19 / 6, -7]), np.array([11.0, 1, -3])
B = {"d": (2 / 3, 0, 1), "u": (8 / 3, 0, 1), "L": (1, 1, 0), "e": (2, 0, 0), "Q": (1 / 3, 3, 2), "6": (8 / 3, 0, 5), "3": (0, 2, 0), "8": (0, 0, 3)}


def minors(a):
    """Effective orders: differences of the least cost of a matching of size 1, 2, ... in a matrix of orders (inf: no term)."""
    big, (m, n) = 1e4, a.shape
    c, tot = np.where(np.isfinite(a), a, big), [0.0]
    for r in range(1, min(m, n) + 1):
        x = np.zeros((m + n - r, m + n - r))                             # m - r rows and n - r columns go to dummies
        x[:m, :n] = c
        x[m:, n:] = 10 * big
        i, j = linear_sum_assignment(x)
        t = float(x[i, j].sum())
        if t >= big:
            break
        tot.append(t)
    return [int(v) for v in np.diff(tot)]


def scale(x):
    g = (4 * pi / x) ** 0.5
    return 5.27e17 * g, 1.22e18 * g


def fit(pairs, eps, x, free=(), top=1e4, kr=1, light=2.0, alpha=1.0, chosen=(), vr=True, shift=0.0):
    """Least miss over m_S, v_R and the masses in `free` (types) or `chosen` (indices): (miss, m_S, v_R, 1/alpha_R(v_R), chosen masses)."""
    ms, st = scale(x)
    r = INV - SM / 2 / pi * log(ms / MZ) - K * x + shift
    cols, bd, ar = [(MSSM - SM) / 2 / pi], [(log(ms / top), log(ms / 1e3))], kr * x
    cols.append(np.array([-4.0 if vr else 0, 0, 0]) / 2 / pi)
    bd.append((0, log(ms / 1e3)))
    for i, (t, k) in enumerate(pairs):
        if t in free or i in chosen:
            cols.append(np.array(B[t]) / 2 / pi)
            bd.append((0, log(ms / 1e3)))
        else:
            r = r - np.array(B[t]) * max(0.0, log(ms / (st * eps**k))) / 2 / pi
    a = np.array(cols).T
    n = a.shape[1]
    rows, rhs = [np.r_[q, -1] for q in a] + [np.r_[-q, -1] for q in a], [*r, *(-r)]
    br = -6 + light
    if vr and alpha is not None:
        rows.append(np.r_[0, -br / 2 / pi, np.zeros(n - 1)])
        rhs.append(ar - alpha)
    s = linprog(np.r_[np.zeros(n), 1], A_ub=np.array(rows), b_ub=rhs, bounds=[*bd, (0, None)], method="highs")
    if s.status:
        return None
    return float(s.fun), ms * np.exp(-s.x[0]), ms * np.exp(-s.x[1]), ar + br * s.x[1] / 2 / pi, (ms * np.exp(-s.x[2:-1])).tolist()


def best(pairs, epss, **kw):
    out = [(z[0], float(e), float(x), *z[1:]) for e in epss for x in np.arange(6, 20.1, 0.5) if (z := fit(pairs, e, x, **kw))]
    return min(out) if out else None


def show(b):
    return "none" if b is None else f"{b[0]:.2f} (eps {b[1]:.2f}, 1/a {b[2]:.1f}, m_S {b[3]:.0e}, v_R {b[4]:.0e}, 1/a_R {b[5]:.1f}{', chosen ' + ' '.join(f'{m:.0e}' for m in b[6]) if b[6] else ''})"


def orders(con, c, st, w, e, k, h):
    """Effective orders of every pair with the step-1 singlets on H_u = row h left out; and the light index of SU(2)_R."""
    p = e["p"]
    v = c.co @ np.array(e["chi"]) % p
    x = {key: int(v[i]) for key, i in c.top.items()}
    one = [con.neutral[z] for z in con.by["1"] if not x[z] and not w[z]]
    cei = ce.Ceiling(con, one, [], k)
    out, idx, rng = [], 0.0, np.random.default_rng(0)
    dim = {"Q": 6, "u": 3, "d": 3, "e": 2, "L": 2}         # e counts twice: the other half of its doublet is an N
    rw = weights(con, c, st, w)
    for t, op in (("Q", "Qb Q"), ("u", "ub u"), ("d", "db d"), ("e", "eb e"), ("L", "H L"), ("6", "sixb six"), ("8", "octet octet"), ("3", "W3 W3")):
        if any(r not in con.by for r in op.split()):
            if t in "Qude":
                idx += dim[t] * sum((rw[q] / 2) ** 2 for q in con.by[t])
            continue
        a, b = ru.legs(con, op)
        if t == "L":
            a = [z for z in a if list(z[0]) != list(h)]
            idx += 2 * (rw[tuple(h)] / 2) ** 2
        m = np.full((len(a), len(b)), np.inf)
        for (i, (qa, ia)), (j, (qb, ib)) in itertools.product(enumerate(a), enumerate(b)):
            if (x[qa] + x[qb]) % p == 0:
                g = cei.first([ia, ib], 1)[0]
                m[i, j] = np.inf if g is None else g
        o = minors(m)
        out += [(t, z) for z in o]
        if t in dim:
            r = np.where(np.isfinite(m), rng.normal(size=m.shape) + 1j * rng.normal(size=m.shape), 0)
            nr, nl = ce.null(r), ce.null(r.T)
            idx += dim[t] * float(sum((rw[q[0]] / 2) ** 2 * (np.abs(nr[j]) ** 2).sum() for j, q in enumerate(b)) + sum((rw[q[0]] / 2) ** 2 * (np.abs(nl[i]) ** 2).sum() for i, q in enumerate(a)))
        out += [(t, None)] * (min(m.shape) - len(o))
    return out, idx


def weights(con, c, st, w):
    x = st.r[st.rho[w["rho"]]] if "rho" in w else None
    g = st.g
    return {k: int(round(2 * float(st.q[i] @ g @ x) / float(x @ g @ x))) for k, i in c.top.items()}


def main(wide2, ceiling, out, k, names="", word=""):
    res = []
    rows = [y for y in json.load(open(ceiling)) if (not names or y["name"] in names.split(",")) and word in y["symmetry"]]
    for name, group in itertools.groupby(rows, key=lambda y: y["name"]):
        c = ce.case(name, wide2)
        con, st = ce.fields(name, c), sv.Step(c)
        for y in group:
            w = st.weight(st.rho[y["rho"]])
            w["rho"] = y["rho"]
            h = y["1"]["H_u"][0]["H_u"]
            o, idx = orders(con, c, st, w, y, int(k), h)
            left = [t for t, z in o if z is None]
            pairs = [(t, z) for t, z in o if z is not None]
            print(name, "rho", y["rho"], y["symmetry"], "N", y["net N"], y["invariant"], "H_u", h, "orders", {t: [z for q, z in pairs if q == t] for t in "QudeL638" if any(q == t for q, _ in pairs)}, "without", left, f"light R index {idx:.2f} level {y['level']}", flush=True)
            es, r = (0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5), {"name": name, "rho": y["rho"], "symmetry": y["symmetry"], "net N": y["net N"], "invariant": y["invariant"], "orders": o, "R index": idx}
            for tag, kw in (("natural, m_S <= 10 TeV", {}), ("natural, no light vector", {"vr": False}), ("natural, m_S free", {"top": 1e12}), ("d and L free", {"free": "dL"}), ("all free", {"free": "QudeL638"})):
                b = best(pairs, es, kr=y["level"], light=idx, **kw)
                r[tag] = b
                print("    ", tag, show(b), flush=True)
            res.append(r)
            json.dump(res, open(out, "w"), default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])
