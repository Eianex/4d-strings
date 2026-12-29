# ruff: noqa: E501, E741
r"""The other known columns for the strings that pass both filters: one heavy family, orders of uude and QQQL and of the exchange of an even d pair, mu, and the hidden pair of dilaton-target kept whole  (task forces-filter, step 3)

Orders: least number of even neutral values allowed by D = 0 and the parity, exact momentum rule (necessary; size not computed), over ALL odd copies, so a lower bound for the light families.
hidden pair: confining groups + two factors with C1 = 3, 4, 5 < C2 and T2 >= 3 (C2 - C1) whole, D = 0, every U(1) broken, all extra pairs and the matter of the pair massive.
joint: m_S where the 1/alpha asked by the smaller group (x = C1 (3.1 - 0.159 ln(m_S / 1e9)), from the table of dilaton-target, heuristic) lies in the range allowed by the forces.
Run: python FILE OUT.json PARITY.json ...
"""
import json
import sys
import time

import numpy as np
from forces_filter_lists import extra, index
from forces_filter_parity import factors, left, load, neutrinos, zero_doublets
from forces_filter_rule import MS, floor
from scipy.optimize import Bounds, LinearConstraint, milp
from sixth_shifts_orders import C3, PLANE, Q3, R
from sixth_susy_parity import Even, pairs, parities
from sixth_susy_yukawa import pick


def least(M, groups, on, top=10, limit=40):
    """sixth_shifts_orders.least for left lattices of any dimension: (least number of values, status)."""
    if any(not len(g) for g in groups):
        return None, "no fields"
    F = np.concatenate(groups)
    n, m = len(F), len(on)
    r = np.concatenate([R[p] for p in PLANE])
    U = np.linalg.svd(M.P, full_matrices=False)
    U = U[2][U[1] > 1e-6]
    rows, rhs = [np.c_[U @ M.P[F].T, U @ M.P[on].T, np.zeros((len(U), 17))], np.c_[M.k[F].T, M.k[on].T, r.T]], [np.zeros(len(U)), np.zeros(8 if M.k.shape[1] == 8 else M.k.shape[1])]
    o = 0
    for a, p in enumerate(PLANE):
        v = np.zeros(17)
        v[o:o + len(p)] = -1
        o += len(p)
        rows.append(np.r_[M.h[F, a], M.h[on, a], v][None])
        rhs.append(np.ones(1))
    o = 0
    for g in groups:
        v = np.zeros(n + m + 17)
        v[o:o + len(g)] = 1
        o += len(g)
        rows.append(v[None])
        rhs.append(np.ones(1))
    A, b = np.vstack(rows), np.concatenate(rhs)
    c = np.r_[np.zeros(n), np.ones(m), np.zeros(17)]
    z = milp(c, constraints=[LinearConstraint(A, b - 1e-5, b + 1e-5), LinearConstraint(c[None], 0, top)], integrality=np.ones(len(c)), bounds=Bounds(0, np.r_[np.ones(n), np.full(m + 17, top)]), options={"time_limit": limit})
    if z.x is None:
        return None, "none" if z.status == 2 else "time"
    return int(round(z.fun)), "ok" if z.status == 0 else "bound only"


def orders(M, odd, v):
    on = np.array([i for k in v.i for i in v.kinds[k]])
    p = lambda c, w, y, q: (lambda i: i[odd[i] == q])(pick(M.P, M.c, M.w, M.Y, (c, w, y)))      # noqa: E731
    a, neg = M.at, lambda c: (-c[0], -c[1])                                # noqa: E731
    u, d = [p(c, 0, -4, True) for c in C3], [p(c, 0, 2, True) for c in C3]
    Q = [p(c, w, 1, True) for c, w in Q3]
    e, L = a["e"][odd[a["e"]]], a["L-"][odd[a["L-"]]]
    D, Db = [p(neg(c), 0, -2, False) for c in C3], [p(c, 0, 2, False) for c in C3]
    Hu, Hd = a["Hu-"][~odd[a["Hu-"]]], a["L+"][~odd[a["L+"]]]
    QQ = [p(c, w, 1, True) for c, w in (((1, 0), 1), ((-1, 1), -1))]
    f = {"uude": (u[0], u[1], d[2], e), "QQQL": (*Q, L), "u e D": (u[0], e, D[0]), "u d D~": (u[0], d[1], Db[2]), "Q Q D": (*QQ, D[2]), "Q L D~": (Q[0], L, Db[0]), "mass D D~": (D[0], Db[0]), "mu": (Hu, Hd)}
    return {k: least(M, g, on)[0 if k not in ("uude", "QQQL") else slice(None)] for k, g in f.items()}


def whole(M, r, m, odd):
    """The hidden pairs that pass by index, and what happens when both groups are kept whole."""
    F, conf, out = factors(M), r["confining"], []
    for a in F:
        for b in F:
            if not (3 <= a[1] <= 5 and a[1] < b[1] and b[2] >= 3 * (b[1] - a[1])):
                continue
            o = {"pair": [a, b]}
            names = sorted({*conf, a[0], b[0]})
            v = Even(M, odd, names)
            o["D = 0"] = bool(len(v.p) and v.solvable())
            if o["D = 0"]:
                v.prepare()
                o["U(1) left"], o["neutrinos"] = left(v), neutrinos(v, odd)
                p = pairs(v, odd) + zero_doublets(v, odd)
                o["never massive"] = float(sum(x[3] for x in p))
                o["T never massive"] = []
                for f in (a, b):                                          # index of the matter of the kept group without a mass
                    s = M.al[int(f[0].split(":")[1])][1]
                    q = M.P @ np.linalg.pinv(s) @ s
                    w, lost = (q * q).sum(1) / (2 * len(s)), 0.
                    for g in (True, False):
                        J = np.flatnonzero((w > 1e-6) & (odd == g))
                        if len(J):
                            lost += w[J].sum() * (1 - v.match(v.table(J, J)) / len(J))
                    o["T never massive"].append(round(float(lost), 2))
            out.append(o)
    return out


def content(r):
    at = {}
    N = {(k.split()[0], float(k.split()[1])): v for k, v in r["numbers"].items()} if "numbers" in r else r["N"]
    for k, n in extra(N).items():
        y, w, c = index(*k)
        z = (y, w, c) if w or c else (1., 0, 0)
        at[z] = at.get(z, 0) + (n if w or c else n * y)
    return np.array(list(at)), list(at.values()), r["kY"]


def joint(r, C1):
    """[least and largest m_S where x(C1, m_S) is allowed by the forces, and at the best m_S the largest floor of the pair masses in units of M]."""
    c, ok = content(r), {}
    for t in np.arange(9, 11.71, .3):
        f = floor(*c, 10**t, x=np.array([C1 * (3.1 - .159 * np.log(10**(t - 9)))]))
        if f:
            ok[float(10**t)] = f[0]
    b = max(ok, key=ok.get, default=None)
    return [min(ok), max(ok), b, ok[b]] if ok else None


if __name__ == "__main__":
    from sixth_susy_scan import numbers
    res, t0 = [], time.time()
    for path in sys.argv[2:]:
        for r in json.load(open(path))["rows"]:
            ms = [m for m in r.get("models", []) if not m["never massive"] and m["forces"]["1e+09"]]
            if not ms:
                continue
            M = load(r)
            r["N"] = numbers(M.P, M.c, M.w, M.Y)
            _, X2, _ = parities(M)
            r["joint"] = {f"C1 = {c}": joint(r, c) for c in (2, 3, 4, 5)}
            r["floor"] = {f"{m:.0e}": floor(*content(r), m, x=np.arange(4, 40, .25)) for m in MS}
            for m in ms:
                odd = (X2 @ np.array(m["z"]) % 2).astype(bool)
                v = Even(M, odd, r["confining"]).prepare()
                m["orders"], m["hidden pairs"] = orders(M, odd, v), whole(M, r, m, odd)
                print(r["list"], r["n"] if "n" in r else r["V"], round(r["kY"], 3), r["extra [Q, u, d, H, e]"], r["fractional pairs"], r["confining"], [f[:3] for f in r["hidden factors"]], "|", [x[0] for x in m["ranks"].values()], "x", m["forces"]["1e+09"], m["forces"]["1e+11"], "|", m["orders"], "|", m["hidden pairs"], "|", r["joint"], r["floor"], round(time.time() - t0), flush=True)
            del r["N"]
            r["models"] = ms
            res.append(r)
            json.dump(res, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
    print(len(res), "strings")
