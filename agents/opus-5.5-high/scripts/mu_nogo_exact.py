# ruff: noqa: E501
"""Exact certificates for chosen sets of mu-nogo: whole-number covectors that forbid mu, |v|^2 as fractions for D = 0 with the
Fayet-Iliopoulos term, and the depth rule. Run: python FILE DEFINITIONS CHECK|KEYS CONTENT SETS.jsonl OUT.jsonl LINE,LINE...
(lines of the file that belong to the content, from 0)
"""

import json
import sys
from fractions import Fraction as Fr
from math import lcm

import a2cubed_51_cone as co
import mu_nogo_cuts as mc
import mu_nogo_identity as mi
import mu_nogo_program as mp
import numpy as np
from mu_nogo_sizes import kaehler
from scipy.optimize import linprog


def reduce(rows, n):
    base, piv = [], []
    for r in rows:
        v = [Fr(int(x)) for x in r]
        for b, p in zip(base, piv, strict=True):
            if v[p]:
                k = v[p]
                v = [x - k * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            continue
        k = v[p]
        v = [x / k for x in v]
        for j, b in enumerate(base):
            if b[p]:
                k = b[p]
                base[j] = [x - k * w for x, w in zip(b, v, strict=True)]
        base.append(v)
        piv.append(p)
    return base, piv


def covector(m, v, h, ls):
    """Integers (y; n) with y.q + n.6r_B >= 0 on v and y.(q_h + q_l) + n.(6r_h + 6r_l + 6) > 0 for every l of ls, or None."""
    a = np.c_[m.q[v][:, m.col], m.r[v]].astype(object)
    e = np.array([[*(m.q[h] + m.q[j])[m.col], *(m.r[h] + m.r[j] + 6)] for j in ls], object)
    s = np.r_[m.sc, [6.0] * 3]
    af, ef, n = a.astype(float) / s, e.astype(float) / s, a.shape[1]
    z = linprog(np.r_[np.zeros(n), -1], A_ub=np.r_[np.c_[-af, np.zeros(len(a))], np.c_[-ef, np.ones(len(e))]], b_ub=np.zeros(len(a) + len(e)),
                bounds=[(-1, 1)] * (n - 3) + [(0, 1)] * 3 + [(None, 1)], method="highs")  # fmt: skip
    if z.status or z.x[-1] < 1e-7:
        return None
    y0 = z.x[:n] / s
    zero = [list(a[i]) for i in np.flatnonzero(np.abs(af @ z.x[:n]) < 1e-8)] + [[int(k == n - 3 + j) for k in range(n)] for j in range(3) if z.x[n - 3 + j] < 1e-9]
    base, piv = reduce(zero, n)
    top = float(np.abs(y0).max())
    for den in (10**2, 10**4, 10**6, 10**8):
        y = [Fr(0)] * n
        for k in range(n):
            if k not in piv:
                y[k] = Fr(float(y0[k] / top)).limit_denominator(den)
        for b, p in zip(base, piv, strict=True):
            y[p] = -sum((b[k] * y[k] for k in range(n) if k not in piv), Fr(0))
        d = lcm(*(x.denominator for x in y))
        w = np.array([int(x * d) for x in y], object)
        if min(w[-3:]) >= 0 and min(a @ w) >= 0 and min(e @ w) > 0:
            return w
    return None


def flat(m, v):
    """Fractions |v|^2 > 0 with sum |v|^2 q = -Tr q on every charge."""
    full = np.vstack([m.q[v], m.t[None] if m.t.ndim == 1 else m.t]).astype(object)
    n = len(v)
    a = m.qf[v].T
    z = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[a, np.zeros(len(a))], b_eq=-m.tf, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(None, 1)], method="highs")
    if z.status or z.x[-1] <= 1e-9:
        return None
    rows = [[*c[:-1], c[-1]] for c in full.T.tolist()]  # sum x q + t = 0
    base, piv = reduce(rows, n)
    for den in (10**3, 10**5, 10**7, 10**9):
        x = [Fr(float(k)).limit_denominator(den) for k in z.x[:n]]
        for b, p in zip(base, piv, strict=True):
            x[p] = -b[n] - sum((b[k] * x[k] for k in range(n) if k not in piv), Fr(0))
        if min(x) > 0 and all(sum((Fr(int(q)) * y for q, y in zip(c[:-1], x, strict=True)), Fr(int(c[-1]))) == 0 for c in full.T.tolist()):
            return x
    return None


def main(defs, check, name, sets, out, which):
    m, f, g = mp.model(defs, check, name)
    at, ls = {m.name(i): i for i in range(len(g.comp))}, co.sets(m, co.L)
    rows = [r for r in map(json.loads, open(sets, encoding="utf8")) if r["content"] == name]
    kappa = [Fr(k) for k in mi.study(f, g)["kappa"]]
    for k in map(int, which.split(",")):
        r = rows[k]
        h, hd, v = at[r["H_u"]], at[r["H_d"]], [at[x] for x in r["names"]]
        one = covector(m, v, h, ls)
        each = [one] if one is not None else [covector(m, v, h, [j]) for j in ls]
        d, _ = mc.deficits(m, g, v, h, hd)
        x = flat(m, v)
        res = {"content": name, "line": k, "H_u": r["H_u"], "H_d": r["H_d"], "vevs": len(v), "one covector for all L": one is not None, "every L forbidden, exact": all(c is not None for c in each),
               "D = 0 exact": x is not None, "missing": mc.missing(d), "ranks": d, "Kaehler [conjugate, holomorphic]": kaehler(m, g, v, (h, hd)), "one component per multiplet": len({g.comp[i][0] for i in v}) == len(v)}  # fmt: skip
        if one is not None:
            c, n = one, one[-3:]
            val = lambda i, c=c: int(m.q[i][m.col] @ c[:-3] + m.r[i] @ c[-3:])  # noqa: E731
            w = 6 * int(sum(n))
            left = val(h) + val(hd) + w
            res |= {"m + w": left, "w": w, "vevs with X > 0": sum(val(i) > 0 for i in v), "kappa.n": str(sum(a * int(b) * 6 for a, b in zip(kappa, n, strict=True))),
                    "leptonic minus quark depth": str(left - sum(a * int(b) * 6 for a, b in zip(kappa, n, strict=True)))}  # fmt: skip
            lep = -sum(val(i) for i in [*ls, *co.sets(m, co.HU), *co.sets(m, co.E), *co.sets(m, co.ps.bar(co.E))]) + val(h) + val(hd)
            down = -sum(val(i) for t in (co.Q, co.ps.bar(co.Q), co.D, co.ps.bar(co.D)) for i in co.sets(m, t))
            n_lep, n_down = len(ls) - 1 + len(co.sets(m, co.ps.bar(co.E))), len(co.sets(m, co.Q)) + len(co.sets(m, co.ps.bar(co.D)))
            lep, down = lep - 3 * val(hd) - n_lep * w, down - 3 * val(hd) - n_down * w
            real = Fr(0)
            for t, ids in m.set.items():
                if t != ps_one and (t == co.ps.bar(t) or t[0] == 2):
                    k2 = 2 if t == co.ps.bar(t) else 1
                    ids2 = ids if k2 == 2 else [*ids, *m.set[co.ps.bar(t)]]
                    real += Fr(mi.coefficient(t), k2) * (-w * len(ids) - k2 * sum(val(i) for i in ids2)) if k2 == 2 else mi.coefficient(t) * (-w * len(ids) - sum(val(i) for i in ids2))
            res |= {"depth of lepton side": lep, "depth of down side": down, "real types": str(real), "rule holds": Fr(left) == Fr(res["kappa.n"]) + lep - down + real, "covector": [int(z) for z in one]}
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(res | {"names": r["names"], "|v|^2": [str(z) for z in x] if x else None}) + "\n")
        print(json.dumps({a: b for a, b in res.items() if a not in ("covector",)}), flush=True)


ps_one = co.ps.ONE
if __name__ == "__main__":
    main(*sys.argv[1:])
