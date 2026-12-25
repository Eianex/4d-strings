# ruff: noqa: E501
"""Exact zeros of F and D, equation by equation, against points where V is only small (task b565-top-rule).

V < 1e-30 does not see an equation whose terms are all below 1e-15: such a point can keep a mass that no zero has. Here every equation is divided by the sum of the moduli of its
own terms, S_i, and the unknowns are log v: R_i = sum t / sum |t|. The fields that are off (below a threshold) are exactly zero and their equations are kept too. Newton with a pseudoinverse;
an exact zero reaches max |R_i| < 1e-10 in double precision, because both F_i / S_i and its derivative are known to 1e-15 whatever the size of S_i.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl VACUA.json [exact|random] [NAME]
"""

import json
import sys

import a2cubed_28_joint_walk as wk
import numpy as np

PLAIN, GOAL = wk.project, 1e-10


def system(m, v, k):
    """(residual, jacobian in (Re, Im) of log v of the fields that are on, labels)."""
    x, c = m.xarr, m.carr
    on = np.flatnonzero(v)
    off = v == 0
    od = x @ off
    u = np.where(off, 1, v)
    ok = (m.xsum <= k) & (od <= 1)
    x, od = x[ok], od[ok]
    t = c[ok] * np.exp(x @ np.log(u))
    a, r, j, lab = np.abs(t), [], [], []
    z = od == 0
    xo, to, ao = x[z][:, on], t[z], a[z]
    s = ao @ xo
    y = s > 0
    if y.any():
        r.append((to @ xo)[y] / s[y])
        j.append((xo.T @ (to[:, None] * xo))[y] / s[y][:, None])
        lab += on[y].tolist()
    z = ~z
    if z.any():
        which = np.argmax(x[z] * off, 1)
        ids, inv = np.unique(which, return_inverse=True)
        s = np.bincount(inv, a[z])
        r.append((np.bincount(inv, t[z].real) + 1j * np.bincount(inv, t[z].imag)) / s)
        q = np.zeros((len(ids), len(on)), complex)
        np.add.at(q, inv, t[z][:, None] * x[z][:, on])
        j.append(q / s[:, None])
        lab += ids.tolist()
    n = len(on)
    r, j = (np.concatenate(r), np.vstack(j)) if r else (np.zeros(0, complex), np.zeros((0, n), complex))
    rr, jj = [r.real, r.imag], [np.c_[j.real, -j.imag], np.c_[j.imag, j.real]]
    a2, e = np.abs(v[on]) ** 2, np.abs(m.xi).max()
    rr.append((a2 @ m.Q[on] - m.xi) / e)
    jj.append(np.c_[2 * (m.Q[on] * a2[:, None]).T / e, np.zeros((m.Q.shape[1], n))])
    for g in m.op:
        w = v[on].conj()[:, None] * g[np.ix_(on, on)] * v[on][None]
        s = np.abs(w).sum()
        if s > 0:
            o, da = w.sum() / s, (w.sum(1) + w.sum(0)) / s               # o = conj(v_a) g_ab v_b; d/d log |v|, and the phases
            db = 1j * (w.sum(0) - w.sum(1)) / s
            rr.append(np.array([o.real, o.imag]))
            jj.append(np.array([np.r_[da.real, db.real], np.r_[da.imag, db.imag]]))
    return np.concatenate(rr), np.vstack(jj), lab, on


def newton(m, v, k, steps=40, cut=1e-9):
    if getattr(m, "xold", None) is not m.x:
        m.xold, m.xarr, m.carr = m.x, np.asarray(m.x, float), np.asarray(m.c)
        m.xsum = m.xarr.sum(1)
    last, e = np.inf, 9.0
    for s in range(steps + 1):
        r, j, _, on = system(m, v, k)
        e = np.abs(r).max()
        if e < GOAL or s == steps or (s > 12 and e > 0.5 * last):
            break
        if s % 6 == 0:
            last = e
        d = -np.linalg.pinv(j, rcond=cut) @ r
        d = d * min(1, 0.5 / np.abs(d).max())
        n, v = len(on), v.copy()
        v[on] = v[on] * np.exp(d[:n] + 1j * d[n:])
        if not np.isfinite(v).all() or np.abs(v).max() > 1.5:
            return v, 9.0
    return v, float(e)


def project(m, v, k, steps=12, cut=wk.CUT, goal=1e-31, lows=(1e-9, 1e-6, 1e-4)):
    """Same use as a2cubed_28_joint_walk.project: (v, V), V = 1 unless v is an exact zero equation by equation."""
    v, V = PLAIN(m, v, k, steps + 4, cut, 1e-26)
    if V > 1e-16:
        return v, max(V, 1e-29)
    seen = set()
    for low in lows:
        x = np.where(np.abs(v) > low, v, 0)
        if (q := int((x != 0).sum())) in seen:
            continue
        seen.add(q)
        x, e = newton(m, x, k)
        if e < GOAL and np.abs(np.abs(x) - np.abs(v)).max() < 0.05:
            return x, min(float((m.residual(wk.real(x), k)[0] ** 2).sum()), 9e-31)
    return v, 1.0


def main(path, file, mode="exact", name=""):
    import b565_top_rule_walk as tw
    import b565_walk as bk

    d, m, p = (tw.setup if mode == "exact" else bk.setup)(path, 8)
    for q, r in json.loads(open(file, encoding="utf8").read()).items():
        if f"class {d['line']}," not in q or name not in q:
            continue
        m.draw(np.random.default_rng(r["seed"]))
        v = np.array([complex(*z) for z in r["v"]])
        newton(m, np.where(np.abs(v) > 1e-9, v, 0), 8, 0)
        s = system(m, np.where(np.abs(v) > 1e-9, v, 0), 8)
        print(q, "V", f"{r['V']:.0e}", "largest relative residual as stored", round(float(np.abs(s[0]).max()), 3), flush=True)

        def show(t, v):
            p.draw(np.random.default_rng(100))
            r = p.numbers(v)  # noqa: B023
            print("   ", t, {z: [float(f"{y:.0e}") for y in r[z]] for z in p.kinds}, "top", round(r["top weight"], 2), "y_t", float(f"{r['yu'][2]:.1e}"), "mu", float(f"{r['mu']:.0e}"), flush=True)

        show("stored", v)
        for low in (1e-9, 1e-6, 1e-4, 1e-3):
            x, e = newton(m, np.where(np.abs(v) > low, v, 0), 8, 60)
            show(f"vevs above {low:g}: {int((np.abs(v) > low).sum())} on, relative residual {e:.0e}, moved {np.abs(np.abs(x) - np.abs(v)).max():.0e}", x)


if __name__ == "__main__":
    main(*sys.argv[1:])
