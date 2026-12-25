# ruff: noqa: E501
"""Exact zeros of F and D, equation by equation, against points where V is only small (task b565-top-rule).

V < 1e-30 does not see an equation whose terms are all below 1e-15: such a point can keep a mass that no zero has. Here every equation is divided by the sum of the moduli of its
own terms, S_i, and the unknowns are log v: R_i = sum t / sum |t|. The fields that are off (below a threshold) are exactly zero and their equations are kept too. Newton with a pseudoinverse;
an exact zero reaches max |R_i| < 1e-10 in double precision, because both F_i / S_i and its derivative are known to 1e-15 whatever the size of S_i.
`fine` and `sharp` are copies of the functions of su3_551d_walk.py (branch 551d-su3 @ b64b2a08), V in 113-bit numbers; `certify` asks V < 1e-50.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl VACUA.json [exact|random] [NAME]
"""

import json
import sys

import a2cubed_28_joint_walk as wk
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr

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


def fine(m, v, k, steps=12, cut=1e-13, coef=None):
    """F = D = 0 once more with 113-bit numbers (np.longdouble on aarch64), steps from the double pseudoinverse: (v, V, W by degree, largest mass scale skipped).
    Fields at zero stay at zero. In double precision W is known only to about 1e-17, which is larger than the W_0 that matters when P is small."""
    assert np.finfo(np.longdouble).nmant > 100
    x = np.asarray(m.x)
    x, c = x[x.sum(1) <= k], np.asarray(m.c if coef is None else coef)[x.sum(1) <= k].astype(np.clongdouble)
    on = np.flatnonzero(np.abs(v) > 1e-9)
    keep = x[:, np.setdiff1d(np.arange(m.n), on)].sum(1)
    x1, c1 = x[keep <= 1], c[keep <= 1]                                  # terms with two fields at zero give nothing to F
    pos = np.array([np.r_[np.repeat(np.arange(m.n), r), np.full(k - r.sum(), m.n)] for r in x1], dtype=int).reshape(-1, k)
    qq, xi, ops = m.Q.astype(np.longdouble), np.asarray(m.xi).astype(np.longdouble), [np.asarray(o).astype(np.longdouble) for o in m.op]
    s = np.sqrt(np.longdouble(0.5))
    y = np.where(np.abs(v) > 1e-9, v, 0).astype(np.clongdouble)

    def res(y):
        e = np.append(y, 1)[pos]
        f = np.zeros(m.n + 1, np.clongdouble)
        for a in range(k):                                               # product without the a-th factor
            np.add.at(f, pos[:, a], c1 * np.delete(e, a, 1).prod(1))
        d = s * ((np.abs(y) ** 2) @ qq - xi)
        o = [np.array([z.real, z.imag]) for z in (y.conj() @ a @ y for a in ops)]
        return np.concatenate([f[:-1].real, f[:-1].imag, d, *o]), e

    best = None
    for _ in range(steps):
        r, e = res(y)
        V = float((r**2).sum())
        if best is None or V < best[1]:
            best = y, V, e
        if V < 1e-58:
            break
        _, j = m.residual(np.r_[y.real, y.imag].astype(float), k)
        n = np.where(np.abs(j) > 1e-60, j, 0)[:, np.r_[on, on + m.n]]
        try:
            a, b, h = np.linalg.svd(n, full_matrices=False)
        except np.linalg.LinAlgError:
            break
        g = b > cut * b[0]
        z = max(np.abs(r).max(), np.longdouble(1e-60))
        dz = (h[g].T @ ((a[:, g].T @ (r / z).astype(float)) / b[g])).astype(np.longdouble) * z
        if np.abs(dz).max() > 0.02:
            break
        y = y.copy()
        y[on] -= dz[: len(on)] + 1j * dz[len(on):]
    y, V, e = best
    t, d = c1 * e.prod(1), x1.sum(1)
    w = {int(q): complex(t[d == q].sum()) for q in np.unique(d)}
    return y, V, w, float(abs(t.sum()))


def sharp(m):
    """Coefficients of W made invariant under the unbroken-before-vevs hidden SU(2) to 1e-30: the draw projects in double precision, and the 1e-16 left over puts a floor of
    about 1e-20 under F and W in the classes with a hidden root (14 generators)."""
    n, c = np.asarray(m.x), np.asarray(m.c).astype(np.clongdouble)
    if not m.op:
        return c
    at, r, q, w = {}, [], [], []
    for a, o in enumerate(m.op):
        for t, e in enumerate(n):
            for i in np.flatnonzero(e):
                for j in np.flatnonzero(o[:, i]):
                    y = e.copy()
                    y[i] -= 1
                    y[j] += 1
                    r.append(at.setdefault((a, y.tobytes()), len(at)))
                    q.append(t)
                    w.append(e[i] * o[j, i])
    if not r:
        return c
    r, q, w = np.array(r), np.array(q), np.array(w)
    big = csr_matrix((w.astype(float), (r, q)), shape=(len(at), len(n)))
    for _ in range(4):
        f = np.zeros(len(at), np.clongdouble)
        np.add.at(f, r, w.astype(np.longdouble) * c[q])
        z = np.abs(f).max()
        if z < 1e-31:
            break
        g = (f / z).astype(complex)
        c = c - z * (lsmr(big, g.real, atol=1e-14, btol=1e-14)[0] + 1j * lsmr(big, g.imag, atol=1e-14, btol=1e-14)[0]).astype(np.clongdouble)
    print("    invariance left", float(np.abs(f).max()), flush=True)
    return c


def certify(m, v, k, cut=1e-15):
    """(v in 113-bit numbers and back, V, relative residual): a vacuum counts with V < 1e-50. The coefficients are first made invariant to 1e-30 (`sharp`)."""
    y, V, _, _ = fine(m, v, k, 30, cut, sharp(m))
    x = y.astype(complex)
    newton(m, x, k, 0)
    return x, V, float(np.abs(system(m, x, k)[0]).max())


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
