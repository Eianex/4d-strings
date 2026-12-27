# ruff: noqa: E501
r"""Zero of F and D of M15 with the calculated coefficients, and for which values of the others it exists (task relations-4, part 4).

W to degree 12: cubic and quartic terms exact, the calculated ones of degree 5 and 6 (relations4_exact.py), the rest unknown.
find     zeros with the unknown terms drawn or put to zero, moved to small vevs, sharpened
certify  Around a zero y0 of the KNOWN part alone.  E = (F over the sum of the moduli of its known terms, D).  With A a right inverse of DE(y0), y = y0 + A u, G(u) = E(y0 + A u): DG(0) = 1.  If for |u| <= r (largest component)
             |G(0)| + sup |DG - 1| r <= r      and   sup |DG - 1| < 1,
         the map u -> u - G(u) is a contraction and there is a zero.  A term w_m = c_m exp(e_m . y) changes at most by |w_m| (exp(L_m r) - 1) with L_m = |e_m . A| (sum of moduli), so the bound holds for EVERY phase and every
         size up to R of each unknown coefficient, r_m = c_m / (g Lambda)^(k-3), at once.  Largest R by bisection.  Floating point; degrees above the last one kept are not covered.
Run: python FILE find LABELS.pkl FIELDS.pkl CACHE.json ZERO.json TOP SEEDS STARTS OUT.json ['none']
     python FILE certify LABELS.pkl FIELDS.pkl CACHE.json FOUND.json TOP OUT.json
"""

import json
import sys

import controlled_sets_zero as cz
import m4_exact_zero as ez
import mpmath as mp
import numpy as np
import relations4_exact as rx

rx.register()


def problem(labels, fields, cache, on, top, seed):
    p = ez.problem(labels, on, seed, fields, cache, top)
    p.__class__ = type("Z", (cz.Zero,), {})
    p.known = np.array(p.known, bool)
    return p


def find(labels, fields, cache, zero, top, seeds, starts, out, none=""):
    z = json.load(open(zero))
    log0 = np.array(z["draws"][0]["then"][-1]["vevs"])[:, 0]
    res = {"key": z["key"], "on": z["on"], "unknown terms": none or "drawn", "points": []}
    for seed in range(int(seeds)):
        p = problem(labels, fields, cache, z["on"], int(top), 1 + seed)
        if none:
            p.w = p.known.astype(float)
        n, rng, cost, got = p.t.n, np.random.default_rng(seed), [], None
        for s in range(int(starts)):
            ok, c, y = cz.start(p, 0.45, 0, 400, np.r_[log0 + 0.3 * (s % 4) * rng.normal(size=n), rng.uniform(-np.pi, np.pi, n)])
            cost.append(float(f"{c:.0e}"))
            if ok:
                y = p.small(y, 60)
                V, y = p.sharp(y)
                if got is None or y[:n].max() < got[0]:
                    got = y[:n].max(), y, V
        o = {"seed": seed, "costs": cost, "equations": p.ne, "terms known, unknown": [int(p.known.sum()), int((~p.known).sum())], "misfit": float(p.worst)}
        if got:
            _, y, V = got
            o |= {"V": mp.nstr(V, 4), "largest": float(np.exp(y[:n].max())), "median": float(np.median(np.exp(y[:n]))), "series": cz.series(p, y), "flat": p.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]}
        res["points"].append(o)
        print({k: v for k, v in o.items() if k != "vevs"}, flush=True)
        json.dump(res, open(out, "w"))


def matrices(p, y):
    """Scaled system at y with the known terms: residual, Jacobian and, term by term, the complex row e_m."""
    n = p.t.n
    w = np.exp(p.e @ (y[:n] + 1j * y[n:])) * p.val
    s = np.bincount(p.r[p.known], np.abs(w[p.known]), p.ne)
    return w, s


def bound(p, y, R, scale=1.0):
    """Least r/r_max data of the contraction for unknown coefficients up to R: (works, r, Lipschitz constant)."""
    n, ne = p.t.n, p.ne
    w, s = matrices(p, y)
    k = p.known
    x = np.exp(y[:n] + 1j * y[n:])
    f = np.zeros(ne, complex)
    np.add.at(f, p.r[k], w[k])
    jf = np.zeros((ne, n), complex)
    np.add.at(jf, p.r[k], w[k][:, None] * p.e[k])
    jf /= s[:, None]
    d, jd = p.d(y)
    dn = np.maximum(np.abs(jd).max(1), 1e-12)
    keep = np.abs(jd).max(1) > 1e-9
    d, jd, dn = d[keep], jd[keep], dn[keep]
    J = np.vstack([np.c_[jf.real, -jf.imag], np.c_[jf.imag, jf.real], jd / dn[:, None]])
    u, sv, _ = np.linalg.svd(J, full_matrices=False)
    r0 = int((sv > 1e-9 * sv[0]).sum())
    A = np.linalg.pinv(J, rcond=1e-9)                                       # rows of D may be dependent: exact identities of the charges
    dep = r0 < len(J)
    res = np.r_[(f / s).real, (f / s).imag, d / dn]
    ea = p.e @ A[:n] + 1j * (p.e @ A[n:])                                   # e_m . (dlog|v| + i dphase) for every column
    L = np.abs(ea).sum(1)
    un = ~k
    size = np.zeros(len(w))
    size[un] = np.abs(np.exp(p.e[un] @ y[:n])) * (2.5036) ** (p.k[un] - 3) * R
    off = np.bincount(p.r[un], size[un], ne) / s
    g0 = np.r_[off, off, np.zeros(len(d))] + np.abs(res)
    # D: sum |v|^2 q and the hidden steps are sums of exponentials too
    xa = np.exp(2 * y[:n])
    a1 = A[:n]
    ld = 2 * np.abs(a1).sum(1)
    lp = np.abs(A[:n]).sum(1) + np.abs(A[n:]).sum(1)
    q = np.abs(p.q)
    best = None
    for r in np.geomspace(1e-5, 0.5, 60):
        rate = np.zeros(ne)
        np.add.at(rate, p.r[k], np.abs(w[k]) / s[p.r[k]] * np.expm1(L[k] * r) * L[k])
        np.add.at(rate, p.r[un], size[un] / s[p.r[un]] * np.exp(L[un] * r) * L[un])
        dd = [q @ (xa * np.expm1(ld * r) * ld)]
        for e in p.g:
            i, j = np.nonzero(e)
            t = np.abs(e[i, j] * x[i] * x[j])
            v = (t * np.expm1((lp[i] + lp[j]) * r) * (lp[i] + lp[j])).sum()
            dd.append([v])
        dd = np.concatenate([dd[0], *dd[1:], *dd[1:]])[keep] / dn
        lip = np.r_[rate, rate, dd].max()
        if lip < 1 and (g0 + np.r_[rate, rate, dd] * r).max() <= r:
            best = float(r), float(lip)
            break
    return best, {"rank, rows": [r0, len(J)], "dependent rows": dep, "largest |G(0)|": float(g0.max()), "worst equation": p.t.c.name[p.rows[int(off.argmax())]], "largest L of a known term": float(L[k].max()), "off by equation": {p.t.c.name[j]: float(f"{v:.2g}") for j, v in zip(p.rows, off, strict=True)}}


def certify(labels, fields, cache, found, top, out):
    z, res = json.load(open(found)), []
    p = problem(labels, fields, cache, z["on"], int(top), 1)
    for o in z["points"]:
        if "vevs" not in o:
            continue
        y = np.array(o["vevs"]).T.ravel()
        b, info = bound(p, y, 0.0)
        lo, hi = 0.0, 0.0
        if b:
            hi = 1e-3
            while bound(p, y, hi)[0] and hi < 100:
                lo, hi = hi, hi * 1.5
        res.append({"seed": o["seed"], "contraction with the unknown terms off": b, "largest R": lo, "info at R = 1": bound(p, y, 1.0)[1]})
        print(res[-1], flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    {"find": find, "certify": certify}[sys.argv[1]](*sys.argv[2:])
