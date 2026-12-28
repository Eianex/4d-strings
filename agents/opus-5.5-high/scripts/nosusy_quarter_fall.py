# ruff: noqa: E501, E741
r"""Tree quartic couplings, one-loop masses and falling directions of the quarter-turn strings  (task nosusy-quarter).

Quartic: for two complex scalars (w_1; k_1), (w_2; k_2) the four-point amplitude 1 1* 2 2* is a sum of integrals I(a, a') = int d^2z z^a zbar^a' |1 - z|^(..); with s, t, u -> 0 it is
    C + A_t (s - u)/t + A_s (t - u)/s + A_u (t - s)/u    (exchange of gauge bosons; no scalar poles in a string without cubic terms),    and the potential is V = lam_12 |1|^2 |2|^2, lam_12 = -C;  lam_11/2 |1|^4 with lam_11 = -C/2.
Averaged over the phases V_tree = (1/2) t.lam.t, t = |phi|^2.  A direction t >= 0 with t.lam.t = 0 and m2.t < 0 falls, whatever the phases do on average.
Run: python FILE STRINGS.json TABLES.npz OUT.json [index ...]
"""
import json
import sys
import time
from collections import Counter
from pathlib import Path

import mpmath as mp
import numpy as np
from nosusy_quarter import FS, current, model, scalars
from origin21_quarter import niemeier
from origin22_half import Left
from scipy.optimize import linprog

mp.mp.dps = 40
MEMO = {}


def pieces(k0, F=FS):
    return F[np.abs(F @ k0 + 1) < 1e-6] + k0


def contact(W, nf, n0):
    """Constant part of the amplitude and misfit.  W = w1.w2, nf = {k1.(k2 + f)}, n0 = k1.k2."""
    key = round(8 * W), tuple(sorted(round(8 * x) for x in nf)), round(8 * n0)
    if key in MEMO:
        return MEMO[key]
    W, nf, n0 = mp.mpf(key[0]) / 8, [mp.mpf(x) / 8 for x in key[1]], mp.mpf(key[2]) / 8

    def whole_plane(a, b, t):
        return mp.gamma(1 + a) * mp.gamma(t - 1) * mp.gamma(1 - b - t) * mp.rgamma(-b) * mp.rgamma(2 - t) * mp.rgamma(a + t)
    pts = [(mp.mpf(x) * mp.mpf("1e-9"), mp.mpf(y) * mp.mpf("1e-9")) for x, y in ((3, 1), (1, 2), (-2, 5), (4, -1), (2, 7), (-3, 1), (5, 3))]
    M, b = mp.matrix(len(pts), 4), mp.matrix(len(pts), 1)
    for i, (t, m) in enumerate(pts):
        s = -t - m
        M[i, 0], M[i, 1], M[i, 2], M[i, 3] = 1, (s - m) / t, (t - m) / s, (t - s) / m
        b[i] = sum(whole_plane(m - W, m - n, t) for n in nf) / len(nf) - t * whole_plane(m - W, m - n0, t)
    x = mp.lu_solve(M, b)
    MEMO[key] = float(x[0]), float(mp.norm(M * x - b))
    return MEMO[key]


def build(r):
    L = Left(niemeier(r["lattice"])[0], np.array(r["frame"]))

    def snap(x, n):
        c = np.linalg.solve(L.G, L.L @ np.array(x)) * n
        assert np.abs(c - np.round(c)).max() < 1e-4
        return np.round(c) @ L.L / n
    return model(L, snap(r["v"], 4), snap(r["d"], 2), [(snap(x, 4), k) for x, k in r.get("T", [])])


def half(sc):
    """One of each particle-antiparticle pair."""
    return [x for x in sc if (z := np.round(np.r_[x[2], x[1]], 5))[np.flatnonzero(np.abs(z) > 1e-4)[0]] > 0]


def quartic(sc, F=FS):
    w, k = np.array([x[1] for x in sc]), np.array([x[2] for x in sc])
    W, K = w @ w.T, k @ k.T
    nf = [np.sort(np.round(8 * k @ pieces(x, F).T).astype(int), 1) for x in k]     # nf[j][i] = 8 k_i.(k_j + f)
    lam, worst = np.zeros(W.shape), 0
    for j in range(len(sc)):
        key = np.c_[np.round(8 * W[:, j]).astype(int), np.round(8 * K[:, j]).astype(int), nf[j]]
        u, ix = np.unique(key, axis=0, return_inverse=True)
        v = []
        for q in u:
            c, e = contact(q[0] / 8, q[2:] / 8, q[1] / 8)
            v.append(-c)
            worst = max(worst, e)
        lam[:, j] = np.array(v)[ix.ravel()]
    lam[np.diag_indices(len(sc))] /= 2
    return lam, worst


def masses(M, I, sc, full=False):
    """m^2 of every scalar (average over its supercurrent pieces), one calculation for each different set of left counts (full: and for each right vector; same values, checked on two strings)."""
    from nosusy_quarter_torus import Torus
    T = Torus(M)
    memo, out, worst = {}, [], np.zeros(3)
    norm = np.concatenate([n for n in T.norm])
    vec = np.concatenate([v for v in T.vec if len(v)])
    lab = np.concatenate([np.full(len(v), i) for i, v in enumerate(T.vec)])
    bins = lab * (T.top + 1) + norm
    for a, w, k0 in sc:
        m = vec @ w
        sig = np.concatenate([np.abs(np.bincount(bins, m**q, minlength=T.D * (T.top + 1))) for q in (1, 2)])
        key = a, tuple(np.round(np.sort(np.abs(k0)), 3)) if full is False else tuple(np.round(k0, 3)), hash(tuple(np.round(sig, 2)))
        if key not in memo:
            r = I.mass(T, w, pieces(k0))
            memo[key] = float(np.mean(r[0])), r[1:], [round(float(x), 3) for x in r[0]]
        out.append(memo[key][0])
        worst = np.maximum(worst, memo[key][1][1:])
    return np.array(out), T, worst, len(memo)


def fall(m, lam):
    """min m.t with lam t = 0, sum t = 1, t >= 0 (lam semidefinite), or None."""
    n = len(m)
    A = np.r_[lam, np.ones((1, n))]
    r = linprog(m, A_eq=A, b_eq=np.r_[np.zeros(n), 1], method="highs")
    return (float(r.fun), r.x) if r.status == 0 else (None, None)


def study(r, I):
    M = build(r)
    sc = half(scalars(M))
    lam, e = quartic(sc, current(M))
    ev = float(np.linalg.eigvalsh((lam + lam.T) / 2)[0]) if len(sc) else 0.
    t0 = time.time()
    m, T, worst, n = masses(M, I, sc)
    f, t = fall(m, (lam + lam.T) / 2)
    sec = [f"{x[0][0]}{x[0][1]}" for x in sc]
    V, nb = I.energy(T)
    return {"group": r["group"], "weyl": r["weyl"], "scalars": len(sc), "quartic misfit": e, "asymmetry": float(np.abs(lam - lam.T).max()), "least quartic eigenvalue": ev, "different masses": n,
            "m2 by sector": {s: sorted({round(float(x), 2) for x, y in zip(m, sec, strict=True) if y == s}) for s in sorted(set(sec))}, "negative": int((m < 0).sum()), "steepest flat": f,
            "flat support": dict(Counter(sec[i] for i in np.flatnonzero(t > 1e-7))) if t is not None else None, "worst": worst.tolist(), "V": float(V), "Nb-Nf": float(nb), "seconds": round(time.time() - t0)}, (sc, m, lam)


if __name__ == "__main__":
    from nosusy_quarter_torus import Integrator
    D = json.loads(Path(sys.argv[1]).read_text())
    I = Integrator(sys.argv[2])
    P = Path(sys.argv[3])
    out = json.loads(P.read_text()) if P.exists() else {}
    for i in [int(x) for x in sys.argv[4:]] or range(len(D)):
        if str(i) in out:
            continue
        out[str(i)], _ = study(D[i], I)
        print(i, json.dumps(out[str(i)]), flush=True)
        P.write_text(json.dumps(out))
