# ruff: noqa: E501, E741
r"""c 5: how many of the six extra d pairs can be massless at an exact vacuum (F = 0 and D = 0) that keeps the top coupling?  (task flavor-forces, step 2c)

The forces need sum tau(d) of about 20 to 25 in 1/alpha units, that is six pairs near 1e7 to 1e9 GeV or five near 1e5 GeV.  f = sum of the squares of the r smallest singular values of M_d is lowered inside the set of vacua
with |N0c| >= 0.12 (y_t / g = K |N0c| |H2b part| / 2 at most).
Run: python flavor_forces_rank.py START.npy OUT.json r [steps]
"""
import json
import sys

import numpy as np
from flavor_forces_fit import ASK, Fit, string
from flavor_forces_heavy import KINDS, Mass, total

TOP = .12


def run(F, M, v, r, steps, say=print, top=TOP, extra=None):
    S, n, m = F.S, len(v), F.m
    i = np.ravel([[3 * j + a for a in range(3)] for j in m.mult["N0c"][1]])

    def value(v):
        x = np.append(v, 1.)
        u, s, wh = np.linalg.svd(M(v), full_matrices=False)
        G = 2 * (u[:, -r:].conj() * s[-r:]) @ wh[-r:].conj()
        d = np.zeros(n + 1, complex)
        w = G[M.r, M.c] * M.k
        np.add.at(d, M.p, w * x[M.q])
        np.add.at(d, M.q, w * x[M.p])
        q = np.linalg.norm(v[i])
        f, d = float((s[-r:]**2).sum()), d[:n]
        if extra:                                                      # extra = (weight, matrices, g): the cost of flavor_forces_heavy.py, and |v| of one component <= 0.3
            a, b, _ = total(extra[1], v, extra[2])
            f, d = f + extra[0] * a, d + extra[0] * b
            c = np.maximum(np.abs(v) - .3, 0)
            f, d = f + 5 * (c**2).sum(), d + 10 * c * v.conj() / np.maximum(np.abs(v), 1e-12)
        if q < top:
            f += (top - q)**2
            d[i] -= 2 * (top - q) * v[i].conj() / q
        return f, d, s

    f, d, s = value(v)
    old, h = None, .05
    for _it in range(steps):
        u, sv, wh = np.linalg.svd(S.slope(v.reshape(-1, 3)), full_matrices=False)
        B = wh[sv > 1e-7 * sv[0]]
        gr = np.r_[d.real, -d.imag]
        gr -= B.T @ (B @ gr)
        # conjugate direction (Polak-Ribiere) in the tangent space
        if old is not None:
            g0, p0 = old
            b = max(0., gr @ (gr - g0) / (g0 @ g0))
            p = -gr + b * (p0 - B.T @ (B @ p0))
            if p @ gr > 0:
                p = -gr
        else:
            p = -gr
        old = (gr, p)
        nrm = np.linalg.norm(p)
        ok = False
        while h > 1e-7:
            w = v + h * (p[:n] + 1j * p[n:]) / nrm
            for _ in range(6):
                q = S(w.reshape(-1, 3))
                if np.abs(q).max() < 1e-14:
                    break
                q = np.linalg.lstsq(S.slope(w.reshape(-1, 3)), q, rcond=1e-7)[0]
                w = w - (q[:n] + 1j * q[n:])
            if np.abs(S(w.reshape(-1, 3))).max() < 1e-12:
                a = value(w)
                if a[0] < f:
                    v, (f, d, s), h, ok = w, a, min(h * 1.5, .2), True
                    break
            h /= 2.5
        if not ok:
            if old is None:
                break
            if old[1] is not None and np.allclose(p, -gr):
                break
            old, h = None, .01
        if f < 1e-20:
            break
    return v, f, s


if __name__ == "__main__":
    m, _ = string()
    g = 2.05
    F = Fit(m, g, ASK)
    M = Mass(m, ("d", "~d"), F.K)
    MM = {k: Mass(m, p, F.K) for k, (p, _) in KINDS.items()}
    r = int(sys.argv[3])
    v = np.load(sys.argv[1]).ravel()[:F.nN]
    J = np.linalg.svd(F.S.slope(v.reshape(-1, 3)))[1]
    print("free directions of the vacuum, phases of the gauge group included", 2 * F.nN - int((J > 1e-9 * J[0]).sum()), flush=True)
    v, f, s = run(F, M, v, r, int(sys.argv[4]))
    if len(sys.argv) > 5:                                              # then the other pairs as heavy as possible with the r light d pairs kept
        for w in (1e-2, 1e-3, 1e-4, 1e-5):
            v, f, s = run(F, M, v, r, int(sys.argv[5]), extra=(w, MM, g))
            print("weight", w, "masses d", s, "others", {k: round(float(z), 2) for k, z in total(MM, v, g)[2].items()}, "|v|", np.linalg.norm(v), flush=True)
        v, f, s = run(F, M, v, r, int(sys.argv[4]))
    x = {n: np.round(np.linalg.svd(v.reshape(-1, 3)[i])[1], 3).tolist() for n, (a, i) in m.mult.items() if a == "N"}
    print("r", r, "f", f, "masses d", s, "others", {k: float(z) for k, z in total(MM, v, g)[2].items()}, "e below 1e-6", int((np.linalg.svd(MM["e"](v))[1] < 1e-6).sum()), "H below 1e-6", int((np.linalg.svd(MM["H"](v))[1] < 1e-6).sum()), x)
    json.dump({"r": r, "f": f, "d": s.tolist(), "v": [v.real.tolist(), v.imag.tolist()]}, open(sys.argv[2], "w"))
