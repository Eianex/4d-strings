# ruff: noqa: E501, E741
r"""c 5: the quark fit kept while five of the six extra d pairs go to small masses  (task flavor-forces, step 2c)

D = 0 gives |N2d|^2 = (|N0c|^2 - |N0d|^2) / 2: raising N0d takes N2d, and the three dt1a pairs, to zero with the top coupling kept.  Then the two smaller masses of the dt0a pairs are lowered to EPS.
D = 0 of the hidden SU(3) and |N2e|^2 >= 3/2 |N0c|^2 forbid that the third dt0a pair goes too.
Run: python flavor_forces_light.py START.npy OUT.npy EPS y_t |N0c| |N2d|
"""
import sys

import numpy as np
from flavor_forces_fit import ASK, Fit, string
from flavor_forces_look import matrix
from flavor_forces_walk import newton, weights


def goal(y):
    return {"up": (y, y * .003), "down": (y * .012, y * .012 * .019, y * .012 * .019 * .05), "ckm": ASK["ckm"]}


def make(m, g, y, light, **norm):
    F = Fit(m, g, goal(y), light=light, norm=norm)
    F.free[F.block["hd"].start + 9:F.block["hd"].stop] = False
    F.free[F.block["yu"]] = False
    weights(F)
    return F


def blocks(m, v, K):
    M = matrix(m, ("d", "~d"), "~d", "d", v, K)
    i, j = (3 * m.mult[a][1][0] for a in ("dt0a", "dt1a"))
    c = np.ravel([[3 * k, 3 * k + 1, 3 * k + 2] for k in m.mult["dPa"][1]])
    return M[i:i + 3][:, c], M[j:j + 3][:, c]


if __name__ == "__main__":
    m, _ = string()
    g, y, c1, eta = 2.05, *map(float, sys.argv[4:7])
    z = np.load(sys.argv[1])

    def size(z, a):
        return float(np.linalg.norm(z[:135].reshape(-1, 3)[m.mult[a][1]]))

    c0, d0 = size(z, "N0c"), size(z, "N0d")
    t, dt = 0., .02
    while t < 1 - 1e-12:
        s = min(1., t + dt)
        F = make(m, g, y, None, N0c=(1 - s) * c0 + s * c1, N0d=((1 - s) * d0**2 + s * (c1**2 - 2 * eta**2))**.5)
        n, e = newton(F, z)
        if e < 1e-11:
            z, t, dt = n, s, min(1.6 * dt, .1)
        else:
            dt /= 3
            if dt < 1e-4:
                raise SystemExit(f"stopped at {t} {e}")
    np.save(sys.argv[2], z)
    a, b = blocks(m, z[:135].reshape(-1, 3), F.K)
    print("dt0a", np.linalg.svd(a)[1], "dt1a", np.linalg.svd(b)[1], {k: round(size(z, k), 4) for k in ("N0c", "N0d", "N2d", "N1b", "N2e")}, flush=True)
    u, s, wh = np.linalg.svd(a)
    row, e1 = s[1:].copy(), float(sys.argv[3])
    z = np.r_[z, u[:, 1:].conj().ravel(), wh[1:3].ravel()]
    t, dt = 0., .02
    while t < 1 - 1e-12:
        q = min(1., t + dt)
        want = np.exp((1 - q) * np.log(row) + q * np.log(e1))
        F = make(m, g, y, 1., N0c=c1, N2d=eta)
        A = F.block["Z"].start
        for k in range(2):
            F.P.c[(F.P.v[:, 0] >= A + 9 * k) & (F.P.v[:, 0] < A + 9 * k + 9)] = -want[k]
        n, e = newton(F, z)
        if e < 1e-11:
            z, t, dt = n, q, min(1.6 * dt, .15)
            vv = z[F.block["v"]].reshape(-1, 3)
            print(f"t {t:.3f} residue {e:.0e} dt0a", np.linalg.svd(blocks(m, vv, F.K)[0])[1], flush=True)
            np.save(sys.argv[2], z)
        else:
            dt /= 3
            if dt < 1e-4:
                print("stopped", t, e)
                break
