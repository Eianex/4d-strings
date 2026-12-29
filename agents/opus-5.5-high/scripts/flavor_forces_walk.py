# ruff: noqa: E501, E741
r"""From a vacuum with one H_d inside LP to the asked quark couplings, by steps that are solved exactly  (task flavor-forces)

Run: python flavor_forces_walk.py START.npy OUT.npy [steps]
"""
import sys

import numpy as np
from flavor_forces_fit import ASK, Fit, ckm, string
from flavor_forces_look import higgs, light, matrix, quarks
from scipy.linalg import expm, logm

WR = np.r_[np.full(6, 300.), np.full(3, 200.), np.full(3, 3e4)]
WL = np.r_[np.full(9, 300.), np.full(3, 3.)]


def rows(m, names):
    return np.ravel([[3 * i, 3 * i + 1, 3 * i + 2] for a in names for i in m.mult[a][1]])


def weights(F):
    F.weight[:] = 1
    F.weight[F.group["right"]] = WR
    F.weight[F.group["left"]] = WL
    F.weight[F.group["Yd"]] = 30
    F.weight[F.group["Yu"]] = 10


def frames(F, z, keep_hu=False):
    """Fill the frames of a point from its v and hd; returns (up values, down values, V)."""
    m, K = F.m, F.K
    v = z[F.block["v"]].reshape(-1, 3)
    D, _ = light(matrix(m, ("d", "~d"), "~d", "d", v, K, F.signs))
    hd = np.zeros(3 * len(m.st["L or H_d"]), complex)
    hd[rows(m, F.DOWN)] = z[F.block["hd"]]
    Yd = matrix(m, ("Q", "d", "L or H_d"), "Q", "d", v, K, F.signs, ("L or H_d", hd)) @ D
    b, y, ch = np.linalg.svd(Yd)
    D = D @ ch.conj().T
    hrow = rows(m, F.UP)
    if not keep_hu:
        N, _ = light(higgs(m, v, K, F.signs)[rows(m, F.DOWN)][:, hrow])
        X = [np.zeros(3 * len(m.st["H_u"]), complex) for _ in range(N.shape[1])]
        for k, x in enumerate(X):
            x[hrow] = N[:, k]
        Y = np.array([matrix(m, ("Q", "u", "H_u"), "Q", "u", v, K, F.signs, ("H_u", x))[:, rows(m, ["u1a"])].ravel() for x in X])
        c = np.linalg.svd(Y.T)[2][0].conj()                            # largest coupling to the light u
        z[F.block["hu"]] = N @ c
    hu = np.zeros(3 * len(m.st["H_u"]), complex)
    hu[hrow] = z[F.block["hu"]]
    Yu = matrix(m, ("Q", "u", "H_u"), "Q", "u", v, K, F.signs, ("H_u", hu))[:, rows(m, ["u1a"])]
    a, x, rh = np.linalg.svd(Yu)
    z[F.block["D"]] = D[rows(m, ["dPa"])].ravel()
    z[F.block["A"]] = a.ravel()
    z[F.block["R"]] = rh.conj().T.ravel()
    z[F.block["yu"]] = x[2]
    return x, y, a.conj().T @ b


def newton(F, z, steps=25, tol=1e-13, rcond=1e-9, limit=.3):
    """Full Newton steps of least norm; stops when the move from the start exceeds `limit`."""
    z0 = z
    for _ in range(steps):
        f, J = F(z)
        e = np.abs(f).max()
        if e < tol:
            return z, e
        d = -np.linalg.lstsq(J, f, rcond=rcond)[0]
        z = z + d[:F.n] + 1j * d[F.n:]
        if np.linalg.norm(z - z0) > limit:
            return z, np.inf
    return z, float(np.abs(F(z)[0]).max())


def path(m, g, z, goal, steps, signs=None, say=print, seed=0, norm=None):
    F = Fit(m, g, goal, signs=signs, seed=seed, norm=norm)
    x, y, V0 = frames(F, z)
    say("start", x, y, np.round(abs(V0), 3).tolist())
    Vc = ckm(*goal["ckm"])
    L = logm(V0.conj().T @ Vc)
    p0 = np.log(np.r_[x[:2], y])
    p1 = np.log(np.r_[goal["up"], goal["down"]])
    t, dt = 0., 1 / steps
    while t < 1 - 1e-12:
        s = min(1., t + dt)
        p = np.exp((1 - s) * p0 + s * p1)
        F = Fit(m, g, {"up": p[:2], "down": p[2:], "V": V0 @ expm(s * L), "ckm": goal["ckm"]}, signs=signs, seed=seed, norm=norm)
        F.free[F.block["hd"].start + 9:F.block["hd"].stop] = False
        weights(F)
        n, r = newton(F, z)
        if r < 1e-11:
            z, t, dt = n, s, min(dt * 1.6, .2)
            say(f"t {t:.4f} residue {r:.0e} yu {abs(z[F.block['yu']][0]):.2e} N {np.linalg.norm(z[F.block['v']]):.3f}")
        else:
            dt /= 3
            say(f"   step refused {r:.1e} dt {dt:.1e}")
            if dt < 1e-5:
                return z, t
    return z, t


if __name__ == "__main__":
    m, _ = string()
    z = np.load(sys.argv[1])
    goal = dict(ASK)
    if len(sys.argv) > 4:
        y = float(sys.argv[4])
        goal = {"up": (y, y * .003), "down": (y * .012, y * .012 * .019, y * .012 * .019 * .05), "ckm": ASK["ckm"]}
    z, t = path(m, 2.05, z, goal, int(sys.argv[3]), say=lambda *a: print(*a, flush=True))
    np.save(sys.argv[2], z)
    F = Fit(m, 2.05, goal)
    from flavor_forces_look import show
    show(quarks(m, z[F.block["v"]].reshape(-1, 3), 2.05, F.K))
