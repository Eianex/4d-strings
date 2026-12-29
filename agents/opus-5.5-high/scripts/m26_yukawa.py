"""First-order masses of the light states in the vacuum of string 122, for several coefficient sets.

The light states are the null vectors of the full mass matrix without the eaten directions.  The
mass matrix is linear in the fields for cubic terms; the quartic ones enter by the odd part of a
finite step, which is exact up to second order in the step.  Run: python m26_yukawa.py [SEEDS]
"""

import contextlib
import io
import sys

import m26_s122 as m
import numpy as np

A, B = 2 / 3, 1 / 3
STATES = {
    "Q": ((A, -B, -B), 0.5, B / 2),
    "uc": ((-A, B, B), 0, -A),
    "dc": ((-A, B, B), 0, B),
    "dc2": ((B, -A, B), 0, B),
    "dc3": ((B, B, -A), 0, B),
    "Hu": ((0, 0, 0), -0.5, 0.5),
    "L": ((0, 0, 0), -0.5, -0.5),
    "Lup": ((0, 0, 0), 0.5, -0.5),
    "ec": ((0, 0, 0), 0, 1),
}


def light(th, hb, basis, keys, key, gauge):
    def find(k):
        flat = [*k[0], k[1], k[2]]
        return [i for i, z in enumerate(keys) if np.allclose([*z[0], z[1], z[2]], flat, atol=2e-3)]

    idx, jdx = find(key), find((tuple(-c for c in key[0]), -key[1], -key[2]))
    _, s, vh = np.linalg.svd(hb[np.ix_(jdx, idx)])
    null = vh[int((s > 1e-10).sum()) :].conj().T
    g = (gauge @ basis.conj())[:, idx]
    g = g[abs(g).max(1) > 1e-12]
    if len(g):
        eaten = np.linalg.svd(g)[2][: m.rank(g)].conj().T
        u, sv, _ = np.linalg.svd(null - eaten @ (eaten.conj().T @ null), full_matrices=False)
        null = u[:, sv > 1e-6]
    out = np.zeros((th.n, null.shape[1]), complex)
    out[idx] = null
    return basis @ out


def third(th, phi, a, b, c, step=0.1):
    out = np.zeros((a.shape[1], b.shape[1], c.shape[1]), complex)
    for k in range(c.shape[1]):
        d = th.masses(phi + step * c[:, k]) - th.masses(phi - step * c[:, k])
        out[:, :, k] = a.T @ d @ b / (2 * step)
    return out


def sv(x):
    return np.linalg.svd(x.reshape(x.shape[0], -1))[1]


def run(seed):
    with contextlib.redirect_stdout(io.StringIO()):
        th, phi, hb, basis, q = m.main(seed)
    extra = np.zeros((th.n, 3))
    for x in th.names:
        extra[th.at[x]] = m.extra(x)
    gauge = np.array([g @ phi for g in th.small] + [extra[:, k] * phi for k in range(3)])
    keys = [m.label(x) for x in q]
    s = {k: light(th, hb, basis, keys, v, gauge) for k, v in STATES.items()}
    ten = np.zeros(th.n, bool)
    for x in th.names:
        ten[th.at[x]] = x[0] in "Hh"
    hd = np.linalg.svd(s["L"][ten], full_matrices=False)[2][0].conj()
    up = sv(third(th, phi, s["Q"], s["uc"], s["Hu"]))
    down = sv(third(th, phi, s["Q"], s["dc"], s["L"]) @ hd)
    lepton = sv(third(th, phi, s["Lup"], s["ec"], s["L"]) @ hd)
    udd = abs(third(th, phi, s["uc"], s["dc2"], s["dc3"])).max()
    qld = np.linalg.svd(third(th, phi, s["Q"], s["dc"], s["L"]).reshape(-1, s["L"].shape[1]))[1]
    return s["Hu"].shape[1], up, down, lepton, udd, int((qld > 1e-10).sum())


def main(seeds=8):
    print("seed | light Hu | up | down | lepton | udd | directions of L, Hd that couple to Q dc")
    for seed in range(seeds):
        n, up, down, lepton, udd, k = run(seed)
        text = [" ".join(f"{v:.3f}" for v in x[:3]) for x in (up, down, lepton)]
        print(seed, "|", n, "|", " | ".join(text), "|", f"{udd:.0e}", "|", k, flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
