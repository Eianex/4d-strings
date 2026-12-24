"""One-loop D-terms (pole part of the scalar masses) and vacuum energy of a stored Z6-I model
without supersymmetry (e6_z6i_su4.py build ROW first).

D_i = (3/pi) int_F d^2tau/tau_2^2 tau_2 <J_A psi_i psibar_i>, i = 1, 2, 3 (as e6_fi_2532.Tadpole,
without moduli here). Pole mass of a scalar with charge q and H-momentum r, in units of
g_a^2 M_s^2/(48 pi^2), g_a^2 = g^2/2:   sum_i r_i q.D_i.   Supersymmetric case: D_i = -Tr q.
The constant mode in tau_1 of the integrand is a finite sum over levels alpha' m^2 = 4 j/6, fitted
above tau_2 = 1.5; the tail beyond `cut` uses it.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW
"""

import pickle
import sys
from pathlib import Path

import e6_fi_2532 as fi
import e6_no_susy as en
import e6_vacuum_energy as ve
import e6_vacuum_moduli as vm
import e6_z6i_scan as sc
import numpy as np
from scipy.special import expn

TMP = Path("/tmp/z6i-su4")


def load(i):
    with open(TMP / f"spec{i}.pkl", "rb") as f:
        d = pickle.load(f)
    return d, ve.Vacuum(en.Split(d["orb"], d["d"], 1 - 2 * d["row"]["eps"]))


class Series:
    """Theta function of a Frame with characteristic (mu, nu), as finite q-series per class of each
    planar block: value and first moment (in the coordinates of the blocks) at any tau."""

    def __init__(self, fr, mu, nu, low=.012):
        self.blocks = []
        for gram, right, conv, b in fr.blocks:
            c = (fr.reps + mu) @ conv
            c = np.round((c - np.floor(c + 1e-9)) * 20736) / 20736
            key, inv = np.unique(c, axis=0, return_inverse=True)
            top = 40 / (np.pi * low)
            m = np.ceil(np.sqrt(top * np.diag(np.linalg.inv(gram)))).astype(int) + 1
            n = np.stack(np.meshgrid(*(np.arange(-x, x + 1) for x in m), indexing="ij"),
                         -1).reshape(-1, len(gram))
            x = (n[None] + key[:, None]).reshape(-1, len(gram))
            k = np.repeat(np.arange(len(key)), len(n))
            q = np.einsum("ni,ij,nj->n", x, gram, x)
            on = q < top
            x, k, q = x[on], k[on], q[on]
            u, j = np.unique(np.round(q * 1296).astype(int), return_inverse=True)
            w = np.exp(2j * np.pi * (x @ (b @ nu)))
            co = np.zeros((1 + len(gram), len(key), len(u)), complex)
            np.add.at(co[0], (k, j), w)
            for i in range(len(gram)):
                np.add.at(co[1 + i], (k, j), w * x[:, i])
            self.blocks.append((right, co, u / 1296, inv.ravel()))

    def __call__(self, tau):
        """(S, M): M has one entry for each block coordinate."""
        val = []
        for right, co, u, inv in self.blocks:
            t = -np.conj(tau) if right else tau
            val.append((co @ np.exp(1j * np.pi * t * u))[:, inv])
        n = len(val)
        left, right = [1], [1]
        for v in val[:-1]:
            left.append(left[-1] * v[0])
        for v in val[:0:-1]:
            right.append(right[-1] * v[0])
        M = [(left[i] * right[n - 1 - i] * val[i][1:]).sum(1) for i in range(n)]
        return (left[-1] * val[-1][0]).sum(), np.concatenate(M)


class Current:
    """tau_2 <J_A psi_i psibar_i> summed over all pairs: (4, 14), A = pairing with the basis of I;
    `both` also gives the partition function."""

    def __init__(self, vac):
        self.vac, orb = vac, vac.split.orb
        self.g, self.ib = vm.num(orb.gram_l - orb.gram_r), vm.num(orb.I.basis)
        self.memo = {}

    def series(self, lv):
        key = id(lv.lat), lv.MU.tobytes(), lv.NU.tobytes()
        if key not in self.memo:
            fr = self.vac.frame_of[id(lv.lat)]
            q = np.vstack([b @ vm.num(lv.lat.basis) for *_, b in fr.blocks]) @ self.g @ self.ib.T
            self.memo[key] = Series(fr, lv.MU[0] / lv.D, lv.NU[0] / lv.D), q
        return self.memo[key]

    def pair(self, rep, tau):
        """(Z, tau_2 <J psi psibar>) of a representative."""
        e, z, out, done = ve.eta(tau), 0, 0, {}
        for (el, er, facs), lv in self.vac.data[rep].items():
            s, q = self.series(lv)
            if id(s) not in done:
                S, M = s(tau)
                done[id(s)] = S, M @ q
            S, M = done[id(s)]
            x = lv.C[0] * e**el * np.conj(e)**er / abs(e)**4
            f = fi.fermions(facs, tau)
            out = out + x * np.outer(f, M)
            for side, role, _, a, b in facs:
                t = ve.theta1d(a, b, tau)
                t = np.conj(t) if side == "R" else t
                x = x / t if role == "B" else x * t
            z += x * S
        return z / tau.imag, out

    def both(self, tau):
        """Weight (1, 1) of J psi psibar cancels in tau_2 <...> of a modular image."""
        z = out = 0
        for rep, word in self.vac.table.values():
            a, b = self.pair(rep, ve.act(word, tau))
            z, out = z + a / 12, out + b / 12
        return z, out

    def total(self, tau):
        return self.both(tau)[1]


def tadpole(cur, nx=7, ny=11, cut=2.5):
    val = 0
    for x, wx in zip(*ve.gauss(nx, 0., .5), strict=True):
        for y, wy in zip(*ve.gauss(ny, np.sqrt(1 - x * x), cut), strict=True):
            val = val + 2 * wx * wy / y**2 * cur.total(complex(x, y)).real
    grid, n1 = np.arange(1.5, 3.3, .2), 12
    line = np.array([np.mean([cur.total(complex((k + .5) / n1, y)).real for k in range(n1)], 0)
                     for y in grid])
    j = np.arange(-3, 6)
    err = 1e-13 * np.exp(2 * np.pi * grid) + 1e5 * np.exp(-4 * np.pi * grid)
    a = np.exp(-4 * np.pi * np.outer(grid, j / 6)) / err[:, None]
    s = a.max(0)
    lev = np.linalg.lstsq(a / s, line.reshape(len(grid), -1) / err[:, None], rcond=1e-13)[0]
    lev = (lev / s[:, None]).reshape(len(j), 4, 14)
    val = val + sum(expn(2, 4 * np.pi * cut * k / 6) * v for k, v in zip(j, lev, strict=True)
                    if k >= 0) / cut
    return 3 / np.pi * val, lev


def main(i):
    d, vac = load(i)
    cur = Current(vac)
    t = .137 + 1.21j
    a = cur.total(t)
    print("modular invariance of the integrand", abs(cur.total(t + 1) - a).max(),
          abs(cur.total(-1 / t) - a).max(), "size", abs(a).max())
    # charges of I pairing -> orthonormal coordinates of e6_z6i_scan
    eu = d["gi"] @ sc.euclid(sc.proj(d["base"]))
    for nx, ny, cut in ((5, 7, 2.), (7, 11, 2.5)):
        D, lev = tadpole(cur, nx, ny, cut)
        E = D @ eu
        print("cut", cut, "levels below 0", abs(lev[:3]).max(), "\nD_i (orthonormal)\n",
              E.round(4), "\nmassless part\n", (lev[3] @ eu).round(3))
    deg = ve.degeneracies(vac.total, np.arange(1.5, 3.3, .2))
    vals = [ve.integral(vac.total, deg, *n) for n in ((6, 9, 2.), (8, 12, 2.5))]
    print("N_b - N_f", deg[0], "I", vals, "V/M_s^4", [-x / (2 * (2 * np.pi)**4) for x, _ in vals])
    with open(TMP / f"pole{i}.pkl", "wb") as f:
        pickle.dump({"D": E, "massless": lev[3] @ eu, "I": vals, "deg": deg}, f)


if __name__ == "__main__":
    main(int(sys.argv[1]))
