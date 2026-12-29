# ruff: noqa: E501, E741
r"""How heavy can the unwanted pairs of c 5 be at an exact vacuum?  The cost in 1/alpha_Y-type units of their thresholds, lowered along the set of solutions of F = 0, D = 0  (task flavor-forces, step 2c)

cost = 2 sum tau(e) + sum tau(H) + sum tau(S) / 2,  tau = max(0, ln(M_s / m)) / 2 pi,  m = (singular value) g^2 x 1.2175e18 GeV, M_s = 5.27e17 g GeV.
The room is computed from the measured couplings (flavor_forces_confine.py): about 4.2 (error 0.3: 4.6) at 1/alpha = 3 with every d pair and u pair as light as colour needs.
Run: python flavor_forces_heavy.py START.npy OUT.npy [steps] [largest |v| of one field]
"""
import sys

import numpy as np
from flavor_forces_fit import ASK, Fit, matter_terms, string

MU = [0.]                                                              # reward for light d pairs (weight of sum tau(d))
DFLOOR = 1e-10
KINDS = {"e": (("e", "~e"), 2.), "H": (("L or H_d", "H_u"), 1.), "S": (("(1,1) 3.0", "(1,1) -3.0"), .5)}
SKIP = {"e": 0, "H": 1, "S": 0}                                        # one light Higgs pair (12 columns); the 3 light e and the 3 leptons are not in the count of the smaller side
FLOOR = 1e-3                                                           # masses that vanish at four fields count as this one


class Mass:
    """Sparse polynomial mass matrix M(v) with its slope."""

    def __init__(self, m, pattern, K):
        a, b = pattern
        self.shape = (3 * len(m.st[a]), 3 * len(m.st[b]))
        nv = 3 * len(m.st["N"])
        R = []
        for _, L in matter_terms(m, pattern):
            for mon, c, T in L:
                i = next(k for k, f in enumerate(mon) if f[0] == a)
                j = next(k for k, f in enumerate(mon) if f[0] == b)
                o = [k for k in range(len(mon)) if k not in (i, j)]
                T = np.transpose(T, [i, j, *o])
                for ix in zip(*np.nonzero(T), strict=True):
                    V = [3 * mon[k][1] + z for k, z in zip(o, ix[2:], strict=True)]
                    R.append((3 * mon[i][1] + ix[0], 3 * mon[j][1] + ix[1], c * T[ix] * (K if len(mon) == 4 else 1), *V, *[nv] * (2 - len(V))))
        R = np.array(R)
        self.r, self.c, self.k, self.p, self.q = R[:, 0].astype(int), R[:, 1].astype(int), R[:, 2], R[:, 3].astype(int), R[:, 4].astype(int)
        self.nv = nv

    def __call__(self, v):
        x = np.append(v, 1.)
        M = np.zeros(self.shape, complex)
        np.add.at(M, (self.r, self.c), self.k * x[self.p] * x[self.q])
        return M

    def cost(self, v, g, skip, floor=FLOOR):
        """(sum of tau, slope d cost / d v as a complex vector: change = Re(slope . dv))."""
        x = np.append(v, 1.)
        u, s, wh = np.linalg.svd(self(v), full_matrices=False)
        n = len(s) - skip
        q = np.hypot(s[:n], floor)
        y = q * g * 2.31
        on = y < 1
        tau = -np.log(y[on]).sum() / 2 / np.pi
        G = (u[:, :n][:, on].conj() * (s[:n] / q**2)[on]) @ wh[:n][on].conj()    # d sum ln s = Re sum G_ab dM_ab
        d = np.zeros(self.nv + 1, complex)
        w = G[self.r, self.c] * self.k
        np.add.at(d, self.p, w * x[self.q])
        np.add.at(d, self.q, w * x[self.p])
        return tau, -d[:self.nv] / 2 / np.pi, s


def total(MM, v, g):
    c, d, parts = 0., 0., {}
    for k, (_, w) in KINDS.items():
        a, b, _ = MM[k].cost(v, g, SKIP[k])
        c, d, parts[k] = c + w * a, d + w * b, round(a, 2)
    if MU[0]:
        a, b, _ = MM["d"].cost(v, g, 0, DFLOOR)
        c, d, parts["d"] = c - MU[0] * a, d - MU[0] * b, round(a, 2)
    return c, d, parts


def descend(F, MM, v, g, steps, cap, say=print, keep=None):
    S, n = F.S, len(v)
    h = .02
    keep = keep or []                                                  # [(indices, least size)]: values that must stay

    def pen(v):
        return (30 * np.maximum(0, abs(v) - cap)**2).sum() + sum(1e3 * max(0, r - np.linalg.norm(v[i]))**2 for i, r in keep)
    c, d, p = total(MM, v, g)
    c += pen(v)
    for it in range(steps):
        J = S.slope(v.reshape(-1, 3))
        u, s, wh = np.linalg.svd(J, full_matrices=False)
        B = wh[s > 1e-7 * s[0]]
        gr = np.r_[d.real, -d.imag]                                    # cost change = Re(d . dv)
        a = np.abs(v)
        e = 60 * np.maximum(0, a - cap) * v / np.maximum(a, 1e-12)
        for i, r in keep:
            q = np.linalg.norm(v[i])
            if q < r:
                e[i] -= 2e3 * (r - q) * v[i] / q
        gr = gr + np.r_[e.real, e.imag]
        gr -= B.T @ (B @ gr)
        gr /= max(1e-12, np.linalg.norm(gr))
        ok = False
        while h > 1e-6:
            w = v - h * (gr[:n] + 1j * gr[n:])
            for _ in range(6):
                f = S(w.reshape(-1, 3))
                if np.abs(f).max() < 1e-13:
                    break
                q = np.linalg.lstsq(S.slope(w.reshape(-1, 3)), f, rcond=1e-7)[0]
                w = w - (q[:n] + 1j * q[n:])
            if np.abs(S(w.reshape(-1, 3))).max() < 1e-12 and np.linalg.norm(w - v) < 3 * h:
                c1, d1, p1 = total(MM, w, g)
                c1 += pen(w)
                if c1 < c:
                    v, c, d, p, ok, h = w, c1, d1, p1, True, h * 1.4
                    break
            h /= 2.5
        if it % 40 == 0 or not ok:
            say(it, "cost", round(c, 3), p, "|v|", round(float(np.linalg.norm(v)), 3), "largest", round(float(np.abs(v).max()), 3), f"{h:.0e}")
        if not ok:
            break
    return v, c


if __name__ == "__main__":
    m, _ = string()
    g = 2.05
    F = Fit(m, g, ASK)
    MM = {k: Mass(m, p, F.K) for k, (p, _) in KINDS.items()}
    v = np.load(sys.argv[1]).ravel()[:F.nN]
    v, c = descend(F, MM, v, g, int(sys.argv[3]), float(sys.argv[4]), say=lambda *a: print(*a, flush=True))
    np.save(sys.argv[2], v)
    print({n: np.round(np.linalg.svd(v.reshape(-1, 3)[i])[1], 3).tolist() for n, (a, i) in m.mult.items() if a == "N"})
