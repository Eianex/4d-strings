# ruff: noqa: E501, E741
"""M30 in the copy basis where every picture change uses the roots of one plane: exact three- and four-field terms  (task m30-direction)

The exact engine (m30_quartic) and the fine selection rule (sixth_shifts_right) are independent; here both must give the same list.
Also: superpotential of the even neutral fields up to six fields (five and six: fine rule only, coefficients not computed).
Run: python m30_fine.py CACHE.pkl            (two minutes; needed by m30_direction.py and m30_to_m32.py)
"""

import collections
import pickle
import sys

import numpy as np
from m30_light import KINDS
from m30_masses import Masses
from m30_quartic import Quartic
from sixth_shifts_right import FINE, PLANE
from sixth_shifts_right import R as R0
from sixth_susy_flat import neutral
from sixth_susy_orders import ints, terms


class FineQ(Quartic):
    def dz(self, seed):
        ad = self.adjoint()
        s = self.s
        M = self.M
        perm = self.perm
        # isometry old -> own: q_own = k_old @ T
        k = np.array(M.k)
        q = s.q[perm]
        T = np.linalg.lstsq(k, q, rcond=None)[0]
        assert np.abs(k @ T - q).max() < 1e-6
        idx = []
        for p in PLANE:
            idx.append(np.array([int(np.abs(self.R - r).sum(1).argmin()) for r in R0[p] @ T]))
            assert np.abs(self.R[idx[-1]] - R0[p] @ T).max() < 1e-6
        self.idx = idx
        print("heights", [sorted(set((self.ht[i] % 6).tolist())) for i in idx])
        from scipy.optimize import least_squares

        def A(v):
            return np.tensordot(v, ad, 1)
        ns = [len(i) for i in idx]

        def full(y):
            out = []
            o = 0
            for i, n in zip(idx, ns, strict=False):
                v = np.zeros(72, complex)
                v[i] = y[o : o + n] + 1j * y[o + n : o + 2 * n]
                o += 2 * n
                out.append(v)
            return out

        def f(y):
            v = [A(x) for x in full(y)]
            r = []
            for a in range(3):
                for b in range(3):
                    d = v[b].conj().T
                    r.append((v[a] @ d - d @ v[a]).ravel())
                    if a < b:
                        r.append((v[a] @ v[b] - v[b] @ v[a]).ravel())
            r = np.concatenate(r)
            return np.r_[r.real, r.imag, [(np.abs(x) ** 2).sum() - 1 for x in full(y)]]

        z = least_squares(f, np.random.default_rng(1).normal(size=2 * sum(ns)) * 0.4, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        print("residual", np.abs(z.fun).max())
        assert np.abs(z.fun).max() < 1e-8
        self.c = np.array(full(z.x))


def build():
    ms = Masses(0)
    FineQ.M, FineQ.perm = ms.M, ms.perm
    ms.Q = FineQ(ms.s)
    s, odd, inv = ms.s, ms.odd, np.argsort(ms.perm)
    X, w = ints(ms.M.X), ms.M.P.shape[1]
    E = [i for i in s.comp(("1", 1, 0), (0, 0), 0) if not odd[i]]

    def allowed(t):
        v = X[[inv[i] for i in t]].sum(0)
        return (not v[:w].any()) and FINE.ok(v[w : w + 8], v[w + 8 :])

    tab, bad = {}, 0
    for nm, par in (("H", 0), ("d", 1), ("d", 0), ("u", 1), ("u", 0), ("Q", 1), ("Q", 0), ("e", 1), ("e", 0), ("H", 1)):
        ka, ca, ta, kb, cb, tb = KINDS[nm]
        a, b = ([i for i in s.comp(*z) if odd[i] == par] for z in ((ka, ca, ta), (kb, cb, tb)))
        e = ms.entries(a, b, E) if a and b else []
        bad += sum(not allowed((a[x], b[y], *f)) for x, y, f, c, p in e if len(f) == 2 and not p)
        tab[nm, par] = (a, b, e)
        print(nm, par, len(a), "x", len(b), "three fields", sum(len(x[2]) == 1 for x in e), "four", sum(len(x[2]) == 2 for x in e), "massless exchange", sum(x[4] for x in e))
    assert not bad, "exact term outside the fine rule"
    N = neutral(ms.M, odd[ms.perm])
    W = {3: [t for t in s.sign if all(x in set(E) for x in t)]}
    for n in (4, 5, 6):
        t0 = [tuple(sorted(int(ms.perm[N[i]]) for i in t)) for t in terms(ms.M, N, n)]
        W[n] = [t for t in t0 if allowed(t)]
        print("W of", n, "neutral fields: coarse rule", len(t0), "fine rule", len(W[n]))
        if n == 4:
            v = {t: ms.Q.lam(*t) for t in t0}
            ex = {t for t, (c, p) in v.items() if abs(c) > 1e-9 and not p}
            print("exact: not zero", len(ex), "same list:", ex == set(W[4]), "massless exchange", [t for t in v if v[t][1]], "sizes", collections.Counter(round(abs(v[t][0]), 3) for t in ex))
            W[4] = sorted(ex | {t for t in v if v[t][1]})
    a, b, e = tab["H", 0]
    for x, y, f, c, p in e:
        print("H_u", a[x], "H_d", b[y], f, np.round(c, 3), "exchange" if p else "")
    return ms, tab, W, E


if __name__ == "__main__":
    r = build()
    r[0].Q = None
    pickle.dump(r, open(sys.argv[1], "wb"))
