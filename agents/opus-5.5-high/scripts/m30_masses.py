# ruff: noqa: E501, E741
"""First-order Yukawas of the light states of M30, with exact three- and four-field masses, in the stored flat directions.

Sizes: W = g C phi^3 + g^2 sqrt(alpha') lam / (2 pi) phi^4 and X = 4 pi^2 alpha' |v|^2 (as in sixth_susy_point.py), so a mass is
g |v| [C + g lam sqrt(X) / (4 pi^2)].  The normalisation of the four-field term is taken from higher_couplings_amplitude.py;
the zeros, the ranks and the kernels do not depend on it at leading order.
"""

import json

import m30_engine as eng
import numpy as np
from m30_compare import match, stored
from m30_light import KINDS, points
from m30_quartic import Quartic
from m30_values import DATA, Values, hypercharge


class Masses:
    def __init__(self, seed=0):
        self.s = Values(eng.M30, hypercharge())
        self.D, _, self.M, old = stored()
        self.perm, _ = match(self.s, self.M)
        self.odd = np.zeros(len(old), bool)
        self.odd[self.perm] = old
        self.Q = Quartic(self.s, seed)

    def cubic(self, i, j, n):
        q = self.Q
        a, b, c = q.co(q.fp[i])[0], q.co(q.fm[j])[0], q.co(q.b1[n])[0]
        return q.eps(a, b) * q.eps(a + b, c)

    def entries(self, A, B, on):
        """[(row, column, fields on, coefficient, pole)] of three and four fields."""
        s, out = self.s, []
        for x, i in enumerate(A):
            for y, j in enumerate(B):
                third = {t for a, b, _ in s.of[i] for t, z in ((a, b), (b, a)) if z == j}
                out += [(x, y, (n,), self.cubic(i, j, n), False) for n in third if n in on]
                for a, n in enumerate(on):
                    for m in on[a:]:
                        v, p = self.Q.lam(i, j, n, m)
                        if abs(v) > 1e-9 or p:
                            out.append((x, y, (n, m), v * (0.5 if n == m else 1), p))
        return out

    def matrix(self, e, shape, X, g=1.0):
        m = np.zeros(shape, complex)
        for x, y, f, c, p in e:
            assert not p
            m[x, y] += c * np.prod([np.sqrt(X[n]) for n in f]) * (1 if len(f) == 1 else g / 4 / np.pi**2)
        return m


def left_kernel(m, tol=1e-9):
    u, w, _ = np.linalg.svd(m)
    return u[:, int((w > tol).sum()):].conj()


def main(seed=0):
    ms = Masses(seed)
    s, out = ms.s, {}
    for v in ms.D["vacua"]:
        on = sorted(int(ms.perm[i]) for i in v["fields on (index of sixth_susy_yukawa.Model)"])
        _, X = points(s.P[on], 8)
        res = {"on": on}
        ker = {}
        for nm, par in (("u", 1), ("d", 1), ("e", 1), ("H", 1), ("H", 0)):
            ka, ca, ta, kb, cb, tb = KINDS[nm]
            a = [i for i in s.comp(ka, ca, ta) if ms.odd[i] == par]
            b = [i for i in s.comp(kb, cb, tb) if ms.odd[i] == par]
            e = ms.entries(a, b, on)
            four = [t for t in e if len(t[2]) == 2]
            tag = nm + ("+" if par else "0")
            mats = [ms.matrix([t for t in e if not t[4]], (len(a), len(b)), dict(zip(on, x, strict=True))) for x in X]
            sv = [np.linalg.svd(m, compute_uv=False) for m in mats]
            r = sorted({int((w > 1e-9).sum()) for w in sv})
            ker[tag] = [(a, left_kernel(m), b, left_kernel(m.T)) for m in mats]
            res[tag] = {"rows": a, "cols": b, "three fields": sum(len(t[2]) == 1 for t in e), "four fields": len(four), "with pole": sum(t[4] for t in e), "rank": r}
            print(v["label"], tag, len(a), "x", len(b), "terms of three", res[tag]["three fields"], "of four", len(four), "poles", res[tag]["with pole"], "rank through four", r)
            for t in four:
                if a[t[0]] in (103, 129, 245, 246, 316, 317, 406, 407, 352, 334, 335) or b[t[1]] in (154, 155, 324, 325, 334, 335):
                    print("     ", a[t[0]], b[t[1]], t[2], np.round(t[3], 4), "abs", round(abs(t[3]), 4))
        # overlaps
        for n in range(3):
            au, Ku, _, _ = ker["u+"][n]
            hu, Kh, hd, Kd = ker["H0"][n]
            ae, Ke, _, _ = ker["e+"][n]
            ad, Kq, _, _ = ker["d+"][n]
            T = np.outer(Ku[au.index(316)], Kh[hu.index(246)]) + np.outer(Ku[au.index(317)], Kh[hu.index(245)])
            B = np.outer(Kq[ad.index(406)], Kd[hd.index(155)]) - np.outer(Kq[ad.index(407)], Kd[hd.index(154)])
            # tau: rows L (346, 347), one e, columns Hd
            lt = [np.linalg.norm(Ke[ae.index(352)]) * np.linalg.norm(Kd[[hd.index(324), hd.index(325)]], 2)]
            res.setdefault("largest y/g", []).append({"top": float(np.linalg.norm(T, 2)), "bottom": float(np.linalg.norm(B, 2)), "tau": float(lt[0])})
        print(v["label"], "largest y/g over the light states through four fields:", res["largest y/g"])
        out[v["label"]] = res
    return out


if __name__ == "__main__":
    (DATA / "m30_masses.json").write_text(json.dumps(main()) + "\n")
