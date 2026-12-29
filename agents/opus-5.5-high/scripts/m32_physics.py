# ruff: noqa: E501, E741
"""Third family, extra pairs, neutrinos and proton exchange in M32 at points with D = 0 (task m32-vacuum).  F = 0 is NOT solved.

Units: X = 4 pi^2 alpha' |v|^2.  A term with matter fields and vevs: three fields: g times a sign; four fields: exact coefficient
g lam g / (4 pi^2); more fields: unknown, a complex normal number times g (0.317 g)^(n - 3), one number for each monomial, frozen by the seed.
Four-field terms with a massless exchange are redefinitions of one neutral field and are left out (see the report).
Run: python m32_physics.py [OUT.json]
"""

import itertools
import json
import sys

import numpy as np
from m30_light import points
from m30_quartic import Quartic
from m32_orders import SPECIES, Terms, fields, load, neutral

SETS = {                                                               # from m32_sets.py: C = the 24-field set of the report, D = 26 fields, no H_d 133 with 156, 194 either
    "C": [6, 10, 14, 34, 39, 40, 67, 71, 113, 150, 162, 163, 179, 180, 201, 202, 229, 230, 231, 240, 257, 294, 303, 304],
    "E": [6, 10, 13, 33, 36, 41, 66, 70, 113, 152, 162, 163, 179, 180, 201, 202, 228, 232, 233, 242, 257, 294, 303, 304],
    "D": [6, 10, 12, 33, 37, 38, 66, 69, 113, 152, 162, 163, 179, 180, 201, 202, 228, 232, 233, 242, 255, 256, 257, 294, 303, 304]}
S = 0.317                                                              # 12.512 / (4 pi^2)


class Physics:
    def __init__(self, s, odd, on, top=5, seed=0, Q=None):
        self.s, self.odd, self.on = s, odd, on
        self.T = Terms(s, on, top)
        self.Q = Q or Quartic(s, 0)
        self.seed, self.c, self.e = seed, {}, {}

    def rand(self, key):
        if key not in self.c:
            r = np.random.default_rng([self.seed, *key])
            self.c[key] = complex(r.normal(), r.normal()) / np.sqrt(2)
        return self.c[key]

    def terms(self, F):
        """[(vevs, coefficient class: number, or None = unknown)]"""
        F = tuple(F)
        if F not in self.e:
            out = []
            for n, ms in self.T.coupled(F).items():
                tot = n + len(F)
                for m in ms:
                    if tot == 3:
                        a, b, c = (self.Q.co(x)[0] for x in (self.Q.fp[F[0]], self.Q.fm[F[1]], self.Q.b1[(*F, *m)[2]]))
                        out.append((m, self.Q.eps(a, b) * self.Q.eps(a + b, c), 0))
                    elif tot == 4:
                        if redefinition(self.s, (*F, *m)):
                            continue
                        v, p = self.Q.lam(*F, *m)
                        if not p and abs(v) > 1e-9:
                            out.append((m, v * (0.5 if n == 2 and m[0] == m[1] else 1) / (4 * np.pi**2), 1))
                    else:
                        out.append((m, S ** (tot - 3) * self.rand((*sorted(F), *m)), tot - 3))
            self.e[F] = out
        return self.e[F]

    def value(self, F, v, g):
        return g * sum(c * g**k * np.prod([v[i] for i in m]) for m, c, k in self.terms(F))

    def matrix(self, A, B, v, g, extra=()):
        return np.array([[self.value((a, b, *extra), v, g) for b in B] for a in A], complex).reshape(len(A), len(B))


def redefinition(s, f):
    """Four-field term that comes from a cubic one by phi -> phi + c phi' phi'': two of the fields have together the charges of one field that couples to the others."""
    for a, b in itertools.combinations(range(4), 2):
        k, l = (f[z] for z in range(4) if z not in (a, b))
        for x, y, _ in s.of[k]:
            for i, j in ((x, y), (y, x)):
                if i == l and np.abs(s.P[f[a]] + s.P[f[b]] - s.P[j]).max() < 1e-6:
                    return True
    return False


def light(m, n):
    """The n lightest combinations of the rows and of the columns (fields: row . m . column), and the masses."""
    u, w, vh = np.linalg.svd(m)
    r = len(u) - n[0]
    return u[:, r:].conj(), vh[len(vh) - n[1]:].T.conj(), w


def point(p, v, g):
    s, o = p.s, p.odd
    f = lambda n, q=1: [i for i in fields(s, n) if o[i] == q]            # noqa: E731
    U = 1.94e17 * g                                                    # GeV, unit of the vevs: 1 / (2 pi sqrt(alpha'))
    out = {}
    ql, _, w = light(p.matrix(f("Q"), f("~Q"), v, g), (3, 0))
    out["Q pair"] = w * U
    dl, _, w = light(p.matrix(f("d"), f("~d"), v, g), (3, 0))
    out["d pair, odd"] = w * U
    MD = p.matrix(f("d", 0), f("~d", 0), v, g)
    out["d pairs, even"] = np.linalg.svd(MD, compute_uv=False) * U
    el, _, w = light(p.matrix(f("e"), f("~e"), v, g), (3, 0))
    out["e pairs, odd"] = w * U
    out["e pair, even"] = np.abs(p.matrix(f("e", 0), f("~e", 0), v, g)).ravel() * U
    Hu, Hd = f("Hu", 0), f("Hd", 0)
    hu, hd, w = light(p.matrix(Hu, Hd, v, g), (1, 1))
    out["Higgs pairs"] = w * U
    hu, hd = hu[:, 0], hd[:, 0]
    out["H_u light"] = {i: abs(x)**2 for i, x in zip(Hu, hu, strict=True) if abs(x)**2 > .01}
    out["H_d light"] = {i: abs(x)**2 for i, x in zip(Hd, hd, strict=True) if abs(x)**2 > .01}
    # lepton doublets: odd H_d minus odd H_u partners; L is the other isospin component
    Lp = f("Hd")
    _, ll, w = light(p.matrix(f("Hu"), Lp, v, g), (0, 3))
    out["L pairs"] = w * U
    lm = [partner(s, i) for i in Lp]
    Yu = sum(hu[n] * p.matrix(f("Q"), f("u"), v, g, (h,)) for n, h in enumerate(Hu))
    Yd = sum(hd[n] * p.matrix(f("Qd"), f("d"), v, g, (h,)) for n, h in enumerate(Hd))
    Ye = sum(hd[n] * p.matrix(lm, f("e"), v, g, (h,)) for n, h in enumerate(Hd))
    Yu, Yd, Ye = ql.T @ Yu, ql.T @ Yd @ dl, ll.T @ Ye @ el
    for n, y in (("up", Yu), ("down", Yd), ("lepton", Ye)):
        out[n] = np.linalg.svd(y, compute_uv=False) / g
    K = [np.linalg.svd(y)[0] for y in (Yu, Yd)]
    out["quark mixing"] = np.abs(K[0].conj().T @ K[1])
    y = s.P @ s.Y
    N = neutral(s, o, 1)
    b = bl(s)
    Np, Nm = [i for i in N if b[i] > .5], [i for i in N if b[i] < -.5]
    nl, _, w = light(p.matrix(Np, Nm, v, g), (3, 0))
    out["N pairs"] = np.sort(w) * U
    Yn = sum(hu[n] * p.matrix(lm, Np, v, g, (partner(s, h),)) for n, h in enumerate(Hu))
    out["Dirac neutrino"] = np.linalg.svd(ll.T @ Yn @ nl, compute_uv=False) / g
    assert np.abs(y).max() < 2
    # exchange of the even d pairs: colour components fixed, families in the mass basis
    fam = {"Q": ql @ np.linalg.svd(Yu)[0].conj(), "u": np.linalg.svd(Yu)[2].conj().T, "d": dl @ np.linalg.svd(Yd)[2].conj().T, "L": ll @ np.linalg.svd(Ye)[0].conj(), "e": el @ np.linalg.svd(Ye)[2].conj().T}
    C = lambda n, cw, w=0, q=1: [i for i in s.comp(SPECIES[n][0], cw, w) if o[i] == q]      # noqa: E731
    inv = np.linalg.inv(MD)                                            # columns: d fields, rows: ~d fields
    qq = np.stack([p.matrix(C("Q", (1, 0), 1), C("Q", (-1, 1), -1), v, g, (h,)) for h in C("~d", (0, -1), 0, 0)], -1)
    qle = np.stack([p.matrix(C("Q", (1, 0), 1), lm, v, g, (h,)) for h in C("d", (-1, 0), 0, 0)], -1)
    ue = np.stack([p.matrix(C("u", (-1, 0)), f("e"), v, g, (h,)) for h in C("~d", (1, 0), 0, 0)], -1)
    ud = np.stack([p.matrix(C("u", (-1, 0)), C("d", (1, -1)), v, g, (h,)) for h in C("d", (0, 1), 0, 0)], -1)
    ro = lambda t, a, b: np.einsum("abh,ai,bj->ijh", t, fam[a], fam[b])       # noqa: E731
    w = np.einsum("ijh,hg,klg->ijkl", ro(qq, "Q", "Q"), inv, ro(qle, "Q", "L"))
    r = np.einsum("ijh,hg,klg->ijkl", ro(ue, "u", "e"), inv, ro(ud, "u", "d"))
    r = (r - r.transpose(2, 1, 0, 3)) / 2                              # u, e, u, d
    for nm, x in (("QQQL", w), ("uude", r)):
        k = [np.abs(x).max(), np.abs(x[1:, 1:, 1:, 1:]).max()]           # all light families; the two lightest
        out[nm + ": m_S asked (GeV), all families and two lightest"] = [a / U * 2.7e-3 / 1e-31 for a in k]
    pairs = {k: out[k] for k in ("Q pair", "d pair, odd", "d pairs, even", "e pairs, odd", "e pair, even", "L pairs")}
    pairs["Higgs"] = out["Higgs pairs"][:5]
    for y6 in (2, 3, 4):
        a, b = ([i for i in range(len(s.P)) if s.yy[i] == z and not s.col[i] and s.t3[i] == 0] for z in (y6, -y6))
        pairs[y6] = np.concatenate([np.linalg.svd(p.matrix([i for i in a if o[i] == q], [i for i in b if o[i] == q], v, g), compute_uv=False) * U if any(o[i] == q for i in a) else [] for q in (0, 1)])
        out[f"charge {y6}/6 pairs, lightest"] = np.sort(pairs[y6])[:3]
    out["forces: 1/alpha, m_S, miss in 1/alpha"] = forces(pairs, g)
    return out


SHIFT = {"Q": (1 / 3, 3, 2), "d": (2 / 3, 0, 1), "e": (2, 0, 0), "L": (1, 1, 0), "H": (1, 1, 0)}   # (Y^2, weak, colour) of one pair


def forces(pairs, g):
    """Best 1/alpha of the string and m_S (1e4 to 1e13 GeV) for one loop running with these pair masses; k_Y = 7/3; no string thresholds."""
    a0 = np.array([98.4, 29.58, 8.47])                                 # 1/alpha_Y, 1/alpha_2, 1/alpha_3 at M_Z
    b0, b1, k, mz = np.array([41 / 6, -19 / 6, -7]), np.array([11, 1, -3]), np.array([7 / 3, 1, 1]), 91.19
    best = (9e9, 0, 0)
    for ms in 10 ** np.arange(4, 13.01, .25):
        for x in np.arange(2, 40, .1):
            top = 5.27e17 * np.sqrt(4 * np.pi / x)
            a = a0 - b0 * np.log(ms / mz) / 2 / np.pi - b1 * np.log(top / ms) / 2 / np.pi
            for n, m in pairs.items():
                s = np.array(SHIFT[n[0]]) if isinstance(n, str) else np.array([2 * (n / 6)**2, 0, 0])
                a = a - s * np.log(np.maximum(top / np.maximum(m, ms), 1)).sum() / 2 / np.pi
            best = min(best, (np.abs(a - k * x).max(), x, ms))
    return [best[1], best[2], best[0]]


def partner(s, i):
    """The other weak component of the doublet field i."""
    for r in s.weak:
        d = np.abs(s.P - s.P[i] - r).max(1) + np.abs(s.q - s.q[i]).max(1) + np.abs(s.H - s.H[i]).max(1)
        if d.min() < 1e-6:
            return int(d.argmin())
    raise ValueError(i)


def bl(s):
    """B - L: the U(1) without Y part that no even neutral field feels, fixed by Q and u."""
    from m32_orders import kept
    full = np.vstack([s.P, s.gauge])
    B = np.linalg.svd(full, full_matrices=False)[2][:np.linalg.matrix_rank(full, tol=1e-6)]
    _, odd, _ = load()
    A = np.vstack([s.P[neutral(s, odd[1])], s.colour, s.weak, s.Y[None], *kept(s)]) @ B.T
    q = s.P @ (np.linalg.svd(A)[2][-1] @ B)
    y = s.P @ s.Y
    a = [fields(s, "Q")[0], fields(s, "u")[0]]
    return np.c_[q, y] @ np.linalg.solve(np.c_[q, y][a], [1 / 3, -1 / 3])


def show(x):
    if isinstance(x, dict):
        return {k: show(v) for k, v in x.items()}
    return np.array([float(f"{t:.2g}") for t in np.ravel(x)]).tolist()


if __name__ == "__main__":
    s, odd, _ = load()
    o, Q = odd[1], Quartic(s, 0)
    res = {}
    for nm, on in SETS.items():
        _, X = points(s.P[on], 4)
        p = Physics(s, o, on, 5, 0, Q)
        res[nm] = {"on": on, "points": []}
        for x, top in itertools.product(X, (1.0, 0.3)):
            r = show(point(p, dict(zip(on, np.sqrt(x * top), strict=True)), 1.3))
            r["largest X"] = top
            r["X"] = show(x * top)
            res[nm]["points"].append(r)
            print("==", nm, top)
            for k, v in r.items():
                print("   ", k, v)
    if len(sys.argv) > 1:
        json.dump(res, open(sys.argv[1], "w"))
    print(sorted(SPECIES))
