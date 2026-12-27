# ruff: noqa: E501, E741
r"""Is there any hypercharge that leaves exactly three families as net matter?  (task w-minus)
Y is an unknown vector orthogonal to colour and the weak force and left alone by the symmetry r of the model.  Every net charge must be one of Q 1/6, u -2/3, d 1/3, L -1/2, e 1, three copies each; all the rest must cancel in pairs.
Backtracking: take a field that does not cancel yet; it is either a family member or cancels against another one; each choice is one linear equation on Y.  Arithmetic modulo a prime, so no rounding.  A found Y is written back in whole numbers and checked.
Run: python FILE MODELS.json   (list with v,a,b, r, second)
"""

import json
import sys
from collections import Counter

import numpy as np
import wminus_charges as C
import wminus_flags as W

PR = 2_147_483_629
CAP = 40000


def inv(x):
    return pow(int(x) % PR, PR - 2, PR)


SIXTH = inv(6)
WANT = {"3b2": {}, "32": {1: 1}, "3b": {-4: 1, 2: 1}, "2": {-3: 1}, "1": {6: 1}}               # 6 Y -> families


def weyl_first(r):
    """E8 matrix (row action) that fixes the simple roots of colour and weak force and permutes the six (3,2)."""
    B = np.array([C.A1, C.A2, C.B0, *C.QW[:5]])
    T = np.array([C.A1, C.A2, C.B0, *[C.QW[r[i]] for i in range(5)]])
    m = np.linalg.solve(B, T)
    assert np.abs(m @ m.T - np.eye(8)).max() < 1e-9
    return m


def forms(e, o):
    w2 = W.ALL[list(e["second"])]
    w = np.c_[np.array([C.vec(x) for x in e["v,a,b"]]), w2 @ C.SIMPLE]
    m2 = next(m for t, m in C.second(o, "B")[W.gram(tuple(e["second"]))] if t == tuple(e["second"])) if "m2" not in e else e["m2"]
    r = np.block([[weyl_first(e["r"]), np.zeros((8, 8))], [np.zeros((8, 8)), m2]])
    p, m, tw, _ = C.raw(w)
    n = np.where(tw > 0, m, 1)
    # invariant subspace: (r - 1) Y = 0 and Y orthogonal to the three roots
    A = np.r_[(r - np.eye(16)).T, np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)])]
    s, vt = np.linalg.svd(A)[1:]
    basis = null_int(A) if (s > 1e-9).sum() < 16 else np.zeros((0, 16))
    del vt
    q = np.rint(np.c_[p[:, :8] @ C.A1, p[:, :8] @ C.A2, p[:, :8] @ C.B0]).astype(int)
    kinds = {(1, 0, 1): ("32", 1), (0, 1, 1): ("32", -1), (0, 1, 0): ("3b", 1), (1, 0, 0): ("3b", -1), (0, 0, 1): ("2", 1), (0, 0, 0): ("1", 1)}
    f, odd = Counter(), False
    x = np.rint(6 * p @ basis.T).astype(int)
    for a, b, k in zip(map(tuple, q.tolist()), x.tolist(), n.tolist(), strict=True):
        if a in kinds:
            kd, s = kinds[a]
            f[kd, tuple(s * y for y in b)] += s * k
        elif (np.array(a) >= 0).all():
            odd = True
    return basis, f, odd


def null_int(A):
    """Whole-number basis of the null space of a rational matrix."""
    import sympy as sp

    M = sp.Matrix([[sp.nsimplify(round(float(x) * 12)) for x in row] for row in A])
    out = []
    for v in M.nullspace():
        d = sp.ilcm(*[x.q for x in v])
        out.append([int(x * d) for x in v])
    return np.array(out)


def norm_form(kd, c):
    """Self-conjugate kinds (2 and 1): one sign."""
    if kd in ("2", "1"):
        for x in c:
            if x % PR:
                if x % PR > PR // 2:
                    return tuple(-y % PR for y in c), -1
                break
    return tuple(y % PR for y in c), 1


class Search:
    """Forms are vectors (coefficients on the free parameters, constant): value 6*Y(field)."""

    def __init__(self, f, dim):
        self.dim, self.nodes = dim, 0
        self.start = [(k, (*c, 0), n) for (k, c), n in f.items()]

    def reduce(self, fs):
        tot = Counter()
        for k, c, n in fs:
            c, s = norm_form(k, c)
            if any(c) or k not in ("2", "1"):
                tot[k, c] += s * n
        return {x: n for x, n in tot.items() if n}

    def ok(self, tot):
        """Constant forms must be exactly the families (or less, never other charges)."""
        for (k, c), n in tot.items():
            if any(c[:-1]):
                continue
            v = c[-1] if c[-1] < PR // 2 else c[-1] - PR
            want = WANT[k]
            top = want.get(v, 0) - (want.get(-v, 0) if k in ("2", "1") else 0)
            free = any(kk == k and any(cc[:-1]) for kk, cc in tot)
            if not free and n != top:
                return False
        for k in WANT:
            if k == "3b2":
                continue
            have = {c[-1]: n for (kk, c), n in tot.items() if kk == k and not any(c[:-1])}
            free = any(kk == k and any(c[:-1]) for kk, c in tot)
            for v in WANT[k]:
                if not free and v % PR not in have and -v % PR not in have:
                    return False
        return True

    def sub(self, tot, eq):
        """Impose eq (vector, constant) = 0."""
        j = next(i for i in range(self.dim) if eq[i] % PR)
        iv = inv(eq[j])
        e = [x * iv % PR for x in eq]
        return self.reduce([(k, tuple((x - c[j] * y) % PR for x, y in zip(c, e, strict=True)) if c[j] else c, n) for (k, c), n in tot.items()])

    def run(self, tot=None, eqs=()):
        if tot is None:
            tot = self.reduce(self.start)
        self.nodes += 1
        if self.nodes > CAP:
            return "cap"
        if not self.ok(tot):
            return None
        free = [(k, c, n) for (k, c), n in tot.items() if any(c[:-1])]
        if not free:
            return list(eqs)
        order = {"32": 0, "3b": 1, "2": 2, "1": 3}
        kd = min((k for k, _, _ in free), key=order.get)
        same = [(c, n) for k, c, n in free if k == kd]
        c0, n0 = max(same, key=lambda x: abs(x[1]))
        opts = set()
        vals = list(WANT[kd]) + ([-v for v in WANT[kd]] if kd in ("2", "1") else []) + ([0] if kd in ("2", "1") else [])
        for v in vals:
            opts.add((*c0[:-1], (c0[-1] - v) % PR))
        for k, c in tot:                                                   # cancel against another field of the kind (free or constant)
            if k == kd and c != c0:
                for s in (1, -1) if kd in ("2", "1") else (1,):
                    if (tot[k, c] * n0 < 0) == (s == 1) or kd in ("2", "1"):
                        eq = tuple((x - s * y) % PR for x, y in zip(c0, c, strict=True))
                        if any(eq[:-1]):
                            opts.add(eq)
        # equal charge with the same sign of the number does not cancel, but adds up: it is met when the partner that cancels is taken
        for eq in sorted(opts):
            r = self.run(self.sub(tot, eq), (*eqs, eq))
            if r is not None:
                return r
        return None


def solve(e, o):
    basis, f, odd = forms(e, o)
    s = Search(f, len(basis))
    r = s.run()
    return basis, r, s.nodes, odd, f


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    o = W.orbits()
    sec = {t: m for v in C.second(o, "B").values() for t, m in v}
    out = Counter()
    for i, e in enumerate(json.load(open(sys.argv[1]))):
        e["m2"] = sec[tuple(e["second"])]
        basis, r, nodes, odd, f = solve(e, o)
        res = "none" if r is None else r if r == "cap" else "FOUND"
        out[res] += 1
        print(i, "dim of Y", len(basis), "fields", len(f), "steps", nodes, res, flush=True)
        if res == "FOUND":
            print("   equations", len(r), "|", "".join(map(str, e["v,a,b"])), e["second"])
    print(dict(out))
