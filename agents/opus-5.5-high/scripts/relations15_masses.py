# ruff: noqa: E501, E741
r"""Mass matrices with one and two vevs, coefficients fixed by the hidden gauge group, on the flat families of relations15_flat.py  (task relations-15)

W contains  c x_i y_j s_k eps_ijk (one sector) and  c x y s s' C (four sectors).  For every set of monomials joined by hidden roots the invariance under the root generators leaves ONE number;
its size is g (three fields) and 1, 1/2, 1 (four fields, R9543), its sign relative to the other sets is not computed (`sign` chooses it).  `Couplings.check`: the sizes found from invariance agree with R9543.
Run: python relations15_masses.py SCAN2.json FORCES.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_strings import tensor
from asym_planes2_tensors import C
from relations15_flat import NAME, Gauge, sub_dflat, unique
from relations15_strings import Neutral, chosen, key

PAIRS = (("u", "~u"), ("d", "~d"), ("e", "~e"), ("L or H_d", "H_u"))


class Fields:
    """All left-handed fields of some species plus the neutral ones, with the hidden root generators on each list."""

    def __init__(self, N, g):
        self.N, self.g, self.memo = N, g, {}
        st = N.s.st
        rows = [N.p[i] - N.p[j] for s in (-1, 0, 1, 2) for i in np.flatnonzero(N.sec == s) for j in np.flatnonzero(N.sec == s)[:1]]
        self.ref = {}
        for t in st.values():
            for v in t:
                self.ref.setdefault(v[2], v[3])
                rows.append(v[3] - self.ref[v[2]])
        if len(N.r0):
            from relations15_flat import Signs
            self.roots = N.r0
            self.eps = Signs(np.vstack([N.r0, rows]))
        else:
            self.roots = []

    def act(self, name, X):
        """{root index: {i: (j, sign)}}: E_a phi_i = sign phi_j."""
        if name not in self.memo:
            at = {(v[2], key(v[3])): i for i, v in enumerate(X)}
            self.memo[name] = [{i: (at[z], self.eps(a, v[3] - self.ref[v[2]])) for i, v in enumerate(X) if (z := (v[2], key(v[3] + a))) in at} for a in self.roots]
        return self.memo[name]


def size(p):
    """|coefficient| of a four-field term from the products of the plane charge with the three points: 1, 1/2, 1."""
    a = sorted(np.round(3 * (p[0] @ np.array(p[1:]).T)).astype(int).tolist())
    return {(-2, -2, -2): 1., (-5, -2, 1): .5, (-5, -5, 4): 1.}[tuple(a)]


class Couplings:
    """All terms x y s and x y s s' for two species (or, with extra=, Q x y ...): list of (i, j, vevs, coefficient)."""

    def __init__(self, F, a, b, fixed=None, top=2, seed=0):
        N = F.N
        X, Y, S = N.s.st[a], N.s.st[b], N.X
        self.X, self.Y, self.S, self.fixed = X, Y, S, fixed
        q = np.array([v[1] for v in S])
        look = {}
        for k, v in enumerate(q):
            look.setdefault(key(v), []).append(k)
        mon = {}
        for i, x in enumerate(X):
            for j, y in enumerate(Y):
                r = x[1] + y[1] + (0 if fixed is None else fixed[1])
                have = [x[2], y[2]] + ([] if fixed is None else [fixed[2]])
                if np.abs(r).max() < 1e-5 and len(have) == 3:
                    mon[i, j, ()] = None
                for n in range(1, top + 1):
                    cand = [(k,) for k in look.get(key(-r), [])] if n == 1 else [(k, m) for k in range(len(S)) for m in look.get(key(-r - q[k]), []) if m >= k]
                    for t in cand:
                        if len(have) + n > 4 or tensor([*have, *[S[k][2] for k in t]]) is None:
                            continue
                        mon[i, j, t] = None
        self.mon = list(mon)
        self.solve(F, a, b, seed)

    def solve(self, F, a, b, seed):
        ix = {m: k for k, m in enumerate(self.mon)}
        A, B, V = F.act(a, self.X), F.act(b, self.Y), F.act("N" + str(len(self.S)), self.S)
        n = len(self.mon)
        par = list(range(n))

        def find(i):
            while par[i] != i:
                i = par[i]
            return i
        eqs = {}
        for (i, j, t), k in ix.items():
            for r in range(len(F.roots)):
                # a term (i, j, t) feeds the monomial where one field is replaced by the one E_a sends to it
                for lab, table, pos in (("x", A[r], i), ("y", B[r], j), *[("s", V[r], z) for z in t]):
                    for src, (dst, e) in table.items():
                        if dst != pos:
                            continue
                        if lab == "x":
                            m = (src, j, t)
                        elif lab == "y":
                            m = (i, src, t)
                        else:
                            u = list(t)
                            u[u.index(pos)] = src
                            m = (i, j, tuple(sorted(u)))
                        eqs.setdefault((r, m), []).append((k, e))
        for v in eqs.values():
            for k, _ in v[1:]:
                par[find(k)] = find(v[0][0])
        comp = {}
        for k in range(n):
            comp.setdefault(find(k), []).append(k)
        rows = {}
        for v in eqs.values():
            rows.setdefault(find(v[0][0]), []).append(v)
        self.c, self.check, self.comp = np.zeros(n), 0., len(comp)
        rng = np.random.default_rng(seed)
        self.bad = 0
        for h, K in comp.items():
            pos = {k: z for z, k in enumerate(K)}
            M = np.zeros((max(1, len(rows.get(h, []))), len(K)))
            for z, v in enumerate(rows.get(h, [])):
                for k, e in v:
                    M[z, pos[k]] += e
            sv, vt = np.linalg.svd(M)[1:]
            null = vt[(sv > 1e-9).sum():]
            want = np.array([self.expected(self.mon[k]) for k in K])
            if len(null) != 1:
                self.bad += 1
                continue
            z = null[0] / np.abs(null[0]).max() * want.max()
            self.check = max(self.check, float(np.abs(np.abs(z) - want).max()))
            self.c[K] = z * rng.choice([-1, 1])

    def expected(self, m):
        i, j, t = m
        f = [self.X[i], self.Y[j], *([] if self.fixed is None else [self.fixed]), *[self.S[k] for k in t]]
        if len(f) == 3:
            return 1.
        u = next(k for k, v in enumerate(f) if v[2] == -1)
        p = [v[3] for v in f]
        k = 1 if u != 1 else 0                                         # one charged field takes the weight that closes the sum
        p[k] = -sum(p[z] for z in range(4) if z != k)
        return size([p[u], *[p[z] for z in range(4) if z != u]])

    def matrix(self, vev, scale=1.):
        """vev: neutral fields x 3 copies."""
        M = np.zeros((3 * len(self.X), 3 * len(self.Y)), complex)
        for (i, j, t), c in zip(self.mon, self.c, strict=True):
            f = [self.X[i], self.Y[j], *[self.S[k] for k in t]]
            if all(np.abs(vev[k]).max() > 0 for k in t):
                T = tensor([v[2] for v in f])
                for k in reversed(t):
                    T = T @ vev[k]
                M[3 * i:3 * i + 3, 3 * j:3 * j + 3] += scale**(len(t) - 1) * c * T
        return M


def directions(sec, rng):
    """Copy directions of the sectors on: for three sectors with the fourth off, C(., n, n', n'') = 0."""
    n = {s: rng.normal(size=3) + 0j for s in (-1, 0, 1, 2)}
    if len(sec) != 3:
        return n
    off = next(s for s in (-1, 0, 1, 2) if s not in sec)
    T = np.moveaxis(C, off + 1, 0)                                     # off, then the three on in the order -1, 0, 1, 2
    a, b, c = sorted(sec)
    m = rng.normal(size=3)

    def mat(t):
        return np.einsum("oabc,a,b->oc", T, n[a], n[b] + t * m)
    ts = np.arange(4.) - 1.5
    t = min(np.roots(np.polyfit(ts, [np.linalg.det(mat(z)) for z in ts], 3)), key=lambda z: (abs(np.linalg.svd(mat(z))[1][-1]), abs(z)))
    for _ in range(20):                                                # Newton
        d = (np.linalg.det(mat(t + 1e-6)) - np.linalg.det(mat(t - 1e-6))) / 2e-6
        t = t - np.linalg.det(mat(t)) / d
    n[b] = n[b] + t * m
    n[c] = np.linalg.svd(mat(0))[2][-1].conj()                         # n[b] already moved
    assert np.abs(np.einsum("oabc,a,b,c->o", T, n[a], n[b], n[c])).max() < 1e-9, (sec, t)
    return n


def point(N, on, seed=1):
    """A generic point of the family: amplitudes x and allowed directions."""
    rng = np.random.default_rng(seed)
    n = directions(sorted({int(N.sec[i]) for i in on}), rng)
    v = np.zeros((len(N.p), 3), complex)
    for i in on:
        v[i] = (rng.normal() + 1j * rng.normal()) * n[int(N.sec[i])]
    return v


if __name__ == "__main__":
    scan, flat = json.loads(open(sys.argv[1]).read()), []
    for r in unique(chosen(sys.argv[2]), scan):
        for all_on in (False, True):
            N = Neutral(r["case"], scan[r["case"]][r["kind"]]["x"], r["w"], all_on)
            if all_on and len(N.p) == len(N.s.N) or not N.dflat()[0]:
                continue
            F = Fields(N, Gauge(N))
            K = {}
            for a, b in PAIRS:
                if a in N.s.st and b in N.s.st:
                    K[a] = Couplings(F, a, b)
            print(r["case"], r["kind"], r["kY"], r["confining"], "all" if all_on else "", {a: (len(k.mon), k.comp, k.bad, round(k.check, 6)) for a, k in K.items()}, flush=True)
            line = {"case": r["case"], "kind": r["kind"], "kY": r["kY"], "w": r["w"], "confining": r["confining"], "hidden factor may break": all_on, "couplings (terms, invariants, without unique one, error of the sizes)": {a: [len(k.mon), k.comp, k.bad, k.check] for a, k in K.items()}, "families": []}
            for off in (None, -1, 0, 1, 2):
                S = sub_dflat(N, [i for i in range(len(N.p)) if N.sec[i] != off])
                if not S:
                    continue
                v = point(N, S)
                o = {}
                for a, k in K.items():
                    m = [np.linalg.matrix_rank(k.matrix(v, s), tol=1e-7) for s in (0., 1.)]
                    o[a] = [3 * len(k.X), 3 * len(k.Y), int(m[0]), int(m[1])]
                line["families"].append({"off": off, "on": len(S), "sectors": dict(Counter(N.sec[S].tolist())), "masses": o})
                print("   off", "none" if off is None else NAME[off + 1], "light pairs left with 1 vev, 1 or 2:", {a: (z[1] - z[2], z[1] - z[3]) for a, z in o.items()}, flush=True)
            flat.append(line)
    json.dump(flat, open(sys.argv[3], "w"))
