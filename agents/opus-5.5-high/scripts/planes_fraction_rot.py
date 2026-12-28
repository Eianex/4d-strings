# ruff: noqa: E501, E741
r"""Every symmetry that acts with order 3 on the massless fields and keeps p Higgs pairs light, turns of one plane included (task planes-fraction).

Charge of a field f, modulo 3:   y.p + t0 (f twisted) + n.(f1, f2, f3) + sum_i k_i (c_i(f) + y_T.p) / 3
    y in M*;  c_i = -3 delta (plane field), 3 z_i - 1 (point): the turn of the plane i (planes_charm_rules);  y_T in M* with y_T.p = 1 mod 3 on every twisted field and 0 on every plane field and gauge boson: it exists in the 31 models, and makes the turn of order 3.
W has charge t = -(k_1 + k_2 + k_3).  k = 0, or one plane, or the difference of two (all the others are inverses or contain the full twist).
The patterns of planes_fraction_charges (masses, quark and lepton mixing, no mu, no L H_u, anomalies; neutrinos from L L H_u H_u or light Dirac ones) are compared after a hypercharge rotation that puts Q_1 at 0.
Search: the charges of the coloured, weak and charged fields are linear in (y, t0, n); the free values are enumerated kind by kind, so the list is complete.
Then D = 0 with the neutral fields that have charge 0.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json PMAX [CLASS]
"""

import functools
import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction

import numpy as np
import origin16_rules as R
import planes_charm_third as T3
import planes_charm_third_orders as O3
import planes_charm_z2 as Z
import planes_fraction_charges as PC
import wminus_charges as C
from scipy.optimize import linprog

NAME = {v: k for k, v in Z.FAM.items()}
TURNS = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 0), (1, 0, 2), (0, 1, 2))
CAP = 3_000_000


def conj(t):
    return (t[1], t[0], t[2], -t[3] + 0.0)


def solve3(A, b):
    """One solution of A x = b mod 3, or None."""
    M = np.array(sorted({tuple(map(int, r)) for r in np.c_[A, b] % 3}))
    n, piv = M.shape[1] - 1, []
    for j in range(n):
        k = next((i for i in range(len(piv), len(M)) if M[i, j]), None)
        if k is None:
            continue
        r = len(piv)
        M[[r, k]] = M[[k, r]]
        M[r] = M[r] * M[r, j] % 3
        o = np.arange(len(M)) != r
        M[o] = (M[o] - M[o, j][:, None] * M[r]) % 3
        piv.append(j)
    if any(r[-1] and not r[:-1].any() for r in M):
        return None
    x = np.zeros(n, int)
    for i, j in enumerate(piv):
        x[j] = M[i, -1]
    return x


class Rot:
    def __init__(self, s):
        self.w = np.array(s["w"]) / 2 if "w" in s else np.r_[R.model(s), np.zeros((1, 16))]
        y = np.array([float(Fraction(v)) for v in s["Y"]])
        p, m, tw, f = T3.raw(self.w)
        V, *lines = O3.normal(self.w)
        r = np.rint(3 * f * (p @ np.array(lines).T)).astype(int) % 3
        i, k = np.repeat(np.arange(len(p)), 3), np.tile(np.arange(3), len(p))
        keep = (tw[i] != 1) | (k == 0)                                               # one row per copy: plane or oscillator index k
        i, k = i[keep], k[keep]
        self.p, self.tw, self.f = p[i], tw[i], f[i]
        e = np.eye(3, dtype=int)[k]
        self.c = np.where(self.tw[:, None] == 0, -3 * e, 3 * (r[i] + (self.tw[:, None] == 2) * e) - 1)
        B = Z.dual_basis(self.w)
        zi = np.rint(self.p @ B.T).astype(int)
        rt = T3.qk.fam.e8_roots()
        rt = rt[(np.rint(rt @ self.w.T).astype(int) % 3 == 0).all(1)]
        sm = np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)])
        yT = solve3(np.r_[zi, np.rint(rt @ B.T).astype(int)], np.r_[self.tw > 0, np.zeros(len(rt), int)])
        assert yT is not None
        u = zi @ yT
        self.base = (self.c + u[:, None]) // 3
        assert ((self.c + u[:, None]) % 3 == 0).all()
        t = (self.tw > 0).astype(int)[:, None]
        self.F = np.c_[zi, t, t * self.f] % 3                                        # linear forms in (y, t0, n)
        self.need = np.c_[np.rint(sm @ B.T).astype(int), np.zeros((3, 4), int)] % 3   # colour and the weak force untouched
        self.lab = np.rint(self.p[:, :8] @ np.array([C.A1, C.A2, C.B0]).T).astype(int)
        q = np.round(6 * self.p @ y, 5) + 0.0
        self.types = {}
        for j in np.flatnonzero((self.lab >= 0).all(1)):
            self.types.setdefault((*self.lab[j].tolist(), float(q[j])), []).append(j)
        self.types = {a: np.array(b) for a, b in self.types.items()}
        self.neutral = self.types.get((0, 0, 0, 0.0), np.zeros(0, int))
        self.trace, self.rt, self.sm = self.p.sum(0), rt, np.r_[sm, y[None]]

    def scan(self, turn, want):
        """want: {(u, d, L, e excess): pattern}.  Yields the solutions x (values of all linear forms) that pass every kind."""
        t = -sum(turn) % 3
        base = self.base @ np.array(turn) % 3
        exo = [("x", a) for a in self.types if a > conj(a) and a not in Z.FAM and conj(a) not in Z.FAM]
        X = np.zeros((1, 0), int)                                                    # values of the independent forms chosen so far
        E = np.array([r for r in self.need if r.any()])                               # chosen forms (echelon through coordinates below)
        basis = Basis(20)
        for r in E:
            if basis.add(r):
                X = np.c_[X, np.zeros((len(X), 1), int)]
        ex, cut = {}, False
        for step, (k, a) in enumerate([(k, NAME[k]) for k in "QudLe"] + exo):
            rows = {}
            for b, s in ((a, 1), (conj(a), -1)):
                for j in self.types.get(b, ()):
                    rows[j, s] = 0
            for j, _ in rows:
                if basis.add(self.F[j]):
                    X = np.c_[np.repeat(X, 3, 0), np.tile(np.arange(3), len(X))]
                    ex = {n: np.repeat(v, 3, 0) for n, v in ex.items()}
                    if len(X) > CAP:
                        return None
            e, r = np.zeros((len(X), 3), int), np.arange(len(X))
            for j, s in rows:
                v = (X @ basis.coords(self.F[j]) + base[j]) % 3
                e[r, v if s > 0 else (t - v) % 3] += s
            ex[k] = e
            if k == "x":
                ok = (e == 0).all(1)
            elif k == "Q":
                j = self.types[NAME["Q"]]
                first = j[0]
                q0 = (X @ basis.coords(self.F[first]) + base[first]) % 3
                ex["q0"] = q0[:, None]
                ok = np.ones(len(X), bool)
            else:                                                                    # turn back by hypercharge: x -> x - 6Y q0
                y6 = int(a[3])
                ex[k] = e = e[r[:, None], (np.arange(3)[None] + y6 * ex["q0"]) % 3]
                names = "udLe"[: "udLe".index(k) + 1]
                good = {tuple(w[:len(names)]) for w in want}
                ok = np.array([tuple(tuple(ex[n][i].tolist()) for n in names) in good for i in range(len(X))], bool) if len(X) else np.zeros(0, bool)
            X, ex = X[ok], {n: v[ok] for n, v in ex.items()}
            if not len(X):
                break
        return X, ex, basis, base, step, cut

    def vevs(self, zero):
        """D = 0 with the neutral copies in the mask zero: (fields on, rank, Fayet-Iliopoulos cancelled, extra charged bosons left)."""
        s = self.neutral[zero]
        if not len(s):
            return 0, 0, False, None
        P, inv = np.unique(np.rint(6 * self.p[s]).astype(int), axis=0, return_inverse=True)
        n = len(P)
        A = np.c_[P.T / 6, self.trace / max(np.abs(self.trace).max(), 1), np.zeros((16, n))]
        r = linprog(np.r_[np.zeros(n), -n, -np.ones(n)], A_ub=np.c_[-np.eye(n), np.zeros((n, 1)), np.eye(n)], b_ub=np.zeros(n), A_eq=A, b_eq=np.zeros(16), bounds=[(0, None)] * n + [(0, 1)] * (n + 1), method="highs")
        on = P[r.x[n + 1 :] > 1e-7] / 6
        own = np.array([np.linalg.matrix_rank(np.r_[self.sm[:3], v[None]]) == 3 for v in self.rt])
        left = sum(1 for v in self.rt[~own] if np.abs(self.sm @ v).max() > 1e-9 and not np.abs(on @ v).max(initial=0) > 1e-9)
        return len(on), int(np.linalg.matrix_rank(on)) if len(on) else 0, bool(r.x[n] > 1e-7), left


class Basis:
    """Independent vectors mod 3 in the order they arrive; coords(v) in that basis."""

    def __init__(self, n):
        self.n, self.rows, self.comb = n, [], []

    def red(self, v):
        v, c = np.array(v) % 3, np.zeros(self.n + 4, int)
        for r, k in zip(self.rows, self.comb, strict=True):
            j = np.flatnonzero(r)[0]
            if v[j]:
                g = v[j] * r[j]
                v, c = (v - g * r) % 3, (c + g * k) % 3
        return v, c

    def add(self, v):
        r, c = self.red(v)
        if not r.any():
            return False
        k = -c % 3
        k[len(self.rows)] = 1
        self.rows.append(r)
        self.comb.append(k)
        return True

    def coords(self, v):
        r, c = self.red(v)
        assert not r.any()
        return c[: len(self.rows)]


def basis_copy(b):
    c = Basis(b.n)
    c.rows, c.comb = list(b.rows), list(b.comb)
    return c


@functools.lru_cache(None)
def patterns(a, p):
    """{(u, d, L, e excess vectors): list of patterns}, Q_1 at 0; `a` = charges of the three Q."""
    t, out = sum(a) % 3, {}
    for s, L in itertools.chain(PC.solutions(a, 3, p), PC.solutions(a, 3, p, True)):
        h = Counter(s["l"]) + Counter(s["hd"])
        g = Counter((t - x) % 3 for x in s["hu"])
        k = tuple(tuple(v.get(i, 0) for i in range(3)) for v in (Counter(s["u"]), Counter(s["d"]))) + (tuple(h.get(i, 0) - g.get(i, 0) for i in range(3)), tuple(Counter(s["e"]).get(i, 0) for i in range(3)))
        out.setdefault(k, []).append((s, L))
    return out


def major(key, a, p):
    """Does some pattern with these excesses give neutrino masses through L L H_u H_u?"""
    return any((sum(w["l"]), sum(w["e"]), w["l"], w["e"]) in PC.leptons(w["hu"], w["hd"], sum(a) % 3, 3) for w, _ in patterns(a, p)[key])


if __name__ == "__main__":
    out, tab = [], Counter()
    L = json.load(open(T3.DATA / "origin16.json"))["models"] + json.load(open(T3.DATA / "planes_charm.json"))["three lines"]
    for n, s in enumerate(L):
        if len(sys.argv) > 3 and s["class"] != int(sys.argv[3]):
            continue
        t0, S = time.time(), Rot(s)
        line = []
        for p, turn in itertools.product(range(1, int(sys.argv[2]) + 1), TURNS):
            q = [-x % 3 for x in turn]                                               # plane field of the plane i: c_i = -3
            a = tuple((x - q[0]) % 3 for x in q)
            want = patterns(a, p)
            if not want:
                continue
            r = S.scan(turn, want)
            if r is None:
                line.append((p, turn, "too many"))
                tab["cut"] += 1
                continue
            X, ex, basis, base, step, _ = r
            if not len(X):
                continue
            # remaining freedom: forms of the neutral fields
            Fn = S.F[S.neutral]
            seen, good, B2 = {}, 0, basis_copy(basis)
            free = sum(B2.add(v) for v in Fn)
            K = np.array([np.r_[c, np.zeros(len(B2.rows) - len(c), int)] for c in (B2.coords(v) for v in Fn)])
            zz = np.array(list(itertools.product(range(3), repeat=free)), int).reshape(3**free, free)
            tail = zz @ K[:, len(X[0]):].T
            for i in range(len(X)):
                key = tuple(tuple(ex[e][i].tolist()) for e in "udLe")
                mask = np.unique((X[i] @ K[:, : len(X[0])].T + base[S.neutral] + tail) % 3 == 0, axis=0)
                for zero in mask:
                    k = zero.tobytes()
                    if k not in seen:
                        seen[k] = S.vevs(zero)
                    if seen[k][2]:
                        good += 1
                        out.append({"model": n, "class": s["class"], "k_Y": s["k_Y"], "three lines": "w" in s, "pairs": p, "turn": turn, "excess u d L e": key, "example": want[key][0][0], "Majorana": major(key, a, p), "on": seen[k][0], "rank": seen[k][1], "extra bosons left": seen[k][3], "zero": np.flatnonzero(zero).tolist()})
            line.append((p, turn, "patterns", len(X), "Majorana", sum(major(tuple(tuple(ex[e][i].tolist()) for e in "udLe"), a, p) for i in range(len(X))), "vev sets", len(seen), "D = 0", good))
        print(n, s["class"], s["k_Y"], "three lines" if "w" in s else "two lines", line, f"{time.time() - t0:.0f}s", flush=True)
        json.dump(out, open(sys.argv[1], "w"))
    print(dict(tab), Counter((o["class"], o["k_Y"], o["pairs"], tuple(o["turn"]), o["extra bosons left"]) for o in out))
