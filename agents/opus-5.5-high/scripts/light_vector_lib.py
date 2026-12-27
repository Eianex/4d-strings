# ruff: noqa: E501
"""Models with an SU(2)_R left unbroken by the large vevs (task light-vector): fields, sets of vevs, exact checks.

Step 1: vevs of SU(2)_R singlets, neutral under the Standard Model and U(1)_X, cancel the Fayet-Iliopoulos term. Step 2: a small vev
of an SU(2)_R doublet pair. One mixed integer program looks over all sets of step 1 at once for a real covector y1 that forbids
H_u L v...v at every order for the H_u of the cubic top, and y2 that forbids chi' chi v...v (chi' = the doublet that breaks SU(2)_R).
Needs a2cubed_rank_{fields,tests}.py (branch local-a2cubed-rank @ 712eb02b) and a2cubed_check_*.py on the path.
"""

import json
import os
import threading
import time
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix

DEF = "agents/opus-5.5-high/data/a2cubed_definitions.json"
UB, DB, EB, HU = (0, 1, 0, 4), (0, 1, 0, -2), (0, 0, 0, -6), (0, 0, 1, 3)
Q, U, D, L, E = (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)


def guard(limit=180):
    """Stop this process if it holds more than `limit` MB."""

    def watch():
        while True:
            if cm.memory() > limit:
                print("stopped by the memory guard", round(cm.memory()), "MB", flush=True)
                os._exit(3)
            time.sleep(0.2)

    threading.Thread(target=watch, daemon=True).start()


def load(name, wide=None):
    if ":" in name:
        row, tor, *o = map(int, name.split(":"))
        return rf.load(DEF, row, o[0] if o else 0, tor)
    with open(wide, encoding="utf8") as fo:
        d = json.load(fo)
    x = next(m for m in d["models"] if m["key"] == name)
    c = d["cases"][x["case"]]
    lat = cm.Left(c["blocks"], c["code"], c["perm"], c["sign"])
    r = cm.glue_vectors(lat)
    order, tor = x["engine (order of planes, torsion)"]
    h, s = (np.array(x[k], float) / 432 for k in ("432 h", "432 s"))
    fr = np.array(x["432 frame a, b, w, F"], float) / 432
    return rf.Fields(cm.Model(lat, cm.a2cubed_right(), r if order == 0 else r[[1, 0, 2]], h, s, tor), fr, name)


def pivots(rows):
    """Independent columns of an integer matrix, exact."""
    a = [[Fr(int(v)) for v in r] for r in rows]
    piv, r = [], 0
    for c in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][c]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        for i in range(r + 1, len(a)):
            if a[i][c]:
                k = a[i][c] / a[r][c]
                a[i] = [x - k * y for x, y in zip(a[i], a[r], strict=True)]
        piv.append(c)
        r += 1
    return piv


class LR:
    """Fields sorted by SU(2)_R multiplet. A component is (multiplet, hidden index)."""

    def __init__(self, f, which=0):
        self.f, self.st = f, rt.Study(f)
        self.up = self.st.up()
        ys = [[round(6 * float(f.lat.ip(s / 432, f.y))) for s in x.s] for x in f.factors]
        rs = [i for i, (x, y) in enumerate(zip(f.factors, ys, strict=True)) if x.rank == 1 and abs(y[0]) == 6]
        self.rs, self.R = rs, rs[which]
        self.root = f.factors[self.R].s[0]
        self.big = [i for i, (x, y) in enumerate(zip(f.factors, ys, strict=True)) if any(y) and i != self.R]
        g, b = self.st.gram, self.st.basis.T
        raw = {}
        for m in f.mult:
            for c in range(len(m["types"])):
                raw[m["id"], c] = m["perp"][c].astype(object) @ g @ b  # six times the product with 6 I
        self.trace = np.array([6 * v for v in self.st.trace], dtype=object)
        piv = pivots([*raw.values(), self.trace])
        self.q = {k: np.array([int(v[i]) for i in piv], np.int64) for k, v in raw.items()}
        self.t = np.array([int(self.trace[i]) for i in piv], np.int64)
        self.full = raw
        self.sc = max(int(np.abs(v).max()) for v in self.q.values())
        self.n = len(piv)

    @property
    def goal(self):
        """(rank, roots) of SU(3) x SU(2) x SU(2)_R x U(1)_X."""
        return 5, 10

    def partner(self, c):
        """The other member of the SU(2)_R doublet of a component."""
        h = self.f.mult[c[0]]["high"]
        return next((c[0], k) for k in range(len(h)) if any((h[k] - h[c[1]] == e * self.root).all() for e in (1, -1)))

    def r(self, c):
        """SU(2)_R dimension minus one of a component's multiplet."""
        return self.f.mult[c[0]]["hid"][self.R][0]

    def of(self, t, r=None):
        return [c for c in self.st.by.get(t, []) if r is None or self.r(c) == r]

    def vevs(self):
        """Step 1 candidates. The zero-charge ones (moduli) do not matter for D and are left out."""
        return [c for c in self.of(rt.ONE, 0) if self.f.mult[c[0]]["high"][c[1]].any()]

    def blocks(self):
        """{name: (rows, columns, pairs that need a mass, symmetric)}: one component of each SU(2)_R multiplet."""
        out = {}
        for nm, a, b, r in (("q^c", U, UB, 1), ("u", U, UB, 0), ("d", D, DB, 0), ("l^c", E, EB, 1), ("e", E, EB, 0), ("L", L, HU, 0)):
            x, y = self.of(a, r), self.of(b, r)
            if x and y:
                out[nm] = x, y
        for nm, t in (("Q", Q),):
            x, y = self.of(t), self.of(rt.bar(t))
            if x and y:
                out[nm] = x, y
        x, y = self.of(HU, 1), self.of(L, 1)
        if x:
            out["Phi"] = x, y
        return out

    # ------------------------------------------------------------- the program
    def search(self, h, chi=None, cover=(), delta=0.01, big=300.0, seconds=60, seed=0, need=None, ban=(), some=(), least=1.0, mons=None, forbid=(), soft=False, gap=0.02, near=None):
        """(status, set, y1, y2). `need`: {block: number of pairs with a matching}; default all but the light ones.
        `mons`: {block: {(i, j): [sets of vevs]}}: a matched entry must have one of these terms (else the charges only allow some).
        `forbid`: sets of vevs that must not all be on.
        `soft`: the number of matched pairs is maximised instead of imposed (self.got, self.wanted, self.bound).
        `near`: (set, number of changes allowed), a local search."""
        V = [v for v in self.vevs() if v not in ban]
        nv, ny, B = len(V), self.n, self.blocks()
        two = chi is not None
        Y1, Y2 = np.arange(ny), np.arange(ny, 2 * ny) if two else None
        s0 = 2 * ny if two else ny
        x0, z0 = s0 + nv, s0 + 2 * nv
        n = z0 + 1
        ent = {}
        for nm, (a, b) in B.items():
            row = [(i, j) for i in a for j in b if not (nm == "Phi" and (i[0] == h[0] or j[0] == h[0] or i[0] > j[0]))]
            row = [(i, j) for i, j in row if i != h and j != h and j != chi and (mons is None or mons[nm].get((i, j)))]
            ent[nm] = [(i, j, n + k) for k, (i, j) in enumerate(row)]
            n += len(row)
        tm = []
        if mons is not None:
            for nm, p in ent.items():
                for i, j, k in p:
                    tm.append((k, [(n + a, m) for a, m in enumerate(mons[nm][i, j])]))
                    n += len(mons[nm][i, j])
        R, lo, hi = ([], [], []), [], []

        def add(cols, vals, low, high):
            R[0].extend([len(lo)] * len(cols))
            R[1].extend(int(c) for c in cols)
            R[2].extend(float(v) for v in vals)
            lo.append(low)
            hi.append(high)

        q = {k: v / self.sc for k, v in self.q.items()}
        ys = [Y1] + ([Y2] if two else [])
        for k, v in enumerate(V):
            m = np.abs(q[v]).sum()
            for y in ys:
                add([*y, s0 + k], [*q[v], -m], -m, np.inf)
            add([x0 + k, s0 + k], [1, -least], 0, np.inf)
            add([x0 + k, s0 + k], [1, -big], -np.inf, 0)
        for j in self.of(L):
            add(Y1, q[h] + q[j], delta, np.inf)
        for c in cover:
            add(Y1, q[c], 0, np.inf)
        if two:
            for j in self.of(E, self.r(chi)):
                add(Y2, q[chi] + q[j], delta, np.inf)
        if near:  # at most near[1] changes with respect to the set near[0]
            on = set(near[0])
            add([s0 + k for k in range(nv)], [-1.0 if v in on else 1.0 for v in V], -np.inf, near[1] - len(on & set(V)))
        for c in range(ny):
            add([*range(x0, x0 + nv), z0], [*(q[v][c] for v in V), self.t[c] / self.sc], 0, 0)
        by = {}
        for k, v in enumerate(V):
            by.setdefault(v[0], []).append(s0 + k)
        for k in by.values():
            if len(k) > 1:
                add(k, [1] * len(k), 0, 1)
        for c in some:
            add([s0 + V.index(v) for v in c], [1] * len(c), 1, np.inf)
        at = {v: s0 + k for k, v in enumerate(V)}
        for m in forbid:  # terms that must not appear
            if all(v in at for v in m):
                add([at[v] for v in m], [1.0] * len(m), 0, len(m) - 1)
        for k, ms in tm:
            ms = [(a, m) for a, m in ms if all(v in at for v in m)]
            add([k, *(a for a, _ in ms)], [1.0, *(-1.0 for _ in ms)], -np.inf, 0)
            for a, m in ms:
                for v in m:
                    add([a, at[v]], [1.0, -1.0], -np.inf, 0)
        prize, self.wanted = [], {}
        for nm, p in ent.items():
            for i, j, k in p if mons is None else ():
                w = q[i] + q[j]
                m = np.abs(w).sum()
                for y in ys:
                    add([*y, k], [*w, m], -np.inf, m)
            a, b = {i for i, _, _ in p}, {j for _, j, _ in p}
            if nm == "Phi":  # symmetric: each bidoublet once, a diagonal entry counts for one
                ids = {i[0] for i in a | b}
                for i in ids:
                    add([k for x, y, k in p if i in (x[0], y[0])], [1.0] * sum(i in (x[0], y[0]) for x, y, _ in p), 0, 1)
                w = [1.0 if x[0] == y[0] else 2.0 for x, y, _ in p]
                full = len(ids)
            else:
                for i in a:
                    add([k for x, _, k in p if x == i], [1.0] * sum(x == i for x, _, _ in p), 0, 1)
                for j in b:
                    add([k for _, y, k in p if y == j], [1.0] * sum(y == j for _, y, _ in p), 0, 1)
                w, full = [1.0] * len(p), min(len(a), len(b))
            goal = full if need is None or nm not in need else need[nm]
            self.wanted[nm] = goal
            if goal:
                add([k for _, _, k in p], w, 0 if soft else goal, np.inf)
            prize += [(k, -u) for (_, _, k), u in zip(p, w, strict=True)]
        low, up = np.zeros(n), np.ones(n)
        low[: s0], up[x0:z0], low[z0], up[z0] = -1, big, 1e-3, np.inf
        integ = np.ones(n)
        integ[:s0] = integ[x0 : z0 + 1] = 0
        for _, ms in tm:
            for a, _ in ms:
                integ[a] = 0  # a <= each of its vevs, which are 0 or 1
        c = np.zeros(n)
        c[s0:x0] = -np.random.default_rng(seed).random(nv)
        if soft:
            c[s0:x0] *= 1e-4
            for k, u in prize:
                c[k] = u
        r = milp(c, constraints=LinearConstraint(csr_matrix((R[2], (R[0], R[1])), shape=(len(lo), n)), lo, hi), integrality=integ, bounds=Bounds(low, up),
                 options={"time_limit": seconds, "mip_rel_gap": gap if soft else 1.0})
        if r.x is None:
            return r.status, None, None, None
        self.got = {nm: [(i, j) for i, j, k in p if r.x[k] > 0.5] for nm, p in ent.items()}
        self.bound = r.mip_dual_bound
        return r.status, [v for v, s in zip(V, r.x[s0:x0], strict=True) if s > 0.5], r.x[Y1], r.x[Y2] if two else None

    # ------------------------------------------------------------- exact checks
    def flat(self, S):
        """Exact positive |v|^2 with sum |v|^2 q = - Tr q for all of S, or None."""
        st = self.st
        st.set_vevs(list(S))
        # the point with the largest smallest |v|^2 (st.flat maximises a sum and can leave some at zero)
        n = len(S)
        r = linprog(np.r_[np.zeros(n), -1], A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), A_eq=np.c_[st.Af.T, np.zeros(st.Af.shape[1])],
                    b_eq=st.b, bounds=[(0, None)] * n + [(0, None)], method="highs")
        if r.status or r.x[-1] < 1e-7:
            return None
        return st.exact(list(range(n)), r.x[:n])

    def left(self, S):
        """(Cartan directions, roots) unbroken by the vevs S, the Standard Model included."""
        self.st.set_vevs(list(S))
        acts = self.st.acts
        rk = np.linalg.matrix_rank(np.array([self.q[v] for v in S]) / self.sc, tol=1e-8)
        return self.f.rank - int(rk), 8 + int((~acts.any(1)).sum()) + self.st.never

    def covector(self, S, targets, extra=()):
        """Integer y with y.v >= 0 on S + extra and y.t > 0 on every target sum, checked exactly; None if there is none."""
        a = np.array([self.q[v] for v in (*S, *extra)], float) / self.sc
        t = np.array(targets, float) / self.sc
        n = self.n
        r = linprog(np.r_[np.zeros(n), -1], A_ub=np.vstack([np.c_[-a, np.zeros(len(a))], np.c_[-t, np.ones(len(t))]]),
                    b_ub=np.zeros(len(a) + len(t)), bounds=[(-1, 1)] * n + [(0, None)], method="highs-ds")
        if r.status or r.x[-1] < 1e-7:
            return None
        A = [[int(v) for v in self.q[c]] for c in (*S, *extra)]
        # the vertex: active constraints solved again in fractions
        for den in (1, 2, 6, 12, 60, 360, 2520, 10**4, 10**6, 10**8):
            y = [Fr(float(v)).limit_denominator(den) for v in r.x[:n]]
            if all(sum(p * q for p, q in zip(y, x, strict=True)) >= 0 for x in A) and all(
                sum(p * int(q) for p, q in zip(y, x, strict=True)) > 0 for x in targets):
                return self.integer(y)
        return self.vertex(r.x[:n], A, targets)

    def vertex(self, y, A, targets):
        """Project y on the exact face given by the constraints that are tight."""
        tight = [x for x in A if abs(sum(p * q for p, q in zip(y, x, strict=True))) / self.sc < 1e-7]
        rows = [[Fr(v) for v in x] for x in tight]
        piv, r = [], 0
        for c in range(self.n):
            p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
            if p is None:
                continue
            rows[r], rows[p] = rows[p], rows[r]
            d = rows[r][c]
            rows[r] = [v / d for v in rows[r]]
            for i in range(len(rows)):
                if i != r and rows[i][c]:
                    k = rows[i][c]
                    rows[i] = [v - k * w for v, w in zip(rows[i], rows[r], strict=True)]
            piv.append(c)
            r += 1
        free = [c for c in range(self.n) if c not in piv]
        for den in (10**3, 10**5, 10**7):
            z = [Fr(0)] * self.n
            for c in free:
                z[c] = Fr(float(y[c])).limit_denominator(den)
            for i, c in enumerate(piv):
                z[c] = -sum(rows[i][k] * z[k] for k in free)
            if all(sum(p * q for p, q in zip(z, x, strict=True)) >= 0 for x in A) and all(
                sum(p * int(q) for p, q in zip(z, x, strict=True)) > 0 for x in targets):
                return self.integer(z)
        return None

    @staticmethod
    def integer(y):
        d = int(np.lcm.reduce([v.denominator for v in y]))
        return [int(v * d) for v in y]
