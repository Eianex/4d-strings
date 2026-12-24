# ruff: noqa: E501
"""Content 51: exact integer programme, "no mass term of H_u and no L H_u N at any order, all the other pairs heavy".

Unknowns (all 0/1): s_i = the X = 0 singlet i has a vev; e_O = the charges of the operator O can be cancelled by the vevs, that is
-q(O) lies in the cone of the charges of the vevs. Everything about real numbers enters through cuts, added when violated:
  O absent (functional y, y.q >= 0 on the largest possible set T of vevs, y(O) > 0):  e_O <= sum of s_i outside T;
  O present (monomial with support M):  e_O >= 1 - sum over M of (1 - s_i);
  D-flatness with every chosen vev switched on, and breaking of the 14 U(1): cuts of the first kind.
Masses: a perfect matching of present operators. Massless at every order: a block of absent operators with rows + columns =
size + number of massless pairs (Koenig), so generic coefficients are assumed, and only charges (necessary conditions) are used:
"infeasible" is a proof up to the 1e-9 arithmetic of the cones; a solution must be tested with the true rules.
Modes: mu (H_u protected), nu (three neutrinos massless in W), both; "+f" also asks for a bottom and a tau mass at some order.
Run: python FILE MODE MAX_SECONDS OUT.jsonl
"""

import itertools
import json
import sys
import time

import a2cubed_51_neutrinos_search as se
import numpy as np
from a2cubed_51_neutrinos_cone import Cone
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp, nnls

NQ, TOL = 50, 1e-7


class Programme:
    def __init__(self, mode):
        k = self.k = Cone()
        t = self.t = k.t
        c, g = t.c, t.g
        q = c.q.astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))
        self.pq = q @ k.u
        self.fi = q.sum(0) @ k.u
        self.v = k.v
        self.ops, self.ids, self.rows, self.n = [], {}, [], NQ
        self.cuts = 0
        for v in t.twin:
            self.add([(i, 1) for i in v], 0, 1)
        hs, ls = g["H L"][:2]
        for o in ("db d", "ub u", "eb e"):
            if o[:2] == "ub" or not mode.endswith("+f"):
                self.block(*g[o][:2])
        self.block([hs[i] for i in t.hx[0]], [ls[j] for j in t.lx[0]])
        self.block([hs[i] for i in t.hx[1]], [ls[j] for j in t.lx[2]])
        self.block([hs[i] for i in t.hx[2] if i != k.top], [ls[j] for j in t.lx[1]])
        self.block(t.nb, t.nn)
        w, z = g["W3 W3"][:2]
        w3 = [self.var(self.op(self.pq[w[a][1]] + self.pq[z[b][1]])) for a, b in ((0, 0), (1, 1), (0, 1))]
        self.add([(w3[0], 1), (w3[2], 1)], 1, 2)
        self.add([(w3[1], 1), (w3[2], 1)], 1, 2)
        if mode.startswith(("mu", "both")):
            a = [self.pq[hs[i][1]] for i in t.hx[2]]
            b = [self.pq[ls[j][1]] for j in t.lx[1]]
            self.zero([[x + y for y in b] for x in a], 1)
        if mode.startswith(("nu", "both")):
            hu = k.hu
            rows = [(1, self.pq[ls[j][1]]) for j in t.lx[2]] + [(0, self.pq[i]) for _, i in t.nb]
            cols = [(1, self.pq[hs[i][1]]) for i in t.hx[1]] + [(0, self.pq[i]) for _, i in t.nn]
            assert len(rows) == len(cols) == 45
            self.zero([[None if hb and not la else x + y + (hu if la and not hb else 0) for hb, y in cols] for la, x in rows], 3)
        if mode.endswith("+f"):
            self.family(g["db d"], "down")
            self.family(g["eb e"], "lep")

    def op(self, ch):
        key = tuple(np.round(ch, 6) + 0.0)
        if key not in self.ids:
            self.ids[key] = len(self.ops)
            self.ops.append([ch, None])
        return self.ids[key]

    def var(self, o):
        if self.ops[o][1] is None:
            self.ops[o][1] = self.n
            self.n += 1
        return self.ops[o][1]

    def add(self, z, a, b):
        self.rows.append((z, a, b))

    def block(self, rows, cols, extra=0):
        """Perfect matching of the smaller side with present operators."""
        if len(rows) > len(cols):
            rows, cols = cols, rows
        ids = []
        for (a, (ka, i)), (b, (kb, j)) in itertools.product(enumerate(rows), enumerate(cols)):
            if (self.t.x[ka] + self.t.x[kb]) % 3 == 0:
                m, self.n = self.n, self.n + 1
                self.add([(m, 1), (self.var(self.op(self.pq[i] + self.pq[j])), -1)], -1, 0)
                ids.append((a, b, m))
        for a in range(len(rows)):
            self.add([(m, 1) for r, _, m in ids if r == a], 1, 1)
        for b in range(len(cols)):
            z = [(m, 1) for _, s, m in ids if s == b]
            if z:
                self.add(z, 0, 1)

    def family(self, g, kind):
        """The heavy pairs plus one Yukawa coupling of a light pair (rank at least one)."""
        t = self.t
        rows, cols = g[:2]
        ls = t.g["H L"][1]
        el = [ls[j] for j in t.lx[1]]
        fam = t.g["Q d L"][0] if kind == "down" else [ls[j] for j in t.lx[2]]
        ids = []
        for (a, (ka, i)), (b, (kb, j)) in itertools.product(enumerate(rows), enumerate(cols)):
            if (t.x[ka] + t.x[kb]) % 3 == 0:
                m, self.n = self.n, self.n + 1
                self.add([(m, 1), (self.var(self.op(self.pq[i] + self.pq[j])), -1)], -1, 0)
                ids.append((a, b, m))
        for (a, (ka, i)), (b, (kb, j)), (kl, h) in itertools.product(enumerate(fam), enumerate(cols), el):
            if (t.x[ka] + t.x[kb] + t.x[kl]) % 3 == 0:
                m, self.n = self.n, self.n + 1
                self.add([(m, 1), (self.var(self.op(self.pq[i] + self.pq[j] + self.pq[h])), -1)], -1, 0)
                ids.append((len(rows) + a, b, m))
        for a in range(len(rows)):
            self.add([(m, 1) for r, _, m in ids if r == a], 1, 1)
        self.add([(m, 1) for r, _, m in ids if r >= len(rows)], 1, np.inf)
        for b in range(len(cols)):
            z = [(m, 1) for _, s, m in ids if s == b]
            if z:
                self.add(z, 0, 1)

    def zero(self, ch, massless):
        nr, nc = len(ch), len(ch[0])
        r0, self.n = self.n, self.n + nr + nc
        self.add([(r0 + i, 1) for i in range(nr + nc)], max(nr, nc) + massless, nr + nc)
        for a, b in itertools.product(range(nr), range(nc)):
            if ch[a][b] is not None:
                self.add([(r0 + a, 1), (r0 + nr + b, 1), (self.var(self.op(ch[a][b])), 1)], 0, 2)

    # ---- cones
    def cancel(self, ch, on, fi=False):
        """Support of a non-negative solution of sum x q = -ch, or None."""
        m = self.v[on].T
        if fi:
            m = np.c_[m, self.fi / 40]
        x, res = nnls(m, -ch, maxiter=1000)
        if res > TOL:
            return None
        return [on[i] for i in np.flatnonzero(x[: len(on)] > 1e-9)]

    def outside(self, ch, on, fi=False):
        """`on` enlarged while ch stays impossible to cancel: the vevs left out."""
        on = list(on)
        for i in self.order:
            if i not in on and self.cancel(ch, [*on, i], fi) is None:
                on.append(i)
        return [i for i in range(NQ) if i not in on]

    def cut(self, var, ch, on, fi=False):
        self.cuts += 1
        self.add([(i, 1) for i in self.outside(ch, on, fi)] + ([(var, -1)] if var is not None else []), 0 if var is not None else 1, np.inf)

    def present(self, o, sup):
        self.cuts += 1
        self.add([(self.ops[o][1], 1), *((i, -1) for i in sup)], 1 - len(sup), np.inf)

    def check(self, x):
        """Adds the violated cuts; returns their number."""
        on = [i for i in range(NQ) if x[i] > 0.5]
        n0 = self.cuts
        if self.cancel(self.fi, on) is None:
            self.cut(None, self.fi, on)
        else:
            for i in on:
                if self.cancel(self.v[i], on, True) is None:
                    self.cuts += 1
                    out = self.outside(self.v[i], on, True)
                    self.add([(j, 1) for j in out] + [(i, -1)], 0, np.inf)
        if np.linalg.matrix_rank(self.v[on], 1e-8) < 14:
            _, _, vt = np.linalg.svd(self.v[on])
            nul = vt[np.linalg.matrix_rank(self.v[on], 1e-8):]
            self.cuts += 1
            self.add([(i, 1) for i in range(NQ) if np.abs(nul @ self.v[i]).max() > 1e-8], 1, np.inf)
        for o, (ch, var) in enumerate(self.ops):
            if var is None:
                continue
            sup = self.cancel(ch, on)
            if x[var] > 0.5 and sup is None:
                self.cut(var, ch, on)
            elif x[var] < 0.5 and sup is not None:
                self.present(o, sup)
        return self.cuts - n0

    def solve(self, seconds, rng):
        ri, ci, val = [], [], []
        for r, (z, _, _) in enumerate(self.rows):
            for i, v in z:
                ri.append(r)
                ci.append(i)
                val.append(v)
        a = sparse.csr_matrix((val, (ri, ci)), shape=(len(self.rows), self.n))
        cost = np.zeros(self.n)
        cost[:NQ] = rng.uniform(-1, 0.6, NQ)                          # another corner each time
        return milp(cost, integrality=np.ones(self.n), bounds=Bounds(0, 1),
                    constraints=LinearConstraint(a, [r[1] for r in self.rows], [r[2] for r in self.rows]),
                    options={"time_limit": float(seconds), "mip_rel_gap": 5.0})


def main(mode, seconds, out):
    t0, rng = time.time(), np.random.default_rng(7)
    p = Programme(mode)
    p.order = list(range(NQ))
    print(mode, "operators", len(p.ops), "variables", p.n, "constraints", len(p.rows), flush=True)
    # start: cuts of random large sets, both kinds
    for _ in range(12):
        on = np.flatnonzero(rng.random(NQ) < 0.6).tolist()
        rng.shuffle(p.order)
        x = np.full(p.n, 0.0)
        x[on] = 1
        for o, (ch, var) in enumerate(p.ops):
            sup = p.cancel(ch, on)
            if var is not None:
                if sup is None:
                    if rng.random() < 0.3:
                        p.cut(var, ch, on)
                else:
                    p.present(o, sup)
    z = {"mode": mode}
    for it in itertools.count():
        left = float(seconds) - (time.time() - t0)
        if left < 5:
            z |= {"answer": "time"}
            break
        r = p.solve(left, rng)
        if r.x is None:
            z |= {"answer": "infeasible" if r.status == 2 else "time"}
            break
        rng.shuffle(p.order)
        n = p.check(r.x)
        if it % 5 == 0 or not n:
            print(it, "vevs", int(r.x[:NQ].round().sum()), "new cuts", n, "total", p.cuts, f"{time.time() - t0:.0f} s", flush=True)
        if not n:
            s = sum(1 << i for i in range(NQ) if r.x[i] > 0.5)
            f = p.t.flat(s)
            z |= {"answer": "feasible", "set": [p.t.keys[i] for i in range(NQ) if s >> i & 1], "flat": bin(f).count("1"), "orders": se.evaluate(p.t, f) if f else None}
            break
    z |= {"iterations": it, "cuts": p.cuts, "seconds": round(time.time() - t0)}
    print(z, flush=True)
    with open(out, "a", encoding="utf8") as fo:
        fo.write(json.dumps(z) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
