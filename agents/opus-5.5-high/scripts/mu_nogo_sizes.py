# ruff: noqa: E501, B023
"""Real products behind the sets of mu_nogo_program.py: which entries have a product of vevs, at which least order, and the rank
of every matrix. A product passes the charges (all U(1)s), the torsion of the label group (sectors, right momentum) and the H-momentum
rule m_i >= 0. Not used: the reversed parts (rule N) and the invariants of the hidden groups.

The set is first enlarged with every neutral component of X >= 0 (one for each multiplet): it stays protected, and D = 0 stays
solvable because the first set has |v|^2 >= 1 on every vev and breaks every charge (`rank`).
Run: python FILE DEFINITIONS CHECK|KEYS CONTENT PROGRAM.jsonl OUT.jsonl
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_proton_sym as ps
import mu_nogo_identity as mi
import numpy as np
from mu_nogo_program import model
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp


class Products:
    def __init__(self, m, g, v):
        self.m, self.g, self.v, self.memo = m, g, v, {}
        self.tor = [k for k, d in enumerate(g.div) if d]
        n, t = len(v), len(self.tor)
        rows = [np.c_[m.qf[v].T, np.zeros((m.qf.shape[1], t))]]
        for j, k in enumerate(self.tor):
            rows.append(np.r_[[int(g.co[i][k]) for i in v], [g.div[k] if i == j else 0 for i in range(t)]][None].astype(float))
        rows.append(np.c_[m.r[v].T / 6.0, np.zeros((3, t))])
        self.a, self.n = np.vstack(rows), n

    def least(self, ids, most=30):
        """Least number of vevs of an allowed product with the fields `ids`, None if there is none, -1 if undecided."""
        ids = tuple(sorted(ids))
        if ids in self.memo:
            return self.memo[ids]
        m, g, t = self.m, self.g, len(self.tor)
        e = -sum(m.qf[i] for i in ids)
        s = [int(g.w[k]) - sum(int(g.co[i][k]) for i in ids) for k in self.tor]
        r = -1 - sum(m.r[i] for i in ids) / 6.0
        lo, hi = np.r_[e, s, -np.inf, -np.inf, -np.inf], np.r_[e, s, r]
        z = milp(np.r_[np.ones(self.n), np.zeros(t)], integrality=np.ones(self.n + t), constraints=LinearConstraint(self.a, lo - 1e-6, hi + 1e-6),
                 bounds=Bounds(np.r_[np.zeros(self.n), np.full(t, -200)], np.r_[np.full(self.n, most), np.full(t, 200)]), options={"time_limit": 10})  # fmt: skip
        self.memo[ids] = None if z.status == 2 else -1 if z.x is None else int(round(z.x[: self.n].sum()))
        return self.memo[ids]


def matrix(p, rows, cols, term):
    """(generic rank by products, orders of the best complete matching, undecided entries)."""
    a = np.full((len(rows), len(cols)), 1e6)
    bad = 0
    for i, x in enumerate(rows):
        for j, y in enumerate(cols):
            ids = term(x, y)
            k = p.least(ids) if ids else None
            bad += k == -1
            if k is not None and k >= 0:
                a[i, j] = k
    r, c = linear_sum_assignment(a)
    d = sorted(int(a[i, j]) for i, j in zip(r, c, strict=True) if a[i, j] < 1e5)
    return [len(d), min(len(rows), len(cols))], d, bad


def kaehler(m, g, v, ids):
    """Least [conjugate vevs, vevs] of a neutral product ids vbar^a v^b."""
    n, tor = len(v), [k for k, d in enumerate(g.div) if d]
    q = np.vstack([m.qf[v].T, *[[int(g.co[i][k]) for i in v] for k in tor]]).astype(float)
    e = -np.r_[sum(m.qf[i] for i in ids), [sum(int(g.co[i][k]) for i in ids) for k in tor]].astype(float)
    t = np.vstack([np.zeros((m.qf.shape[1], len(tor))), np.diag([g.div[k] for k in tor])])
    z = milp(np.r_[np.ones(2 * n), np.zeros(len(tor))], integrality=np.ones(2 * n + len(tor)), constraints=LinearConstraint(np.c_[q, -q, t], e - 1e-6, e + 1e-6),
             bounds=Bounds(np.r_[np.zeros(2 * n), np.full(len(tor), -200)], np.r_[np.full(2 * n, 30), np.full(len(tor), 200)]), options={"time_limit": 60})  # fmt: skip
    return None if z.x is None else [int(round(z.x[n : 2 * n].sum())), int(round(z.x[:n].sum()))]


def main(defs, check, name, prog, out):
    m, _, g = model(defs, check, name)
    at = {m.name(i): i for i in range(len(g.comp))}
    full = int(np.linalg.matrix_rank(m.qf[m.vev], tol=1e-8))  # one less than the columns: hypercharge
    st = lambda t: co.sets(m, t)  # noqa: E731
    a3 = sum((mi.INDEX3[t[:2]][1] * (t[2] + 1)) * m.qf[i] for i, t in enumerate(g.type))
    for line in open(prog, encoding="utf8"):
        r = json.loads(line)
        if r["content"] != name or "y" not in r:
            continue
        t0, y = time.time(), np.array(r["y"])
        on = [at[x] for x in r["names"]]
        rank = int(np.linalg.matrix_rank(m.qf[on], tol=1e-8))
        used = {g.comp[i][0] for i in on}
        v = list(on)
        if rank == full:
            for i in m.vev:
                if g.comp[i][0] not in used and m.qf[i] @ y[:-3] + m.rf[i] @ y[-3:] >= -1e-9:
                    v.append(i)
                    used.add(g.comp[i][0])
        p, h, hd = Products(m, g, v), at[r["H_u"]], at[r["H_d"]]
        res = {"content": name, "H_u": r["H_u"], "H_d": r["H_d"], "vevs": len(on), "enlarged": len(v), "rank": [rank, full], "names": [m.name(i) for i in v]}
        res["mu orders"] = sorted({str(p.least((h, j))) for j in st(co.L)})
        hus, ls = [x for x in st(co.HU) if x != h], [x for x in st(co.L) if x != hd]
        for t in m.set:
            b = ps.bar(t)
            if t in (ps.ONE, co.L, co.HU) or (t not in ps.FAM and t != b and t[0] != 2):
                continue
            res["mass " + str(t)] = matrix(p, st(b), st(t), lambda x, z: (x, z))
        res["mass L"] = matrix(p, hus, ls, lambda x, z: (x, z))
        for tag, a, b, hh in (("up", co.Q, co.U, h), ("down", co.Q, co.D, hd)):
            bars, qb = set(st(ps.bar(b))), set(st(ps.bar(co.Q)))
            res[tag] = matrix(p, [*st(a), *bars], [*st(b), *qb], lambda x, z, bars=bars, qb=qb, hh=hh: (None if z in qb else (x, z)) if x in bars else ((x, z) if z in qb else (x, z, hh)))
        bars, hs = set(st(ps.bar(co.E))), set(hus)
        res["lepton"] = matrix(p, [*ls, *bars], [*st(co.E), *hus], lambda x, z: (None if z in hs else (x, z)) if x in bars else ((x, z) if z in hs else (x, z, hd)))
        res["Kaehler [conjugate, holomorphic]"] = kaehler(m, g, v, (h, hd))
        z = linprog(np.r_[np.zeros(len(v)), 1], A_eq=np.c_[m.qf[v].T, a3], b_eq=-(m.qf[h] + m.qf[hd]), bounds=[(0, None)] * (len(v) + 1), method="highs")
        res["least f"] = round(float(z.fun), 4) if z.status == 0 else None
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(res) + "\n")
        print(json.dumps({k: x for k, x in res.items() if k != "names"}), round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
