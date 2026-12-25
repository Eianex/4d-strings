# ruff: noqa: E501
r"""Orders of all masses, Yukawas and proton operators in the Z4^R set of content 28 (task a2cubed-28-z4r).

Generic ranks by matching: entry (i, j) is on if the phases add up to that of W and some monomial of at most K vevs passes
every rule (exact quartic zeros removed). F equations: Hall condition on the ranks of ratios of monomials (strong condition).
Run: python FILE LAB.pkl TERMS.pkl HC K [VEVS as json list]
"""

import itertools
import json
import pickle
import sys
import time

import a2cubed_28_challenge_rules as cr
import numpy as np
from a2cubed_28_z4r_terms import Find, Terms
from scipy.optimize import linprog


def match(edges, rows, cols):
    """Size of the largest matching; edges = set of (row, col)."""
    adj = {r: [c for c in cols if (r, c) in edges] for r in rows}
    back = {}

    def go(r, seen):
        for c in adj[r]:
            if c not in seen:
                seen.add(c)
                if c not in back or go(back[c], seen):
                    back[c] = r
                    return True
        return False

    return sum(go(r, set()) for r in rows), back


def hall(sp, eq, on):
    """Largest deficit max over groups of equations of (size - rank of their ratios), by growing connected groups greedily,
    and the full rank; equations with a single term are listed. eq: {field: [monomials]}."""
    pos = {i: k for k, i in enumerate(on)}
    s = set(on)
    rows = {}
    for x, ts in eq.items():
        t = [m for m in ts if s.issuperset(m)]
        if t:
            v = np.zeros((len(t), len(on)))
            for k, m in enumerate(t):
                for i in m:
                    v[k, pos[i]] += 1
            rows[x] = v[1:] - v[0]
    single = [x for x, v in rows.items() if not len(v)]
    names = [x for x in rows if x not in single]
    bad = []
    for n in range(1, min(len(names), 4) + 1):
        for c in itertools.combinations(names, n):
            if np.linalg.matrix_rank(np.vstack([rows[x] for x in c]), 1e-9) < n:
                bad.append(c)
    r = np.linalg.matrix_rank(np.vstack([rows[x] for x in names]), 1e-9) if names else 0
    return {"equations": len(rows), "single": single, "groups up to 4 that fail": bad[:5], "rank of all": int(r)}


def dflat(sp, on):
    """max min |v|^2 (at most 1) with sum |v|^2 q = - Tr q x scale 0.01, and the rank of the charges."""
    q = sp.q[on].astype(float) / 432
    tr = sp.q.sum(0) / 432
    n = len(on)
    res = linprog(np.r_[np.zeros(n), -1], A_ub=np.hstack([-np.eye(n), np.ones((n, 1))]), b_ub=np.zeros(n),
                  A_eq=np.hstack([q.T, np.zeros((22, 1))]), b_eq=-tr / 100, bounds=[(0, None)] * n + [(None, 1)], method="highs")
    return (None if res.status else float(res.x[-1])), int(np.linalg.matrix_rank(q))


class Set:
    def __init__(self, lab, terms, hc, on=None, half=4):
        self.d = pickle.load(open(terms, "rb"))
        self.T = Terms(lab, hc)
        self.sp = self.T.sp
        self.on = list(on) if on else self.d["n0"]
        self.z, self.E = self.d["phase"], self.d["E"]
        self.F = Find(self.T, self.on, half)

    def order(self, ids, k, kmin=0):
        if (sum(int(self.z[i]) for i in ids) - self.E // 2) % self.E:
            return None
        for n in range(max(kmin, 3 - len(ids)), k + 1):
            if len(ids) + n >= 3 and self.F.terms(ids, n, True):
                return n
        return None

    def matrix(self, op, k, fix=None):
        rs = cr.rows(self.sp, op)
        out = {}
        for c in itertools.product(*[[i for _, i in r] for r in rs]):
            o = self.order(c, k)
            if o is not None:
                out[c] = o
        return [[i for _, i in r] for r in rs], out


def main(lab, terms, hc, k, vevs=None):
    t0, k = time.time(), int(k)
    S = Set(lab, terms, hc, json.loads(vevs) if vevs else None, (k + 1) // 2)
    sp, z, E = S.sp, S.z, S.E
    print("vevs", len(S.on), "D = 0: least |v|^2 possible, rank", dflat(sp, S.on))
    clash = [(i, j) for i, j in itertools.combinations(S.on, 2) if sp.mult[i] == sp.mult[j]]
    print("both members of a hidden doublet on:", clash)
    print("F equations:", hall(sp, S.d["eq"], S.on))
    for op in ("D d", "E e", "L H", "six", "W3"):
        (a, b), m = S.matrix(op, k)
        size = {n: match({c for c, o in m.items() if o <= n}, a, b)[0] for n in range(1, k + 1)}
        _, back = match(set(m), a, b)
        ph = lambda i: f"{int(z[i]) * 4 / E:g}"  # noqa: E731
        print(op, len(a), "x", len(b), "rank by number of vevs", size, "| alone:", [(i, ph(i)) for i in a if i not in back.values()],
              [(j, ph(j)) for j in b if j not in back], round(time.time() - t0), "s", flush=True)
    for op in ("Q u H", "Q d L", "L L e", "Q Q D", "u d d", "Q Q Q L", "u u d e", "L H"):
        _, m = S.matrix(op, min(k, 4))
        by = {}
        for c, o in m.items():
            key = tuple(f"{int(z[i]) * 4 / E:g}" for i in c)
            by.setdefault(key, []).append((o, c))
        print(op, {q: (min(v), len(v)) for q, v in sorted(by.items())}, round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
