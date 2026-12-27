# ruff: noqa: E501, E741
"""Can T3 keep Z3 R x Z3 symmetries that forbid u d d and still join every pair?  Exhaustive (task t3-gh1, R8533-R8535).

A symmetry of the matter (t3_gh1_rules.py) lifts to all fields in 3^9 ways: it can be combined with elements of the hidden gauge group that leave the matter alone.  Every lift is tried.
masses: for a lift of (a, b), the pairs f, t (hidden charged) and the SU(2) doublets D joined by W (classes c, w - c) or K (c, -c); a pair left over is a pair without mass in every vacuum with that symmetry.
Lifts of a are taken once per orbit of the hidden Weyl reflections; b runs over all of them.
sets: for each lift that passes, all neutral fields left neutral, once per orbit; every pair counted again with the exact lattice of that set (k_masses), then with only the fields that D = 0 (Cartan part) can keep on.
closed: for the sets that pass both, a cubic F equation of the form a b (1 + plane pairs) = 0 whose two fields are both needed.
Fewer vevs never give more masses, so a pair left over in the full set is left over in every vacuum with that symmetry.
Control: the same steps with the Z3 R symmetry of GH1 alone must find sets that join every pair and contain a stored GH1 set.
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
from scipy.optimize import linprog
from t3_gh1_rules import Charges, Group, nullspace, reduced

LAB = {"f": ((0, 0, 0, 3), (0, 0, 0, -3)), "t": ((1, 0, 0, 1), (0, 1, 0, -1)), "D": ((0, 0, 1, 0), None)}
C = list(itertools.product(range(3), repeat=2))


def flat(m, S):
    """Fields of S that are on in some solution of D = 0 (Cartan part): one linear program."""
    q, k = np.array([m.q[i] for i in S]), len(S)
    r = linprog(-np.r_[np.zeros(k), np.ones(k)], A_eq=np.c_[q.T, np.zeros((q.shape[1], k))], b_eq=np.zeros(q.shape[1]), A_ub=np.c_[-np.eye(k), np.eye(k)], b_ub=np.zeros(k), bounds=[(0, None)] * k + [(0, 1)] * k)
    assert r.status == 0
    return [i for i, x in zip(S, r.x[k:], strict=True) if x > 0.5]


def without_mass(m, on):
    return {k: r["massless in W"] - r["mass from K"] for k, r in km.table_model(m, on).pairs().items() if r["massless in W"] != r["mass from K"]}


class Lifts:
    def __init__(self, ch):
        self.ch, m = ch, ch.m
        self.ne, self.n = list(m.ne), nullspace(ch.R, 3)
        self.E = np.array([ch.co[i] for i in self.ne]).T
        t = nullspace((self.n @ ch.rows.T).T % 3, 3) @ self.n % 3
        self.shift = np.array(list(itertools.product(range(3), repeat=len(t))), np.int64) @ t % 3
        self.sE = self.shift @ self.E % 3
        rs = [[int(6 * km.Fr(x)) for x in v] + [0] * 10 for v in m.d["colour and weak"]]
        at = lambda y: [i for i, l in enumerate(m.lab) if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == y]  # noqa: E731
        self.X = {k: [None if y is None else np.array([ch.coord([int(z) for z in km.project(m.v[i], m.lab[i], *rs)]) for i in at(y)]).T for y in v] for k, v in LAB.items()}
        gi, pos, self.perms = np.array(m.gi, float), {(tuple(m.v[i])): k for k, i in enumerate(self.ne)}, []
        for g in (np.array(r[:22], float) for r, x in zip(m.gauge, m.glab, strict=True) if not any(x)):
            p = [pos.get((*np.round(v[:22] - 2 * (v[:22] @ gi @ g) / (g @ gi @ g) * g).astype(int).tolist(), *m.v[i][22:]), -1) for i in self.ne for v in [np.array(m.v[i], float)]]
            if min(p) >= 0:
                self.perms.append(np.array(p))

    def lift(self, x):
        a = np.vstack([self.n @ self.ch.rows.T, self.ch.y, -np.array(x)]).T % 3
        k = next(k for k in nullspace(a, 3) if k[-1])
        return k[: len(self.n)] * int(k[-1]) @ self.n % 3

    def orbits(self, rows):
        """First member of each orbit of the reflections among the given rows (0, 1, 2 or bool)."""
        key, seen, out = {r.tobytes() for r in rows}, set(), []
        for n, r in enumerate(rows):
            if r.tobytes() in seen:
                continue
            out.append(n)
            st = [r]
            seen.add(r.tobytes())
            while st:
                u = st.pop()
                for p in self.perms:
                    w = u[p]
                    t = w.tobytes()
                    if t in key and t not in seen:
                        seen.add(t)
                        st.append(w)
        return out

    def neutral(self, f):
        return (self.sE + f @ self.E) % 3

    def left(self, fa, fb, na, nb, w=1):
        """Matrix (lifts na of a) x (lifts nb of b): pairs f, t, D that no term of W or K joins.  Without b: fb = None."""
        bad = 0
        for p, q in self.X.values():
            hot = lambda f, y, n: [((((self.shift[n] + f) @ y) % 3) == c).astype(np.float32) for c in range(3)]  # noqa: E731
            cnt = []
            for y in (p, q):
                if y is None:
                    cnt.append(None)
                    continue
                A = hot(fa, y, na)
                B = hot(fb, y, nb) if fb is not None else [np.ones((1, y.shape[1]), np.float32), *2 * [np.zeros((1, y.shape[1]), np.float32)]]
                cnt.append({(a, b): A[a] @ B[b].T for a, b in C})
            inv, mi = lambda c: ((w - c[0]) % 3, -c[1] % 3), lambda c: (-c[0] % 3, -c[1] % 3)  # noqa: E731
            x, y = cnt[0], cnt[1] or cnt[0]
            r = {c: np.maximum(x[c] - y[inv(c)], 0) if q is not None or inv(c) != c else 0 * x[c] for c in C}
            s = r if q is None else {c: np.maximum(y[c] - x[inv(c)], 0) for c in C}
            bad = bad + sum(np.maximum(r[c] - s[mi(c)], 0) for c in C if q is not None or mi(c) != c)
        return bad


def two_of_order_three(ch):
    """The pairs (Z3 R, Z3) without u d d in W and without extra u, d, e pairs, top and bottom allowed."""
    ok = lambda x: any(x[ch.at[i]] == 0 for i in ch.nu) and any(x[ch.at[i]] == 0 for i in ch.nb)  # noqa: E731
    X, y, seen = ch.characters(3), ch.y % 3, set()
    base = [x for x in X if x[-1] == 1 and ok(x) and (r := Group(ch, [(3, x)]).report()) and not any(r["extra"][:3])]
    for a, b in itertools.product(base, [x for x in X if x[-1] == 0 and ok(x) and x.any()]):
        g = Group(ch, [(3, a), (3, b)])
        k = reduced([a, b, y], 3).tobytes()
        if k in seen or not (g.on[0] and g.on[1]):
            continue
        seen.add(k)
        r = g.report()
        if r and not any(r["extra"][:3]) and not r["udd"] and any(h["top"] and h["bottom"] for h in r["higgs"]):
            yield a, b, g


def operators(g):
    """Allowed (u d d in W, u d d in K, Q d L in W, Q d L in K) for the three families."""
    f = g.light()[1]
    up = lambda k: [c for c, n in f[k].items() for _ in range(n)]  # noqa: E731
    d2 = {tuple(sorted(x)) for x in itertools.combinations(up("d"), 2)}
    return tuple(sum(g.add(u, *x) == w for u in f["u"] for x in d2) for w in (g.w, g.zero)) + tuple(sum(g.add(*x) == w for x in itertools.product(f["Q"], f["d"], f["L"])) for w in (g.w, g.zero))


def study(L, sets):
    m, out = L.ch.m, []
    sets = np.unique(sets, axis=0)
    for n in L.orbits(sets):
        S = [i for i, x in zip(L.ne, sets[n], strict=True) if x]
        w = without_mass(m, S)
        on = flat(m, S) if not w else []
        out.append({"S": S, "without mass": w, "D = 0": on, "without mass, D = 0": without_mass(m, on) if on else None})
    return out


def closed(m, S):
    """(source, two fields) of a cubic F equation of S that is one product times (1 + products of plane pairs) and whose two fields cannot be switched off: without either of them D = 0 leaves a pair without mass.
    Counted from the charges and the invariants of t3_small_solve; None if there is no such equation."""
    from t3_small_solve import Solver

    s, at = Solver(m), {tuple(m.v[i]): i for i in m.ne}
    part = {i: at.get((*(-x for x in m.v[i][:22]), *m.v[i][22:])) for i in m.ne if m.v[i][22] == 3}

    def core(u):
        c = Counter(u)
        for i in list(c):
            j = part.get(i)
            if j is not None and j != i:
                k = min(c[i], c.get(j, 0))
                c[i] -= k
                c[j] -= k
        return tuple(sorted((+c).elements()))

    for x, l in s.monomials(sorted(S), m.generates_w(S)[1], 7).items():
        c = {core(u) for u in l}
        if len(c) == 1 and len(u := next(iter(c))) == 2:
            on = [flat(m, [j for j in S if j != i]) for i in u]
            if all(not y or without_mass(m, y) for y in on):
                return x, u
    return None


if __name__ == "__main__":
    ch = Charges()
    m = ch.m
    res = {"operators": Counter(), "patterns": 0, "patterns with a lift that joins f, t, D": []}
    L = Lifts(ch)
    every = np.arange(len(L.shift))
    S14 = [r["S"] for r in json.loads((km.DATA / "t3_gh1_rules.json").read_text())["sets"]]
    fa = L.lift(next(x for x in ch.characters(3, S14[0]) if x[-1] == 1))
    rows = L.neutral(fa)
    o = np.array(L.orbits(rows))
    o = o[L.left(fa, None, o, None)[:, 0] == 0]
    c = study(L, rows[o] == 0)
    res["control"] = {"sets": len(c), "every pair joined": sum(not x["without mass"] for x in c), "and with D = 0": sum(x["without mass, D = 0"] == {} for x in c), "contain a GH1 set": sum(any(set(s) <= set(x["S"]) for s in S14) for x in c)}
    print(res["control"], flush=True)
    memo = {}
    for a, b, g in two_of_order_three(ch):
        res["patterns"] += 1
        res["operators"][str(operators(g))] += 1
        fa, fb = L.lift(a), L.lift(b)
        if a.tobytes() not in memo:
            o = np.array(L.orbits(L.neutral(fa)))
            memo = {a.tobytes(): o[L.left(fa, None, o, None)[:, 0] == 0]}
        pa, pb = memo[a.tobytes()], every[L.left(fb, None, every, None, 0)[:, 0] == 0]
        if not len(pa) or not len(pb):
            continue
        x = np.argwhere(L.left(fa, fb, pa, pb) == 0)
        if len(x):
            na, nb = L.neutral(fa) == 0, L.neutral(fb) == 0
            q = study(L, na[pa[x[:, 0]]] & nb[pb[x[:, 1]]])
            r = {"a": a.tolist(), "b": b.tolist(), "operators": operators(g), "lifts": len(x), "sets": len(q), "every pair joined": sum(not y["without mass"] for y in q), "fewest pairs left": min(sum(y["without mass"].values()) for y in q), "and with D = 0": [y["D = 0"] for y in q if y["without mass, D = 0"] == {}]}
            r["closed by F"] = [closed(m, S) for S in r["and with D = 0"]]
            res["patterns with a lift that joins f, t, D"].append(r)
            print({k: v for k, v in r.items() if k not in "ab"}, flush=True)
    print(res["patterns"], res["operators"])
    Path(sys.argv[1]).write_text(json.dumps(res, indent=1, default=int))
