# ruff: noqa: E501, E741
r"""Fields that D = 0 forces on in EVERY supersymmetric vacuum, for all strings of the class, and what they do  (task relations-16)

Units: X_i = 4 pi^2 alpha' |v_i|^2 (summed over the three copies).  D = 0 on the Cartan torus:  sum_i X_i p_i = - A / 12,  A = sum of the charges of all left-handed states.
A set S is forced when min sum_S X > 0 (linear programme): no D = 0 with S off.  Necessary for the full D = 0, so what is forced here is forced in every vacuum; what is not forced is checked with all hidden generators in relations16_aligned.py.
Cubic couplings join three fields of one sector, tensor eps, size exactly g: a field with value v gives TWO equal masses g |v| (one more copy stays massless).
For every kind of charged pair: S = all neutral fields that give it a cubic mass; `sum` = least sum_S X, `one` = least value of the largest X in S.
For every operator: allowed when minus its charge is in the cone of the neutral fields that can be on (rational cone: a zero is exact to all orders of the vevs).
Run: python relations16_forced.py SCAN2.json OUT.json
"""
import functools
import itertools
import json
import sys
import time

import asym_planes2_strings as strings
import numpy as np
from asym_planes_lattice import states
from relations15_forced import mates
from relations15_strings import key
from scipy.linalg import qr
from scipy.optimize import linear_sum_assignment, linprog


@functools.lru_cache(4)
def _states(name, i2, x):
    return states(name, i2, [np.array(v) for v in x])


strings.states = lambda name, i2, x: _states(name, i2, tuple(tuple(float(z) for z in v) for v in x))   # one enumeration for all hypercharges of a string


def solve(c, **k):
    """linprog, with other methods when the first one stops without an answer."""
    for m in ({}, {"method": "highs-ds", "options": {"presolve": False}}, {"method": "highs-ipm"}, {"method": "highs-ipm", "options": {"presolve": False}}):
        r = linprog(c, **k, **m)
        if r.status in (0, 2):
            break
    return r


class Torus:
    """Linear programmes sum X p = b, X >= 0."""

    def __init__(self, p, A):
        self.p, self.A = p, A
        _, sv, vt = np.linalg.svd(np.vstack([p, A]), full_matrices=False)
        V = vt[sv > 1e-6]                                              # the span; then as many plain coordinates, rational with small denominators
        J = np.sort(qr(V, pivoting=True, mode="r")[1][:len(V)])
        self.V, self.B = V.T, np.eye(p.shape[1])[:, J]
        self.D = next(d for d in range(1, 5000) if np.abs(np.round(d * p @ self.B) - d * p @ self.B).max(initial=0) < 1e-4)
        self.B = self.B * self.D                                       # whole numbers: no rounding noise in the equations
        self.q = np.round(p @ self.B)

    def side(self, b):
        z = b @ self.B
        return np.round(12 * z) / 12 if np.abs(np.round(12 * z) - 12 * z).max() < 1e-3 else z

    def least(self, c, b):
        """min c.X with sum X p = b; None when there is no solution."""
        if np.abs(b - self.V @ (self.V.T @ b)).max() > 1e-6:
            return None
        if not len(self.p):
            return 0. if np.abs(b).max() < 1e-6 else None
        r = solve(c, A_eq=self.q.T, b_eq=self.side(b), bounds=(0, None))
        if r.status == 2:
            return None
        assert r.status == 0, r.message
        return float(r.fun)

    def largest(self, S, b):
        """Least value of the largest X_i, i in S."""
        n = len(self.p)
        G = np.zeros((len(S), n + 1))
        G[np.arange(len(S)), S] = 1
        G[:, -1] = -1
        r = solve(np.r_[np.zeros(n), 1], A_ub=G, b_ub=np.zeros(len(S)), A_eq=np.c_[self.q.T, np.zeros(self.q.shape[1])], b_eq=self.side(b), bounds=(0, None))
        assert r.status == 0, r.message
        return float(r.fun)


def cubic(X, Y, S, same, weak=False):
    """{index of the neutral field: [(i, j)]} for the couplings x_i y_j s with eps, colour and weak directions dropped.  One kind with itself: only doublets (eps of the weak group makes it symmetric)."""
    at = {(s[2], key(s[1])): k for k, s in enumerate(S)}
    out = {}
    for i, x in enumerate(X):
        for j, y in enumerate(Y):
            if x[2] == y[2] and not (same and (i > j or i == j and not weak)):
                k = at.get((x[2], key(-x[1] - y[1])))
                if k is not None:
                    out.setdefault(k, []).append((i, j))
    return out


OPS = {"Q u H_u": ("Q", "u", "H_u"), "Q d H_d": ("Q", "d", "L or H_d"), "e L H_d": ("e", "L or H_d", "L or H_d"), "u d d": ("u", "d", "d"), "Q L d": ("Q", "L or H_d", "d"), "L L e": ("e", "L or H_d", "L or H_d"),
       "Q Q Q L": ("Q", "Q", "Q", "L or H_d"), "u u d e": ("u", "u", "d", "e"), "mu": ("H_u", "L or H_d"), "Q Q ~d": ("Q", "Q", "~d"), "u e ~d": ("u", "e", "~d")}


class Case:
    def __init__(self, case, x, w, all_on):
        self.s = s = strings.String(case, x, w)
        st = {}
        for a, t in s.st.items():                                      # "-0.0" and "0.0" are one kind
            st.setdefault(a.replace(" -0.0", " 0.0"), []).extend(t)
        s.st = st
        self.S = s.st["N"] if all_on else s.N
        self.p = np.array([v[1] for v in self.S]).reshape(-1, len(w))
        self.A = s.A
        self.t = Torus(self.p, s.A)
        self.b = -s.A / 12
        self.memo = {}

    def solvable(self):
        return self.t.least(np.zeros(len(self.p)), self.b) is not None

    def forced(self, S):
        """(least sum, least largest) of the set S."""
        if not len(S):
            return 0., 0.
        c = np.zeros(len(self.p))
        c[list(S)] = 1
        z = self.t.least(c, self.b)
        return (z, self.t.largest(list(S), self.b)) if z > 1e-7 else (0., 0.)

    def on(self):
        """Fields that can be on: maximal support."""
        n = len(self.p)
        if not n:
            return []
        r = solve(-np.r_[np.zeros(n + 1), np.ones(n)], A_eq=np.c_[self.t.q.T, -self.t.side(self.b), np.zeros((self.t.q.shape[1], n))], b_eq=np.zeros(self.t.q.shape[1]),
                    A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1e-2 if np.abs(self.b).max() > 1e-6 else 0, None)] + [(0, 1)] * n)
        assert r.status == 0
        return [i for i in range(n) if r.x[i] > 1e-7]

    def cone(self, on):
        T, memo = Torus(self.p[on], self.A), {}

        def f(q, cost=None):
            k = (key(q), cost is None)
            if k not in memo:
                memo[k] = T.least(np.zeros(len(on)) if cost is None else cost, -q)
            return memo[k]
        return f

    def allowed(self, name, cone):
        """(kinds combinations tried until the first allowed one, allowed)."""
        st = self.s.st
        f = OPS[name]
        if any(a not in st for a in f):
            return None
        for ch in itertools.product(*[range(len(st[a])) for a in f]):
            if name == "u d d" and ch[1] > ch[2] or f[1:] == ("L or H_d", "L or H_d") and ch[1] > ch[2]:
                continue
            if cone(sum(st[a][i][1] for a, i in zip(f, ch, strict=True))) is not None:
                return True
        return False


def sm_trace(s):
    """Sum of the charges of all states with colour (weak multiplicity and copies counted) and of all doublets."""
    c, d = 0, 0
    for a, t in s.st.items():
        rep = {"Q": "(3,2)", "u": "(3b,1)", "d": "(3b,1)", "L or H_d": "(1,2)", "H_u": "(1,2)", "e": "(1,1)", "N": "(1,1)"}.get(a.strip("~"), a.strip("~").split(" ")[0])
        q = 3 * sum(v[1] for v in t)
        if "3" in rep:
            c = c + q * (2 if ",2" in rep else 1)
        if ",2" in rep:
            d = d + q * (3 if "3" in rep else 1)
    return c, d


def assign(M):
    """Least cost perfect matching (None = forbidden)."""
    C = np.array([[1e6 if z is None else z for z in r] for r in M], float)
    if C.shape[0] != C.shape[1]:
        return None
    i, j = linear_sum_assignment(C)
    v = C[i, j].sum()
    return None if v > 1e5 else float(v)


def colour_mass(c, S, cone, pairs):
    """For every light Higgs pair (kinds h, k): least number of fields of S in det(Y_u, u mirrors), det(Y_d, d mirrors) and the masses of the other coloured pairs (None = some state stays massless to all orders)."""
    st, n = c.s.st, len(c.p)
    cost = np.zeros(n)
    cost[list(S)] = 1
    Q = st["Q"]
    Qm = st.get("~Q", [])
    if Qm:
        return None

    def block(a, h):
        rows = [Q[0][1] + h] + [v[1] for v in st.get("~" + a, [])]
        k = [3, *[3] * (len(rows) - 1)]
        z = assign([[cone(r + v[1], cost) for v in st[a]] for r in rows])
        return None if z is None else z * k[0]
    up = [block("u", h[1]) for h in st.get("H_u", [])]
    down = [block("d", h[1]) for h in st["L or H_d"]]
    other = 0.
    for a, b in pairs:
        if "3" not in a.split(" ")[0] or a.strip("~") in ("u", "d", "Q"):  # the representation, not the hypercharge
            continue
        M = [[cone(x[1] + y[1], cost) for y in st[b]] for x in st[a]]
        z = assign(M)
        if z is None:
            other = None
            break
        other += 3 * z
    return up, down, other


def higgs(c):
    """Light Higgs choices (kinds h, k) for which every quark and every coloured pair can get a mass from neutral fields, with the charge of H_u H_d zero or not and mu allowed or not."""
    cone = c.cone(range(len(c.p)))
    m = colour_mass(c, [], cone, mates(c.s.st))
    out = {"other coloured pairs": m is not None and m[2] is not None, "choices": 0, "all masses": 0, "of these, neutral": 0, "of these, mu allowed": 0}
    if m is None:
        return out
    up, down, other = m
    for h, a in enumerate(up):
        for k, b in enumerate(down):
            out["choices"] += 1
            if a is None or b is None or other is None:
                continue
            q = c.s.st["H_u"][h][1] + c.s.st["L or H_d"][k][1]
            assert c.t.least(np.zeros(len(c.p)), c.b - 3 * q) is not None  # the exponents themselves
            out["all masses"] += 1
            out["of these, neutral"] += bool(np.abs(q).max() < 1e-6)
            out["of these, mu allowed"] += cone(q) is not None
    return out


def udd(c):
    """u d d without vevs, or with one (sets of neutral fields, forced or not); `no mirrors` = every u and d is light, so the coupling cannot be mixed away."""
    st = c.s.st
    at = {}
    for k, v in enumerate(c.S):
        at.setdefault(key(v[1]), []).append(k)
    zero, one = 0, set()
    for u in st.get("u", []):
        for a, b in itertools.combinations_with_replacement(st.get("d", []), 2):
            q = u[1] + a[1] + b[1]
            f = [u[2], a[2], b[2]]
            if np.abs(q).max() < 1e-6 and len(set(f)) == 1:
                zero += 1                                              # colour eps times copies eps: d and d of one kind is allowed
            for k in at.get(key(-q), []):
                if sorted([*f, c.S[k][2]]) == [-1, 0, 1, 2]:
                    one.add(k)
    return {"no mirrors": "~u" not in st and "~d" not in st, "without vevs": zero, "fields with one vev": len(one), "forced": c.forced(sorted(one)) if one and np.abs(c.A).max() > 1e-6 else (0., 0.)}


def study(case, j, s, z, all_on):
    c = Case(case, s["x"], z["w"], all_on)
    st = c.s.st
    out = {"case": case, "kind": j, "kY": z["kY"], "w": z["w"], "confining": c.s.confine, "all": all_on, "A": float(np.linalg.norm(c.A)), "neutral": len(c.p)}
    tr3, tr2 = sm_trace(c.s)
    out["error of the sum rule (colour, weak)"] = [float(np.abs(t - c.A / 12).max()) for t in (tr3, tr2)]
    out["D = 0"] = c.solvable()
    pairs = mates(st)
    if c.s.confine == "none":                                          # free half charges: only D = 0 is recorded
        out["D = 0"] = c.solvable()
        return out, c
    out["coloured masses"] = higgs(c)
    out["kinds"] = {a: len(v) for a, v in st.items()}
    if not out["D = 0"]:
        # would charged states help: each kind alone, and all states at once (colour, weak and hypercharge D terms left out: necessary only)
        good = []
        p = np.array([v[1] for t in st.values() for v in t])
        out["enough with everything"] = Torus(p, c.A).least(np.zeros(len(p)), c.b) is not None
        for a in st:
            if a == "N":
                continue
            p = np.vstack([c.p, [v[1] for v in st[a]]])
            if Torus(p, c.A).least(np.zeros(len(p)), c.b) is not None:
                good.append(a)
        out["enough with"] = good
        return out, c
    out["forced fields"] = {k: v for k in range(len(c.p)) if (v := c.forced([k])[0]) > 0} if out["A"] > 1e-6 else {}
    on = c.on()
    out["can be on"] = len(on)
    cone = c.cone(on)
    out["operators allowed"] = {o: c.allowed(o, cone) for o in OPS}
    out["udd"] = udd(c)
    out["pairs"] = {}
    for a, b in pairs:
        C = cubic(st[a], st[b], c.S, a == b, "(1,2)" in a)
        f = c.forced(sorted(C)) if out["A"] > 1e-6 else (0., 0.)
        out["pairs"][f"{a} | {b}"] = {"kinds": [len(st[a]), len(st[b])], "neutral fields": len(C), "forced": f}
        if f[0] > 0 and "3" in {"u": "3", "d": "3", "Q": "3"}.get(a.strip("~"), a.split(" ")[0]):
            m = colour_mass(c, sorted(C), c.cone(range(len(c.p))), pairs)
            out["pairs"][f"{a} | {b}"]["powers in the coloured masses (up, down, other)"] = m
    return out, c


if __name__ == "__main__":
    scan, out, t0 = json.loads(open(sys.argv[1]).read()), [], time.time()
    for case, kinds in scan.items():
        for j, s in enumerate(kinds):
            for z in s["sol"]:
                if z["miss"]:
                    continue
                for all_on in (True, False):
                    o, c = study(case, j, s, z, all_on)
                    if not all_on and len(c.S) == len(c.s.st["N"]):
                        continue
                    out.append(o)
                    print("  ", o["kY"], o["confining"], all_on, round(time.time() - t0, 1), flush=True)
                    t0 = time.time()
            print(case, j, len(out), flush=True)
        json.dump(out, open(sys.argv[2], "w"))
