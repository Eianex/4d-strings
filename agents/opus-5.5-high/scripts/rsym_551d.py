# ruff: noqa: E501
"""551D40AD725A, character 39: supports with an exact R symmetry on which F = 0 at all orders (task 551d-rsym).

Labels: column l_j of structure_551d.Rules.A for field j (rules G, S, H, P as one integer system), M = lattice of the auxiliary columns, w = right-hand side
of a W term. A monomial of W with exponents n has sum n_j l_j in w + M (necessary). L(S) = M + span of the l_j of the fields that are on.
weak R support:   w not in L(S)                                  (no W monomial with every field on; what structure_551d.rsym looked for)
strong R support: w not in L(S) and w - l_j not in L(S), j off   (every W monomial has total degree >= 2 in off fields: dW = 0 on the whole support, all orders)
Every subset of a strong support is strong (docstring of `strong`), so the complete list is the list of the maximal ones.

control  X.pkl OUT.json                 the lattice form of the rules against every W monomial and mass entry of the table; the label group
two      X.pkl RSYM.json OUT.json       the two supports of structure_551d_rsym.json that keep every pair: strong or not, the off fields with a non-empty F
                                        equation (lattice, real cone, integer program), the table monomials linear in one off field, the forced cascade
all      X.pkl OUT.json [SECONDS]       every maximal strong support of the 62 fields (backtracking with exact pruning), with D cone and unbroken U(1)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import json
import sys
import time
from fractions import Fraction

import numpy as np
import structure_551d as st


def hnf_add(piv, vec):
    """Add an integer vector to an echelon basis (dict column -> row with that leading column); exact. Returns False if it was already in the lattice."""
    r = list(vec)
    n = len(r)
    col = 0
    new = False
    while col < n:
        if r[col] == 0:
            col += 1
            continue
        a = piv.get(col)
        if a is None:
            piv[col] = r
            return True
        if r[col] % a[col] == 0:
            f = r[col] // a[col]
            r = [x - f * y for x, y in zip(r, a, strict=True)]
            col += 1
            continue
        # gcd step: replace the pivot by the combination with the smaller leading entry, go on with the other
        while r[col]:
            f = a[col] // r[col]
            a, r = r, [x - f * y for x, y in zip(a, r, strict=True)]
        piv[col] = a
        new = True
        col += 1
    return new


def inside(piv, vec):
    r = list(vec)
    for col in sorted(piv):
        if r[col]:
            a = piv[col]
            if r[col] % a[col]:
                return False
            f = r[col] // a[col]
            r = [x - f * y for x, y in zip(r, a, strict=True)]
    return not any(r)


class Labels:
    """The label group of the 62 fields, reduced: Z^36 / M written as a lattice problem in fewer coordinates."""

    def __init__(self, path):
        self.d, self.m, self.p, self.keys, self.v = st.load(path)
        self.c, self.tw = st.content(self.d)
        d = self.d
        self.n, self.ids = d["n"], d["ids"]
        self.ru = st.Rules(self.c, self.ids)
        A, b = self.ru.A, self.ru.rhs([], [], 1)
        assert np.abs(A - np.round(A)).max() < 1e-9 and np.abs(b - np.round(b)).max() < 1e-9
        self.A, self.w = np.round(A).astype(int), [int(t) for t in np.round(b)]
        self.aux = [[int(t) for t in self.A[:, j]] for j in range(self.n, self.A.shape[1])]
        self.lab = [[int(t) for t in self.A[:, j]] for j in range(self.n)]
        self.base = {}
        for a in self.aux:
            hnf_add(self.base, a)
        self.wl = [[x - y for x, y in zip(self.w, lj, strict=True)] for lj in self.lab]   # w - l_j
        self.x = np.asarray(self.m.x)

    def lattice(self, on):
        piv = {k: v for k, v in self.base.items()}
        for j in np.flatnonzero(on):
            hnf_add(piv, self.lab[j])
        return piv

    def weak(self, on):
        return not inside(self.lattice(on), self.w)

    def bad(self, on):
        """None if the support is strong; else ('W', None) or ('F', off fields whose F equation is allowed by the lattice)."""
        piv = self.lattice(on)
        if inside(piv, self.w):
            return "W", None
        f = [int(j) for j in np.flatnonzero(~on) if inside(piv, self.wl[j])]
        return ("F", f) if f else None

    def strong(self, on):
        """Strong support. Heredity: let S be strong and T a subset of S. L(T) is inside L(S), so w is not in L(T) and w - l_j is not in L(T) for j outside S.
        For j in S but not in T: l_j is in L(S); if w - l_j were in L(T), then w = (w - l_j) + l_j would be in L(S). So T is strong."""
        return self.bad(on) is None

    def mask(self, names):
        on = np.zeros(self.n, bool)
        on[[self.keys.index(k) for k in names]] = True
        return on


def control(path, out):
    lb = Labels(path)
    x = lb.x
    res = {"W monomials by degree 3..10": np.bincount(x.sum(1))[3:].tolist()}
    fails = 0
    for row in x.tolist():
        vec = [-t for t in lb.w]
        for j, e in enumerate(row):
            if e:
                vec = [a + e * b for a, b in zip(vec, lb.lab[j], strict=True)]
        fails += not inside(lb.base, vec)
    res["W monomials of the table whose label is not w mod M (must be 0)"] = fails
    # the group Z^36 / M: invariants from the echelon of M and of M + all fields
    full = lb.lattice(np.ones(lb.n, bool))
    res["rank of M"], res["rank of M + all field labels"] = len(lb.base), len(full)
    res["pivots of M (absolute leading entries)"] = sorted(abs(a[c]) for c, a in lb.base.items())
    res["w in the lattice of all 62 fields (must be True: W exists)"] = inside(full, lb.w)
    res["w in M (a constant term in W; must be False)"] = inside(lb.base, lb.w)
    res["fields with w - l_j in M (a tadpole of field j alone; must be none)"] = [lb.keys[j] for j in range(lb.n) if inside(lb.base, lb.wl[j])]
    res["empty support strong"] = lb.strong(np.zeros(lb.n, bool))
    res["the 38 fields of the old point: weak R support"] = lb.weak(lb.v != 0)
    single = []
    for j in range(lb.n):
        on = np.zeros(lb.n, bool)
        on[j] = True
        if not lb.strong(on):
            single.append([lb.keys[j], lb.bad(on)[0], [lb.keys[i] for i in (lb.bad(on)[1] or [])]])
    res["single fields that are not a strong support by themselves (never on in any strong support)"] = single
    print(json.dumps(res, indent=1))
    json.dump(res, open(out, "w"), indent=1)


class Dterms:
    """Exact D terms. D_A = sum_i q_iA |v_i|^2 + trace_A / (48 pi^2) in the integer charges (real_551d_mp.integer_d); the 14 U(1) directions of the table are the
    span of g q_k (k over the 62 fields; column space of T). With |v_i|^2 = s_i / (48 pi^2): D = 0  <=>  K s = -tau, K = q g q^T, tau = q g trace^T (integers)."""

    def __init__(self, lb):
        import b565_walk as bk
        import real_551d_mp as rm

        d = lb.d
        self.q, self.tr, self.T = rm.integer_d(d)
        c = bk.ce.pr.Vac(d["key"]).ru
        g = np.asarray(c.g)
        assert np.abs(g - np.round(g)).max() == 0
        g = np.round(g).astype(int)
        self.K, self.tau = self.q @ g @ self.q.T, self.q @ g @ self.tr
        self.Q, self.c, self.lb = np.asarray(d["Q"]), c, lb
        # control: K is proportional to Q Q^T, tau to -Q xi (same normalisation)
        f = (self.K * (self.Q @ self.Q.T)).sum() / ((self.Q @ self.Q.T) ** 2).sum()
        self.control = [float(np.abs(self.K - f * self.Q @ self.Q.T).max() / np.abs(self.K).max()), float(np.abs(self.tau / 48 / np.pi**2 + f * self.Q @ np.asarray(d["xi"])).max() / np.abs(self.tau / 48 / np.pi**2).max())]
        self.kappa = 1 / (48 * np.pi**2)
        # the hidden root: the fields come in SU(2) doublets (a, b) with the same coefficient and D = 0 asks sum_k v_k v_k^+ proportional to the identity. In a basis where it is written
        # with the lengths N_k = |a_k|^2 + |b_k|^2: vectors of length N_k in three dimensions with sum zero, so N_k <= sum of the others for every k. Linear in |v|^2 and necessary
        # (sufficient after a rotation of the root). Rows of G, G s <= 0.
        up, low = np.nonzero(np.asarray(d["ops"][0][0]))
        assert len(d["ops"]) == 1 and np.allclose(np.asarray(d["ops"][0][0])[up, low], 1)
        pr = np.zeros((len(up), self.Q.shape[0]))
        pr[np.arange(len(up)), up] = pr[np.arange(len(up)), low] = 1
        self.G = 2 * pr - pr.sum(0)

    def scaled(self):
        """The D equations with entries of order one: (Q^T, xi / |xi|); the solution s is then in units of |v|^2 / |xi| (rounding noise of xi below 1e-14 removed)."""
        xi = -np.linalg.lstsq(self.Q, self.tau.astype(float), rcond=None)[0]
        xi = xi / np.linalg.norm(xi)
        return self.Q.T.copy(), np.where(np.abs(xi) > 1e-13, xi, 0.0)

    def cone(self, on, top=None):
        """(feasible with every field of `on` strictly positive, least s of the best point in units of |v|^2, s) by a linear program in doubles."""
        from scipy.optimize import linprog

        ids = np.flatnonzero(on)
        n = len(ids)
        if not n:
            return False, None, None
        A = np.c_[self.K[:, ids].astype(float), np.zeros(len(self.K))]
        r = linprog(np.r_[np.zeros(n), -1.0], A_ub=np.r_[np.c_[-np.eye(n), np.ones(n)], np.c_[self.G[:, ids], np.zeros(len(self.G))]], b_ub=np.zeros(n + len(self.G)), A_eq=A, b_eq=-self.tau.astype(float),
                    bounds=[(0, None if top is None else top / self.kappa)] * n + [(None, 1.0 / self.kappa)], method="highs")
        if r.status != 0:
            return False, None, None
        s = np.zeros(len(on))
        s[ids] = r.x[:n]
        return bool(r.x[-1] > 1e-7 * max(1.0, np.abs(r.x[:n]).max())), float(r.x[-1] * self.kappa), s

    def inside_cone(self, on):
        """Fields of `on` that D = 0 forces to zero (their largest |v|^2 over the D-flat points of the support with s >= 0 is 0), and feasibility."""
        from scipy.optimize import linprog

        ids = np.flatnonzero(on)
        n = len(ids)
        A, b = self.scaled()
        A = A[:, ids]
        r0 = linprog(np.zeros(n), A_ub=self.G[:, ids], b_ub=np.zeros(len(self.G)), A_eq=A, b_eq=b, bounds=[(0, None)] * n, method="highs")
        if r0.status != 0:
            return None
        zero = []
        for a, i in enumerate(ids):
            cst = np.zeros(n)
            cst[a] = -1
            r = linprog(cst, A_ub=self.G[:, ids], b_ub=np.zeros(len(self.G)), A_eq=A, b_eq=b, bounds=[(0, 1e9)] * n, method="highs")
            if r.status == 0 and -r.fun < 1e-6:
                zero.append(int(i))
        return zero

    def rational(self, on, s):
        """An exact rational D-flat point near the double-precision s on the support (fractions), or None. Solves K s = -tau exactly and checks s > 0."""
        ids = [int(i) for i in np.flatnonzero(on)]
        n = len(ids)
        rows = [[Fraction(int(self.K[k, i])) for i in ids] + [Fraction(-int(self.tau[k]))] for k in range(len(self.K))]
        piv, r = [], 0
        for col in range(n):
            p = next((i for i in range(r, len(rows)) if rows[i][col] != 0), None)
            if p is None:
                continue
            rows[r], rows[p] = rows[p], rows[r]
            rows[r] = [z / rows[r][col] for z in rows[r]]
            for i in range(len(rows)):
                if i != r and rows[i][col] != 0:
                    f = rows[i][col]
                    rows[i] = [u - f * w for u, w in zip(rows[i], rows[r], strict=True)]
            piv.append(col)
            r += 1
        if any(row[-1] != 0 for row in rows[r:]):
            return None
        free = [c for c in range(n) if c not in piv]
        x = [Fraction(0)] * n
        for c in free:
            x[c] = Fraction(float(s[ids[c]])).limit_denominator(10**6)
        for row, c in zip(rows[:r], piv, strict=True):
            x[c] = row[-1] - sum(row[f] * x[f] for f in free)
        if min(x) <= 0:
            return None
        assert all(sum(int(self.K[k, i]) * z for i, z in zip(ids, x, strict=True)) == -int(self.tau[k]) for k in range(len(self.K)))
        return {self.lb.keys[i]: z for i, z in zip(ids, x, strict=True)}

    def unbroken(self, on):
        """Directions of the 14 U(1)s that no field of the support breaks, and for each the number of states of every type of the content with non-zero charge."""
        Qs = self.Q[on]
        if not len(Qs):
            vt, rank = np.eye(self.Q.shape[1]), 0
        else:
            s, vt = np.linalg.svd(Qs)[1:]
            rank = int((s > 1e-9 * s[0]).sum())
        null = vt[rank:]
        allq = (np.asarray(self.c.q) @ self.T) @ null.T                   # every state of the content
        by = {}
        for t, ks in self.c.by.items():
            idx = [self.c.top[k] for k in ks]
            by[t] = int((np.abs(allq[idx]) > 1e-9).any(1).sum()) if len(null) else 0
        return rank, len(null), by, null


def table_linear(lb, on, x=None):
    """Rows of the W table that are linear in exactly one off field with every other field on: {off field: [rows]}; and the rows with every field on."""
    x = lb.x if x is None else x
    offdeg = x[:, ~on].sum(1)
    out = {}
    for r in np.flatnonzero(offdeg == 1):
        j = int(np.flatnonzero((x[r] > 0) & ~on)[0])
        out.setdefault(j, []).append(int(r))
    return out, np.flatnonzero(offdeg == 0)


def real_w(path, k=10):
    """W_R of 551d-real (variant Z0, draw A0): exact degree 3 and 4, computed degree 5, the 76 zeros out, the rest drawn. (exponent rows, coefficients)."""
    import real_551d as rl

    d, m, p = rl.build(path, "Z0", "A0", k, show=False)
    return np.asarray(m.x), np.asarray(m.c), d, m, p


def lp_empty(lb, j, on):
    """Real relaxation of the F equation of the off field j on the support: is there a real n >= 0 (and real m, a >= 0 of rules H and P) with A (n, aux) = w - l_j?
    If not, the equation is empty at every order with any integer exponents (Farkas). Returns True if EMPTY."""
    from scipy.optimize import linprog

    ru = lb.ru
    n, nv = ru.n, ru.nv
    b = ru.rhs([lb.ids[j]], [], 1)
    lo = [(0, None if on[i] else 0) for i in range(n)] + [(0, None)] * (nv - n - 2) + [(None, None)] * 2
    r = linprog(np.zeros(nv), A_eq=ru.A, b_eq=b, bounds=lo, method="highs")
    return r.status == 2


def describe(lb, dt, on, x, c):
    """Everything about one support: strong or not, F equations of off fields (lattice / real cone / integer program / table), D cone, unbroken U(1)."""
    keys = lb.keys
    bad = lb.bad(on)
    lat = [] if bad is None else (list(range(lb.n)) if bad[0] == "W" else bad[1])
    lin, full = table_linear(lb, on, x)
    eqs = {}
    for j in np.flatnonzero(~on):
        j = int(j)
        if j not in lat and j not in lin:
            continue
        row = {"lattice allows a term": j in lat}
        row["real cone: empty at every order (Farkas)"] = bool(lp_empty(lb, j, on))
        k_, x_ = lb.ru.solve([lb.ids[j]], [], 1, on=on)
        row["integer program (exponents <= 40): least number of vevs"] = k_
        row["least monomial"] = st.mono(keys, x_) if x_ is not None else None
        rows = lin.get(j, [])
        row["terms in the table (real W, degree <= 10): number, least degree"] = [len(rows), int(min(x[r].sum() for r in rows)) if rows else None]
        row["terms of degree <= 5 (coefficient exact or computed)"] = [[st.mono(keys, x[r]), [float(c[r].real), float(c[r].imag)]] for r in rows if x[r].sum() <= 5]
        eqs[keys[j]] = row
    feas, least, s = dt.cone(on, 0.36)
    feas2, least2, s2 = dt.cone(on, 25.0)
    rank, nfree, by, null = dt.unbroken(on)
    return {"fields on": int(on.sum()), "on": [keys[i] for i in np.flatnonzero(on)], "strong (lattice)": bad is None, "weak (no W monomial fully on, lattice)": bad is None or bad[0] != "W",
            "W monomials of the table with every field on": len(full),
            "off fields with a term in their F equation": eqs,
            "off fields whose equation has a table term of degree <= 5": [k for k, r in eqs.items() if r["terms of degree <= 5 (coefficient exact or computed)"]],
            "off fields whose equation is not empty in the table (degree <= 10)": [k for k, r in eqs.items() if r["terms in the table (real W, degree <= 10): number, least degree"][0]],
            "off fields allowed by the lattice but empty by the real cone": [k for k, r in eqs.items() if r["real cone: empty at every order (Farkas)"]],
            "off fields not empty by the real cone and with no table term (undecided beyond degree 10)": [k for k, r in eqs.items() if not r["real cone: empty at every order (Farkas)"] and not r["terms in the table (real W, degree <= 10): number, least degree"][0]],
            "D cone, every field on, |v|^2 <= 0.36: [feasible, least |v|^2]": [feas, least], "D cone with |v|^2 <= 25": [feas2, least2],
            "U(1) rank of the support": rank, "unbroken U(1) directions": nfree, "states of the content charged under an unbroken U(1), by type": {t: z for t, z in by.items() if z}}


def cascade(lb, dt, on, x, c, depth=6, kmax=5):
    """The forced chain: while an off field has an F equation with a single table term of degree <= kmax with a known non-zero coefficient (others absent up to
    degree 10 are NOT assumed: single means the only term of ANY degree in the table), one of its on fields must vanish. Every branch to `depth`.
    Also stops a branch when equations have two or more terms (then a relation among vevs is needed, not a zero by symmetry). Returns the leaves."""
    keys, leaves, seen = lb.keys, [], set()

    def go(on, path):
        key = tuple(np.flatnonzero(on))
        if key in seen:
            return
        seen.add(key)
        lin, full = table_linear(lb, on, x)
        single = {j: rows for j, rows in lin.items() if len(rows) == 1}
        if len(full):
            r = full[0]
            if len(path) < depth:
                for i in np.flatnonzero(x[r]):
                    t = on.copy()
                    t[i] = False
                    go(t, [*path, keys[i]])
            return
        if not single or len(path) >= depth:
            leaves.append({"switched off": path, "fields on": int(on.sum()), "table equations left: off fields with 2 or more terms": {keys[j]: len(rows) for j, rows in lin.items() if len(rows) > 1},
                           "single-term equations left (depth reached)": len(single), "strong (lattice)": lb.strong(on), "D cone (|v|^2 <= 0.36)": dt.cone(on, 0.36)[0], "on": [keys[i] for i in np.flatnonzero(on)]})
            return
        j = min(single, key=lambda t: x[single[t][0]].sum())
        r = single[j][0]
        for i in np.flatnonzero((x[r] > 0) & on):
            t = on.copy()
            t[i] = False
            go(t, [*path, keys[i]])

    go(on.copy(), [])
    return leaves


def two(path, rsym, out):
    lb = Labels(path)
    dt = Dterms(lb)
    x, c, d, m, p = real_w(path)
    print("W_R monomials by degree", np.bincount(x.sum(1))[3:].tolist(), "| D control (K against Q Q^T, tau against Q xi)", dt.control, flush=True)
    rows = json.load(open(rsym))["rows"]
    good = [z for z in rows if z["D cone"] and z["U(1) rank of the fields on"] == 14 and not z["blocks below full rank at all orders (exact loss of a pair)"]]
    res = {"D control: relative difference of K and Q Q^T, of tau and Q xi": dt.control, "supports": {}}
    for z in good:
        on = lb.mask(z["on"])
        r = describe(lb, dt, on, x, c)
        lv = cascade(lb, dt, on, x, c)
        r["forced chain: leaves"] = {"number": len(lv), "strong": sum(v["strong (lattice)"] for v in lv), "with D cone": sum(v["D cone (|v|^2 <= 0.36)"] for v in lv),
                                     "strong with D cone": sum(v["strong (lattice)"] and v["D cone (|v|^2 <= 0.36)"] for v in lv), "largest number of fields on": max((v["fields on"] for v in lv), default=None), "rows": lv[:200]}
        res["supports"][f"seed {z['seed']}"] = r
        print(f"seed {z['seed']}: on {r['fields on']} strong {r['strong (lattice)']} | off fields with a term: lattice {sum(q['lattice allows a term'] for q in r['off fields with a term in their F equation'].values())},"
              f" table {len(r['off fields whose equation is not empty in the table (degree <= 10)'])}, degree <= 5 {r['off fields whose equation has a table term of degree <= 5']},"
              f" empty by the cone {len(r['off fields allowed by the lattice but empty by the real cone'])}, undecided {r['off fields not empty by the real cone and with no table term (undecided beyond degree 10)']}", flush=True)
        for k, q in r["off fields with a term in their F equation"].items():
            print("   ", k, q["integer program (exponents <= 40): least number of vevs"], q["least monomial"], "| table", q["terms in the table (real W, degree <= 10): number, least degree"], q["terms of degree <= 5 (coefficient exact or computed)"], flush=True)
        print("    D", r["D cone, every field on, |v|^2 <= 0.36: [feasible, least |v|^2]"], r["D cone with |v|^2 <= 25"], "rank", r["U(1) rank of the support"], "| chain leaves", {k: v for k, v in r["forced chain: leaves"].items() if k != "rows"}, flush=True)
    json.dump(res, open(out, "w"), indent=1)



def enumerate_strong(lb, seconds=3600, need=(), order=None, log=None):
    """Every maximal strong support (containing the fields `need`), by backtracking over the fields in a fixed order. Exact pruning:
    (1) heredity: a partial set that is not strong has no strong superset; (2) a node is dropped when some excluded field j could be added to the set made of
    everything still possible (included + undecided): then no leaf below is maximal. Fast necessary filter first: every table monomial needs off-degree >= 2.
    Returns (list of masks, complete, nodes)."""
    n, x = lb.n, lb.x.astype(np.int64)
    order = list(range(n)) if order is None else list(order)
    t0, nodes, found, done = time.time(), [0], [], [True]
    deg = x.sum(1)

    def strong_piv(piv, on):
        if inside(piv, lb.w):
            return False
        return not any(inside(piv, lb.wl[j]) for j in np.flatnonzero(~on))

    def table_ok(on):
        return bool(((deg - x[:, on].sum(1)) >= 2).all())

    def go(pos, on, piv, excl):
        nodes[0] += 1
        if time.time() - t0 > seconds:
            done[0] = False
            return
        rest = order[pos:]
        if excl:                                                         # prune (2)
            big = on.copy()
            big[rest] = True
            pb = None
            for j in excl:
                t = big.copy()
                t[j] = True
                if not table_ok(t):
                    continue
                if pb is None:
                    pb = {k: v for k, v in piv.items()}
                    for i in rest:
                        hnf_add(pb, lb.lab[i])
                pj = {k: v for k, v in pb.items()}
                hnf_add(pj, lb.lab[j])
                if strong_piv(pj, t):
                    return
        if pos == len(order):
            found.append(on.copy())
            if log and len(found) % 50 == 0:
                print(f"    maximal strong supports so far {len(found)}, nodes {nodes[0]}, {time.time() - t0:.0f} s", file=log, flush=True)
            return
        i = order[pos]
        t = on.copy()
        t[i] = True
        if table_ok(t):
            pi = {k: v for k, v in piv.items()}
            hnf_add(pi, lb.lab[i])
            if strong_piv(pi, t):
                go(pos + 1, t, pi, excl)
        if i not in need:
            go(pos + 1, on, piv, [*excl, i])

    on = np.zeros(n, bool)
    go(0, on, {k: v for k, v in lb.base.items()}, [])
    return found, done[0], nodes[0]


def table_maximal(lb, seconds=600, kmax=10, x=None, log=None):
    """The same enumeration with only the table: supports on which every W monomial of the table up to degree kmax has off-degree >= 2 (F = 0 checked by
    enumeration to that degree, nothing beyond). x: the rows to use (default the whole table)."""
    n = lb.n
    x = (lb.x if x is None else x).astype(np.int64)
    x = x[x.sum(1) <= kmax]
    deg = x.sum(1)
    t0, nodes, found, done = time.time(), [0], [], [True]

    def ok(on):
        return bool(((deg - x[:, on].sum(1)) >= 2).all())

    def go(pos, on, excl):
        nodes[0] += 1
        if time.time() - t0 > seconds:
            done[0] = False
            return
        if excl:
            big = on.copy()
            big[pos:] = True
            for j in excl:
                t = big.copy()
                t[j] = True
                if ok(t):
                    return
        if pos == n:
            found.append(on.copy())
            return
        t = on.copy()
        t[pos] = True
        if ok(t):
            go(pos + 1, t, excl)
        go(pos + 1, on, [*excl, pos])

    go(0, np.zeros(n, bool), [])
    return found, done[0], nodes[0]


def every(path, out, seconds=3600):
    lb = Labels(path)
    dt = Dterms(lb)
    found, complete, nodes = enumerate_strong(lb, float(seconds), log=sys.stdout)
    print(f"maximal strong supports {len(found)}, complete {complete}, nodes {nodes}", flush=True)
    for on in found:                                                     # each one strong and maximal, checked again from scratch
        assert lb.strong(on)
        for j in np.flatnonzero(~on):
            t = on.copy()
            t[j] = True
            assert not lb.strong(t)
    rows = []
    for on in found:
        feas = dt.inside_cone(on)
        row = {"fields on": int(on.sum()), "on": [lb.keys[i] for i in np.flatnonzero(on)], "U(1) rank": dt.unbroken(on)[0], "D-flat point inside (some fields may vanish)": feas is not None}
        if feas is not None:
            eff = on.copy()
            eff[feas] = False
            rank, nfree, by, _ = dt.unbroken(eff)
            row.update({"fields forced to zero by D": [lb.keys[i] for i in feas], "effective support": int(eff.sum()), "U(1) rank of the effective support": rank, "unbroken U(1) directions": nfree,
                        "states charged under an unbroken U(1), by type": {t: z for t, z in by.items() if z}})
        rows.append(row)
    res = {"maximal strong supports": len(found), "complete": complete, "nodes": nodes, "sizes": sorted({r["fields on"] for r in rows}), "U(1) ranks": sorted({r["U(1) rank"] for r in rows}),
           "with a D-flat point inside": sum(r["D-flat point inside (some fields may vanish)"] for r in rows), "rows": rows}
    print({k: v for k, v in res.items() if k != "rows"}, flush=True)
    json.dump(res, open(out, "w"), indent=1)



class Physical:
    """The monotone physical filter of a support: eff(S) = the fields of S that can be non-zero at a D-flat point inside S (one linear program), and whether the
    charges of eff(S) span every U(1) direction under which a state with Standard Model charge is charged (then no such U(1) is left unbroken).
    Both grow with S, so a node of the search whose largest possible set fails can be dropped."""

    def __init__(self, lb, dt):
        self.lb, self.dt = lb, dt
        c = dt.c
        allq = np.asarray(c.q) @ dt.T
        idx = [c.top[k] for t, ks in c.by.items() if t != "1" for k in ks]
        self.types = [t for t in c.by if t != "1"]
        s, vt = np.linalg.svd(allq[idx])[1:]
        self.P = vt[: int((s > 1e-9 * s[0]).sum())]                      # directions (in the basis of Q) that charge a state with Standard Model charge
        # D = 0 as Q^T s = xi lam with the orthonormal charges and xi / |xi| (entries of order one). With the raw integers K, tau (up to 4e6) the solver called
        # systems infeasible that have an exact rational solution.
        self.A, self.b = dt.scaled()

    def eff(self, on):
        """Mask of the fields that are non-zero at some D-flat point inside the support, or None if there is no D-flat point.
        LP: Q^T s = xi lam, s >= 0, lam >= 1, t <= s, t <= 1, maximise sum t (solutions add up, so every field that can be positive reaches t = 1)."""
        from scipy.optimize import linprog

        ids = np.flatnonzero(on)
        n = len(ids)
        if not n:
            return None
        A_eq = np.c_[self.A[:, ids], -self.b, np.zeros((len(self.A), n))]
        A_ub = np.r_[np.c_[-np.eye(n), np.zeros(n), np.eye(n)], np.c_[self.dt.G[:, ids], np.zeros((len(self.dt.G), n + 1))]]
        r = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_ub=A_ub, b_ub=np.zeros(len(A_ub)), A_eq=A_eq, b_eq=np.zeros(len(self.A)), bounds=[(0, None)] * n + [(1, None)] + [(0, 1)] * n, method="highs")
        if r.status != 0:
            return None
        out = np.zeros(len(on), bool)
        out[ids[r.x[n + 1:] > 0.5]] = True
        return out

    def covers(self, eff):
        """Number of directions of P that the charges of eff do not span (0 = no unbroken U(1) acts on a state with Standard Model charge)."""
        if eff is None or not eff.any():
            return len(self.P)
        Qs = self.dt.Q[eff]
        s, vt = np.linalg.svd(Qs)[1:]
        row = vt[: int((s > 1e-9 * s[0]).sum())]
        res = self.P - (self.P @ row.T) @ row
        return int((np.linalg.svd(res)[1] > 1e-8).sum())

    def aligned(self, eff):
        """D = 0 can force N_k = sum of the other lengths for one doublet k (largest slack 0): then all the doublets point along one axis, and after a rotation of the root the point has only the
        upper component of k and the lower ones of the others: a U(1) may stay unbroken that the charges of the support do not show. Returns `covers` for that rotated support, or None if no
        doublet is saturated."""
        from scipy.optimize import linprog

        up, low = np.nonzero(np.asarray(self.lb.d["ops"][0][0]))
        ids = np.flatnonzero(eff)
        g, a = self.dt.G[:, ids], [k for k in range(len(up)) if eff[up[k]] or eff[low[k]]]
        for k in a:
            r = linprog(g[k], A_ub=g, b_ub=np.zeros(len(g)), A_eq=self.A[:, ids], b_eq=self.b, bounds=[(0, None)] * len(ids), method="highs")
            assert r.status in (0, 3), r.message
            if r.status == 0 and -r.fun < 1e-9:
                s = eff.copy()
                for q in a:
                    s[up[q]], s[low[q]] = q == k, q != k
                return self.covers(s)
        return None

    def ok(self, on):
        return self.covers(self.eff(on)) == 0


def search(n, strong, fast, upper=None, seconds=3600, log=None, every_found=None, maximal=True):
    """Every maximal set S of {0..n-1} with the hereditary property `strong` (and `fast` a cheap necessary test of it), restricted to the sets that pass the
    monotone test `upper` (if a set fails it, all its subsets fail). Maximal means: no field can be added keeping `strong`. Backtracking, fields in order;
    a node is dropped when (1) its set is not strong, (2) `upper` fails on everything still possible, (3) an excluded field could be added to everything still
    possible (only if `maximal`; without it every set with the properties is listed, maximal or not, and an empty list is still a proof
    that there is none). Returns (masks, complete, nodes)."""
    t0, nodes, found, done = time.time(), [0], [], [True]

    def go(pos, on, excl):
        nodes[0] += 1
        if time.time() - t0 > seconds:
            done[0] = False
            return
        big = on.copy()
        big[pos:] = True
        if upper is not None and pos < n and not upper(big):
            return
        if maximal:
            for j in excl:
                t = big.copy()
                t[j] = True
                if fast(t) and strong(t):
                    return
        if log and nodes[0] % 2000 == 0:
            print(f"    nodes {nodes[0]}, depth {pos}, on {int(on.sum())}, found {len(found)}, {time.time() - t0:.0f} s", file=log, flush=True)
        if pos == n:
            if upper is None or upper(on):
                found.append(on.copy())
                if every_found:
                    every_found(found)
                if log:
                    print(f"    found {len(found)}: {int(on.sum())} fields, nodes {nodes[0]}, {time.time() - t0:.0f} s", file=log, flush=True)
            return
        t = on.copy()
        t[pos] = True
        if fast(t) and strong(t):
            go(pos + 1, t, excl)
        go(pos + 1, on, [*excl, pos])

    go(0, np.zeros(n, bool), [])
    return found, done[0], nodes[0]


def physical(path, out, seconds=3600, mode="lattice", maximal="any"):
    """Complete list of the maximal strong supports that hold a D-flat point with no unbroken U(1) acting on a state with Standard Model charge.
    mode lattice: strong by the lattice (all orders). mode table: only the table (F = 0 checked by enumeration to degree 10, all 3854 monomials of the rules
    G, S, H, P, N, I, no zero rule used), then each result is tested with the integer programs."""
    lb = Labels(path)
    dt = Dterms(lb)
    ph = Physical(lb, dt)
    x = lb.x.astype(np.int64)
    deg = x.sum(1)
    fast = lambda on: bool(((deg - x[:, on].sum(1)) >= 2).all())  # noqa: E731
    strong = lb.strong if mode == "lattice" else (lambda on: True)
    print(f"mode {mode}; directions that charge a state with Standard Model charge: {len(ph.P)} of {dt.Q.shape[1]}; all 62 fields pass the filter: {ph.ok(np.ones(lb.n, bool))}", flush=True)
    res = {"mode": mode, "directions of the 14 U(1)s that charge a state with Standard Model charge": len(ph.P)}

    def save(found):
        res["rows"] = [[lb.keys[i] for i in np.flatnonzero(on)] for on in found]
        json.dump(res, open(out, "w"), indent=1)

    found, complete, nodes = search(lb.n, strong, fast, ph.ok, float(seconds), sys.stdout, save, maximal=maximal == "maximal")
    res.update({"maximal supports found": len(found), "complete": complete, "nodes": nodes})
    save(found)
    print({k: v for k, v in res.items() if k != "rows"}, flush=True)



def exists(n, strong, ph, seconds=3600, log=None, first=False, start=None):
    """Complete search for sets S with the hereditary property `strong` that pass the monotone physical test, with propagation at every node:
    with `big` = S + undecided, E = eff(big): fields outside E can never be non-zero below this node, so they are dropped (also from S: a subset of a strong
    set is strong and the test only looks at eff); an undecided field without which the test fails on `big` must be in S; an undecided field that cannot be
    added to S is excluded. A node ends when nothing is undecided: then S is strong and passes. Lists every such end (not only maximal sets; an empty list
    is a proof that none exists, if the search is complete). Returns (masks, complete, nodes)."""
    t0, nodes, found, done = time.time(), [0], [], [True]

    def go(S, R):
        nodes[0] += 1
        if time.time() - t0 > seconds or (first and found):
            done[0] = done[0] and bool(first and found)
            return
        if log and nodes[0] % 500 == 0:
            print(f"    nodes {nodes[0]}, on {int(S.sum())}, undecided {int(R.sum())}, found {len(found)}, {time.time() - t0:.0f} s", file=log, flush=True)
        while True:
            big = S | R
            E = ph.eff(big)
            if E is None or ph.covers(E):
                return
            S, R = S & E, R & E
            changed = False
            for i in np.flatnonzero(R):                                  # fields that cannot be added
                t = S.copy()
                t[i] = True
                if not strong(t):
                    R[i] = False
                    changed = True
            if changed:
                continue
            for i in np.flatnonzero(R):                                  # fields that must be in
                t = S | R
                t[i] = False
                if not ph.ok(t):
                    S[i], R[i] = True, False
                    if not strong(S):
                        return
                    changed = True
                    break
            if not changed:
                break
        if not R.any():
            if strong(S) and ph.ok(S):
                found.append(S.copy())
                if log:
                    print(f"    found {len(found)}: {int(S.sum())} fields, nodes {nodes[0]}, {time.time() - t0:.0f} s", file=log, flush=True)
            return
        i = int(np.flatnonzero(R)[0])
        S1, R1 = S.copy(), R.copy()
        S1[i], R1[i] = True, False
        go(S1, R1)
        R2 = R.copy()
        R2[i] = False
        go(S.copy(), R2)

    go(np.zeros(n, bool), np.ones(n, bool) if start is None else start.copy())
    return found, done[0], nodes[0]


def physical2(path, out, seconds=3600, mode="lattice"):
    """`exists` with strong = lattice (all orders), or mode table = only the table rows (F = 0 by enumeration to degree 10)."""
    lb = Labels(path)
    dt = Dterms(lb)
    ph = Physical(lb, dt)
    x = lb.x.astype(np.int64)
    deg = x.sum(1)
    fast = lambda on: bool(((deg - x[:, on].sum(1)) >= 2).all())  # noqa: E731
    strong = (lambda on: fast(on) and lb.strong(on)) if mode == "lattice" else fast
    E0 = ph.eff(np.ones(lb.n, bool))
    print(f"mode {mode}; directions that charge a state with Standard Model charge: {len(ph.P)} of {dt.Q.shape[1]}; fields that can be non-zero at some D-flat point: {int(E0.sum())} of {lb.n}", flush=True)
    found, complete, nodes = exists(lb.n, strong, ph, float(seconds), sys.stdout)
    rows = []
    for on in found:
        e = ph.eff(on)
        rows.append({"fields on": int(on.sum()), "on": [lb.keys[i] for i in np.flatnonzero(on)], "strong (lattice)": lb.strong(on), "non-zero at a D-flat point": int(e.sum())})
    res = {"mode": mode, "directions of the 14 U(1)s that charge a state with Standard Model charge": len(ph.P), "fields that can never be non-zero at a D-flat point (of the 62)": [lb.keys[i] for i in np.flatnonzero(~E0)],
           "supports found (strong, with a D-flat point, no unbroken U(1) acting on a state with Standard Model charge)": len(found), "complete": complete, "nodes": nodes, "rows": rows}
    json.dump(res, open(out, "w"), indent=1)
    print({k: v for k, v in res.items() if k != "rows"}, flush=True)



if __name__ == "__main__":
    a = sys.argv[1:]
    {"control": control, "two": two, "all": every, "physical": physical, "physical2": physical2}[a[0]](*a[1:])
