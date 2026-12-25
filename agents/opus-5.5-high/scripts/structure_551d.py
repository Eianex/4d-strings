# ruff: noqa: E501
"""551D40AD725A, character 39, the degree-7 point confirmed by two codes: what the structure fixes without draws (task 551d-structure).

Table: the one of task 551d-climb (b565_walk.py table data/chosen_551d_class.json 0 T.pkl 10 8 7 6 7 with RULE_I=exact, then b565_top_rule_walk.exact with
data/chosen_551d_quartic.json). W: the draw of the certificate (seed 1, high 1002), used only for WHICH monomials exist; no coefficient of degree >= 5 enters a result.

decisive  X.pkl OUT.json     the 12 single-term F equations of degree 8 and their six monomials; critical fields of every pair type; for every subset of the six
                             monomials taken as non-zero, every set of at most 3 fields (4 for the full set) switched off that leaves no single-term equation,
                             with the generic ranks of the pair masses (matching bound, and 3 control seeds) and the D cone test
orders    X.pkl OUT.json     hypotheses of theorem C, counts of what each rule removes, quasi-homogeneity, positive functional, maximal positive sub-supports
residual  X.pkl OUT.json     residual symmetry of the support (Smith normal form of the labels) and the three levels of exact zeros of every entry
textures  X.pkl OUT.json     leading monomial of every entry, tropical estimate of the singular values, 3 control seeds
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import gzip
import itertools
import json
import sys

import chosen_551d_descent as cd
import chosen_551d_solve as cs
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

DATA = cs.ru.DATA
BEST, TAG = DATA / "chosen_551d_cert_degree7_best.json.gz", "seed 1 start 1 | joint descent"
SEED, HIGH = 1, 1002


def load(path, k=10):
    d, m, p = cs.setup(path, SEED, HIGH, k)
    keys = [str(a) for a in d["keys"]]
    c = json.load(gzip.open(BEST))
    at = {a: i for i, a in enumerate(keys)}
    v = np.zeros(d["n"], complex)
    for f, (a, b) in zip(c["fields"], c["points"][TAG]["v"], strict=True):
        v[at[f["name"]]] = float(a) + 1j * float(b)
    return d, m, p, keys, v


def mono(keys, row):
    return " ".join(keys[i] + (f"^{row[i]}" if row[i] > 1 else "") for i in np.flatnonzero(row))


def blocks(d):
    """{name: (tensor, rows, columns)} of the pair-mass blocks: Q, d odd (holds the three light d), d even, the Higgs block, the lepton block, e, W3, octet."""
    ph, r, co = d["phase"], {t: np.array(q) for t, q in d["rows"].items()}, {t: np.array(q) for t, q in d["cols"].items()}
    a = lambda z: np.flatnonzero(z)  # noqa: E731
    return {"Q": ("MQ", a(r["Q"] > -1), a(co["Q"] > -1)), "d odd": ("Md", a(r["d"] == ph["d"]), a(co["d"] == ph["d"])), "d even": ("Md", a(r["d"] != ph["d"]), a(co["d"] != ph["d"])),
            "Higgs": ("ML", a(r["L"] == ph["Hu"]), a(co["L"] == ph["Hd"])), "L": ("ML", a(r["L"] != ph["Hu"]), a(co["L"] == ph["L"])), "e": ("Me", a(r["e"] > -1), a(co["e"] > -1)),
            "W3": ("MW3", np.arange(1), np.arange(1)), "octet": ("Moctet", np.arange(1), np.arange(1))}


class Masses:
    """Entries of the pair-mass tensors by number of vevs; generic ranks on a support without and with numbers."""

    def __init__(self, d):
        self.d, self.n, self.bl = d, d["n"], blocks(d)
        self.rows = {}
        for t in {b[0] for b in self.bl.values()}:
            k = np.flatnonzero(d["ten"] == d["names"].index(t))
            pos = d["pos"][k]
            x = np.zeros((len(k), self.n + 1), np.int8)
            np.add.at(x, (np.arange(len(k))[:, None], pos), 1)
            self.rows[t] = (np.array(np.unravel_index(d["ent"][k], d["shape"][t])).T, x[:, : self.n], (pos < self.n).sum(1))

    def pattern(self, name, on, kmax):
        t, rr, cc = self.bl[name]
        e, x, deg = self.rows[t]
        ok = (deg <= kmax) & (x[:, ~on].sum(1) == 0)
        a = np.zeros(self.d["shape"][t][:2], bool)
        a[e[ok, 0], e[ok, 1]] = True
        return a[np.ix_(rr, cc)], ok

    def bound(self, name, on, kmax):
        """Largest matching of the allowed entries: the generic rank cannot be larger, with any coefficients."""
        a, _ = self.pattern(name, on, kmax)
        if not a.any():
            return 0
        return int((maximum_bipartite_matching(csr_matrix(a.astype(int)), perm_type="column") >= 0).sum())

    def rank(self, name, on, kmax, seeds=(11, 12, 13)):
        """Rank with random vevs on the support and random coefficients (controls): it must be the same for the three seeds."""
        t, rr, cc = self.bl[name]
        e, x, deg = self.rows[t]
        ok = (deg <= kmax) & (x[:, ~on].sum(1) == 0)
        out = []
        for s in seeds:
            rng = np.random.default_rng(s)
            v = np.where(on, rng.uniform(0.5, 1.5, self.n) * np.exp(2j * np.pi * rng.random(self.n)), 0)
            c = rng.uniform(0.5, 1.5, len(e)) * np.exp(2j * np.pi * rng.random(len(e)))
            w = c[ok] * np.prod(np.where(x[ok] > 0, v[None, :] ** x[ok], 1), 1)
            a = np.zeros(self.d["shape"][t][:2], complex)
            np.add.at(a, (e[ok, 0], e[ok, 1]), w)
            a = a[np.ix_(rr, cc)]
            out.append(int(np.linalg.matrix_rank(a, 1e-9 * max(np.abs(a).max(), 1e-300))) if a.size and np.abs(a).max() > 0 else 0)
        assert len(set(out)) == 1, (name, out)
        return out[0]


def cone(d, on, top=0.36):
    """(D-flat point exists with every field of the support on and |v|^2 <= top, U(1) rank, least |v|^2 of the best point)."""
    ids = np.flatnonzero(on)
    q = d["Q"][ids]
    rank = int(np.linalg.matrix_rank(q, 1e-8))
    n = len(ids)
    r = linprog(np.r_[np.zeros(n), -1.0], A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), A_eq=np.c_[q.T, np.zeros(q.shape[1])], b_eq=d["xi"], bounds=[(0, top)] * n + [(None, None)], method="highs")
    return bool(r.status == 0 and r.x[-1] > 1e-9), rank, float(r.x[-1]) if r.status == 0 else None


def fterm(v, on, row, i):
    """|d(monomial)/d(field i)| at the point with coefficient 1 (fields that are off count as 1: the term is linear in them)."""
    e = row.copy()
    e[i] -= 1
    return float(row[i] * np.prod(np.where(on, np.abs(v), 1.0) ** e))


def root_groups(d, on):
    """The two identities of the hidden root among the F equations: sum over doublets of (component that is on) x F(partner that is off) = 0, one for each
    direction of the root. Returns the two lists of off partners."""
    op = d["ops"][0][0]
    up, low = np.nonzero(op)                                             # the root takes `low` to `up`
    return [[int(a) for a, b in zip(up, low, strict=True) if on[b] and not on[a]], [int(b) for a, b in zip(up, low, strict=True) if on[a] and not on[b]]]


def torus(x, on, d=None, keys=None, n_gauge=14, seed=5):
    """Necessary condition for a zero of F with EVERY field of the support non-zero and coefficients generic term by term (own argument, see the report):
    after dividing each equation by one of its terms it is a Laurent polynomial whose exponents span a subspace L_j of the gauge-neutral exponent vectors; a set J of
    equations whose subspaces together span fewer than |J| dimensions is |J| generic equations in fewer unknowns and has no solution. By Rado's condition this is the
    same as: one random vector from each L_j, are they independent? Equations of the fields that are on are not independent (gauge identities): they are equivalent to
    sum_J c_J J n(J) = 0 over the monomials J with every field on, i.e. rank{n(J)} equations, each with the subspace of the differences n(J) - n(J').
    The hidden root ties the equations of the off partners of the doublets that are on (root_groups): one equation of each tied group is implied by the others, so
    the test is made for every choice of the equation left out and must pass for all of them.
    `passes` False is an exact obstruction for generic coefficients; True proves nothing."""
    rng, n = np.random.default_rng(seed), x.shape[1]
    out = x[:, ~on].sum(1)
    full = x[out == 0]
    rho = int(np.linalg.matrix_rank(full.astype(float))) if len(full) else 0
    von, single = [], 0
    if len(full):
        dif = (full[1:] - full[0]).astype(float)
        for _ in range(rho):
            von.append(rng.normal(size=len(dif)) @ dif if len(dif) else np.zeros(n))
        if len(full) == rho:
            single += rho
    lin = np.flatnonzero(out == 1)
    which = np.argmax(x[lin] * ~on, 1)
    eqs = {}
    for i in np.unique(which):
        t = x[lin[(which == i) & (x[lin, i] == 1)]].astype(float)
        if len(t):
            eqs[int(i)] = t
    single += sum(len(t) == 1 for t in eqs.values())
    groups = [[i for i in g if i in eqs] for g in (root_groups(d, on) if d is not None else [])]
    groups = [g for g in groups if len(g) >= 2]
    worst = None
    for leave in itertools.product(*groups) if groups else [()]:
        use = [i for i in eqs if i not in leave]
        vec = list(von)
        for i in use:
            dif = eqs[i][1:] - eqs[i][0]
            vec.append(rng.normal(size=len(dif)) @ dif if len(dif) else np.zeros(n))
        rank = int(np.linalg.matrix_rank(np.array(vec), 1e-9)) if vec else 0
        row = (len(vec) - rank, len(vec), rank, leave, use)
        if worst is None or row[0] > worst[0]:
            worst = row
    deficit, neq, rank, leave, use = worst
    res = {"monomials with every field on": len(full), "independent equations of the fields that are on": rho, "equations of fields that are off, with a term": len(eqs),
           "terms in them": sorted(len(t) for t in eqs.values()), "single-term equations": int(single), "equations tied by the hidden root (groups)": [len(g) for g in groups],
           "independent equations": neq, "independent directions they can use (Rado rank)": rank, "passes": bool(deficit == 0),
           "free complex directions left if it passes (fields on - gauge - equations)": int(on.sum()) - n_gauge - neq}
    if deficit and keys is not None:                                     # a smallest set of equations of off fields that is already short of directions
        cur = list(use)

        def short(sub):
            vec = list(von)
            for i in sub:
                dif = eqs[i][1:] - eqs[i][0]
                vec.append(rng.normal(size=len(dif)) @ dif if len(dif) else np.zeros(n))
            return len(vec) - (int(np.linalg.matrix_rank(np.array(vec), 1e-9)) if vec else 0)

        for i in list(cur):
            trial = [j for j in cur if j != i]
            if short(trial) > 0:
                cur = trial
        res["a minimal set of off-field equations short of directions (with the on-field ones)"] = {keys[i]: [mono(keys, t.astype(int)) for t in eqs[i]][:6] for i in cur}
    return res


def clean_sets(x, on0, size):
    """Every set of at most `size` fields of the support switched off after which no F equation has a single term (rows x)."""
    ids, out = np.flatnonzero(on0), []
    for r in range(size + 1):
        for f in itertools.combinations(ids.tolist(), r):
            if any(set(g) <= set(f) for g in out):
                continue                                                 # only the minimal ones (a superset of a clean set is listed through its subset)
            on = on0.copy()
            on[list(f)] = False
            if not cd.singles(x, on):
                out.append(f)
    return out


def decisive(path, out):
    d, m, p, keys, v = load(path)
    on0, xall = v != 0, np.asarray(m.x)
    x8 = xall[xall.sum(1) <= 8]
    ms, bl = Masses(d), blocks(d)
    sg = cd.singles(x8, on0)
    six = sorted({j for _, j in sg}, key=lambda j: (int(x8[j, ~on0].sum()), mono(keys, x8[j])))
    label = dict(zip(six, "ABCDEF", strict=True))
    res = {"point": TAG, "fields on": {keys[i]: float(abs(v[i])) for i in np.argsort(-np.abs(v)) if on0[i]}, "fields off": [keys[i] for i in np.flatnonzero(~on0)],
           "W monomials by degree 3 to 10": np.bincount(xall.sum(1))[3:].tolist(),
           "the six monomials": {label[j]: {"monomial": mono(keys, x8[j]), "single-term equations of": [keys[i] for i, jj in sg if jj == j], "value at the point": float(np.prod(np.abs(v[on0]) ** x8[j, on0])) if not x8[j, ~on0].any() else None,
                                            "size of the F term at the point": max(fterm(v, on0, x8[j], i) for i, jj in sg if jj == j)} for j in six}}
    print("single-term equations", len(sg), "monomials", len(six), flush=True)
    for j in six:
        print("  ", label[j], res["the six monomials"][label[j]], flush=True)
    # ranks of the full support and critical fields
    names = list(bl)
    full = {nm: {str(k): [ms.bound(nm, on0, k), ms.rank(nm, on0, k)] for k in (5, 6, 8)} for nm in names}
    res["generic rank on the 38 fields: block -> vevs allowed -> [matching bound, rank with numbers]"] = full
    res["torus test of the 38 fields at degree 7, 8, 9, 10"] = [torus(xall[xall.sum(1) <= k], on0, d, keys) for k in (7, 8, 9, 10)]
    print("torus test of the 38", res["torus test of the 38 fields at degree 7, 8, 9, 10"], flush=True)
    res["block sizes"] = {nm: [len(bl[nm][1]), len(bl[nm][2])] for nm in names}
    print("ranks", full, flush=True)
    crit = {}
    for nm in names:
        for k in (6, 8):
            crit[f"{nm}, up to {k} vevs"] = [keys[i] for i in np.flatnonzero(on0) if ms.rank(nm, on0 & (np.arange(d["n"]) != i), k) < full[nm][str(k)][1]]
    res["critical fields (switching the field off lowers the generic rank)"] = crit
    for a, b in crit.items():
        print("critical", a, b, flush=True)
    quark = ("Q", "d odd", "d even")

    def judge(f):
        on = on0.copy()
        on[list(f)] = False
        flat, rank, least = cone(d, on)
        rk = {nm: [ms.rank(nm, on, 6), ms.rank(nm, on, 8)] for nm in names}
        lost6 = [nm for nm in names if rk[nm][0] < full[nm]["6"][1]]
        lost8 = [nm for nm in names if rk[nm][1] < full[nm]["8"][1]]
        return {"off": [keys[i] for i in f], "torus test at degree 8, 9, 10": [torus(xall[xall.sum(1) <= k], on, d, keys) for k in (8, 9, 10)], "D cone": flat, "U(1) rank": rank, "blocks that lose rank, up to 6 vevs": lost6, "up to 8 vevs": lost8,
                "keeps the quark pairs (6 vevs)": not set(lost6) & set(quark), "keeps the quark pairs (8 vevs)": not set(lost8) & set(quark), "keeps every pair (8 vevs)": not [z for z in lost8 if z != "Higgs"]}

    table, memo = {}, {}
    for r in range(1, 7):
        for t in itertools.combinations(six, r):
            x = x8[[j for j in range(len(x8)) if j not in six or j in t]]
            size = 4 if r == 6 else 3
            sets = clean_sets(x, on0, size)
            rows = []
            for f in sets:
                if f not in memo:
                    memo[f] = judge(f)
                rows.append(memo[f])
            ok = [z for z in rows if z["D cone"] and z["U(1) rank"] == 14]
            name = "".join(label[j] for j in t)
            table[name] = {"largest size searched": size, "minimal clean sets": len(sets), "by size": np.bincount([len(f) for f in sets], minlength=size + 1).tolist(), "with D cone and rank 14": len(ok),
                           "of those, keep the quark pairs up to 6 vevs": sum(z["keeps the quark pairs (6 vevs)"] for z in ok), "up to 8 vevs": sum(z["keeps the quark pairs (8 vevs)"] for z in ok),
                           "keep every pair up to 8 vevs": sum(z["keeps every pair (8 vevs)"] for z in ok),
                           "examples that keep the quark pairs (8 vevs)": [z for z in ok if z["keeps the quark pairs (8 vevs)"]][:6], "sets": rows if r in (1, 6) else None}
            print(name, {k: w for k, w in table[name].items() if k not in ("sets", "examples that keep the quark pairs (8 vevs)")}, flush=True)
            json.dump(res | {"subsets of the six taken as non-zero": table}, open(out, "w"), indent=1)
    res["subsets of the six taken as non-zero"] = table
    forced = [k for k, z in table.items() if z["up to 8 vevs"] == 0]
    res["subsets that force the loss of a quark pair (no clean set of the size searched keeps Q and d, up to 8 vevs)"] = forced
    res["smallest of them"] = [k for k in forced if len(k) == min(map(len, forced))] if forced else []
    print("forced", forced, flush=True)
    json.dump(res, open(out, "w"), indent=1)


class Rules:
    """The rules G, S, H, P of a2cubed_51_check_rules.Content.allowed written as one integer program in the numbers of vevs (rules N and I are not of this kind).
    A product of matter fields O times vevs^n is allowed by G, S, H, P iff there are integers m_i >= 0, a_is >= 0, s0, s1 with
      sum n q + q_O = 0;  sum n n0 + n0_O = 6 s0;  sum n n1 + n1_O = 3 s1;  sum n r_i + r_O,i = 6 (m_i + w);  sum n pr + pr_O + sum a_is e_is = 0;  sum_s a_is = m_i,
    with w = 1 for a term of W (w = 0 compares two fields). `lattice`: n, m, a of any sign: the same question for the symmetry that the vevs leave (negative powers
    allowed); then a term can be forbidden by a symmetry only if this fails."""

    def __init__(self, c, ids, top=40):
        from scipy.optimize import Bounds, LinearConstraint, milp

        self.milp, self.B, self.LC = milp, Bounds, LinearConstraint
        self.c, self.ids, self.top = c, np.asarray(ids), top
        steps = [sorted({e for e, _ in p}) for p in c.steps]
        self.ns = [len(p) for p in steps]
        n, na = len(ids), sum(self.ns)
        self.nv = n + 3 + na + 2
        rows = []
        q = c.q[ids].T.astype(float) / 24                                # 22 rows
        rows += [np.r_[r, np.zeros(3 + na + 2)] for r in q]
        z = np.zeros(self.nv)
        for j, mod in enumerate((6, 3)):
            r = z.copy()
            r[:n], r[n + 3 + na + j] = c.n[ids, j], -mod
            rows.append(r)
        for i in range(3):
            r = z.copy()
            r[:n], r[n + i] = c.r[ids, i], -6
            rows.append(r)
        off = np.cumsum([0, *self.ns])
        for k in range(6):
            r = z.copy()
            r[:n] = c.pr[ids, k]
            for i in range(3):
                for t, e in enumerate(steps[i]):
                    r[n + 3 + off[i] + t] = e[k]
            rows.append(r)
        for i in range(3):
            r = z.copy()
            r[n + 3 + off[i]: n + 3 + off[i + 1]], r[n + i] = 1, -1
            rows.append(r)
        self.A, self.n = np.array(rows), n

    def rhs(self, plus, minus=(), w=1):
        c = self.c
        f = lambda t: (c.__dict__[t][list(plus)].sum(0) - c.__dict__[t][list(minus)].sum(0)).astype(float)  # noqa: E731
        return -np.r_[f("q") / 24, f("n"), f("r") - 6 * w, f("pr"), np.zeros(3)]

    def solve(self, plus, minus=(), w=1, lattice=False, on=None):
        """(least number of vevs or None, exponents)."""
        n, top = self.n, self.top
        lo = np.r_[np.full(n, -top if lattice else 0), np.full(self.nv - n - 2, -6 * top if lattice else 0), np.full(2, -40 * top)].astype(float)
        hi = np.r_[np.full(n, top), np.full(self.nv - n - 2, 6 * top), np.full(2, 40 * top)].astype(float)
        if on is not None:
            lo[:n], hi[:n] = np.where(on, lo[:n], 0), np.where(on, hi[:n], 0)
        b = self.rhs(plus, minus, w)
        cost = np.r_[np.zeros(n) if lattice else np.ones(n), np.zeros(self.nv - n)]
        r = self.milp(cost, constraints=self.LC(self.A, b, b), integrality=np.ones(self.nv), bounds=self.B(lo, hi))
        if r.status != 0 or r.x is None:
            return None, None
        x = np.round(r.x[:n]).astype(int)
        assert np.abs(self.A @ np.round(r.x) - b).max() < 1e-6
        return int(np.abs(x).sum()), x


def content(d):
    import b565_top_rule_walk as tw
    import b565_walk as bk

    c = bk.ce.pr.Vac(d["key"]).ru
    return c, tw


def entries(d, c, tw, name):
    """Component numbers of the matter legs of every entry of a tensor."""
    lg = tw.legs_of(d, c, name)
    return lg, list(itertools.product(*[range(len(a)) for a in lg]))


def residual(path, out):
    d, m, p, keys, v = load(path)
    c, tw = content(d)
    on, ids, n = v != 0, d["ids"], d["n"]
    ru_ = Rules(c, ids)
    xall = np.asarray(m.x)
    # control of the integer program: every monomial of W of the table passes it; the support has no W monomial of G, S, H, P type with every field on below degree 8
    bad = 0
    for row in xall[xall.sum(1) <= 6]:
        b = ru_.rhs([], [], 1) - ru_.A[:, :n] @ row
        r = ru_.milp(np.zeros(ru_.nv - n), constraints=ru_.LC(ru_.A[:, n:], b, b), integrality=np.ones(ru_.nv - n), bounds=ru_.B(np.r_[np.zeros(ru_.nv - n - 2), -1e4, -1e4], np.full(ru_.nv - n, 1e4)))
        bad += r.status != 0
    k0, x0 = ru_.solve([], [], 1, on=on)
    res = {"control: W monomials of degree <= 6 of the table rejected by the integer program (must be 0)": int(bad), "W monomials of degree <= 6 tried": int((xall.sum(1) <= 6).sum()),
           "least degree of a term of W with every field on, by the rules G, S, H, P alone": k0, "that monomial": mono(keys, x0) if x0 is not None else None,
           "least degree in the table (all rules)": int(xall[xall[:, ~on].sum(1) == 0].sum(1).min())}
    print(res, flush=True)
    # 1. classes of the fields under the symmetry left by the 38 vevs
    kinds = {t: [c.top[k] if t == "1" else c.comp(k, *W0[t]) for k in c.by[t]] for t in W0 if c.by.get(t)}
    par = d["parity"]
    cls = {}
    for t, comps in kinds.items():
        reps, lab = [], []
        for i in comps:
            for a, j in enumerate(reps):
                if ru_.solve([i], [j], 0, True, on)[0] is not None:
                    lab.append(a)
                    break
            else:
                reps.append(i)
                lab.append(len(reps) - 1)
        cls[t] = lab
        print("classes", t, len(comps), "fields,", len(reps), "classes", np.bincount(lab).tolist(), flush=True)
    res["classes under the residual symmetry (fields of one type are in one class if they differ by a monomial of the vevs, negative powers allowed)"] = {
        t: {"fields": [f"{k}" for k in c.by[t]], "matter parity": [int(par[k]) for k in c.by[t]], "class": cls[t], "classes": int(max(cls[t]) + 1)} for t in kinds}
    # neutral fields: is the field in the trivial class (then a term linear in it can appear), and the order of its class
    neu = {}
    for k in c.by["1"]:
        i = c.top[k]
        triv = ru_.solve([i], [], 1, True, on)[0] is not None            # W-type term linear in the field, any sign of the powers
        hol, xx = ru_.solve([i], [], 1, False, on)
        neu[f"{k}"] = {"matter parity": int(par[k]), "on": bool(str(k) in keys and on[keys.index(str(k))]), "linear term allowed by the residual symmetry": bool(triv), "least number of vevs of a linear term by G, S, H, P": hol}
    res["neutral fields"] = neu
    off_even = [k for k in neu if not neu[k]["on"] and neu[k]["matter parity"] == 0]
    print("even neutral fields that are off:", len(off_even), "with a linear term allowed by the symmetry:", sum(neu[k]["linear term allowed by the residual symmetry"] for k in off_even),
          "by G, S, H, P with non-negative powers:", sum(neu[k]["least number of vevs of a linear term by G, S, H, P"] is not None for k in off_even), flush=True)
    json.dump(res, open(out, "w"), indent=1)
    # 2. every entry: residual symmetry, holomorphy, least number of vevs by G, S, H, P, least in the table
    res["entries"] = {}
    for name in ("MQ", "Md", "Me", "ML", "MW3", "Moctet", "yu", "yd", "ye", "yn", "MN"):
        lg, ent = entries(d, c, tw, name)
        k = np.flatnonzero(d["ten"] == d["names"].index(name))
        pos = d["pos"][k]
        okrow = np.array([all(a == n or on[a] for a in r) for r in pos.tolist()])
        deg = (pos < n).sum(1)
        least = {}
        for e, g, o in zip(d["ent"][k], deg, okrow, strict=True):
            if o:
                least[int(e)] = min(least.get(int(e), 99), int(g))
        rows, count = [], {"forbidden by the residual symmetry": 0, "forbidden by G, S, H, P with non-negative powers (holomorphy)": 0, "allowed by G, S, H, P, absent from the table": 0, "in the table": 0}
        sym = name == "MN"
        for flat, e in enumerate(ent):
            if sym and e[0] > e[1]:
                continue
            comp = [lg[a][b] for a, b in enumerate(e)]
            tab = least.get(flat)
            lat = ru_.solve(comp, [], 1, True, on)[0] is not None
            hol = ru_.solve(comp, [], 1, False, on)[0] if lat else None
            kind = "in the table" if tab is not None else "forbidden by the residual symmetry" if not lat else "forbidden by G, S, H, P with non-negative powers (holomorphy)" if hol is None else "allowed by G, S, H, P, absent from the table"
            assert tab is None or (hol is not None and hol <= tab), (name, e, hol, tab)
            count[kind] += 1
            rows.append([list(map(int, e)), kind, hol, tab])
        res["entries"][name] = {"shape": list(d["shape"][name]), "largest number of vevs in the table": int(deg.max()), "counts": count, "rows [entry, kind, least vevs by G S H P, least vevs in the table]": rows}
        print(name, d["shape"][name], count, flush=True)
        json.dump(res, open(out, "w"), indent=1)


W0 = {"Q": (0, 1, 1), "u": (0, -1, 0), "d": (0, -1, 0), "db": (0, 1, 0), "Qb": (0, -1, -1), "L": (0, 0, -1), "H": (0, 0, 1), "e": (0, 0, 0), "eb": (0, 0, 0), "1": (0, 0, 0)}


def ties(d, m, x, keys, j, control):
    """Monomials tied to row j of x by the hidden root (same connected block under the root) and the ratios of their coefficients in two draws."""
    op = d["ops"][0][0]
    up, low = np.nonzero(op)
    pair = {int(b): int(a) for a, b in zip(up, low, strict=True)} | {int(a): int(b) for a, b in zip(up, low, strict=True)}
    at = {tuple(r): i for i, r in enumerate(x.tolist())}
    seen, todo = {j}, [j]
    while todo:
        r = x[todo.pop()]
        for f in np.flatnonzero(r):
            if int(f) in pair:
                t = r.copy()
                t[f] -= 1
                t[pair[int(f)]] += 1
                k = at.get(tuple(t.tolist()))
                if k is not None and k not in seen:
                    seen.add(k)
                    todo.append(k)
    out = []
    for k in sorted(seen - {j}):
        r1, r2 = m.c[k] / m.c[j], control[k] / control[j]
        out.append({"monomial": mono(keys, x[k]), "coefficient / coefficient of the monomial": [round(float(r1.real), 6), round(float(r1.imag), 6)], "same ratio in a second draw (then it is fixed by the hidden root)": bool(abs(r1 - r2) < 1e-9)})
    return out


def coeffs(path, fields, out, seconds=900):
    """The six monomials (and every W monomial with all fields on up to degree 9, and the terms of the two competing equations): fields, margins of the rules, ties, zero rules."""
    import signal

    import b565_descent_zeros as bz
    import e16b_couplings_zeros as ez
    import twist_phase as tp
    import twist_phase_zeros as tz

    d, m, p, keys, v = load(path)
    c, tw = content(d)
    on, ids, n = v != 0, d["ids"], d["n"]
    xall = np.asarray(m.x)
    c1 = m.c.copy()
    m2 = cs.setup(path, 2, 2002, 10)[1]                                   # control draw, only to see which ratios are fixed by the hidden root
    assert np.array_equal(np.asarray(m2.x), xall)
    x8 = xall[xall.sum(1) <= 8]
    sg = cd.singles(x8, on)
    six = sorted({j for _, j in sg}, key=lambda j: (int(x8[j, ~on].sum()), mono(keys, x8[j])))
    rows = {lab: xall[np.flatnonzero((xall == x8[j]).all(1))[0]] for lab, j in zip("ABCDEF", six, strict=True)}
    x9 = xall[(xall.sum(1) == 9) & (xall[:, ~on].sum(1) == 0)]
    for k, r in enumerate(x9):
        rows[f"degree 9, all on, {k}"] = r
    for nm in ("(0, 5) (69, 0) (112, 0)", "(0, 5) (56, 0) (69, 0) (123, 0) (131, 0)", "(1, 0) (70, 1) (112, 0)", "(1, 0) (56, 0) (70, 1) (123, 0) (131, 0)"):
        hit = [r for r in xall if mono(keys, r) == nm]
        if hit:
            rows["competing: " + nm] = hit[0]
    amp, at, osc = bz.amplitude(fields)
    al = amp.al
    cl, lev = ez.Closure(amp), tz.Levels(tp.Form(amp), cut=10.0, most=60)
    signal.signal(signal.SIGALRM, bz._late)
    info = {keys[a]: {"sector (theta power mod 6, second label mod 3)": c.n[ids[a]].tolist(), "r": c.r[ids[a]].tolist(), "twist field (N-odd sector)": bool(al.tw[at[int(ids[a])]]) if int(ids[a]) in at else None,
                      "oscillator state": int(ids[a]) in osc, "|vev|": float(abs(v[a])), "hidden doublet": bool(d["ops"][0][0][a].any() or d["ops"][0][0][:, a].any())} for a in range(n)}
    res, t0 = {"fields": info, "monomials": {}}, __import__("time").time()
    for lab, r in rows.items():
        q = [int(ids[a]) for a in np.repeat(np.arange(n), r)]
        j = np.flatnonzero((xall == r).all(1))[0]
        mm = (c.r[q].sum(0) - 6) // 6
        nt = sum(bool(al.tw[at[i]]) for i in q if i in at)
        why = c.allowed(q, why=True)
        if set(q) & osc:
            z = "oscillator state: no rule"
        elif __import__("time").time() - t0 > float(seconds):
            z = "not tried (time)"
        else:
            idx = tuple(sorted(at[i] for i in q))
            signal.alarm(120)
            try:
                if nt <= 2:
                    z = "zero by the picture rule" if cl.zero(idx) else "not zero by the rule (some assignment closes)"
                elif nt == 4:
                    zz = lev.zero(idx)
                    z = "zero by the level sums" if zz[0] else "not zero by the rule"
                else:
                    z = f"{nt} twist fields: no rule exists"
            except bz.Late:
                z = "over 120 s"
            except AssertionError:
                z = "rule fails (assertion)"
            signal.alarm(0)
        res["monomials"][lab] = {"monomial": mono(keys, r), "degree": int(r.sum()), "twist fields": int(nt), "sectors": [c.n[i].tolist() for i in q], "m (picture changes per plane)": mm.tolist(), "passes all rules of the table": why == "",
                                 "tied by the hidden root to": ties(d, m, xall, keys, j, m2.c), "zero rule": z, "coefficient in the draw of the point (not a result)": [round(float(c1[j].real), 4), round(float(c1[j].imag), 4)],
                                 "exact value known": bool(r.sum() <= 4)}
        print(lab, res["monomials"][lab]["monomial"], "| twist", nt, "| m", mm.tolist(), "| ties", len(res["monomials"][lab]["tied by the hidden root to"]), "|", z, f"| {__import__('time').time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"), indent=1)


def positive(q, on):
    """A linear functional that is >= 1 on the charges of every field of the support, or None: with one, no gauge-invariant monomial has every field on, at any degree."""
    ids = np.flatnonzero(on)
    r = linprog(np.zeros(q.shape[1]), A_ub=-q[ids], b_ub=-np.ones(len(ids)), bounds=[(None, None)] * q.shape[1], method="highs")
    return r.x if r.status == 0 else None


def orders(path, out, most=200):
    from scipy.optimize import Bounds, LinearConstraint, milp

    d, m, p, keys, v = load(path)
    c, tw = content(d)
    on0, ids, n = v != 0, d["ids"], d["n"]
    xall = np.asarray(m.x)
    ms, bl = Masses(d), blocks(d)
    names = list(bl)
    res = {}
    # (a) hypotheses of theorem C
    op = d["ops"][0][0]
    up, low = np.nonzero(op)
    dbl = sorted(set(up.tolist()) | set(low.tolist()))
    res["group on the 62 fields"] = {"U(1) rank": int(np.linalg.matrix_rank(d["Q"], 1e-8)), "hidden roots that act": len(d["ops"]), "doublets": [[keys[b], keys[a]] for a, b in zip(up, low, strict=True)], "singlets": n - len(dbl),
                                     "fields in a larger multiplet of that root": int(((np.abs(op) > 0).sum(0) + (np.abs(op) > 0).sum(1) > 1).sum()),
                                     "doublets with a component on": [[keys[b], bool(on0[b]), keys[a], bool(on0[a])] for a, b in zip(up, low, strict=True) if on0[a] or on0[b]]}
    print(res["group on the 62 fields"], flush=True)
    # (a') what each rule removes among the gauge-invariant monomials of the 62 fields
    f = cs.ru.Finder(c, ids, 4)
    count = {}
    for k in range(3, 8):
        a, b = k // 2, k - k // 2
        with np.errstate(over="ignore"):
            want = -f.lev[a][0]
        hb, tb = f.lev[b]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        seen, cnt = set(), {}
        for i in np.flatnonzero(hi > lo):
            x = f.ids[f.lev[a][1][i]].tolist()
            for j in range(lo[i], hi[i]):
                t = tuple(sorted(x + f.ids[tb[j]].tolist()))
                if t in seen:
                    continue
                seen.add(t)
                why = c.allowed(t, why=True)
                if why == "G":
                    continue                                             # a clash of the hash, not a gauge invariant
                if why == "H":
                    mm = c.r[list(t)].sum(0) - 6
                    why = "H, r not 0 mod 6 (a character)" if (mm % 6).any() else "H, some m < 0 (not a character)"
                key = {"": "allowed", "S": "S (a character)", "P": "P (reach of the picture-changing roots)", "N": "N (images of the N-odd parts)", "I": "I (hidden invariance beyond the weights)"}.get(why, why)
                cnt[key] = cnt.get(key, 0) + 1
            if len(seen) > 3_000_000:
                cnt["stopped"] = True
                break
        count[str(k)] = cnt
        print("degree", k, cnt, flush=True)
        if cnt.get("stopped"):
            break
    res["gauge-invariant monomials of the 62 fields by degree: allowed, or the first rule that removes them (order S, H, P, N, I)"] = count
    # (b) quasi-homogeneity
    qh = {}
    for k in range(4, 11):
        x = xall[xall.sum(1) <= k].astype(float)
        w = np.linalg.lstsq(x, np.ones(len(x)), rcond=None)[0]
        qh[str(k)] = float(np.abs(x @ w - 1).max())
    res["quasi-homogeneity: largest |sum w n - 1| over the W monomials up to the degree (0 means weights exist, then dW = 0 gives W = 0)"] = qh
    print("quasi-homogeneous", qh, flush=True)
    # (c) positive functional and the least degree of a W-type monomial with every field on (rules G, S, H, P)
    q = d["charges"].astype(float) / 24
    ru_ = Rules(c, ids)

    def describe(on):
        flat, rank, _ = cone(d, on)
        k0, x0 = ru_.solve([], [], 1, on=on)
        rk = {nm: ms.rank(nm, on, 8) for nm in names}
        full = {nm: ms.rank(nm, on0, 8) for nm in names}
        return {"fields on": int(on.sum()), "off (of the 38)": [keys[i] for i in np.flatnonzero(on0 & ~on)], "positive functional": positive(q, on) is not None,
                "least degree of a monomial of W type (G, S, H, P) with every field on, exponents <= 40": k0, "that monomial": mono(keys, x0) if x0 is not None else None,
                "D cone": flat, "U(1) rank": rank, "blocks that lose rank (up to 8 vevs)": [nm for nm in names if rk[nm] < full[nm]],
                "torus test at degree 8, 9, 10: [passes, independent equations, Rado rank, single-term]": [[z["passes"], z["independent equations"], z["independent directions they can use (Rado rank)"], z["single-term equations"]] for z in (torus(xall[xall.sum(1) <= k], on, d) for k in (8, 9, 10))]}

    res["the 38 fields"] = describe(on0)
    print("the 38", res["the 38 fields"], flush=True)
    # (d) maximal sub-supports of the 38 with a positive functional
    idx = np.flatnonzero(on0)
    ns, nq, big, bnd = len(idx), q.shape[1], 1 + 50 * np.abs(q[idx]).sum(1).max(), 50.0
    A = [np.c_[q[idx], -big * np.eye(ns)]]
    lb, ub = [np.full(ns, 1 - big)], [np.full(ns, np.inf)]
    found = []
    while len(found) < int(most):
        r = milp(np.r_[np.zeros(nq), -np.ones(ns)], constraints=LinearConstraint(np.vstack(A), np.concatenate(lb), np.concatenate(ub)), integrality=np.r_[np.zeros(nq), np.ones(ns)],
                 bounds=Bounds(np.r_[np.full(nq, -bnd), np.zeros(ns)], np.r_[np.full(nq, bnd), np.ones(ns)]))
        if r.status != 0 or r.x is None:
            break
        z = np.round(r.x[nq:]).astype(bool)
        on = np.zeros(n, bool)
        on[idx[z]] = True
        assert positive(q, on) is not None
        for i in idx[~z]:                                                # maximal: no field of the 38 can be added
            t = on.copy()
            t[i] = True
            assert positive(q, t) is None, "not maximal"
        found.append(on)
        A.append(np.r_[np.zeros(nq), (~z).astype(float)][None])
        lb.append(np.ones(1))
        ub.append(np.full(1, np.inf))
        if len(found) % 20 == 0:
            print("maximal positive sub-supports so far", len(found), flush=True)
    rows = [describe(on) for on in found]
    res["maximal sub-supports of the 38 with a positive functional"] = {"number": len(rows), "complete (the search ended by itself; functionals bounded by 50)": len(rows) < int(most), "sizes": sorted({z["fields on"] for z in rows}),
                                                                        "with D cone and rank 14": sum(z["D cone"] and z["U(1) rank"] == 14 for z in rows),
                                                                        "of those, losing no pair": sum(z["D cone"] and z["U(1) rank"] == 14 and not [b for b in z["blocks that lose rank (up to 8 vevs)"] if b != "Higgs"] for z in rows),
                                                                        "of those, keeping Q and d": sum(z["D cone"] and z["U(1) rank"] == 14 and not {"Q", "d odd", "d even"} & set(z["blocks that lose rank (up to 8 vevs)"]) for z in rows), "rows": rows}
    print({k: w for k, w in res["maximal sub-supports of the 38 with a positive functional"].items() if k != "rows"}, flush=True)
    for z in rows[:40]:
        print("   ", z["fields on"], z["off (of the 38)"], "cone", z["D cone"], z["U(1) rank"], "lose", z["blocks that lose rank (up to 8 vevs)"], flush=True)
    # the clean sets of the decisive step and the sets of 551d-climb, with the all-orders tests
    extra = {"off (54, 0) (57, 0) (64, 0) (113, 0)": ([], ["(54, 0)", "(57, 0)", "(64, 0)", "(113, 0)"]), "climb: on (23, 1) (58, 0) (62, 0) (101, 1)": (["(23, 1)", "(58, 0)", "(62, 0)", "(101, 1)"], []),
             "climb: on (62, 0) (101, 0) (104, 1) (124, 0)": (["(62, 0)", "(101, 0)", "(104, 1)", "(124, 0)"], []), "climb: off (33, 1) (48, 0) (59, 2), on (28, 1)": (["(28, 1)"], ["(33, 1)", "(48, 0)", "(59, 2)"]),
             "climb: off (33, 1) (48, 0) (59, 2) (113, 0)": ([], ["(33, 1)", "(48, 0)", "(59, 2)", "(113, 0)"]), "all 62 fields": ([k for k in keys], [])}
    res["other supports"] = {}
    for name, (put, off) in extra.items():
        on = on0.copy()
        on[[keys.index(k) for k in put]] = True
        on[[keys.index(k) for k in off]] = False
        res["other supports"][name] = describe(on)
        print(name, res["other supports"][name], flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    {"decisive": decisive, "residual": residual, "coeffs": coeffs, "orders": orders}[sys.argv[1]](*sys.argv[2:])
