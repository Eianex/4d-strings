# ruff: noqa: E501
"""551D40AD725A, character 39, the degree-7 point confirmed by two codes: what the structure fixes without draws (task 551d-structure).

Table: the one of task 551d-climb (b565_walk.py table data/chosen_551d_class.json 0 T.pkl 10 8 7 6 7 with RULE_I=exact, then b565_top_rule_walk.exact with
data/chosen_551d_quartic.json). W: the draw of the certificate (seed 1, high 1002), used only for WHICH monomials exist; no coefficient of degree >= 5 enters a result.

decisive  X.pkl OUT.json     the 12 single-term F equations of degree 8 and their six monomials; critical fields of every pair type; for every subset of the six
                             monomials taken as non-zero, every set of at most 3 fields (4 for the full set) switched off that leaves no single-term equation,
                             with the generic ranks of the pair masses (matching bound, and 3 control seeds) and the D cone test
orders    X.pkl OUT.json     hypotheses of theorem C, counts of what each rule removes, quasi-homogeneity, positive functional, maximal positive sub-supports
residual  X.pkl OUT.json     residual symmetry of the support (integer programs on the labels of rules G, S, H, P) and the three levels of zeros of every entry
textures  X.pkl OUT.json     leading monomial of every entry; light states with unit moduli and 3 control phases by cut; generic ranks by cut; Majorana matrix
coeffs    X.pkl FIELDS.pkl OUT.json [SECONDS]   the six monomials and the fully-on monomials of degree 9: twist fields, rule H, hidden-root partners, zero rule
zeros     X.pkl FIELDS.pkl OUT.json [KMAX] [SECONDS]   zero rule (pictures; level sums) on every W monomial up to degree KMAX, control on the exact quartics
balance   X.pkl ORDERS.json OUT.json   counts of unknowns and equations on the support and on sub-supports
rsym      X.pkl OUT.json [MOST] [SECONDS]   maximal supports that keep an R symmetry (exact lattice test, greedy over fixed orders), with cone and pair blocks
computed  X.pkl OUT.json     (with ZEROS) torus tests when the monomials with a computed zero coefficient are removed; one field off at a time
approx    X.pkl OUT.json     approximate symmetries: only the vevs above a threshold; lattice index; generic ranks; one small field off at a time
ZEROS=file (output of zeros) removes from W the monomials found zero before any command.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import gzip
import itertools
import json
import os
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


ZEROS = os.environ.get("ZEROS")                                         # a file of `zeros`: the W monomials found zero by the rules are taken out


def load(path, k=10):
    d, m, p = cs.setup(path, SEED, HIGH, k)
    keys = [str(a) for a in d["keys"]]
    if ZEROS:
        gone = {tuple(r) for r in json.load(open(ZEROS))["zero monomials (exponents of the 62 fields)"]}
        keep = np.array([tuple(r) not in gone for r in np.asarray(m.x).tolist()])
        m.x, m.c = np.asarray(m.x)[keep], np.asarray(m.c)[keep]
        print("W monomials taken out as exact zeros:", int((~keep).sum()), flush=True)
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


SIX = {"(3, 0) (35, 1) (48, 0) (61, 1) (64, 0) (111, 0) (113, 0) (123, 0)": "A", "(35, 1)^2 (48, 0)^2 (57, 0)^2 (73, 0)^2": "B", "(2, 0) (4, 2) (31, 1) (33, 1) (54, 0) (69, 0) (80, 0) (91, 0)": "C",
       "(31, 1) (35, 1) (48, 0) (57, 0) (69, 0) (73, 0) (92, 2) (131, 0)": "D", "(4, 1) (23, 4) (48, 0) (54, 0) (56, 0) (69, 0) (70, 1) (131, 0)": "E", "(4, 1) (48, 0) (54, 0) (56, 0) (69, 0) (91, 0) (115, 2) (131, 0)": "F"}


def decisive(path, out):
    d, m, p, keys, v = load(path)
    on0, xall = v != 0, np.asarray(m.x)
    x8 = xall[xall.sum(1) <= 8]
    ms, bl = Masses(d), blocks(d)
    sg = cd.singles(x8, on0)
    six = sorted({j for _, j in sg}, key=lambda j: (int(x8[j, ~on0].sum()), mono(keys, x8[j])))
    spare = iter("GHIJKLMNOPQRSTUVWXYZ")
    label = {j: SIX[mono(keys, x8[j])] if mono(keys, x8[j]) in SIX else next(spare) for j in six}    # the letters of the complete W stay; new single-term monomials get new ones
    six = sorted(six, key=lambda j: label[j])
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
    for r in range(1, len(six) + 1):
        for t in itertools.combinations(six, r):
            x = x8[[j for j in range(len(x8)) if j not in six or j in t]]
            size = 4 if r == len(six) else 3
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
                           "examples that keep the quark pairs (8 vevs)": [z for z in ok if z["keeps the quark pairs (8 vevs)"]][:6], "sets": rows if r in (1, len(six)) else None}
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
        fs = [int(f) for f in np.flatnonzero(r) if int(f) in pair]
        for f, g in itertools.permutations(fs, 2):                      # one component raised and another lowered: the weight of the root stays zero
            t = r.copy()
            t[f] -= 1
            t[pair[f]] += 1
            t[g] -= 1
            t[pair[g]] += 1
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
    spare = iter("GHIJKLMNOPQRSTUVWXYZ")
    rows = {SIX.get(mono(keys, x8[j])) or next(spare): xall[np.flatnonzero((xall == x8[j]).all(1))[0]] for j in six}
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


def unit(p, d, seed):
    """Coefficients of the tensors: the exact value where it is known, modulus 1 and a phase of the control seed elsewhere."""
    rng = np.random.default_rng(seed)
    p.draw(np.random.default_rng(seed))                                  # sets the index of the tensors
    c = np.exp(2j * np.pi * rng.random(len(d["value"])))
    p.c = np.where(np.isnan(d["value"]), c, d["value"])


def textures(path, out):
    import b565_degree9_solve as so

    d, m, p, keys, v = load(path)
    c, tw = content(d)
    on, n = v != 0, d["n"]
    av = np.append(np.abs(v), 1.0)
    res = {"note": "size = |coefficient| x product of |vev| at the point; the coefficient is the exact one when the term has at most four fields, else 1"}
    # 1. leading monomial of every entry
    val = np.where(np.isnan(d["value"]), 1.0, np.abs(d["value"]))
    size = val * av[d["pos"]].prod(1)
    deg = (d["pos"] < n).sum(1)
    okrow = (np.append(on, True)[d["pos"]]).all(1)
    lead = {}
    for name in ("MQ", "Md", "Me", "ML", "MW3", "Moctet", "yu", "yd", "ye", "yn", "MN"):
        k = np.flatnonzero((d["ten"] == d["names"].index(name)) & okrow)
        rows = {}
        for i in k:
            e = int(d["ent"][i])
            if e not in rows or size[i] > rows[e][0]:
                rows[e] = (float(size[i]), int(i))
        cnt = np.bincount(d["ent"][k], minlength=int(np.prod(d["shape"][name])))
        low = {}
        for i in k:
            low[int(d["ent"][i])] = min(low.get(int(d["ent"][i]), 99), int(deg[i]))
        lead[name] = {"shape": list(d["shape"][name]), "entries that are not zero": len(rows),
                      "rows [entry, size of the leading term, its vevs, exact coefficient?, least number of vevs of any term, terms]":
                      [[list(map(int, np.unravel_index(e, d["shape"][name]))), sz, " ".join(keys[a] for a in d["pos"][i] if a < n) or "(no vev)", bool(not np.isnan(d["value"][i])), low[e], int(cnt[e])] for e, (sz, i) in sorted(rows.items())]}
        print(name, d["shape"][name], "non-zero entries", len(rows), flush=True)
    res["leading term of every entry on the 38 fields"] = lead
    # 2. light states with unit moduli (three control phases) at every cut; the cut of the point is 7 (masses up to 5 vevs, Yukawas up to 4): above it, trend only
    light = {}
    for k in range(4, 11):
        rows = []
        for seed in (201, 202, 203):
            unit(p, d, seed)
            so.cut(p, d, k)
            with np.errstate(all="ignore"):
                r = p.numbers(v, True)
            rows.append({"yu": np.sort(r["yu"])[::-1].tolist(), "yd": np.sort(r["yd"])[::-1].tolist(), "ye": np.sort(r["ye"])[::-1].tolist(), "mu": float(r["mu"]), "top weight": float(r["top weight"]),
                         "pairs": {t: np.sort(np.asarray(r[t]).ravel()).tolist() for t in p.kinds}, "N without mass (double precision, absolute 1e-13)": int(r["N without mass"])})
        light[str(k)] = rows
        g = lambda t, j: [float(f"{z[t][j]:.2e}") for z in rows]  # noqa: E731, B023
        print("cut", k, "yu", g("yu", 0), g("yu", 1), g("yu", 2), "| yd", g("yd", 0), g("yd", 1), g("yd", 2), "| ye", g("ye", 0), g("ye", 1), g("ye", 2), "| mu", [float(f"{z['mu']:.1e}") for z in rows], flush=True)
    res["light states with unit moduli and three control phases, by cut (total degree of the term: masses have cut - 2 vevs, Yukawas cut - 3)"] = light
    # 3. structural ranks by cut: random vevs of order one on the support (controls)
    gen = {}
    for k in range(3, 11):
        rows = []
        for seed in (301, 302, 303):
            rng = np.random.default_rng(seed)
            w = np.where(on, rng.uniform(0.5, 1.5, n) * np.exp(2j * np.pi * rng.random(n)), 0)
            p.draw(np.random.default_rng(seed))
            so.cut(p, d, k)
            with np.errstate(all="ignore"):
                r = p.numbers(w, True)
            rk = lambda x: int((np.asarray(x) > 1e-9 * max(np.max(x), 1e-300)).sum()) if np.max(x) > 1e-12 else 0  # noqa: E731
            rows.append({"rank yu": rk(r["yu"]), "rank yd": rk(r["yd"]), "rank ye": rk(r["ye"]), "massless pairs": {t: int((np.asarray(r[t]).ravel() < 1e-9).sum()) for t in p.kinds}, "mu is zero": bool(r["mu"] < 1e-9)})
        assert all(json.dumps(z) == json.dumps(rows[0]) for z in rows), (k, rows)
        gen[str(k)] = rows[0]
        print("generic, cut", k, rows[0], flush=True)
    res["generic ranks on the 38 fields by cut (vevs of order one at random, three controls that agree)"] = gen
    # 4. Majorana matrix of the odd neutral fields: generic rank by number of vevs, and the fields of the null vectors
    k = np.flatnonzero((d["ten"] == d["names"].index("MN")) & okrow)
    e = np.array(np.unravel_index(d["ent"][k], d["shape"]["MN"])).T
    nn = d["shape"]["MN"][0]
    nu = [kk for kk in c.by["1"] if d["parity"][kk]]
    maj = {}
    for kv in range(1, int(deg[k].max()) + 1):
        ranks, null = [], None
        for seed in (401, 402, 403):
            rng = np.random.default_rng(seed)
            w = np.append(np.where(on, rng.uniform(0.5, 1.5, n) * np.exp(2j * np.pi * rng.random(n)), 0), 1)
            cf = rng.uniform(0.5, 1.5, len(k)) * np.exp(2j * np.pi * rng.random(len(k)))
            sel = deg[k] <= kv
            a = np.zeros((nn, nn), complex)
            np.add.at(a, (e[sel, 0], e[sel, 1]), cf[sel] * w[d["pos"][k[sel]]].prod(1))
            a = a + a.T
            gold = [x for g in d["vec N"] if np.linalg.norm(x := g @ w[:n]) > 1e-9]
            pr = np.linalg.svd(np.array(gold))[2][np.linalg.matrix_rank(np.array(gold), 1e-9):].conj().T if gold else np.eye(nn)
            b = pr.T @ a @ pr
            sv = np.linalg.svd(b, compute_uv=False)
            ranks.append(int((sv > 1e-9 * sv[0]).sum()))
            if null is None:
                u = np.linalg.svd(b)[2][ranks[-1]:].conj().T
                null = sorted({str(nu[i]) for i in np.flatnonzero((np.abs(pr @ u) > 1e-6).any(1))}) if u.size else []
        assert len(set(ranks)) == 1
        maj[str(kv)] = {"states (66 odd fields minus the eaten directions)": int(b.shape[0]), "generic rank": ranks[0], "without mass": int(b.shape[0] - ranks[0]), "odd fields in the massless directions": null if len(null) <= 12 else len(null)}
        print("MN up to", kv, "vevs", maj[str(kv)], flush=True)
    res["Majorana matrix by number of vevs (generic vevs of order one on the 38 fields)"] = maj
    json.dump(res, open(out, "w"), indent=1)


def balance(path, source, out):
    """All-orders count for the supports of `orders`: unknowns = fields on - 14 (- 2 if a doublet has both components on); equations = fields that are off and have a
    term linear in them with the rest on at SOME order (rules G, S, H, P; exponents <= 40), minus the ties of the hidden root, plus the equations of the fields that
    are on (none if no W-type monomial has every field on). Also: is rule P a character on the gauge-invariant monomials it removes up to degree 7?"""
    from scipy.optimize import Bounds, LinearConstraint, milp

    d, m, p, keys, v = load(path)
    c, tw = content(d)
    on0, ids, n = v != 0, d["ids"], d["n"]
    ru_ = Rules(c, ids)
    src = json.load(open(source))
    res = {}
    # rule P on the monomials it removes: with picture-changing numbers of any sign (the question a character would ask) does the monomial pass?
    f = cs.ru.Finder(c, ids, 4)
    cnt = {}
    for k in range(3, 8):
        a, b = k // 2, k - k // 2
        with np.errstate(over="ignore"):
            want = -f.lev[a][0]
        hb, tb = f.lev[b]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        seen, row = set(), {"removed by P": 0, "of those, also removed when the numbers of picture-changing roots may be negative (a lattice condition, i.e. a character)": 0}
        for i in np.flatnonzero(hi > lo):
            x = f.ids[f.lev[a][1][i]].tolist()
            for j in range(lo[i], hi[i]):
                t = tuple(sorted(x + f.ids[tb[j]].tolist()))
                if t in seen:
                    continue
                seen.add(t)
                if c.allowed(t, why=True) != "P":
                    continue
                row["removed by P"] += 1
                bb = ru_.rhs(list(t), [], 1)
                nv = ru_.nv - n
                r = milp(np.zeros(nv), constraints=LinearConstraint(ru_.A[:, n:], bb, bb), integrality=np.ones(nv), bounds=Bounds(np.full(nv, -1e4), np.full(nv, 1e4)))
                row["of those, also removed when the numbers of picture-changing roots may be negative (a lattice condition, i.e. a character)"] += r.status != 0
        cnt[str(k)] = row
        print("rule P, degree", k, row, flush=True)
    res["rule P as a character"] = cnt

    def count(on):
        lin = {}
        for a in np.flatnonzero(~on):
            k, _ = ru_.solve([int(ids[a])], [], 1, on=on)
            if k is not None:
                lin[keys[a]] = k
        groups = [[i for i in g if keys[i] in lin] for g in root_groups(d, on)]
        tied = sum(len(g) >= 2 for g in groups)
        op = d["ops"][0][0]
        both = any(on[a] and on[b] for a, b in zip(*np.nonzero(op), strict=True))
        k0, _ = ru_.solve([], [], 1, on=on)
        unknown = int(on.sum()) - 14 - (2 if both else 0)
        return {"fields on": int(on.sum()), "unknowns (fields on minus the complex gauge directions)": unknown, "fields off": int((~on).sum()), "of them with a linear term at some order": len(lin),
                "least number of vevs of those linear terms": sorted(lin.values()), "ties of the hidden root": tied, "least degree of a W-type monomial with every field on": k0,
                "equations of off fields minus unknowns (positive: more equations than unknowns at high enough order, before counting the fields that are on)": len(lin) - tied - unknown}

    rows = {"the 38 fields": count(on0)}
    print("the 38", rows["the 38 fields"], flush=True)
    for z in src["maximal sub-supports of the 38 with a positive functional"]["rows"]:
        on = on0.copy()
        on[[keys.index(k) for k in z["off (of the 38)"]]] = False
        rows["off " + " ".join(z["off (of the 38)"])] = count(on) | {"D cone": z["D cone"], "U(1) rank": z["U(1) rank"], "blocks that lose rank (up to 8 vevs)": z["blocks that lose rank (up to 8 vevs)"]}
    for name in src["other supports"]:
        if name.startswith("all 62"):
            on = np.ones(n, bool)
        else:
            on = on0.copy()
            on[[keys.index(k) for k in src["other supports"][name]["off (of the 38)"]]] = False
            for k in name.split("on ")[1].replace(") (", ")|(").split("|") if "on (" in name else []:
                on[keys.index(k.strip())] = True
        rows[name] = count(on)
        print(name, rows[name], flush=True)
    res["all-orders count by support"] = rows
    bal = [z["equations of off fields minus unknowns (positive: more equations than unknowns at high enough order, before counting the fields that are on)"] for k, z in rows.items() if k.startswith("off ") and "D cone" in z]
    res["maximal positive sub-supports: equations minus unknowns, smallest and largest"] = [min(bal), max(bal)] if bal else None
    print("maximal positive: equations minus unknowns", res["maximal positive sub-supports: equations minus unknowns, smallest and largest"], flush=True)
    json.dump(res, open(out, "w"), indent=1)


def zeros(path, fields, out, kmax=9, seconds=3000):
    """The two cheap zero rules on every W monomial of degree 5 to kmax (picture rule with 0 or 2 twist fields, level sums with 4), after a control on the exact
    quartics of this content: every quartic the rules call zero must be an exact zero. A lower bound on the zeros."""
    import signal
    import time

    import b565_descent_zeros as bz
    import e16b_couplings_zeros as ez
    import twist_phase as tp
    import twist_phase_zeros as tz

    d, m, p, keys, v = load(path)
    ids, n, on = d["ids"], d["n"], v != 0
    xall = np.asarray(m.x)
    amp, at, osc = bz.amplitude(fields)
    al = amp.al
    cl, lev = ez.Closure(amp), tz.Levels(tp.Form(amp), cut=10.0, most=60)
    signal.signal(signal.SIGALRM, bz._late)

    def rule(q):
        idx = tuple(sorted(at[i] for i in q))
        nt = sum(bool(al.tw[i]) for i in idx)
        if nt <= 2:
            return nt, bool(cl.zero(idx))
        if nt == 4:
            return nt, bool(lev.zero(idx)[0])
        return nt, None

    quart = json.load(open(DATA / "chosen_551d_quartic.json"))
    ctl = {}
    for t, z in quart["lambda"]:
        if set(t) & osc:
            continue
        nt, r = rule(t)
        key = f"{nt} twist fields, rule says {'zero' if r else 'not zero'}, exact value is {'zero' if z == 0 else 'not zero'}"
        ctl[key] = ctl.get(key, 0) + 1
    print("control on the exact quartics:", ctl, flush=True)
    res = {"control on the exact quartics of the content (651)": ctl, "false zeros in the control (must be 0)": sum(w for k, w in ctl.items() if "says zero" in k and "is not zero" in k)}
    t0, rows, stat = time.time(), [], {}
    order = np.argsort(xall.sum(1), kind="stable")
    for j in order:
        r = xall[j]
        deg = int(r.sum())
        if deg < 5 or deg > int(kmax):
            continue
        q = [int(ids[a]) for a in np.repeat(np.arange(n), r)]
        if time.time() - t0 > float(seconds):
            z, nt = "not tried (time)", -1
        elif set(q) & osc:
            z, nt = "oscillator state", -1
        else:
            signal.alarm(60)
            try:
                nt, zz = rule(q)
                z = "zero" if zz else "not zero by the rule" if zz is not None else "six or more twist fields: no rule"
            except bz.Late:
                z, nt = "over 60 s", -1
            except AssertionError:
                z, nt = "rule fails", -1
            signal.alarm(0)
        key = f"degree {deg}, {nt} twist fields, {z}"
        stat[key] = stat.get(key, 0) + 1
        if z == "zero":
            rows.append(r.tolist())
            print("zero:", deg, mono(keys, r), "| every field on" if not r[~on].any() else "", f"| {time.time() - t0:.0f} s", flush=True)
    res |= {"counts": dict(sorted(stat.items())), "zero monomials": [mono(keys, np.array(r)) for r in rows], "zero monomials (exponents of the 62 fields)": rows, "largest degree": int(kmax), "seconds": round(time.time() - t0)}
    for k, w in sorted(stat.items()):
        print(k, w, flush=True)
    # a zero must come with its whole hidden invariant
    m2 = cs.setup(path, 2, 2002, 10)[1]
    gone = {tuple(r) for r in rows}
    broken = 0
    for r in rows:
        j = np.flatnonzero((xall == np.array(r)).all(1))[0]
        for t in ties(d, m, xall, keys, j, m2.c):
            hit = [x for x in xall if mono(keys, x) == t["monomial"]]
            broken += bool(hit) and tuple(hit[0].tolist()) not in gone
    res["zeros whose partner under the hidden root is not found zero (the rule is a lower bound, so this can be positive)"] = int(broken)
    print("partners not found zero:", broken, flush=True)
    json.dump(res, open(out, "w"), indent=1)


def echelon(rows):
    """Echelon basis (exact integers) of the lattice spanned by integer vectors."""
    rows = [list(map(int, r)) for r in rows if any(r)]
    piv, dim = [], len(rows[0]) if rows else 0
    for col in range(dim):
        act = [r for r in rows if r[col]]
        rows = [r for r in rows if not r[col]]
        while len(act) > 1:
            act.sort(key=lambda r: abs(r[col]))
            a = act[0]
            new = [a]
            for r in act[1:]:
                f = r[col] // a[col]
                r = [x - f * y for x, y in zip(r, a, strict=True)]
                (new if r[col] else rows).append(r)
            act = new
        if act:
            piv.append((col, act[0]))
        rows = [r for r in rows if any(r)]
    return piv


def member(piv, b):
    b = list(map(int, b))
    for col, a in piv:
        if b[col] % a[col]:
            return False
        f = b[col] // a[col]
        if f:
            b = [x - f * y for x, y in zip(b, a, strict=True)]
    return not any(b)


def rsym(path, out, most=120, seconds=1500):
    """Maximal supports inside the 62 fields that keep a discrete R symmetry: the label of W (gauge charges and the labels of rules S, H, P) is not in the lattice
    spanned by the labels of the fields that are on. Then a character of the label group is 1 on every field that is on and not 1 on W, so no monomial of W has
    every field on, at any degree (rules G, S, H, P; exact integer arithmetic). Greedy closure over fixed orders of the fields (the fields of the point first, then
    the rest; seeds 0, 1, ...): each result is maximal, the list is not complete. For each: the D cone test (R7585), the pair-mass blocks with the terms of the
    table (up to 8 vevs) and at all orders (pattern of the entries allowed at some order by G, S, H, P), and the off fields whose F equation is not empty."""
    import time

    d, m, p, keys, v = load(path)
    c, tw = content(d)
    on0, ids, n = v != 0, d["ids"], d["n"]
    ms, bl = Masses(d), blocks(d)
    names = list(bl)
    ru_ = Rules(c, ids)
    A, b = ru_.A, ru_.rhs([], [], 1)
    assert np.abs(A - np.round(A)).max() < 1e-9 and np.abs(b - np.round(b)).max() < 1e-9, "labels are not integers"
    Ai, bi = np.round(A).astype(int), np.round(b).astype(int)
    aux = [Ai[:, j] for j in range(n, Ai.shape[1])]
    charged = lambda on: not member(echelon(aux + [Ai[:, j] for j in np.flatnonzero(on)]), bi)  # noqa: E731
    assert not charged(on0), "the 38 fields have monomial A of degree 8 fully on"
    full = {nm: ms.rank(nm, on0, 8) for nm in names}
    lgs = {nm: tw.legs_of(d, c, bl[nm][0]) for nm in names}
    crit = [list(keys).index(str(k)) for k in ((56, 0), (2, 0), (3, 0), (35, 1), (48, 0), (111, 0))]
    found, out_rows, t0, seed = set(), [], time.time(), 0
    while len(out_rows) < int(most) and time.time() - t0 < float(seconds) and seed < 4 * int(most):
        rng = np.random.default_rng(seed)
        kind = seed % 4                                                  # 0: critical fields, the 38, the rest; 1: the 38, the rest; 2: any order; 3: critical, any order
        first = [j for j in crit] if kind in (0, 3) else []
        mid = [j for j in rng.permutation(np.flatnonzero(on0)) if j not in first] if kind in (0, 1) else []
        rest = [j for j in rng.permutation(n) if j not in first and j not in mid]
        on = np.zeros(n, bool)
        for j in [*first, *mid, *rest]:
            on[j] = True
            if not charged(on):
                on[j] = False
        seed += 1
        key = tuple(np.flatnonzero(on))
        if key in found:
            continue
        found.add(key)
        for j in np.flatnonzero(~on):                                    # maximal
            t = on.copy()
            t[j] = True
            assert not charged(t)
        check = {"W-type monomial with every field on, integer program with exponents <= 40 (must be None)": ru_.solve([], [], 1, on=on)[0]}
        dcone = cone(d, on)[0]
        rk8 = {nm: ms.rank(nm, on, 8) for nm in names}
        allo = {}
        for nm in names:                                                 # pattern at all orders
            t, rr, cc = bl[nm]
            lg = lgs[nm]
            pat = np.zeros((len(rr), len(cc)), int)
            for i, a_ in enumerate(rr):
                for j, b_ in enumerate(cc):
                    pat[i, j] = ru_.solve([lg[0][a_], lg[1][b_]], [], 1, on=on)[0] is not None
            allo[nm] = int((maximum_bipartite_matching(csr_matrix(pat), perm_type="column") >= 0).sum()) if pat.any() else 0
        lin = {}
        for j in np.flatnonzero(~on):                                    # F equation of an off field: W-type monomial linear in it, the rest on
            k_, x_ = ru_.solve([ids[j]], [], 1, on=on)
            if k_ is not None:
                lin[str(keys[j])] = int(k_)
        row = {"order kind": kind, "seed": seed - 1, "fields on": int(on.sum()), "on": [str(keys[i]) for i in np.flatnonzero(on)], "of the 38 fields of the point": int((on & on0).sum()),
               "U(1) rank of the fields on": int(np.linalg.matrix_rank(d["Q"][on], 1e-8)), "D cone": dcone, "checks": check,
               "off fields with a non-empty F equation at some order: least number of vevs": lin,
               "pair blocks [rank up to 8 vevs, bound at all orders, rank on the 38 fields]": {nm: [rk8[nm], allo[nm], full[nm]] for nm in names},
               "blocks below full rank at all orders (exact loss of a pair)": [nm for nm in names if nm != "Higgs" and allo[nm] < full[nm]],
               "blocks below full rank up to 8 vevs": [nm for nm in names if nm != "Higgs" and rk8[nm] < full[nm]]}
        out_rows.append(row)
        print(len(out_rows), "kind", kind, "on", row["fields on"], "of the 38:", row["of the 38 fields of the point"], "rank", row["U(1) rank of the fields on"], "cone", dcone, "| F equations left", len(lin),
              "| lose at all orders", row["blocks below full rank at all orders (exact loss of a pair)"], "| up to 8 vevs", row["blocks below full rank up to 8 vevs"], "| check", list(check.values()),
              f"{time.time() - t0:.0f} s", flush=True)
        good = [z_ for z_ in out_rows if z_["D cone"] and z_["U(1) rank of the fields on"] == 14]
        res = {"supports found (maximal, list not complete)": len(out_rows), "orders tried": seed, "with D cone and U(1) rank 14": len(good),
               "of those, keeping every pair at all orders (bound)": sum(not z_["blocks below full rank at all orders (exact loss of a pair)"] for z_ in good),
               "of those, keeping the quark pairs at all orders (bound)": sum(not {"Q", "d odd", "d even"} & set(z_["blocks below full rank at all orders (exact loss of a pair)"]) for z_ in good),
               "of those, keeping every pair with the terms up to 8 vevs": sum(not z_["blocks below full rank up to 8 vevs"] for z_ in good), "rows": out_rows}
        json.dump(res, open(out, "w"), indent=1)
    if out_rows:
        print({k: w for k, w in res.items() if k != "rows"}, flush=True)


def computed(path, out):
    """Run with ZEROS = a file that also holds the monomials whose computed coefficient is zero within its error (here the degree-5 monomial of the equation of
    (0, 5)). Torus test of the 38 fields at degree 5 to 8, the terms of each single-term equation, and for each field of the 38 switched off alone: torus test at
    degree 7 and 8, D cone and the pair blocks (terms up to 8 vevs)."""
    d, m, p, keys, v = load(path)
    xall = np.asarray(m.x)
    on0 = v != 0
    ms, bl = Masses(d), blocks(d)
    names = list(bl)
    full = {nm: ms.rank(nm, on0, 8) for nm in names}
    short = lambda z: {k: z[k] for k in ("monomials with every field on", "single-term equations", "independent equations", "independent directions they can use (Rado rank)", "passes")}  # noqa: E731
    res = {"W monomials by degree 3 to 10": [int((xall.sum(1) == k).sum()) for k in range(3, 11)],
           "torus test of the 38 fields at degree 5, 6, 7, 8": [short(torus(xall[xall.sum(1) <= k], on0, d, keys)) for k in (5, 6, 7, 8)]}
    single = {}
    for k in (7, 8):
        x = xall[xall.sum(1) <= k]
        for i in range(d["n"]):
            others = x[:, ~on0].sum(1) - (0 if on0[i] else x[:, i])
            t = x[(x[:, i] >= 1) & (others == 0) & (on0[i] | (x[:, i] == 1))]
            if len(t) == 1:
                single.setdefault(str(k), []).append({"equation of": keys[i], "its only term": mono(keys, t[0]), "degree": int(t[0].sum())})
    res["single-term equations at degree 7 and 8"] = single
    rows = []
    for i in np.flatnonzero(on0):
        on = on0.copy()
        on[i] = False
        t7, t8 = (short(torus(xall[xall.sum(1) <= k], on, d, keys)) for k in (7, 8))
        flat, rank, _ = cone(d, on)
        rk = {nm: ms.rank(nm, on, 8) for nm in names}
        rows.append({"off": keys[i], "torus test at degree 7": t7, "at degree 8": t8, "D cone": flat, "U(1) rank": rank, "blocks that lose rank (up to 8 vevs)": [nm for nm in names if rk[nm] < full[nm]]})
        print(keys[i], "torus 7:", t7["passes"], "8:", t8["passes"], "cone", flat, "lose", rows[-1]["blocks that lose rank (up to 8 vevs)"], flush=True)
    res["one field of the 38 switched off"] = rows
    print({k: w for k, w in res.items() if k != "one field of the 38 switched off"}, flush=True)
    json.dump(res, open(out, "w"), indent=1)


def approx(path, out):
    """Approximate symmetries: keep only the fields of the point with |vev| above a threshold. For each threshold: the fields kept, their U(1) rank, whether they keep
    an R symmetry (label of W outside their lattice, exact integers), rank of the label lattice lost against the 38 fields (each unit is one more U(1)-like symmetry;
    equal rank means at most a finite group), and the generic ranks of the Yukawa matrices and pair blocks with only those fields on (vevs of order one at random,
    three controls that must agree; terms of the whole table and terms up to cut 7). What falls against the 38 fields is protected by the symmetry that the small
    vevs break, and is suppressed by them."""
    import b565_degree9_solve as so

    d, m, p, keys, v = load(path)
    c, tw = content(d)
    n, on0 = d["n"], v != 0
    ru_ = Rules(c, d["ids"])
    Ai, bi = np.round(ru_.A).astype(int), np.round(ru_.rhs([], [], 1)).astype(int)
    aux = [Ai[:, j] for j in range(n, Ai.shape[1])]
    lat = lambda on: echelon(aux + [Ai[:, j] for j in np.flatnonzero(on)])  # noqa: E731
    res = {"moduli of the 38 vevs, sorted": sorted(((keys[i], float(abs(v[i]))) for i in np.flatnonzero(on0)), key=lambda z: z[1])}
    full = len(lat(on0))
    def ranks(on, k):
        rows = []
        for seed in (301, 302, 303):
            rng = np.random.default_rng(seed)
            w = np.where(on, rng.uniform(0.5, 1.5, n) * np.exp(2j * np.pi * rng.random(n)), 0)
            p.draw(np.random.default_rng(seed))
            so.cut(p, d, k)
            with np.errstate(all="ignore"):
                r = p.numbers(w, True)
            rk = lambda x: int((np.asarray(x) > 1e-9 * max(np.max(x), 1e-300)).sum()) if np.max(x) > 1e-12 else 0  # noqa: E731
            rows.append({"rank yu": rk(r["yu"]), "rank yd": rk(r["yd"]), "rank ye": rk(r["ye"]), "massless pairs": {t: int((np.asarray(r[t]).ravel() < 1e-9).sum()) for t in p.kinds}, "mu is zero": bool(r["mu"] < 1e-9),
                         "N without mass": int(r["N without mass"])})
        return rows[0] if all(json.dumps(z) == json.dumps(rows[0]) for z in rows) else {"controls disagree": rows}

    index = lambda e: int(np.prod([abs(a_[c_]) for c_, a_ in e], dtype=object))  # noqa: E731
    e0 = lat(on0)
    for thr in (0.0, 1e-4, 1e-3, 1e-2, 1e-1):
        on = np.abs(v) > thr
        e = lat(on)
        row = {"fields kept": int(on.sum()), "fields dropped": [keys[i] for i in np.flatnonzero(on0 & ~on)], "U(1) rank": int(np.linalg.matrix_rank(d["Q"][on], 1e-8)), "D cone": cone(d, on)[0],
               "rank of the label lattice lost against the 38 fields": full - len(e), "index of the lattice in that of the 38 fields (order of the finite symmetry gained; only if no rank is lost)": index(e) // index(e0) if len(e) == full else None,
               "keeps an R symmetry (W label outside the lattice)": not member(e, bi),
               "least number of fields of a W-type monomial with every field kept (G, S, H, P; None: none up to exponent 40)": ru_.solve([], [], 1, on=on)[0]}
        for k in (7, 10):
            row[f"generic ranks, cut {k}"] = ranks(on, k)
        res[f"|vev| > {thr:g}"] = row
        print(thr, row, flush=True)
    one = {}
    for i in np.flatnonzero(on0 & (np.abs(v) < 1e-2)):
        on = on0.copy()
        on[i] = False
        e = lat(on)
        one[keys[i]] = {"|vev|": float(abs(v[i])), "lattice rank lost": full - len(e), "index": index(e) // index(e0) if len(e) == full else None, "generic ranks, cut 7": ranks(on, 7), "generic ranks, cut 10": ranks(on, 10)}
        print("off alone", keys[i], one[keys[i]], flush=True)
    res["one small field off alone"] = one
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    {"decisive": decisive, "residual": residual, "coeffs": coeffs, "orders": orders, "textures": textures, "balance": balance, "zeros": zeros, "rsym": rsym, "computed": computed, "approx": approx}[sys.argv[1]](*sys.argv[2:])
