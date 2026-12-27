# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): is there a support with F = 0 by the selection rules, a D-flat point and no unbroken U(1) on Standard Model states?

One mixed-integer program with lazy cuts (HiGHS through scipy.optimize.milp). Unknowns: z_i in {0, 1} (field i has a vev), s_i >= 0 (|v_i|^2 in units of
lam / 48 pi^2), lam >= 1. Constraints:
  (T) every W monomial of the table (rules G, S, H, P, N, I; degree <= 10) has total degree >= 2 in fields that are off:  sum_i n_i z_i <= degree - 2;
  (D) Q^T s = xi lam (rsym_551d.Dterms.scaled; each support found is checked with an exact rational point of the integer system);  z_i <= s_i <= BIG z_i  (so the vevs are non-zero exactly on the support);
  (need) optional: fields that must be on.
  (P) env PAIRS=1: every pair block (env BLOCKS="Q;d odd;..." for some of them) has a matching of the wanted size among the entries that have a mass term
      of the table (at most 8 vevs) with every vev on; (R) env ROOT=1 (default): at most one component of each doublet of the hidden root is on;
      env DFLAT=0 drops (D), env COVER=0 drops (U).
  (Y) env FLAVOUR=h (0..3): the Hu of the cubic top coupling and the Hd number h have no mass term (they are the light Higgs pair, mu = 0 up to 8 vevs), the
      quark doublet of the cubic couplings has no mass term, and the Yukawa matrices yu (with that Hu), yd and ye (with that Hd) have a matching of size 3
      among the entries with a term of at most 7 vevs with every vev on. Necessary conditions for masses of the nine charged fermions, not sufficient.
      env FPARTS picks the conditions: H, Q, u, d, e as above; h, q, U, D, E the soft versions (light states as mixtures); YRANK the size of the Yukawa matchings.
Lazy cuts, added after each solution S:
  (U) if the charges of S leave unbroken a U(1) direction u that charges a state with Standard Model charge: sum over the fields charged under u of z_i >= 1;
  (L) mode lattice: if S is not a strong support by the lattice (w or some w - l_j in L(S)): a minimal subset S' of S with the same defect cannot be all on;
  (H) mode rules: if an integer program finds a term allowed by G, S, H, P (exponents <= 40) with every field on, or linear in one off field: that monomial is
      added to (T) if its degree is above 10; if its degree is <= 10 it is absent from the table (rules N, I removed it) and the support is reported as it is.
The loop ends with `infeasible` (no such support: a proof up to the tolerance of the solver, with exact integer data) or with a support.
solve X.pkl OUT.json MODE [MOST] [NEED]   MODE = lattice (F = 0 at all orders by the lattice), table (only (T): F = 0 by enumeration to degree 10), rules (H);
                                         MOST = how many supports to list (after each one a cut removes it and its subsets); NEED = "name;name" fields that must be on;
                                         env COVER=0 drops the cuts (U) (then unbroken U(1)s are only reported)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE solve ...
"""

import json
import os
import sys
import time

import numpy as np
import rsym_551d as rs
import structure_551d as st
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix

BIG = 1e4


def pair_rows(lb, kmax=8):
    """For every pair block (structure_551d.blocks): shape, the rank wanted (the smaller side; one less for the Higgs block, whose last pair is the light Higgs)
    and its entries as {(row, column): [sets of fields of a mass term with at most kmax vevs]}."""
    ms = st.Masses(lb.d)
    out = {}
    for name, (t, rr, cc) in ms.bl.items():
        e, x, deg = ms.rows[t]
        ri, ci = {int(a): i for i, a in enumerate(rr)}, {int(a): i for i, a in enumerate(cc)}
        ent = {}
        for (a, b), row, dg in zip(e.tolist(), x, deg, strict=True):
            if dg <= kmax and a in ri and b in ci:
                ent.setdefault((ri[a], ci[b]), set()).add(tuple(np.flatnonzero(row).tolist()))
        want = min(len(rr), len(cc)) - (name == "Higgs")
        out[name] = {"shape": [len(rr), len(cc)], "want": want, "entries": ent}
    return out, ms


def tensor_terms(lb, name, kmax):
    """{entry index tuple: set of the field sets of its terms with at most kmax vevs} of a tensor of the table."""
    d = lb.d
    k = np.flatnonzero(d["ten"] == d["names"].index(name))
    pos = d["pos"][k]
    ent = np.array(np.unravel_index(d["ent"][k], d["shape"][name])).T
    out = {}
    for e, p in zip(ent.tolist(), pos, strict=True):
        f = [int(a) for a in p if a < d["n"]]
        if len(f) <= kmax:
            out.setdefault(tuple(e), set()).add(tuple(sorted(set(f))))
    return out


def solve(path, out, mode="lattice", most=20, need=""):
    lb = rs.Labels(path)
    dt = rs.Dterms(lb)
    ph = rs.Physical(lb, dt)
    cover = os.environ.get("COVER", "1") == "1"
    pairs = os.environ.get("PAIRS", "0") == "1"                          # every pair block with a full matching of entries that have a term with every vev on
    root = os.environ.get("ROOT", "1") == "1"                            # at most one component of each doublet of the hidden root on (its D terms then vanish)
    n, keys = lb.n, lb.keys
    x = lb.x.astype(float)
    deg = x.sum(1)
    R, C, V, lo, hi = [], [], [], [], []
    nvar = [2 * n + 1]                                                   # z, s, lam, then the pair variables
    vlo, vhi, vint = [np.zeros(n), np.zeros(n), np.ones(1)], [np.ones(n), np.full(n, BIG), np.full(1, BIG)], [np.ones(n), np.zeros(n + 1)]

    def row(cols, vals, a, b):
        R.extend([len(lo)] * len(cols))
        C.extend(cols)
        V.extend(vals)
        lo.append(a)
        hi.append(b)

    def var(a, b):
        nvar[0] += 1
        vlo.append(np.array([a], float))
        vhi.append(np.array([b], float))
        vint.append(np.full(1, float(os.environ.get("AUXINT", "0") == "1")))
        return nvar[0] - 1

    def add(vec, a, b):
        idx = np.flatnonzero(vec)
        row(idx.tolist(), np.asarray(vec, float)[idx].tolist(), a, b)

    for r_ in range(len(x)):                                             # (T)
        add(x[r_], -np.inf, deg[r_] - 2)
    QT, xi1 = dt.scaled()                                                # Q^T s = xi lam / |xi|, entries of order one
    for k in range(len(QT) if os.environ.get("DFLAT", "1") == "1" else 0):   # (D)
        row([*range(n, 2 * n), 2 * n], [*QT[k].tolist(), -float(xi1[k])], 0.0, 0.0)
    for i in range(n):
        row([i, n + i], [1.0, -1.0], -np.inf, 0.0)
        row([i, n + i], [-BIG, 1.0], -np.inf, 0.0)
    if root:
        up, low = np.nonzero(lb.d["ops"][0][0])
        for a, b in zip(up, low, strict=True):
            row([int(a), int(b)], [1.0, 1.0], -np.inf, 1.0)
    pr, ms = pair_rows(lb)
    if pairs:
        sel = os.environ.get("BLOCKS")
        for blk in [v for k, v in pr.items() if sel is None or k in sel.split(";")]:
            tot_c, tot_v = [], []
            by_r, by_c = {}, {}
            for (a, b), terms in blk["entries"].items():
                ys = []
                for t in terms:                                          # y <= z_i for every field of the term
                    y = var(0, 1)
                    for i in t:
                        row([y, i], [1.0, -1.0], -np.inf, 0.0)
                    ys.append(y)
                e = var(0, 1)                                            # the entry is there
                row([e, *ys], [1.0] + [-1.0] * len(ys), -np.inf, 0.0)
                tot_c.append(e)
                tot_v.append(1.0)
                by_r.setdefault(a, []).append(e)
                by_c.setdefault(b, []).append(e)
            # e doubles as the matching variable: at most one chosen entry per row and per column, `want` in total (bipartite matching polytope is integral)
            for grp in (*by_r.values(), *by_c.values()):
                row(grp, [1.0] * len(grp), -np.inf, 1.0)
            row(tot_c, tot_v, float(blk["want"]), np.inf)
    flav = os.environ.get("FLAVOUR")                                     # the Hd index (0..3) that stays light; the light Hu is the one of the cubic top coupling
    if flav is not None:
        hd, hu = int(flav), int(lb.d["cubic"][0])
        t_, rr, cc = ms.bl["Higgs"]
        ml, mq = tensor_terms(lb, "ML", 8), tensor_terms(lb, "MQ", 8)

        def off(terms):                                                  # no term of the entry has every vev on
            for t in terms:
                assert t, "an entry without vevs cannot be switched off"
                row(list(t), [1.0] * len(t), -np.inf, len(t) - 1.0)

        def matching(ents, want):                                        # ents: {(i, j): term sets}; a matching of size `want` among the entries that are there
            by_r, by_c, tot = {}, {}, []
            for (a, b), terms in ents.items():
                ys = []
                for t in terms:
                    y = var(0, 1)
                    for i in t:
                        row([y, i], [1.0, -1.0], -np.inf, 0.0)
                    ys.append(y)
                e = var(0, 1)
                row([e, *ys], [1.0] + [-1.0] * len(ys), -np.inf, 0.0)
                tot.append(e)
                by_r.setdefault(a, []).append(e)
                by_c.setdefault(b, []).append(e)
            for grp in (*by_r.values(), *by_c.values()):
                row(grp, [1.0] * len(grp), -np.inf, 1.0)
            row(tot, [1.0] * len(tot), float(want), np.inf)

        parts, yr = os.environ.get("FPARTS", "HQude"), int(os.environ.get("YRANK", "3"))   # which of the conditions, and the size of the Yukawa matchings
        for (a, b), terms in ml.items():                                 # the row of the top Hu and the column of the chosen Hd carry no mass term
            if "H" in parts and ((a == rr[hu] and b in cc) or (b == cc[hd] and a in rr)):
                off(terms)
        if "Q" in parts:
            off(mq.get((0, 0), ()))                                      # the quark doublet of the top and bottom cubics is light
        # soft versions: the light state is a mixture with a component on the wanted one (generic null vector), not exactly that one
        if "h" in parts:                                                 # Higgs block: a matching of size 3 that avoids the row of the top Hu
            matching({(a, b): v for (a, b), v in ml.items() if a in rr and b in cc and a != rr[hu]}, 3)
        if "q" in parts:                                                 # MQ: an entry outside the column of the cubic quark doublet
            matching({(a, b): v for (a, b), v in mq.items() if b != 0}, 1)
        for letter, name in (("U", "yu"), ("D", "yd"), ("E", "ye")):     # yu with any Hu, yd and ye with any Hd (the light Higgs is a mixture)
            if letter in parts:
                un = {}
                for (a, b, _c), v in tensor_terms(lb, name, 7).items():
                    un.setdefault((a, b), set()).update(v)
                matching(un, yr)
        for letter, name, h in (("u", "yu", hu), ("d", "yd", hd), ("e", "ye", hd)):
            if letter in parts:
                matching({(a, b): v for (a, b, c), v in tensor_terms(lb, name, 7).items() if c == h}, yr)
    for k in [k for k in need.split(";") if k]:
        vlo[0][keys.index(k)] = 1
    cuts = {"U": 0, "L": 0, "H": 0, "found": 0}
    found, t0, status = [], time.time(), None
    ru = lb.ru
    print(f"mode {mode}, cover {cover}, pairs {pairs}, root {root}: variables {nvar[0]}, constraints {len(lo)}; pair blocks wanted {({k: [v['shape'], v['want'], len(v['entries'])] for k, v in pr.items()})}", flush=True)
    it = 0
    while len(found) < int(most):
        it += 1
        nv = nvar[0]
        A = csr_matrix((V, (R, C)), shape=(len(lo), nv))
        cost = np.r_[-np.ones(n) * (os.environ.get("OBJ", "1") == "1"), np.zeros(nv - n)]   # as many fields on as possible (OBJ=0: any feasible point)
        r = milp(cost, constraints=LinearConstraint(A, np.array(lo, float), np.array(hi, float)), integrality=np.concatenate(vint), bounds=Bounds(np.concatenate(vlo), np.concatenate(vhi)), options={"time_limit": float(os.environ.get("LIMIT", "900"))})
        if r.status == 2 or r.x is None:
            status = "infeasible" if r.status == 2 else f"solver stopped: {r.message}"
            break
        on = r.x[:n] > 0.5
        s = r.x[n: 2 * n] / r.x[2 * n]
        assert os.environ.get("DFLAT", "1") != "1" or np.abs(QT @ np.where(on, s, 0) - xi1).max() < 1e-5, "D equations of the solution"
        assert ((deg - lb.x[:, on].sum(1)) >= 2).all()
        left = ph.covers(on)
        line = f"{it}: {int(on.sum())} fields on, unbroken directions that charge Standard Model states {left}"
        if left and cover:                                               # cut (U)
            rank, nfree, by, null = dt.unbroken(on)
            pn = null @ ph.P.T                                           # components of the null directions along P
            u_, sv, _ = np.linalg.svd(pn, full_matrices=False)
            for a in range(int((sv > 1e-8).sum())):
                u = u_[:, a] @ null
                ch = np.abs(dt.Q @ u) > 1e-8
                assert not (ch & on).any()
                add(ch.astype(float), 1, np.inf)
                cuts["U"] += 1
            print(line, "-> cut U", flush=True)
            continue
        bad = lb.bad(on)
        first = None                                                     # least degree of a term allowed by G, S, H, P with off-degree <= 1 (None: none up to exponent 40)
        if mode == "table" or bad is None:
            pass
        elif mode == "lattice":                                          # cut (L): a minimal subset with a defect
            sub = on.copy()
            for i in np.flatnonzero(on):
                t = sub.copy()
                t[i] = False
                if lb.bad(t) is not None:
                    sub = t
            add(sub.astype(float), -np.inf, sub.sum() - 1)
            cuts["L"] += 1
            print(line, f"-> not strong by the lattice ({bad[0]}), cut L on {int(sub.sum())} fields: {[keys[i] for i in np.flatnonzero(sub)]}", flush=True)
            continue
        else:                                                            # mode rules: integer programs
            new, low = [], []
            piv = lb.lattice(on)
            targets = ([None] if bad[0] == "W" else []) + [int(j) for j in np.flatnonzero(~on) if rs.inside(piv, lb.wl[j])]
            for j in targets:
                k_, x_ = ru.solve([] if j is None else [lb.ids[j]], [], 1, on=on)
                if k_ is None:
                    continue
                e = x_.copy()
                if j is not None:
                    e[j] += 1
                (new if e.sum() > 10 else low).append(e)
            if new:
                for e in new:
                    add(e.astype(float), -np.inf, e.sum() - 2)
                    cuts["H"] += 1
                first = min(int(e.sum()) for e in new)
                json.dump({"on": [keys[i] for i in np.flatnonzero(on)], "least degree of an allowed term with at most one field off": first, "terms": [st.mono(keys, e) for e in new],
                           "pair blocks: matching bound up to 8 vevs, wanted": {nm: [ms.bound(nm, on, 8), blk["want"]] for nm, blk in pr.items()}}, open(out + f".step{it}.json", "w"), indent=1)
                print(line, f"-> {len(new)} terms above degree 10 allowed by G, S, H, P (degrees {sorted({int(e.sum()) for e in new})}; of degree <= 10 but absent from the table: {len(low)}): cuts H, e.g. {st.mono(keys, min(new, key=lambda e: e.sum()))}", flush=True)
                continue
            if low:
                line += f" | {len(low)} terms of degree <= 10 allowed by G, S, H, P but absent from the table (rules N, I): {[st.mono(keys, e) for e in low[:4]]}"
        ok_, least_, s0 = dt.cone(on, 0.36)
        rat = dt.rational(on, s0) if ok_ else None
        rank, nfree, by, _ = dt.unbroken(on)
        found.append({"fields on": int(on.sum()), "on": [keys[i] for i in np.flatnonzero(on)], "strong by the lattice (F = 0 at all orders)": bad is None, "U(1) rank": rank, "unbroken U(1) directions": nfree,
                      "unbroken directions that charge a state with Standard Model charge": left, "states charged under an unbroken U(1), by type": {t: z for t, z in by.items() if z},
                      "pair blocks: [matching bound up to 8 vevs, generic rank up to 8 vevs, wanted]": {nm: [ms.bound(nm, on, 8), ms.rank(nm, on, 8), blk["want"]] for nm, blk in pr.items()},
                      "exact rational D-flat point, |v|^2 in units of 1/(48 pi^2)": None if rat is None else {k: f"{v.numerator}/{v.denominator}" for k, v in rat.items()},
                      "largest and least |v|^2 of the best-conditioned point": [float(s0[on].max() * dt.kappa), float(s0[on].min() * dt.kappa)] if ok_ else None, "note": line})
        cuts["found"] += 1
        print(line, "-> FOUND", "strong by the lattice" if bad is None else ("table only" if mode == "table" else "no term allowed by G, S, H, P up to exponent 40"), found[-1]["pair blocks: [matching bound up to 8 vevs, generic rank up to 8 vevs, wanted]"], flush=True)
        add((~on).astype(float), 1, np.inf)                              # next: a support that is not a subset of this one
        json.dump({"mode": mode, "found": found, "cuts": cuts, "status": "running"}, open(out, "w"), indent=1)
    res = {"mode": mode, "cover cuts": cover, "pair constraints": pairs, "one component per hidden doublet": root, "need": need, "status": status or f"stopped after {len(found)} supports", "iterations": it, "cuts": cuts,
           "seconds": time.time() - t0, "meaning of infeasible": "no further support (not contained in one already listed) satisfies the constraints", "found": found}
    json.dump(res, open(out, "w"), indent=1)
    print({k: v for k, v in res.items() if k != "found"}, flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"solve": solve}[a[0]](*a[1:])
