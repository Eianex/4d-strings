# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): complete search for supports with F = 0 by the selection rules, branching on conflicts.

State: S (on), R (undecided), the rest off; big = S + R. All conditions pass to subsets or to supersets:
  physics (kept by supersets, so big failing it closes the node): a D-flat point inside with no unbroken U(1) on a state with Standard Model charge
      (rsym_551d.Physical, one linear program); with PAIRS=1 also the matching bound of every pair block (terms of at most 8 vevs) on the D-flat part of big;
  F = 0 (kept by subsets): a conflict is a set C that cannot be all on: for a W monomial, its fields without one field of exponent 1 (then the monomial
      has degree <= 1 in off fields). The node branches on the conflict with fewest undecided fields c1..ck: c1 off; c1 on, c2 off; ... (complete, disjoint).
Modes: table (monomials of the table, degree <= 10), rules (table; at a leaf, integer programs look for a monomial of any degree allowed by G, S, H, P with
exponents <= 40 and at most one field off; it becomes a new conflict for the whole tree; none = F empty by the rules up to exponent 40), lattice (at a leaf the
lattice test; a defect gives a minimal conflict set; none = F = 0 at ALL orders, proved).
tree X.pkl OUT.json MODE [SECONDS]     env PAIRS=1; INSIDE=file:index (sub-supports of one support); FIRST=n stops after n supports. Leaves are disjoint cases, not always maximal supports.
batch X.pkl "SAMPLE.json;..." OUT.json [SECONDS] [SLACK] [MODE] [SECONDS EACH]     the same inside every sampled support
finite X.pkl LEAVES.json OUT.json [MOST]     proof at all orders (or not) for the best leaves of `tree` or `batch`
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE tree ...
"""

import json
import os
import sys
import time

import numpy as np
import rsym_551d as rs
import structure_551d as st


def tools(path):
    lb = rs.Labels(path)
    dt = rs.Dterms(lb)
    return lb, dt, rs.Physical(lb, dt), st.Masses(lb.d), {"x": lb.x.astype(np.int64), "sets": []}


def beyond(ru, plus, on, least):
    """A term with at least `least` fields of the support (exponents <= 40) by G, S, H, P, or None."""
    n, top = ru.n, ru.top
    lo = np.r_[np.zeros(ru.nv - 2), np.full(2, -40.0 * top)]
    hi = np.r_[np.where(on, top, 0), np.full(ru.nv - n - 2, 6 * top), np.full(2, 40 * top)].astype(float)
    b = ru.rhs(plus, (), 1)
    c = np.r_[np.ones(n), np.zeros(ru.nv - n)]
    r = ru.milp(c, constraints=[ru.LC(ru.A, b, b), ru.LC(c[None], least, np.inf)], integrality=np.ones(ru.nv), bounds=ru.B(lo, hi))
    if r.x is None:
        assert r.status == 2, (r.status, r.message)
        return None
    assert np.abs(ru.A @ np.round(r.x) - b).max() < 1e-6
    return np.round(r.x[:n]).astype(np.int64)


def tree(path, out, mode="table", seconds=1800, shared=None, start=None, slack=0, force=None):
    """shared: the output of `tools` (its last entry keeps the conflicts learnt from one call to the next); start: mask of the fields to use; slack: how many
    pairs may stay short of the wanted ranks in total (with PAIRS=1)."""
    lb, dt, ph, ms, store = shared or tools(path)
    pairs, most = os.environ.get("PAIRS", "0") == "1", int(os.environ.get("FIRST", "100000"))
    want = {nm: min(len(rr), len(cc)) - (nm == "Higgs") for nm, (t, rr, cc) in ms.bl.items()}
    order = sorted(want, key=lambda nm: ["Q", "W3", "octet", "e", "L", "d odd", "Higgs", "d even"].index(nm))
    n, t0 = lb.n, time.time()
    cnt = {"nodes": 0, "closed: no D-flat point or U(1) left": 0, "closed: a pair block short": 0, "closed: conflict": 0, "leaves tested": 0, "conflicts learnt": 0, "deepest": 0}
    found, state = [], {"complete": True, "last": t0, "share closed": 0.0}

    def conflict(S, R):
        """The undecided fields of the conflict with fewest of them (None: no conflict left; empty: violated already)."""
        x = store["x"]
        E = ~(S | R)
        off = x[:, E].sum(1)
        live = off <= 1
        if not live.any():
            best, bk = None, 99
        else:
            y, o = x[live], off[live]
            inR = (y > 0) & R
            k = inR.sum(1)
            free1 = o == 0                                               # one field of exponent 1 may still be the off one
            one = (inR & (y == 1)).any(1)
            k2 = k - (free1 & one)
            bk = int(k2.min())
            rows = [np.flatnonzero(inR[i]).tolist() for i in np.flatnonzero(k2 == bk)[:400]]
            which = np.flatnonzero(k2 == bk)[:400]
            for row, i in zip(rows, which, strict=True):
                if free1[i] and one[i]:
                    row.remove(next(j for j in row if y[i, j] == 1))
            use = np.bincount([j for row in rows for j in row], minlength=n)      # fields in most of the shortest conflicts first: they decide most
            best = max(rows, key=lambda row: (max((use[j] for j in row), default=0), sum(use[j] for j in row)))
            best = sorted(best, key=lambda j: -use[j])
        for C in store["sets"]:
            if (C & E).any():
                continue
            u = np.flatnonzero(C & R)
            if len(u) < bk:
                best, bk = u.tolist(), len(u)
        return best

    def leaf(on):
        """None if F = 0 there; else a new conflict was stored."""
        cnt["leaves tested"] += 1
        bad = lb.bad(on)
        if mode == "table" or bad is None:
            return None
        if mode == "lattice":
            sub = on.copy()
            for i in np.flatnonzero(on):
                t = sub.copy()
                t[i] = False
                if lb.bad(t) is not None:
                    sub = t
            store["sets"].append(sub)
            cnt["conflicts learnt"] += 1
            return True
        piv, new = lb.lattice(on), []
        for j in ([None] if bad[0] == "W" else []) + [int(j) for j in np.flatnonzero(~on) if rs.inside(piv, lb.wl[j])]:
            k_, x_ = lb.ru.solve([] if j is None else [lb.ids[j]], [], 1, on=on)
            if k_ is not None:
                e = x_.astype(np.int64)
                if j is not None:
                    e[j] += 1
                if e.sum() <= 10:                                        # of degree <= 10 and not in the table: removed by the rules N or I; is there one of degree > 10?
                    e = beyond(lb.ru, [] if j is None else [lb.ids[j]], on, 11 - (j is not None))
                    if e is None:
                        continue
                    if j is not None:
                        e[j] += 1
                new.append(e)
        if not new:
            return None
        store["x"] = np.vstack([store["x"], *[e[None] for e in new]])
        cnt["conflicts learnt"] += len(new)
        return True

    def save(done=False):
        res = {"mode": mode, "pair blocks asked": pairs, "complete": bool(done and state["complete"]), "seconds": time.time() - t0, "counts": cnt, "share of the tree closed (even splitting)": state["share closed"], "leaves with F = 0": len(found), "leaves": found}
        json.dump(res, open(out, "w"), indent=1)
        return res

    def go(S, R, depth, w):
        # w: share of the tree below this node if every branching split evenly (only a progress measure)
        f0 = state["share closed"]
        inner(S, R, depth, w)
        if state["share closed"] - f0 < w and state["complete"]:
            state["share closed"] = f0 + w

    def inner(S, R, depth, w):
        if time.time() - t0 > float(seconds) or len(found) >= most:
            state["complete"] = False
            return
        cnt["nodes"] += 1
        cnt["deepest"] = max(cnt["deepest"], depth)
        if time.time() - state["last"] > 30:
            state["last"] = time.time()
            print(f"{time.time() - t0:.0f} s", cnt, "share closed", round(state["share closed"], 6), "found", len(found), "largest", max((f["fields on"] for f in found), default=0), flush=True)
            save()
        while (c := conflict(S, R)) is not None and len(c) <= 1:          # forced: no linear program needed
            if not c:
                cnt["closed: conflict"] += 1
                return
            R = R.copy()
            R[c[0]] = False
        big = S | R
        eff = ph.eff(big)
        if eff is None or ph.covers(eff):
            cnt["closed: no D-flat point or U(1) left"] += 1
            return
        if force is not None and (force & ~eff).any():
            cnt["closed: no D-flat point or U(1) left"] += 1             # a forced field that no D-flat point can use
            return
        S, R = S & eff, R & eff                                          # fields that no D-flat point can use play no part
        if pairs:
            short = 0
            for nm in order:
                short += max(0, want[nm] - ms.bound(nm, eff, 8))
                if short > slack:
                    cnt["closed: a pair block short"] += 1
                    return
        while True:
            c = conflict(S, R)
            if c is None:
                if leaf(S | R):
                    continue
                on = S | R
                found.append({"fields on": int(on.sum()), "on": [lb.keys[i] for i in np.flatnonzero(on)], "strong by the lattice (all orders)": lb.strong(on), "U(1) rank": dt.unbroken(on)[0], "pair blocks": {nm: ms.bound(nm, on, 8) for nm in want}})
                return
            break
        if not c:
            cnt["closed: conflict"] += 1
            return
        for i in c:
            r2 = R.copy()
            r2[i] = False
            go(S.copy(), r2, depth + 1, w / len(c))
            S, R = S.copy(), R.copy()
            S[i], R[i] = True, False

    sys.setrecursionlimit(10000)
    inside = os.environ.get("INSIDE")                                    # "file:index": only sub-supports of that support (key "found" or the best rows of the sampler)
    r0 = np.ones(n, bool) if start is None else start.copy()
    if inside:
        f, i = inside.rsplit(":", 1)
        z = json.load(open(f))
        r0 = lb.mask(z["found"][int(i)]["on"])
        print("inside", inside, int(r0.sum()), "fields", flush=True)
    s0 = np.zeros(n, bool) if force is None else force.copy()
    go(s0, r0 & ~s0, 0, 1.0)
    res = save(True)
    if start is None:
        print({k: v for k, v in res.items() if k != "leaves"}, flush=True)
    return res


def batch(path, files, out, seconds=1200, slack=0, mode="rules", each=60):
    """`tree` with PAIRS=1 inside every support of the sampler files (key rows) that misses at most `slack` pairs; the conflicts learnt are shared."""
    os.environ["PAIRS"] = "1"
    sh = tools(path)
    lb, slack, t0 = sh[0], int(slack), time.time()
    rows, seen = [], set()
    for f in files.split(";"):
        for r in json.load(open(f))["rows"]:
            if r["pairs short"] <= slack and tuple(r["on"]) not in seen:
                seen.add(tuple(r["on"]))
                rows.append(r)
    rows.sort(key=lambda r: (r["pairs short"], -r["fields on (D-flat part)"]))
    print("supports to look inside:", len(rows), flush=True)
    leaves, stopped, done = {}, 0, 0
    for r in rows:
        if time.time() - t0 > float(seconds):
            break
        q = tree(path, out + ".part", mode, float(each), sh, lb.mask(r["on"]), slack)
        done += 1
        stopped += not q["complete"]
        for z in q["leaves"]:
            leaves.setdefault(tuple(z["on"]), z)
        if done % 10 == 0 or q["leaves"]:
            print(f"{time.time() - t0:.0f} s, {done} of {len(rows)}: leaves {len(leaves)}, not finished {stopped}, monomials learnt {len(sh[4]['x']) - len(lb.x)}", flush=True)
            json.dump({"mode": mode, "pairs allowed short": slack, "supports looked inside": done, "of": len(rows), "not finished": stopped, "leaves": list(leaves.values())}, open(out, "w"), indent=1)
    json.dump({"mode": mode, "pairs allowed short": slack, "supports looked inside": done, "of": len(rows), "not finished": stopped, "leaves": list(leaves.values())}, open(out, "w"), indent=1)
    print("end", done, len(leaves), stopped, flush=True)


def forced(path, out, seconds=1200, mode="rules", each=60, column=1):
    """Complete by cases: every pair block at the wanted rank needs a mass for each column of the d even block, so the support contains the fields of one monomial of the chosen column
    (at most 8 vevs, table). For each minimal field set of those monomials that has F = 0 itself, `tree` with these fields on, PAIRS=1; the conflicts learnt are shared."""
    os.environ["PAIRS"] = "1"
    sh = tools(path)
    lb, ms, t0 = sh[0], sh[3], time.time()
    t, rr, cc = ms.bl["d even"]
    e, x, deg = ms.rows[t]
    m = (e[:, 1] == cc[int(column)]) & np.isin(e[:, 0], rr) & (deg <= 8)
    sets = {tuple(np.flatnonzero(z).tolist()) for z in x[m]}
    sets = sorted((q for q in sets if not any(set(p) < set(q) for p in sets)), key=lambda q: (len(q), q))
    res = {"mode": mode, "column of the d even block": int(column), "monomials": int(m.sum()), "minimal field sets": len(sets), "sets": [], "leaves": []}
    todo = []
    for q in sets:
        on = np.zeros(lb.n, bool)
        on[list(q)] = True
        if (lb.x[:, ~on].sum(1) >= 2).all():
            todo.append(on)
    res["sets with F = 0 to degree 10 by themselves"] = len(todo)
    print(len(sets), "minimal sets,", len(todo), "to search", flush=True)
    leaves = {}
    for on in todo:
        left = float(seconds) - (time.time() - t0)
        if left < 1:
            break
        q = tree(path, out + ".part", mode, min(float(each), left), sh, None, 0, on)
        for z in q["leaves"]:
            leaves.setdefault(tuple(z["on"]), z)
        res["sets"].append({"on": [lb.keys[i] for i in np.flatnonzero(on)], "complete": q["complete"], "leaves": len(q["leaves"]), "nodes": q["counts"]["nodes"], "share closed": q["share of the tree closed (even splitting)"]})
        res |= {"searched": len(res["sets"]), "complete": sum(r["complete"] for r in res["sets"]), "leaves": list(leaves.values()), "seconds": time.time() - t0}
        json.dump(res, open(out, "w"), indent=1)
        print(f"{time.time() - t0:.0f} s", len(res["sets"]), "of", len(todo), "complete", res["complete"], "leaves", len(leaves), "nodes", q["counts"]["nodes"], "share", round(res["sets"][-1]["share closed"], 4), "learnt", len(sh[4]["x"]) - len(lb.x), flush=True)
    print("end", res["searched"], res["complete"], len(leaves), flush=True)


def finite(path, file, out, most=10):
    """Turns `no term up to exponent 40` into a statement at all orders where possible. For every F equation (and the term with every field on) that the lattice
    allows on a support: the real relaxation (n >= 0, a >= 0) of the integer system. Empty: no term at any order (Farkas). Bounded with every exponent <= 40:
    the integer program with exponents <= 40 was complete, so no term at any order. Unbounded: only `up to exponent 40`, and then the same program with <= 1000."""
    from scipy.optimize import linprog

    lb = tools(path)[0]
    ru, n = lb.ru, lb.n
    res = []
    for z in sorted(json.load(open(file))["leaves"], key=lambda z: -sum(z["pair blocks"].values()) - z["fields on"] / 100)[: int(most)]:
        on = lb.mask(z["on"])
        bad, piv = lb.bad(on), lb.lattice(on)
        targets = [] if bad is None else ([None] if bad[0] == "W" else []) + [int(j) for j in np.flatnonzero(~on) if rs.inside(piv, lb.wl[j])]
        rows, bounds = {}, [(0, None if on[i] else 0) for i in range(n)] + [(0, None)] * (ru.nv - n - 2) + [(None, None)] * 2
        for j in targets:
            b = ru.rhs([] if j is None else [lb.ids[j]], [], 1)
            r = linprog(np.zeros(ru.nv), A_eq=ru.A, b_eq=b, bounds=bounds, method="highs")
            nm = "all on" if j is None else lb.keys[j]
            if r.status == 2:
                rows[nm] = "empty at all orders (real relaxation)"
                continue
            top = 0.0
            for i in np.flatnonzero(on):
                c = np.zeros(ru.nv)
                c[i] = -1
                r = linprog(c, A_eq=ru.A, b_eq=b, bounds=bounds, method="highs")
                top = max(top, np.inf if r.status == 3 else -r.fun if r.status == 0 else np.inf)
                if top > 40:
                    break
            if top <= 40:
                rows[nm] = f"empty at all orders (exponents bounded by {top:.1f}, integer program complete)"
            else:
                old, ru.top = ru.top, 1000
                k_, x_ = ru.solve([] if j is None else [lb.ids[j]], [], 1, on=on)
                ru.top = old
                rows[nm] = "none with exponents <= 1000 (relaxation not bounded by 40)" if k_ is None else f"a term with {k_} vevs: {st.mono(lb.keys, x_)}"
        res.append({**z, "equations the lattice allows": rows, "F = 0 at all orders by G, S, H, P": all(v.startswith("empty") for v in rows.values())})
        print(z["fields on"], z["pair blocks"], res[-1]["F = 0 at all orders by G, S, H, P"], {k: v[:60] for k, v in rows.items()}, flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"tree": tree, "batch": batch, "finite": finite, "forced": forced}[a[0]](*a[1:])
