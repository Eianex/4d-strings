# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): complete search by cases for the supports with F = 0 at all orders (rules G, S, H, P, exponents <= 40; table to degree 10)
that give mass to EVERY pair with at most 8 vevs (table), have a D-flat point and leave no U(1) on Standard Model states.

Every pair block at its wanted rank needs, for each row (or column) of the block, at least one monomial of the table with all its fields on. So the support contains, for each
such row, one of the minimal field sets of its monomials. The cases are the unions, built one row at a time; a union is kept only if
  no known term has at most one field off (table, and the terms beyond the table learnt here: both conditions pass to subsets, so a bad union can be dropped);
  the largest support around it (the fields that can still be added one by one) has a D-flat point with the fields of the union on, no U(1) left on Standard Model states and every pair block at
  the wanted rank (matching bound).
Unions that contain another one are dropped. If nothing is left after some row, no such support exists. If something is left, `tree` closes each one.
cases X.pkl OUT.json SECONDS [EACH]      environment: RULES=all (terms beyond the table must pass the complete rules; not decided, or degree > 13, counts as removed), LEARN=0 (table only), KNOWN=file (control)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE cases ...
"""

import json
import os
import sys
import time

import numpy as np
import rsym_551d as rs
import rsym_551d_tree as tr


def minimal(sets):
    """The sets (rows of a boolean matrix) that contain no other one."""
    a = np.unique(np.asarray(sets, bool), axis=0)
    a = a[np.argsort(a.sum(1), kind="stable")]
    f = a.astype(np.float32)
    size, keep = a.sum(1), np.ones(len(a), bool)
    for i in range(0, len(a), 2000):
        g = f @ f[i:i + 2000].T                                          # size of the intersections
        sub = g == size[None, i:i + 2000]                                # set j (column) inside set k (row)
        sub[np.arange(i, min(i + 2000, len(a))), np.arange(min(2000, len(a) - i))] = False
        keep &= ~sub.any(1)
    return a[keep]


def cases(path, out, seconds, each=30):
    os.environ["PAIRS"] = "1"
    full = os.environ.get("RULES", "GSHP") == "all"                      # all: a term beyond the table is used only if the complete rules (G, S, H, P, N, I) allow it
    learning, known = os.environ.get("LEARN", "1") == "1", os.environ.get("KNOWN")
    t0, seconds = time.time(), float(seconds)
    sh = tr.tools(path)
    lb, _, ph, ms, store = sh
    n = lb.n
    want = {nm: min(len(r), len(c)) - (nm == "Higgs") for nm, (t, r, c) in ms.bl.items()}
    need = {}
    for nm, (t, rr, cc) in ms.bl.items():
        if nm == "Higgs":
            continue
        e, x, deg = ms.rows[t]
        base = np.isin(e[:, 0], rr) & np.isin(e[:, 1], cc) & (deg <= 8)
        for side, ids, other in ((0, rr, cc), (1, cc, rr)):
            if len(ids) <= len(other):
                for k, r in enumerate(ids):
                    need[f"{nm} {'row' if side == 0 else 'column'} {k}"] = minimal(x[base & (e[:, side] == r)] > 0)

    gone = {}                                                            # the terms found beyond the table, by the rule that removes them
    old = [lb.mask(r["on"]) for r in json.load(open(known))["found"]] if known else []
    old = [o for o in old if (store["x"][:, ~o].sum(1) >= 2).all() and all(ms.bound(nm, o, 8) >= want[nm] for nm in want)]

    def good(a):
        """Rows of a that no known term forbids, and the fields that can still be added to each."""
        x = store["x"]
        d = x.sum(1)[None] - a.astype(np.int32) @ x.T.astype(np.int32)   # total degree in the fields off
        return (d >= 2).all(1)

    def room(s):
        x = store["x"]
        d = x.sum(1) - x[:, s].sum(1)
        t = x[d <= 11]
        d = d[d <= 11]
        r = np.array([s[i] or bool((d - t[:, i] >= 2).all()) for i in range(n)])
        return r

    def alive(s):
        eff = ph.eff(room(s))
        if eff is None or (s & ~eff).any() or ph.covers(eff):
            return False
        return all(ms.bound(nm, eff, 8) >= want[nm] for nm in want)

    def learn(s):
        """Terms beyond the table with at most one field off the union: stored; True if there is one."""
        bad = lb.bad(s) if learning else None
        if bad is None:
            return False
        piv, new = lb.lattice(s), []
        for j in ([None] if bad[0] == "W" else []) + [int(j) for j in np.flatnonzero(~s) if rs.inside(piv, lb.wl[j])]:
            e = tr.beyond(lb.ru, [] if j is None else [lb.ids[j]], s, 11 - (j is not None))
            if e is not None:
                if j is not None:
                    e[j] += 1
                ids = tuple(sorted(int(lb.ids[i]) for i in np.flatnonzero(e) for _ in range(int(e[i]))))
                try:
                    why = lb.c.allowed(ids, why=True) if len(ids) <= 13 else f"degree {len(ids)}: N, I not tried"
                except AssertionError:                                   # rule I: the block of monomials is above the limit of hidden_exact
                    why = "I not decided"
                gone[why or "allowed"] = gone.get(why or "allowed", 0) + 1
                if why == "" or not full:
                    new.append(e)
        if new:
            store["x"] = np.vstack([store["x"], *[e[None] for e in new]])
        return bool(new)

    for k in need:
        need[k] = need[k][np.concatenate([good(need[k][i:i + 500]) for i in range(0, len(need[k]), 500)])]
    print({k: len(v) for k, v in need.items()}, flush=True)
    res = {"cases of each row": {k: len(v) for k, v in need.items()}, "steps": [], "complete": False}
    cur, left = np.zeros((1, n), bool), dict(need)
    while left:
        # the next row: the one with fewest new unions (counted exactly up to a sample of the present ones)
        smp = cur[np.random.default_rng(0).permutation(len(cur))[:60]]
        cost = {k: np.mean([1 if (v <= s).all(1).any() else good(v | s).sum() for s in smp]) for k, v in left.items()}
        k = min(cost, key=cost.get)
        v = left.pop(k)
        nxt = []
        for s in cur:
            if (v <= s).all(1).any():
                nxt.append(s[None])
                continue
            u = v | s
            nxt.append(u[good(u)])
        a = minimal(np.vstack(nxt)) if nxt else cur[:0]
        made, stop = len(a), False
        keep = np.zeros(len(a), bool)
        for i, s in enumerate(a):
            if time.time() - t0 > seconds:
                stop = True
                break
            keep[i] = good(s[None])[0] and alive(s) and not learn(s) and alive(s)
        res["steps"].append({"row": k, "unions": made, "tested": made if not stop else i, "left": int(keep.sum()), "terms learnt": len(store["x"]) - len(lb.x), "terms found by rule": dict(gone), "seconds": time.time() - t0})
        if old:                                                          # control: every known support must contain a union that is kept
            res["steps"][-1]["known supports, and those that contain a union kept"] = [len(old), int(sum((~a[keep][:, ~o].any(1)).any() for o in old))]
        print(res["steps"][-1], flush=True)
        json.dump(res, open(out, "w"), indent=1)
        if stop:
            print("time over: not complete", flush=True)
            return
        cur = a[keep]
        if not len(cur):
            break
    res["terms learnt beyond the table"] = [{lb.keys[i]: int(r[i]) for i in np.flatnonzero(r)} for r in store["x"][len(lb.x):]]
    res["complete"], res["cases left after every row"] = True, len(cur)
    leaves, n_ok = {}, 0
    for s in cur:
        if time.time() - t0 > seconds:
            break
        q = tr.tree(path, out + ".part", "rules" if learning else "table", float(each), sh, None, 0, s)
        n_ok += q["complete"]
        for z in q["leaves"]:
            leaves.setdefault(tuple(z["on"]), z)
    res |= {"cases closed by the tree": n_ok, "supports found": list(leaves.values()), "seconds": time.time() - t0}
    res["complete"] = n_ok == len(cur)
    json.dump(res, open(out, "w"), indent=1)
    print("end: cases left", len(cur), "closed", n_ok, "supports", len(leaves), "complete", res["complete"], flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    {"cases": cases}[a[0]](*a[1:])
