# ruff: noqa: E501
"""Discrete symmetries that protect the proton in the 91 contents of a2cubed-wide (task wide-proton, point 1).

Uses a2cubed_proton_{sym,vacuum}.py (830d24ca) unchanged. Added here: order 6 (each D-flat order-2 character with rank-3 Yukawas is multiplied by every
order-3 character, which is complete because the order-2 part of a good one is itself such a character) and the exact D-flat point right after the scan.
`left` = roots without Standard Model charge or with it that the largest exact D-flat set found does not break: must be 0.
Run: python FILE a2cubed_wide.json DEFINITIONS_OUT.json OUT.jsonl ORDERS(2,3,6,4) open|closed|KEY ...
     python FILE control DEFINITIONS.json CHECK.jsonl OUT.jsonl ORDERS ROW ...
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np


def definitions(wide, out):
    """The 91 in the format of a2cubed_check_models.load, ordered: force rule open first, then rank of the list."""
    d = json.load(open(wide, encoding="utf8"))
    ok = [m for m in d["models"] if all(m["passes [P<=18, F3, F4, F5]"])]
    ok.sort(key=lambda m: (not m["force rule leaves it open"], m["rank"]))
    if not Path(out).exists():
        cases = {k: v | {"432 chi": [0] * 22} for k, v in d["cases"].items()}  # chi is not used by the engine
        json.dump({"cases": cases, "models": ok}, open(out, "w", encoding="utf8"))
    return ok


def scan(g, n, block=1 << 14):
    """Characters of prime order n that ps.Group.scan(n, five=True) keeps: the same tests, but the phases of a type are computed only for the characters
    still alive. Yields rows; g.tried and g.massive are set as there."""
    size = [n if d == 0 or d % n == 0 else 1 for d in g.div]
    co = np.array([[int(v) % n for v in r] for r in g.co], np.float32)
    eat = np.array([[int(v) % n for v in r] for r in g.eat], np.float32).reshape(-1, len(g.div))
    wv = np.array([int(v) % n for v in g.w], np.int64)
    pairs = sorted(g.pairs(), key=lambda p: (len(g.set.get(p[0], [])) + len(g.set.get(p[1], [])), p))
    total = int(np.prod(size))
    g.tried = g.massive = 0

    def count(x, t):
        c = np.zeros((len(x), n), np.int16)
        ids = g.set.get(t, [])
        if ids:
            p = np.rint(x @ co[ids].T).astype(np.int16) % n
            for q in range(n):
                c[:, q] = (p == q).sum(1)
        e = [k for k, s in enumerate(g.eat_type) if s == t]
        if e:
            p = np.rint(x @ eat[e].T).astype(np.int16) % n
            for q in range(n):
                c[:, q] -= (p == q).sum(1).astype(np.int16)
        return c

    for lo in range(0, total, block):
        chi = np.array(np.unravel_index(np.arange(lo, min(total, lo + block)), size)).T
        for k, d in enumerate(g.div):
            if d:
                chi = chi[chi[:, k] * d % n == 0]
        g.tried += len(chi)
        w, keep = chi @ wv % n, {}
        for ta, tb in pairs:
            if not len(chi):
                break
            x = chi.astype(np.float32)
            ca, cb = count(x, ta), count(x, tb)
            j = (w[:, None] - np.arange(n)) % n
            if ta == tb:
                ok = ~(ca - np.take_along_axis(ca, j, 1)).any(1)
            else:
                m = np.minimum(ca, np.take_along_axis(cb, j, 1)).sum(1)
                ok = (np.minimum(ca.sum(1), cb.sum(1)) - m <= (ps.HU in (ta, tb))) & (ca.min(1) >= 0) & (cb.min(1) >= 0)
            chi, w, ca, cb, j = chi[ok], w[ok], ca[ok], cb[ok], j[ok]
            keep = {t: c[ok] for t, c in keep.items()}
            if ta != tb and tb in ps.FAM:
                keep[tb] = cb - np.minimum(cb, np.take_along_axis(ca, j, 1))
                if tb == ps.L:
                    keep["Hu"], keep["Hu all"], keep["L all"] = ca - np.minimum(ca, np.take_along_axis(cb, j, 1)), ca, cb
        if len(chi):
            ok = (np.rint(chi.astype(np.float32) @ co[g.s].T).astype(np.int16) % n == 0).sum(1) >= g.r
            chi, w, keep = chi[ok], w[ok], {t: c[ok] for t, c in keep.items()}
        g.massive += len(chi)
        if len(chi):
            yield from chi[ps.five_filter(w, n, *(keep[t].astype(np.int64) for t in (ps.Q, ps.U, ps.D, ps.E, "Hu", ps.L, "Hu all", "L all")))]


def six(g, two):
    """Order 6: scan with the order-2 characters `two` as parents."""
    size = [1 if d and d % 3 else 3 for d in g.div]
    out, tried, massive = [], 0, 0
    for a in two:
        w = [3 * int(x) for x in a]
        # Group.scan lifts mod 2 characters by the p = 2 part; here the lift is the order-3 part, so the blocks are built by hand
        total = int(np.prod(size))
        for lo in range(0, total, 1 << 14):
            b = np.array(np.unravel_index(np.arange(lo, min(total, lo + (1 << 14))), size)).T
            tried += len(b)
            for chi in screen(g, (2 * b + w) % 6):
                massive += 1
                opts = g.test([(chi, 6)])
                gr = ps.best(opts)
                if ps.ORDER.index(gr) < 2 and g.flat(g.even([(chi, 6)])):
                    out.append((chi, gr))
    return out, tried, massive


def screen(g, chi, n=6):
    """Rows of chi (values mod n) for which every extra pair but one Higgs pair may weigh. Same test as Group.scan."""
    for k, d in enumerate(g.div):
        if d:
            chi = chi[chi[:, k] * d % n == 0]
    co = np.array([[int(x) % n for x in r] for r in (*g.co, g.w)], np.float32)
    x = np.rint(chi.astype(np.float32) @ co[g.s].T).astype(np.int32) % n
    i = np.flatnonzero((x == 0).sum(1) >= g.r)
    for lo in range(0, len(i), 1 << 10):
        c = chi[i[lo : lo + (1 << 10)]]
        x = np.rint(c.astype(np.float32) @ co.T).astype(np.int32) % n
        eat = np.array([[int(v) % n for v in r] for r in g.eat], np.float32).reshape(-1, len(g.div))
        ex = np.rint(c.astype(np.float32) @ eat.T).astype(np.int32) % n
        ok = np.ones(len(c), bool)
        j = (x[:, -1][:, None] - np.arange(n)) % n
        for ta, tb in g.pairs():
            ca, cb = (g.count(x, g.set.get(t, []), ex, t, n) for t in (ta, tb))
            if ta == tb:
                ok &= np.abs(ca - np.take_along_axis(ca, j, 1)).sum(1) == 0
            else:
                m = np.minimum(ca, np.take_along_axis(cb, j, 1)).sum(1)
                ok &= (np.minimum(ca.sum(1), cb.sum(1)) - m <= (ps.HU in (ta, tb))) & (ca.min(1) >= 0) & (cb.min(1) >= 0)
        yield from c[ok]


def exact_point(g, on):
    s = pv.point(g, on)
    if s is None:
        try:
            z = pv.solve_d(g, on)
        except KeyError:  # the solver needs all components of a hidden multiplet to be neutral; not so when a larger group is broken
            return None, None, "solver not applicable"
        return None, None, z and {"residual": z[1], "generators left": z[2]}
    return s, pv.exact(g, s), None


def model(name, f, orders, out, most=200):
    t0 = time.time()
    for m in f.mult:
        m.pop("odd", None)
    g = ps.Group(f)
    print(name, "G0", g.div, "W", [int(x) for x in g.w], "neutral", len(g.s), "eaten", len(g.eaten), "flat", bool(g.flat(range(len(g.s)))), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
    res, good = {}, []
    for n in (o for o in orders if o in (2, 3)):
        got = Counter()
        for chi in (c for c in scan(g, n) if ps.canonical(c, n)):  # five_filter: nothing of grade A or B is lost
            gr = ps.best(g.test([(chi, n)]))
            fl = bool(g.flat(g.even([(chi, n)])))
            got[f"{gr}, {'D-flat' if fl else 'not D-flat'}"] += 1
            if fl and gr in "AB":
                good.append((n, chi, gr))
        res[n] = {"characters": g.tried, "masses allowed": g.massive, **got}
        print("  order", n, res[n], f"{time.time() - t0:.0f} s", flush=True)
    if 6 in orders:
        two = [c for blk in g.scan(2) for c in blk if any(c) and max((min(o["ranks"]) for o in g.test([(c, 2)])), default=0) == 3 and g.flat(g.even([(c, 2)]))]
        size = len(two) * 3.0 ** sum(d == 0 or d % 3 == 0 for d in g.div)
        if size > 1.2e7:
            res[6] = {"skipped": size}
        else:
            got, tried, massive = six(g, two)
            res[6] = {"parents": len(two), "characters": tried, "masses allowed": massive, "D-flat": dict(Counter(x for _, x in got))}
            good += [(6, c, x) for c, x in got]
        print("  order 6", res[6], f"{time.time() - t0:.0f} s", flush=True)
    good = sorted((x for x in good if ps.ORDER.index(x[2]) < 2), key=lambda x: (x[2], x[0]))
    rec = {**name, "divisors": g.div, "W": [int(x) for x in g.w], "neutral": len(g.s), "orders": res, "grades (Cartan)": dict(Counter(f"{x[2]}{x[0]}" for x in good)), "points": []}
    failed = 0
    for n, chi, gr in good[:most]:
        on = g.even([(chi, n)])
        s, y, z = exact_point(g, on)
        if y is None:
            failed += 1
            rec.setdefault("no exact point", []).append([n, [int(c) for c in chi], gr, z])
            continue
        gens = pv.kept(g, s)
        opts = g.test(gens)
        b = ps.best(opts) if opts else "-"
        o = min(opts, key=lambda q: (ps.ORDER.index(q["grade"]), q["mu"])) if opts else None
        rec["points"].append({"n": n, "chi": [int(c) for c in chi], "grade": b, "group": [k for _, k in gens], "vevs": len(s), "even": len(on), "roots left": pv.roots_left(g, s),
                              "mu allowed": o and o["mu"], "exchange": pv.exchange(g, gens) if o else None, "phases": o and {k: str(v) for k, v in o["phases"].items()},
                              "set": [[int(v) for v in g.comp[g.s[p]]] for p in s], "|v|^2": [str(v) for v in y]})
    p = [x for x in rec["points"] if x["grade"] in "AB" and not x["roots left"]]
    rec["pass 1"] = bool(p)
    rec["best"] = min((x["grade"] for x in p), default=None)
    rec["seconds"], rec["peak MB"] = round(time.time() - t0), round(cm.memory())
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(rec, separators=(",", ":"), default=int) + "\n")
    print("  =>", rec["pass 1"], rec["best"], rec["grades (Cartan)"], "exact points", len(p), "without", failed, rec["seconds"], "s", rec["peak MB"], "MB", flush=True)


def main(wide, defs, out, orders, *which):
    orders = tuple(map(int, orders.split(",")))
    if wide == "control":
        check, out, orders, rows = out, sys.argv[4], tuple(map(int, sys.argv[5].split(","))), sys.argv[6:]
        known = ps.rows(check)
        for r in map(int, rows):
            model({"key": f"content {r}"}, rf.load(defs, r, *known[r][:2]), orders, out)
        return
    ms = definitions(wide, defs)
    done = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for row, m in enumerate(ms):
        o = m["force rule leaves it open"]
        if m["key"] in done or not ({"open" if o else "closed", m["key"]} & set(which)):
            continue
        name = {"row": row, "key": m["key"], "case": m["case"], "P": m["P"], "force rule": o, "separate": m["SM a separate factor"]}
        try:
            model(name, rf.load(defs, row, *m["engine (order of planes, torsion)"]), orders, out)
        except (AssertionError, MemoryError) as e:
            print(name, "ERROR", repr(e), flush=True)
            with open(out + ".err", "a", encoding="utf8") as h:
                h.write(f"{m['key']} {e!r}\n")


if __name__ == "__main__":
    if sys.argv[1] == "control":
        main("control", sys.argv[2], sys.argv[3], "0")
    else:
        main(*sys.argv[1:])
