# ruff: noqa: E501, E731
"""core-m1ten: which of the ten fields of B can be switched off in M1 (551D40AD725A)?  (report core-m1ten.md, R13620 to R13639)

table : for each of the ten: D = 0, generators broken, masses by classes, octet and triplet, equations with one product, to ten fields
fall  : the same with the integer programme of core_pairtest.py (multiplets, the other fields kept on), to six fields
half  : one half only of the doublets 59, 69, 101, 115: products with every field on, to 14 fields; least product when 60.0 is off
check : stored points (data/core_m1ten.json): D, F and the generators in 60 digits, repository files only
Folders and variables as in core_m1both.py.  WORK must be an empty folder of your own: lists of products are kept there.  Each command under a minute.
core_m1ten_build/ keeps the programs that made the data, as they were run (paths of that session): s2 solves, hi and up go to eight and twelve fields, ref refines, mass, ext, hg, gen give the masses.
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=... PYTHONPATH=../../../src:. python core_m1ten.py <command>
"""
import json
import pickle
import sys
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
DATA = Path(__file__).resolve().parents[1] / "data"
TEN = (["3.0"], ["35.1"], ["48.0"], ["56.0"], ["59.1", "59.2"], ["60.0"], ["115.0", "115.1"], ["118.0"], ["123.0"], ["131.0"])
HALF = ["59.2", "115.1", "69.1", "101.1"]
WHOLE = {f"{m}.{h}": m for m, hs in (("59", "12"), ("69", "01"), ("101", "12"), ("115", "01"), ("0", "35")) for h in hs}
whole = lambda w: tuple(sorted(WHOLE.get(x, x) for x in w))


def words():
    """products to ten fields with at most one field that is off, exact zeros out"""
    import core_review1_terms as ct
    fn = ct.WORK / "ten_products.pkl"
    if not fn.exists():
        out = []
        for k in range(3, 11):
            for f in [None, *(j for j in ct.NEU if j not in ct.ON)]:
                out += [tuple(sorted(ct.NAME[q] for q in [*([] if f is None else [f]), *(ct.ON[i] for i in r)])) for r in (ct.pure(k) if f is None else ct.products([f], k - 1))]
        fn.write_bytes(pickle.dumps(out))
    order = {n: i for i, n in enumerate(ct.NAME)}
    zero = {k for k, v in json.loads((DATA / "core_review1.json").read_text())["neutral"].items() if v == "zero"}
    return [w for w in pickle.loads(fn.read_bytes()) if " ".join(sorted(w, key=order.get)) not in zero], [ct.NAME[j] for j in ct.ON]


def one(L, on, top):
    """fields whose equation has a single product (invariants of the hidden doublets counted once)"""
    e, on = defaultdict(set), set(on)
    for w in L:
        off = [f for f in w if f not in on]
        if len(w) <= top and len(off) < 2:
            for f in off or set(w):
                e[WHOLE.get(f, f)].add(whole(w))
    return {f: " ".join((Counter(next(iter(v))) - Counter([f])).elements()) for f, v in e.items() if len(v) == 1}


def table():
    import core_fair1 as c
    import core_m1both as b
    from scipy.optimize import linprog
    c.load()
    L, ON = words()
    r = np.random.default_rng(0)
    for off in TEN:
        on = [n for n in ON if n not in off]
        q, n = c.RAWQ[[c.back[c.at[x]] for x in on]] / 432., len(on)
        d = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[q.T, np.zeros(22)], b_eq=-c.TR, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, .5)] * n + [(0, 1)])
        ids, x = sorted(c.at[k] for k in on), np.zeros(len(c.FL), complex)
        x[[c.back[i] for i in ids]] = r.normal(size=n) + 1j * r.normal(size=n)
        s = np.linalg.svd(np.array(c.moved(x)), compute_uv=False)
        z = c.look(c.m.lattice(c.ct.neu[ids]))
        o = b.octet(ids)(dict.fromkeys(ids, .3))
        print("off", *off, "| D = 0", "no" if d.x is None else "yes", "| generators broken", int((s > 1e-9 * s[0]).sum()), "| nine masses, mixing, neutrinos by classes", any(map(c.chosen, z["higgs"])), "| octet and triplet: values", len(o[0][1]) if o else None)
        for top in (4, 7, 9, 10):
            print("    one product, to", top, "fields:", one(L, on, top), flush=True)


def fall():
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_array
    L, ON = words()
    M, on = sorted({whole(w) for w in L}, key=lambda t: (len(t), t)), {WHOLE.get(n, n) for n in ON}

    def solve(products, dead, secs=10, big=60.):
        fields, var, rows, both = sorted({a for m in products for a in m} | on), [], [], {}
        new = lambda *v: var.append(v) or len(var) - 1
        N = {a: new(float(a in on and a not in dead), float(a not in dead), 1, float(a not in on)) for a in fields}

        def every(s):
            if len(s) == 1:
                return N[next(iter(s))]
            if s not in both:
                w = both[s] = new(0, 1, 0, 0.)
                rows.extend(({w: 1., N[a]: -1.}, -np.inf, 0.) for a in s)
                rows.append(({w: 1.} | {N[a]: -1. for a in s}, 1. - len(s), np.inf))
            return both[s]
        eq = {a: {} for a in fields}
        for m in products:
            y, T, g = every(frozenset(m)), new(-big, big, 0, 0.), new(0, 1, 1, 0.)
            rows.extend([({T: 1., y: -big}, -np.inf, 0.), ({T: 1., y: big}, 0., np.inf), ({T: 1., g: -big - 1, y: -1.}, -big - 1, np.inf), ({T: 1., g: -big - 1, y: 1.}, -np.inf, 0.)])
            for a in set(m):
                eq[a][T] = float(m.count(a))
        rows.extend((v, 0., 0.) for v in eq.values() if v)
        for i in fields:
            z = [every(frozenset(m) - {i}) for m in products if m.count(i) == 1]
            for a in z:
                q = Counter(z)
                q[a] -= 2
                rows.append(({k: float(v) for k, v in q.items()} | {N[i]: 1.}, 0., np.inf))
        A = csr_array(([v for q, *_ in rows for v in q.values()], ([i for i, (q, *_) in enumerate(rows) for _ in q], [k for q, *_ in rows for k in q])), shape=(len(rows), len(var)))
        lo, up, whole_, cost = zip(*var, strict=True)
        o = milp(np.array(cost), constraints=LinearConstraint(A, [q[1] for q in rows], [q[2] for q in rows]), bounds=Bounds(lo, up), integrality=np.array(whole_), options={"time_limit": secs})
        return o.message.split("(")[0].strip() if o.x is None else ("more fields needed", [a for a in fields if o.x[N[a]] > .5 and a not in on])
    for dead in (["35.1"], ["56.0"], ["60.0"], ["115"], ["118.0"], ["123.0"], ["131.0"]):
        print("off", *dead, "| to six fields:", solve([m for m in M if len(m) <= 6], dead), flush=True)


def half():
    import core_m1scale as sc
    import core_review1_terms as ct
    from scipy.optimize import Bounds, LinearConstraint, milp
    ON = list(ct.ON)
    f = [j for j in ON if ct.NAME[j] != "60.0"]
    rows, rhs = sc.system(f)
    z = milp(np.r_[np.ones(len(f)), np.zeros(8)], constraints=LinearConstraint(np.array(rows, float), rhs, rhs), integrality=np.ones(len(f) + 8), bounds=Bounds(0, np.r_[np.full(len(f), 40), np.full(8, 400)]))
    print("60.0 off, products of any length with every field on:", z.message)
    for off in (sys.argv[2:] or ["131.0"]):
        ct.ON = [j for j in ON if ct.NAME[j] not in [off, *HALF]]
        ct.table.cache_clear()
        q = ct.ON.index(ct.NAME.index("60.0"))                  # every such product holds 60.0 (R13280)
        for k in range(3, 15):
            for r in sorted({tuple(sorted([q, *r])) for r in ct.products([ct.ON[q]], k - 1)}):
                w = [ct.NAME[ct.ON[i]] for i in r]
                held = [f"{e}: {' '.join(p)}" for e, p in (("79.0", ["10.1", "80.0"]), ("79.0", ["48.0", "101.2", "115.0"]), ("16.0", ["10.1", "28.0"]), ("16.0", ["69.0", "101.2"]), ("94.1", ["111.0", "119.0"]), ("94.1", ["112.0", "118.0"])) if not Counter(p) - Counter(w)]
                print("off", off, "and one half of each doublet |", k, "fields:", *w, "| holds a product of the equation of", held, flush=True)


def check():
    import core_review1 as c1
    import mpmath as mp
    mp.mp.dps = 60
    tr = [int(q) for q in np.rint(c1.Q.sum(0)).astype(int)]
    for tag, z in json.loads((DATA / "core_m1ten.json").read_text())["points"].items():
        n, y = len(z["names"]), [mp.mpf(v) for v in z["log values, phases"]]
        x = {a: mp.exp(y[i] + 1j * y[n + i]) for i, a in enumerate(z["names"])}
        F = {f: mp.fsum(mp.mpc(*c) * mp.fprod(x[a] for a in w) for c, w in v) for f, v in z["equations"].items()}
        D = [mp.fsum(int(c1.Q[r, k]) * abs(x[a])**2 for r, a in zip(z["raw"], z["names"], strict=True)) / 432 + mp.mpf(tr[k]) / 432 / (48 * mp.pi**2) for k in range(22)]
        v = dict(zip(z["raw"], x.values(), strict=True))
        off = [mp.fsum(e[2] * mp.conj(v[e[0]]) * v[e[1]] for e in g if e[0] in v and e[1] in v) for _, g in c1.Q4["generators"]]
        s = np.linalg.svd(c1.moved({a: complex(b) for a, b in v.items()}), compute_uv=False)
        a = {k: float(abs(b)) for k, b in x.items()}
        print(tag, "| values", n, f"from {min(a.values()):.1e} to {max(a.values()):.2f} | equations", len(F), "with one product", [f for f, q in z["equations"].items() if len(q) == 1],
              "| V", mp.nstr(mp.fsum(abs(q)**2 for q in F.values()) + mp.fsum(q * q for q in D) / 2 + mp.fsum(abs(q)**2 for q in off) / 2, 2), "| generators broken", int((s > 1e-9 * s[0]).sum()), "of 34 | coefficients", z["coefficients"])


if __name__ == "__main__":
    {"table": table, "fall": fall, "half": half, "check": check}[sys.argv[1]]()
