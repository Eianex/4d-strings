# ruff: noqa: E501
"""Vacua of B565D9970A05 that must keep y_t >= 0.4 from the start, with the exact cubic and quartic coefficients (task b565-top-rule).

`exact`: a table of b565_walk.py with the coefficients of data/b565_top_rule_quartic.json put in (terms of three and four fields, W, masses and Yukawas), the terms that are
zero taken out, and the hidden generators with the phases of the same vertex operators (then the exact terms must be invariant: checked). A quartic term counts g_st = 1.12
times lambda in units where W = C phi^3 + ... and vevs are in 1/sqrt(alpha'); one over the factorials of repeated fields. Higher terms are drawn as before.
Not fixed: the relative sign between the two weak components of each H (cubic Q u H uses one, the mass H L the other).
`walk`: the cost is 60 + 15 log10(0.4 / y_t) until y_t >= 0.4, and only then the cost of b565_walk.py; starts near the sets of b565_top_rule_sets.py.
A point counts only if every F and D equation is zero against the size of its own terms (b565_top_rule_true.py).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE exact TABLE.pkl OUT.pkl | python FILE walk TABLE.pkl SEED SECONDS OUT.json [K] [SCAN SECONDS] [SETS.jsonl] | python FILE on_sets TABLE.pkl SEED OUT.jsonl SETS.jsonl [K] [TRIES] [SECONDS]
"""

import json
import pickle
import sys
import time
from collections import Counter
from math import factorial, pi

import a2cubed_28_joint_walk as wk
import a2cubed_51_check_rules as ru
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_top_rule_true as tz
import b565_walk as bk
import numpy as np

GST, YT, STRICT = 1.12, 0.4, True
FILE = ru.DATA / "b565_top_rule_quartic.json"


def values():
    """{fields: coefficient in W, None if not known}; a term that is allowed by the rules and absent here has more than four fields."""
    q = json.loads(FILE.read_text())
    f = lambda t: np.prod([factorial(k) for k in Counter(t).values()])  # noqa: E731
    out = {tuple(sorted(t)): z / f(t) for t, z in q["C3"]} | {tuple(sorted(t)): GST * z / f(t) for t, z in q["lambda"]}
    osc = {tuple(sorted(t)): z / f(t) for t, z in q["C3 oscillator"]}
    return out, osc, {tuple(sorted(t)) for t in q["unknown"]}, q["generators"]


def legs_of(d, c, t):
    """Lists of components of every leg of the tensor t, as in b565_walk.table."""
    ph, val = d["phase"], None
    del val
    x = d["parity"]
    g = lambda n, w, p=None: [c.comp(k, *w) for k in c.by[n] if p is None or x[k] == p % 2]  # noqa: E731
    al = lambda op: [[i for _, i in z] for z in ru.legs(c, op)]  # noqa: E731
    pick = lambda op, j, p: [i for k, i in ru.legs(c, op)[j] if x[k] == p]  # noqa: E731
    pd, nu = ph["d"] + 1, [c.neutral[k] for k in c.by["1"] if x[k]]
    if t[0] == "M" and t != "MN":
        return al(bk.ce.PAIR[t[1:]][2])
    return {"W": lambda: [], "yu": lambda: [*al("Q u H")[:2], pick("Q u H", 2, ph["Hu"])], "yd": lambda: [al("Q d L")[0], pick("Q d L", 1, ph["d"]), pick("Q d L", 2, ph["Hd"])],
            "ye": lambda: [pick("L L e", 0, ph["L"]), al("L L e")[2], pick("L L e", 1, ph["Hd"])], "A": lambda: [g("Q", (0, 1, 1)), g("Q", (1, -1, -1)), g("db", (-1, 0, 0), pd)],
            "Ap": lambda: [g("u", (0, -1, 0)), g("e", (0, 0, 0)), g("db", (0, 1, 0), pd)], "B": lambda: [g("Q", (0, 1, 1)), g("L", (0, 0, -1), ph["L"]), g("d", (0, -1, 0), pd)],
            "Bp": lambda: [g("u", (1, 0, 0)), g("d", (-1, 1, 0), ph["d"]), g("d", (0, -1, 0), pd)], "F": lambda: [g("Q", (0, 1, 1)), g("Q", (1, -1, -1)), g("Q", (-1, 0, 1)), g("L", (0, 0, -1), ph["L"])],
            "R": lambda: [g("u", (1, 0, 0)), g("u", (-1, 1, 0)), g("d", (0, -1, 0), ph["d"]), g("e", (0, 0, 0))], "MN": lambda: [nu, nu],
            "yn": lambda: [pick("H L", 1, ph["L"]), pick("H L", 0, ph["Hu"]), nu]}[t]()


def exact(path, out):
    with open(path, "rb") as h:
        d = pickle.load(h)
    v = bk.ce.pr.Vac(d["key"])
    val, _ = bk.al.even(v.c, np.array(d["chi"]), 2)
    c = v.ru
    d["parity"] = {k: int(val[i]) for k, i in v.c.top.items()}
    ex, osc, unknown, gens = values()
    ids, n, value = d["ids"], d["n"], np.full(len(d["ten"]), np.nan, complex)
    size, seen = d["size"].copy(), Counter()
    for t, name in enumerate(d["names"]):
        lg = legs_of(d, c, name)
        assert tuple(len(z) for z in lg) == (tuple(d["shape"][name]) if name != "W" else ()), name
        for k in np.flatnonzero(d["ten"] == t):
            p = d["pos"][k]
            q = [int(ids[a]) for a in p if a < n]
            if len(lg) + len(q) > 4:
                continue
            e = np.unravel_index(d["ent"][k], d["shape"][name]) if lg else ()
            q = tuple(sorted([*q, *(int(z[i]) for z, i in zip(lg, e, strict=True))]))
            if q in ex:
                value[k] = ex[q]
                seen[name, len(q), "zero" if ex[q] == 0 else "exact"] += 1
            elif q in osc:
                size[k] = osc[q]
                value[k] = np.nan if osc[q] > 1e-9 else 0
                seen[name, len(q), "modulus"] += 1
            else:
                assert q in unknown, (name, q)
                seen[name, len(q), "not known"] += 1
    keep = ~(value == 0)
    for k in ("ten", "ent", "pos"):
        d[k] = d[k][keep]
    d["size"], d["value"] = size[keep], value[keep]
    # hidden generators with the phases of the vertex operators
    at, ops = {int(i): a for a, i in enumerate(ids)}, []
    ms = []
    for _, r in gens:
        m = np.zeros((n, n), complex)
        for j, i, x, y in r:
            if j in at and i in at:
                m[at[j], at[i]] = x + 1j * y
        ms += [m, m.T] if m.any() else []
    for m, simple in d["ops"]:
        z = next(z for z in ms if ((np.abs(z) > 1e-6) == (np.abs(m) > 1e-6)).all())
        z = z / np.abs(z).max()
        assert np.abs(np.abs(z) - np.abs(m)).max() < 1e-6 and np.abs(z.imag).max() < 1e-9
        ops.append((z.real, simple))
    d["ops"] = ops
    # the exact terms of W must be annihilated by every generator
    w = {}
    for p, z in zip(d["pos"][d["ten"] == 0].tolist(), d["value"][d["ten"] == 0], strict=True):
        if not np.isnan(z):
            w[tuple(sorted(a for a in p if a < n))] = z
    worst = 0.0
    for m, simple in ops:
        if simple:
            for x in (m, m.T):
                tot = Counter()
                for t, z in w.items():
                    for i in set(t):
                        for j in np.flatnonzero(x[i]):                       # phi_i -> x_ij phi_j
                            q = list(t)
                            q.remove(i)
                            tot[tuple(sorted([*q, int(j)]))] += t.count(i) * z * x[i, j]
                worst = max([worst, *map(abs, tot.values())])
    d["exact, invariance"] = worst
    with open(out, "wb") as h:
        pickle.dump(d, h)
    print(d["line"], "fields", n, "terms out", int((~keep).sum()), "exact terms of W", len(w), "violation of the hidden generators", worst, dict(seen), flush=True)


class Pot(aw.Pot):
    def __init__(self, d, k):
        super().__init__(d, k)
        self.ex = {}
        for p, z in zip(d["pos"][d["ten"] == 0].tolist(), d["value"][d["ten"] == 0], strict=True):
            if not np.isnan(z):
                self.ex[tuple(np.bincount([a for a in p if a < d["n"]], minlength=d["n"]).tolist())] = z

    def draw(self, rng):
        super().draw(rng)
        for i, m in enumerate(self.x):
            if m.sum() <= 4 and (t := tuple(m.tolist())) in self.ex:
                self.c[i] = self.ex[t]
        return self.x, self.c


class Phys(bk.Phys):
    def draw(self, rng):
        super().draw(rng)
        self.c = np.where(np.isnan(self.d["value"]), self.c, self.d["value"])


def judge(r):
    yt = float(r["yu"][2])
    if yt < YT:
        return {"top": 60 + 15 * min(np.log10(YT / max(yt, 1e-12)), 6) + 5 * (1 - r["top weight"])}
    c = OLD(r)
    return c | {"massless": 2.5 * c["massless"]}                         # pairs without mass weigh more than in b565-walk


OLD = bk.judge


def setup(path, k=0):
    bk.Phys, aw.Pot, bk.judge = Phys, Pot, judge
    d, m, p = bk.setup(path, k)
    if STRICT:
        wk.project = tz.project                                          # exact zeros equation by equation, not only V < 1e-30
    return d, m, p


def on_sets(path, seed, out, sets, k=9, tries=60, seconds=300):
    """F = D = 0 with exactly the fields of a set on (stage W0 of b565_top_rule_sets.py), Newton in log v from random phases and sizes near the |v|^2 of the set."""
    d, m, p = setup(path, k)
    m.draw(np.random.default_rng(int(seed)))
    rng, t0, found = np.random.default_rng(1000 + int(seed)), time.time(), []
    rows = [r for r in map(json.loads, open(sets, encoding="utf8")) if r["class"] == d["line"] and r.get("on")]
    for r in rows:
        on, y0, hits, best = r["on"], np.array(r["|v|^2"]), 0, 9.0
        for _ in range(int(tries)):
            if time.time() - t0 > float(seconds):
                break
            y = np.full(m.n, 1e-300)
            y[on] = np.maximum(y0, 1e-4) * np.exp(rng.normal(size=len(on)))
            y = bw.flat_point(m.Q[on], m.xi, y[on])
            if y is None or y.max() > 0.3:
                continue
            v = np.zeros(m.n, complex)
            v[on] = np.sqrt(y) * np.exp(2j * pi * rng.random(len(on)))
            v, e = tz.newton(m, v, m.k, 60)
            best = min(best, e)
            if e < tz.GOAL and np.abs(v).max() < 0.6 and np.abs(v[on]).min() > 1e-9:
                hits += 1
                p.draw(np.random.default_rng(0))
                q = p.numbers(v)
                low = {t: int((q[t] < 1e-12).sum()) for t in p.kinds if (q[t] < 1e-12).any()}
                a, b = m.broken(v)
                found.append((sum(low.values()) + (b - a), aw.cost(p, v, (0,))[0], v, r.get("draw"), low, [a, b]))
        print("set", r.get("draw"), "on", len(on), "free", r.get("free"), "zeros found", hits, "least relative residual", f"{best:.0e}", "best", min((z[:2] + z[4:] for z in found if z[3] == r.get("draw")), key=lambda z: z[:2], default=None), flush=True)
    found.sort(key=lambda z: z[:2])
    for z in found[:4]:
        q = aw.cost(p, z[2], (0,))[1][0]
        print("   set", z[3], "massless", z[4], "generators", z[5], bk.points(q), bk.brief(q), "|v|", np.abs(z[2]).max().round(2), np.abs(z[2][z[2] != 0]).min(), flush=True)
    with open(out, "a", encoding="utf8") as h:
        for z in found[:40]:
            h.write(json.dumps({"class": d["line"], "seed": int(seed), "degree": m.k, "set": z[3], "cost": z[1], "massless": z[4], "v": [[x.real, x.imag] for x in z[2].tolist()]}) + "\n")


def walk(path, seed, seconds, out, k=0, starts=0, sup="-"):
    d, m, p = setup(path, k)
    rng = np.random.default_rng(int(seed))
    m.draw(rng)
    seconds, s = float(seconds), []
    if sup != "-":
        for r in map(json.loads, open(sup, encoding="utf8")):
            if r["class"] == d["line"]:
                r = r.get("F", r)
                if r.get("on") and r.get("|v|^2"):
                    s.append((r["on"], np.array(r["|v|^2"]), 6))
    vac, stat = bk.scan(m, p, rng, float(starts) or seconds / 4, s)
    yt = np.array([r["yu"][2] for _, _, r in vac])
    ok = [all((r[t] > 1e-12).all() for t in p.kinds) for _, _, r in vac]
    stat["y_t >= 0.4"], stat["and all pairs massive"] = int((yt >= YT).sum()), int(sum(a and b >= YT for a, b in zip(ok, yt, strict=True)))
    stat["fewest massless with y_t >= 0.4"] = min((sum(int((r[t] < 1e-12).sum()) for t in p.kinds) for (_, _, r), y in zip(vac, yt, strict=True) if y >= YT), default=None)
    name = f"{d['key']} class {d['line']}, exact, seed {seed}, degree {m.k}"
    print(name, "supports", len(s), {k: stat[k] for k in ("y_t >= 0.4", "and all pairs massive", "fewest massless with y_t >= 0.4")}, "best starts", [round(z[0], 1) for z in vac[:5]], flush=True)
    for z in vac[:3]:
        print("   ", bk.points(z[2]), bk.brief(z[2]), flush=True)
    if vac and seconds > 1:
        ends = [aw.walk(m, p, z[1], seconds / 6, rng) for z in vac[:3]]
        c, v, _ = aw.walk(m, p, min(ends, key=lambda z: z[0])[1], seconds / 2, rng)
        bk.finish(d, m, p, c, v, out, name, {"seed": int(seed), "scan": stat})


if __name__ == "__main__":
    {"exact": exact, "walk": walk, "on_sets": on_sets}[sys.argv[1]](*sys.argv[2:])
    _ = pi
