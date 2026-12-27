# ruff: noqa: E501
"""One set of vevs with everything asked at once (task wide-proton, point 3): the symmetry, D = 0, the top's H_u without mu at any order, masses for all extra
pairs and rank-3 Yukawas.

Step 1, over all sets of invariant neutral components: the mixed integer programme of a2cubed_51_cone.py (branch local-a2cubed-51): one covector (y, n), Y >= 0 on the vevs,
Y > 0 on H_u + L for each L the symmetry does not forbid; masses and Yukawas by charges only (any number of vevs, necessary conditions). `impossible` is the
answer of the solver in floating point for ONE covector and H_u, H_d pure components; `time` decides nothing.
Goldstone pairs of the broken extra vectors are taken off the numbers of pairs asked for.
Step 2: the covector is kept and every invariant vev with Y >= 0 is switched on (one component of each multiplet), the largest D-flat part is taken, |v|^2 and the covector
are made exact, and the terms with all rules up to K vevs give masses, light fields and Yukawa ranks (wide_proton_yukawa.Light).
Run: python FILE old|wide DEFINITIONS.json CHECK.jsonl|a2cubed_wide.json POINTS.jsonl OUT.jsonl K SECONDS KEY-OR-ROW[:POINT] ...
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from math import gcd, lcm

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import wide_proton_scan as ws
import wide_proton_six as wx
import wide_proton_yukawa as wy
from scipy.optimize import linprog

Q, U, D, L, E, HU = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU


def model(f, g, name):
    co.load = lambda row: (f, g)
    return co.Model(name)


def breakers(m):
    """{root: positions of the invariant vevs that break it}, for the roots besides colour and weak."""
    f, out = m.f, {}
    sm = {tuple(s * (i * f.sm[0] + j * f.sm[1])) for s in (1, -1) for i, j in ((1, 0), (0, 1), (1, 1))} | {tuple(f.sm[2]), tuple(-f.sm[2])}
    comp = [m.g.comp[i] for i in m.vev]
    q = np.array([f.mult[i]["high"][c] for i, c in comp])
    have = {i: {tuple(x) for x in f.mult[i]["high"].tolist()} for i, _ in comp}
    for r in f.roots:
        if tuple(r) in sm:
            continue
        ip = np.abs(f.lat.ip(q, r)) > 1e-3
        out[tuple(r.tolist())] = [k for k, (i, _) in enumerate(comp) if ip[k] or tuple((q[k] + r).tolist()) in have[i] or tuple((q[k] - r).tolist()) in have[i]]
    return out


def broken(m, p, seconds, rounds=60):
    """Solve p with lazy cuts: every U(1) but hypercharge and every root besides colour and weak must be broken by some vev that is on. Exact as a
    formulation: each cut holds for every admissible set."""
    q, br = m.qf[m.vev], breakers(m)
    if any(not v for v in br.values()):
        return "a root no invariant vev breaks", None
    _, sv, vh = np.linalg.svd(q)
    span = vh[: int((sv > 1e-8 * sv[0]).sum())]
    if len(span) < m.g.r:
        return "a U(1) no invariant vev breaks", None
    end = time.time() + seconds
    for _ in range(rounds):
        s, on = p.solve(max(5, end - time.time()))
        if on is None:
            return s, None
        k = [m.vev.index(i) for i in on]
        _, sv, vh = np.linalg.svd(q[k] @ span.T)
        free = vh[int((sv > 1e-8 * sv[0]).sum()) :] @ span
        cuts = [[j for j in range(len(q)) if abs(q[j] @ u) > 1e-7] for u in free]
        cuts += [v for v in br.values() if not set(v) & set(k)]
        if not cuts:
            return "found", on
        for c in {tuple(c) for c in cuts}:
            p.add([p.s[j] for j in c], 1, 1, np.inf)
        if time.time() > end:
            break
    return "time", None


def programme(m, h, hd, seconds, masses=True, yukawas=True):
    """(status, vevs, covector scaled as in Model.qf + three r_B weights)."""
    g = m.g
    eat = Counter(g.eat_type)
    ls, hus = co.sets(m, L), co.sets(m, HU)
    p = co.Programme(m)
    block = [(h, b) for b in ls if m.ok(h, b)]
    p.covector(block)
    pair = lambda a, b: [(a, b)]  # noqa: E731
    good, asked = True, {}

    def need(name, rows, cols, terms, want):
        nonlocal good
        asked[name] = want
        good &= p.matching(rows, cols, terms, want) is not False

    if masses:
        for a, b in g.pairs():
            ca, cb = co.sets(m, a), co.sets(m, b)
            if HU in (a, b):
                need("L", [x for x in hus if x != h], [x for x in ls if x != hd], pair, len(hus) - 1 - eat[HU])
            elif a == b:
                for x in cb:
                    e = [p.entry((x, y)) for y in cb if m.ok(x, y)]
                    good &= bool(e)
                    if e:
                        p.add(e, 1, 1, np.inf)
            elif ca and cb:
                need(pv.rt.name(b), ca, cb, pair, min(len(ca), len(cb)) - eat[a])
    if yukawas and hd is not None:
        qb = co.sets(m, ps.bar(Q))
        for name, r1, bars, c1, c2, off, fam in (
            ("up", co.sets(m, Q), co.sets(m, ps.bar(U)), co.sets(m, U), qb, eat[U] + eat[Q], h),
            ("down", co.sets(m, Q), co.sets(m, ps.bar(D)), co.sets(m, D), qb, eat[D] + eat[Q], hd),
            ("lepton", [x for x in ls if x != hd], co.sets(m, ps.bar(E)), co.sets(m, E), [x for x in hus if x != h], eat[E] + eat[L], hd),
        ):
            bs, cs = set(bars), set(c2)
            need(name, [*r1, *bars], [*c1, *c2], lambda a, b, bs=bs, cs=cs, fam=fam: ([] if b in cs else [(a, b)]) if a in bs else ([(a, b)] if b in cs else [(a, b, fam)]), len(r1) + len(bars) - off)
    if not good:
        return "impossible by the symmetry", None, None
    s, on = broken(m, p, seconds)
    return s, on, None if on is None else np.array([p.sol[k] for k in p.ys[0]]) if p.ys else None


def grow(m, y, block, on):
    """Largest D-flat set of invariant vevs with Y >= 0 that contains as much of `on` as it can (one component of each multiplet)."""
    g, v = m.g, {}  # keeps D = 0 possible: `on` alone is flat and breaks everything
    val = lambda i: float(y @ np.r_[m.qf[i], m.rf[i]])  # noqa: E731
    for i in [*on, *(i for i in m.vev if i not in on and val(i) >= -1e-9)]:
        v.setdefault(g.comp[i][0], i)
    at = {c: k for k, c in enumerate(g.s)}
    return g.flat(sorted(at[i] for i in v.values()))


def certificate(m, s, block):
    """Exact integer covector for the set s (positions of g.s): Y >= 0 on the vevs, > 0 on the block; found by a linear programme and made rational."""
    ids = [m.g.s[k] for k in s]
    a = np.array([[*map(int, m.q[i]), *map(int, m.r[i])] for i in ids], dtype=object)
    b = np.array([[*(int(x) + int(z) for x, z in zip(m.q[h], m.q[j], strict=True)), *(int(x) + int(z) + 6 for x, z in zip(m.r[h], m.r[j], strict=True))] for h, j in block], dtype=object).reshape(len(block), a.shape[1])
    if not len(b):
        return []
    n = a.shape[1]
    sc = np.maximum(1, np.abs(np.vstack([a, b])).max(0)).astype(float)
    af, bf = a.astype(float) / sc, b.astype(float) / sc
    z = linprog(np.r_[np.zeros(n), -1], A_ub=np.vstack([np.c_[-af, np.zeros(len(a))], np.c_[-bf, np.ones(len(b))]]), b_ub=np.zeros(len(a) + len(b)),
                bounds=[*[(-1, 1)] * (n - 3), *[(0, 1)] * 3, (None, None)], method="highs")
    if z.status or z.x[-1] < 1e-7:
        return None
    y0 = z.x[:n] / sc
    zero = [[Fr(int(t)) for t in a[i]] for i in np.flatnonzero(np.abs(af @ z.x[:n]) < 1e-8)]
    zero += [[Fr(int(k == j)) for k in range(n)] for j in range(n - 3, n) if z.x[j] < 1e-9]
    base, piv = reduce(zero, n)
    free = [k for k in range(n) if k not in piv]
    for den in (10**3, 10**5, 10**7, 10**9):
        t = [Fr(0)] * n
        for k in free:
            t[k] = Fr(float(y0[k] / np.abs(y0).max())).limit_denominator(den)
        for r, p in zip(base, piv, strict=True):
            t[p] = -sum((r[k] * t[k] for k in free), Fr(0))
        big = lcm(*(v.denominator for v in t))
        w = [int(v * big) for v in t]
        c = gcd(*w) or 1
        w = [v // c for v in w]
        dot = lambda r, w=w: sum(x * int(q) for x, q in zip(w, r, strict=True))  # noqa: E731
        if all(dot(r) >= 0 for r in a) and all(dot(r) > 0 for r in b) and min(w[-3:]) >= 0:
            return w
    return None


def reduce(rows, n):
    base, piv = [], []
    for v in rows:
        for b, p in zip(base, piv, strict=True):
            if v[p]:
                k = v[p]
                v = [x - k * w for x, w in zip(v, b, strict=True)]
        p = next((k for k in range(n) if v[k]), None)
        if p is None:
            continue
        k = v[p]
        v = [x / k for x in v]
        for j, b in enumerate(base):
            if b[p]:
                k = b[p]
                base[j] = [x - k * w for x, w in zip(b, v, strict=True)]
        base.append(v)
        piv.append(p)
    return base, piv


def evaluate(m, s, kmax, h=None):
    """Real terms up to kmax vevs on the set s."""
    f, g = m.f, m.g
    y = pv.exact(g, s)
    x = wy.Light(f, g, s, kmax)
    r = x.study()
    gens = pv.kept(g, s)
    o = wx.best(g.test(gens), [n for _, n in gens])
    r["group"], r["grade"], r["kind"] = [n for _, n in gens], o and o["grade"], o and wx.kind(o, [n for _, n in gens])
    r["exact D-flat"], r["roots left"], r["vevs"] = y is not None, pv.roots_left(g, s), len(s)
    if h is not None and r["Higgs"] and r["Higgs"][0]["kind"] == "massless":
        c = x.doublets[0 if x.hside else 1].index(g.comp[h])
        lt = x.lt[HU][0]
        r["weight of the top's H_u in the massless H_u"] = round(float((np.abs(lt[c]) ** 2).sum()), 4)
        r["massless H_u"] = lt.shape[1]
    ex = pv.exchange(g, gens) if o and o["grade"] in "AB" else None
    r["exchange"] = ex
    r["set"], r["|v|^2"] = [[int(v) for v in g.comp[g.s[p]]] for p in s], y and [str(v) for v in y]
    return r


def study(m, gens, kmax, seconds, out, name):
    m.symmetry(gens)
    cub = m.cubic_up()
    hs = sorted({c[2] for c in cub})
    rec = {**name, "invariant components": len(m.vev), "cubic up": [[m.name(i) for i in c] for c in cub], "H_u": {}}
    print(json.dumps(rec), flush=True)
    for h in hs:
        t0, res = time.time(), {}
        block = [(h, b) for b in co.sets(m, L) if m.ok(h, b)]
        res["cubic couplings of it"] = sum(c[2] == h for c in cub)
        res["protected"] = programme(m, h, None, seconds, False, False)[0]
        if res["protected"] == "found":
            res["and all masses"] = Counter()
            best = None
            for hd in [j for _, j in block] or co.sets(m, L):
                s, on, y = programme(m, h, hd, seconds, True, False)
                res["and all masses"][s] += 1
                if on is None:
                    continue
                s2, on2, y2 = programme(m, h, hd, 3 * seconds)
                res.setdefault("and Yukawas of rank 3", Counter())[s2] += 1
                for tag, a, b in (("all", on2, y2), ("masses only", on, y)):
                    if a is None or b is None:
                        continue
                    fl = grow(m, b, block, a)
                    if fl is None or pv.roots_left(m.g, fl):
                        res.setdefault("grown set not usable", []).append(tag)
                        continue
                    e = evaluate(m, fl, kmax, h)
                    e |= {"H_d asked": m.name(hd), "asked": tag}
                    w = e["Higgs"][0] if e["Higgs"] else None
                    sc = (sum(e["pairs without mass"].values()), -sum(min(3, w[k]["rank up to k vevs"][-1]) for k in ("up", "down", "lepton")) if w else 9)
                    if best is None or sc < best[0]:
                        best = sc, e, fl
                    if a is on2:
                        break
            if best:
                e = best[1]
                c = certificate(m, best[2], block)
                e["exact covector"] = c if c is None else [str(v) for v in c]
                res["best"] = e
        res["seconds"] = round(time.time() - t0)
        rec["H_u"][m.name(h)] = res
        b = res.get("best", {})
        print("  H_u", m.name(h), {k: (dict(v) if isinstance(v, Counter) else v) for k, v in res.items() if k != "best"}, "| best: missing", b.get("pairs without mass"), "vevs", b.get("vevs"), [wy.short(x) for x in b.get("Higgs", [])],
              "weight", b.get("weight of the top's H_u in the massless H_u"), "group", b.get("group"), b.get("kind"), "exact", b.get("exact D-flat"), b.get("exact covector") is not None, round(cm.memory()), "MB", flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(rec, separators=(",", ":"), default=lambda v: dict(v) if isinstance(v, Counter) else v.item() if hasattr(v, "item") else str(v)) + "\n")
    return rec


def main(mode, defs, table, points, out, kmax, seconds, *which):
    known = ps.rows(table) if mode == "old" else {m["key"]: (n, m) for n, m in enumerate(ws.definitions(table, defs))}
    rows = [json.loads(x) for x in open(points, encoding="utf8")]
    for w in which:
        key, _, sel = w.partition(":")
        if mode == "old":
            row, oder, pts = int(key), known[int(key)][:2], [r for r in rows if str(r["row"]) == key]
        else:
            row, oder, pts = known[key][0], known[key][1]["engine (order of planes, torsion)"], [p for r in rows if r["key"] == key for p in r["points"]]
        f = rf.load(defs, row, *oder)
        g = ps.Group(f)
        m = model(f, g, key)
        at, seen = {tuple(c): j for j, c in enumerate(g.comp)}, set()
        for n, p in enumerate(pts):
            if (sel and int(sel) != n) or not p.get("set"):
                continue
            s = [g.s.index(at[tuple(c)]) for c in p["set"]]
            gens = pv.kept(g, s)
            m.symmetry(gens)
            if tuple(m.vev) in seen:
                continue
            seen.add(tuple(m.vev))
            study(m, gens, int(kmax), float(seconds), out, {"key": key, "point": n, "kind": p.get("kind"), "grade": p.get("grade")})


if __name__ == "__main__":
    main(*sys.argv[1:])
