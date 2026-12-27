# ruff: noqa: E501
"""Contents 16 and 18 (or any other with a field list) inside one kept symmetry: orders of pair masses, mu and the three Yukawa matrices.

Second code of a2cubed-51-check (rules, finder, 120 digits), for any phase x in Z_n and W phase w. The massless doublets are
separated by their phase: H_u is the class with the odd one out, H_d the class with phase w - x(H_u); if leptons share the phase
of H_d (baryon triality) H_d is the partner of H_u in the smallest mass (mu) and L the exact null vectors.
Orders: slopes in the common vev between 1e-4 and 2e-4, random coefficients: lower bounds. All vevs equal in the sizes.
Run: python FILE DEFINITIONS.json CHECK.jsonl ROW SET_NUMBER KMAX
"""

import itertools
import json
import sys
from collections import Counter

import a2cubed_51_check_light as li
import a2cubed_51_check_rules as ru
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import mpmath as mp
import numpy as np

OPS = ("Qb Q", "db d", "ub u", "eb e", "W3 W3", "H L", "Q u H", "Q d L", "L L e", "octet octet", "Xb X", "sixb six")


def collect(c, f, x, w, n, lg, k, skip):
    out, bad = {}, 0
    for t in itertools.product(*[range(len(z)) for z in lg]):
        ks = [lg[a][i][0] for a, i in enumerate(t)]
        if skip(t):
            continue
        ok = (sum(x[z] for z in ks) - w) % n == 0
        for m in range(max(0, 3 - len(lg)), k + 1 if ok else 4):
            r = f.terms([lg[a][i][1] for a, i in enumerate(t)], m)
            if r and not ok:
                bad += 1
            elif r:
                out.setdefault(t, {})[m] = r
    assert not bad, "the phase is broken by a term"
    return out


def split(m, x, a, b, w, n):
    """Mass matrix class by class: {(row class, column class): (rows, columns, matrix)}."""
    out = {}
    for q in sorted({x[z[0]] for z in b} | {(w - x[z[0]]) % n for z in a}):
        r, s = [i for i, z in enumerate(a) if x[z[0]] == (w - q) % n], [j for j, z in enumerate(b) if x[z[0]] == q]
        out[q] = r, s, (mp.matrix([[m[i, j] for j in s] for i in r]) if r and s else None)
    return out


def null_and_sv(cl, size, extra=None):
    """Null vectors (columns over all fields) by excess of columns over rows, class by class, and all singular values."""
    vec, sv = [], []
    for q, (r, s, m) in cl.items():
        if m is None:
            vec += [(q, li.embed(mp.matrix([[1]]), [j], size)) for j in s]
            continue
        want = max(0, len(s) - len(r)) + (1 if q == extra else 0)
        v, z = li.nulls(m, want) if want else (None, li.svals(m))
        sv += [(q, y) for y in (z[: len(r)] if len(z) > len(r) else z)]
        vec += [(q, li.embed(v[:, k], s, size)) for k in range(want)]
    return vec, sv


def run(c, x, w, n, comps, k, hu=None, size=None):
    f = ru.Finder(c, comps, 3 if k <= 6 else 4)
    lg = {o: ru.legs(c, o) for o in OPS if all(c.by.get(r) for r, _ in ru.OPS[o])}
    tab = {o: collect(c, f, x, w, n, lg[o], k, (lambda t: t[0] >= t[1]) if o == "L L e" else (lambda t: t[0] > t[1]) if o in ("W3 W3", "octet octet") else (lambda t: False)) for o in lg}
    res = {"entries by lowest order": {o: dict(sorted(Counter(min(y) for y in t.values()).items())) for o, t in tab.items()}}
    names = {o: [list(z[0]) for z in lg[o][0]] for o in lg}
    # class of the light Higgs pair: the only class of H rows that has too few leptons, or the mu class
    hc, lc = Counter(x[z[0]] for z in lg["H L"][0]), Counter(x[z[0]] for z in lg["H L"][1])
    over = {q: hc[q] - lc[(w - q) % n] for q in hc if hc[q] > lc[(w - q) % n]}
    ups = {x[z[0]] for z in lg["Q u H"][2]} & {(w - x[a[0]] - x[b[0]]) % n for a in lg["Q u H"][0] for b in lg["Q u H"][1]}
    res["H_u, L by phase"], res["phases of H_u with an up Yukawa"] = [dict(hc), dict(lc)], sorted(ups)
    hq = next(iter(over)) if over else hu
    rng = np.random.default_rng(0)

    def at(co, v):
        lt, sv = {}, {}
        for o, t in (("Qb Q", "Q"), ("db d", "d"), ("ub u", "u"), ("eb e", "e")):
            if o not in lg:
                lt[t] = [li.embed(mp.matrix([[1]]), [j], len(c.by[t])) for j in range(len(c.by[t]))]
                continue
            a, b = lg[o]
            vec, z = null_and_sv(split(li.mat(co[o], (len(a), len(b)), v), x, a, b, w, n), len(b))
            lt[t], sv[o] = [y for _, y in vec], sorted((y for _, y in z), reverse=True)
        if "W3 W3" in lg:
            m = len(lg["W3 W3"][0])
            sv["W3"] = li.svals(li.mat(co["W3 W3"], (m, m), v, True))
        for o in {"octet octet", "Xb X", "sixb six"} & set(lg):
            sv[o] = li.svals(li.mat(co[o], tuple(map(len, lg[o])), v, o == "octet octet"))
        a, b = lg["H L"]
        m = li.mat(co["H L"], (len(a), len(b)), v)
        cl = split(m, x, a, b, w, n)
        h = hq if hq is not None else best_class(cl, x, ups, w, n)
        hd = (w - h) % n
        vec, z = null_and_sv(cl, len(b), None)
        r, s, mm = cl[hd]
        rot = mp.matrix(np.linalg.qr(np.random.default_rng(4).normal(size=(4, 4)))[0].tolist())
        u, sg, vt = mp.svd_r(mm if mm.rows >= mm.cols else mm.T)
        if mm.rows < mm.cols:
            u, vt = vt.T, u.T
        k0 = min(mm.rows, mm.cols) - 1
        lt["Hu"] = [li.embed(u[:, k0], r, len(a))]
        lt["Hd"] = [li.embed(vt[k0, :].T, s, len(b))]
        lt["L"] = [y for _, y in vec]
        if sum(q == hd for q, _ in vec) == 3 and sg[k0] < mp.mpf(10) ** -100:
            # no mu and four massless doublets of one phase: H_d is a fixed generic combination of them (soft terms choose it)
            nul, _ = li.nulls(mm, 4)
            nul = mp.matrix([[nul[i, j] for j in range(4)] for i in range(nul.rows)]) * rot
            lt["Hd"], lt["L"] = [li.embed(nul[:, 0], s, len(b))], [li.embed(nul[:, j], s, len(b)) for j in (1, 2, 3)]
            res["H_d"] = "generic combination of four massless doublets"
        sv["H L"], sv["mu"] = sorted((y for _, y in z), reverse=True), [abs(sg[k0])]
        res["phases"] = {"H_u": h, "H_d": hd, "light L": [q for q, _ in vec]}
        ten = {o: {i: sum(p * mp.mpf(v) ** q for q, p in y.items()) for i, y in co[o].items()} for o in ("Q u H", "Q d L", "L L e") if o in co}
        Y = {o: mp.zeros(3, 3) for o in ("up", "down", "lepton")}
        for op, name, r, h in (("Q u H", "up", "u", "Hu"), ("Q d L", "down", "d", "Hd")):
            for (i, j, q), y in ten.get(op, {}).items():
                for e, g in itertools.product(range(3), repeat=2):
                    Y[name][e, g] += y * lt["Q"][e][i] * lt[r][g][j] * lt[h][0][q]
        for (i, j, q), y in ten.get("L L e", {}).items():
            for g, e in itertools.product(range(3), repeat=2):
                Y["lepton"][g, e] += y * lt["e"][e][q] * (lt["L"][g][i] * lt["Hd"][0][j] - lt["L"][g][j] * lt["Hd"][0][i])
        return lt, sv, {o: li.svals(m) for o, m in Y.items()}, Y

    if size is not None:                                               # vevs of a vacuum, units 1/sqrt(alpha')
        rows = [at({o: li.coefficients(t, np.random.default_rng(100 + s), size) for o, t in tab.items()}, mp.mpf(1)) for s in range(7)]
        med = lambda f: [float(f"{z:.1e}") for z in np.median([[float(y) for y in f(r)] for r in rows], 0)]  # noqa: E731
        res["masses, medians"] = {o: med(lambda r, o=o: r[1][o]) for o in rows[0][1]}
        res["Yukawas, medians"] = {o: med(lambda r, o=o: r[2][o]) for o in rows[0][2]}
        return res
    co = {o: li.coefficients(t, rng) for o, t in tab.items()}
    one, two = at(co, mp.mpf("1e-4")), at(co, mp.mpf("2e-4"))
    res["orders of the masses"] = {o: li.slope(one[1][o], two[1][o]) for o in one[1]}
    res["orders of the Yukawas"] = {o: li.slope(one[2][o], two[2][o]) for o in one[2]}
    for t, o, j in (("Hu", "H L", 0), ("Hd", "H L", 1), ("L", "H L", 1), ("Q", "Q u H", 0), ("u", "Q u H", 1)):
        res["light " + t] = [[(list(lg[o][j][i][0]), float(mp.nstr(y[i], 2))) for i in range(y.rows) if abs(y[i]) > 0.05] for y in one[0][t]]
    del names
    for v in (0.1, 0.2, 0.3):
        rows, ms = [], []
        for s in range(20):
            g = at({o: li.coefficients(t, np.random.default_rng(100 + s)) for o, t in tab.items()}, mp.mpf(v))
            rows.append([float(z) for o in ("up", "down", "lepton") for z in g[2][o]])
            ms.append([float(g[1]["mu"][0]), *(float(min(z)) for o, z in g[1].items() if o != "mu")])
        res[f"v = {v}: medians up, down, lepton"] = [float(f"{z:.1e}") for z in np.median(rows, 0)]
        res[f"v = {v}: mu, then lightest of {[o for o in g[1] if o != 'mu']}"] = [float(f"{z:.1e}") for z in np.median(ms, 0)]
    return res


def best_class(cl, x, ups, w, n):
    """With no excess of H_u in any class: the class with an up Yukawa whose smallest mass is the smallest."""
    z = {h: min(li.svals(cl[(w - h) % n][2])) for h in ups if (w - h) % n in cl and cl[(w - h) % n][2] is not None}
    return min(z, key=z.get)


def main(defs, check, row, which, k):
    mp.mp.dps = 120
    row, which, k = int(row), int(which), int(k)
    c = ru.Content(ru.DATA / f"a2cubed_{row}_fields.json")
    o, t, _ = ps.rows(check)[row]
    g = ps.Group(rf.load(defs, row, o, t))
    s = c.d["sets"][which]
    at = {tuple(z): i for i, z in enumerate(g.comp)}
    gens = pv.kept(g, [g.s.index(at[tuple(z)]) for z in s["set"]])
    assert len(gens) == 1
    val, w, _, mod = g.phases(gens)
    x, n = {z: v[0] for z, v in zip(g.comp, val, strict=True)}, mod[0]
    comps = [c.neutral[tuple(z)] for z in s["set"]]
    assert all(x[tuple(z)] == 0 for z in s["set"])
    hu = next((z["phases"]["Hu"][0] for z in g.test(gens) if z["grade"] in ("A", "B")), None)
    res = {"row": row, "set": which, "name": s["name"], "n": n, "W": w[0], "vevs": len(comps), "K": k} | run(c, x, w[0], n, comps, k, hu)
    for a, b in res.items():
        print(a, ":", b, flush=True)
    p = ru.DATA / ("a2cubed_16_18_light.json" if row in (16, 18) else "a2cubed_filters_light.json")
    old = json.loads(p.read_text()) if p.exists() else {}
    old[f"{row}, set {which}, K = {k}"] = res
    p.write_text(json.dumps(old, default=str, separators=(",", ":")).replace(f'"{row},', f'\n"{row},') + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
