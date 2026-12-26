# ruff: noqa: E501
"""The matter of 0D0A9B9832EE, character 41, at the stored vacuum with every exact zero (task m2-redo, sections 3 and 4). 50 digits.

masses LABELS TERMS MAP ZEROS POINTS.jsonl LINE VALUES.json LAW DRAWS OUT.jsonl
   ZEROS: zeros of W and of the matter terms (m2_redo_matter.py zeros); VALUES: known values of degree 5 and 6 of the matter terms ("-": none).
   W keeps the coefficients of the point; DRAWS draws of the rest (laws A and C of m2_redo_point.py). One draw per hidden invariant: mass terms and W are one function.
   Goldstone directions = hidden root generators of the labels (raising matrices, exact) x vevs; a mass matrix M has M g = 0 and is restricted to the complement of g.
   Neutral odd fields: one single matrix of the doublets L, their partners H, the odd singlets and the gauginos of the broken odd generators.
Run in agents/opus-5.5-high: PYTHONPATH=../../src:scripts python scripts/FILE masses ...
"""

import json
import sys
import time

import mpmath as mp
import numpy as np

mp.mp.dps = 50
MS, VH, G = 1.12 * 1.217e18, 174.0, 0.7
TINY = mp.mpf(10) ** -30


def roots(c):
    """Generators of every hidden root on every multiplet: simple raising matrices, their commutators, and the transposes. List of {multiplet: matrix}."""
    n = len(c.d["mult"])
    ms = range(n)
    simple = [{i: np.array(c.raising(i)[k]) for i in ms} for k in range(len(c.raising(0)))]
    out = list(simple)
    grow = list(simple)
    while grow:
        new = []
        for a in grow:
            for b in simple:
                z = {i: a[i] @ b[i] - b[i] @ a[i] for i in ms}
                if max(np.abs(v).max() for v in z.values()) > 1e-9 and not any(all(np.abs(z[i] - s * o[i]).max() < 1e-9 for i in ms) for o in (*out, *new) for s in (1, -1)):
                    new.append(z)
        out += new
        grow = new
    return [*out, *({i: v.T for i, v in z.items()} for z in out)]


def exact(z):
    """Matrix entry as an mp number (entries are 0, +-1, +-1/sqrt 2, ...)."""
    r = mp.identify(mp.mpf(float(z)) ** 2) if z else None
    del r
    q = round(float(z) ** 2 * 144) / mp.mpf(144)
    assert abs(float(q) - float(z) ** 2) < 1e-9
    return mp.sign(mp.mpf(float(z))) * mp.sqrt(q)


def directions(c, gens, x, fields):
    """E x on FIELDS, one vector for each generator that gives something there."""
    out = []
    for e in gens:
        v = [mp.mpc(0)] * len(fields)
        for k, j in enumerate(fields):
            i, h = c.comp[j]
            for b in np.flatnonzero(np.abs(e[i][h]) > 1e-9):
                y = x.get(c.at[i, int(b)])
                if y is not None:
                    v[k] += exact(e[i][h, b]) * y
        if max(map(abs, v), default=0) > mp.mpf(10) ** -40:
            out.append(v)
    return out


def comp(vs, n):
    """Orthonormal columns of the complement of the vectors VS in C^n, and the number taken out."""
    if not vs:
        return mp.eye(n), 0
    _, s, vh = mp.svd_c(mp.matrix([[mp.conj(z) for z in v] for v in vs]), full_matrices=True)
    r = sum(1 for i in range(len(s)) if s[i] > mp.mpf(10) ** -30 * s[0])
    return mp.matrix([[mp.conj(vh[i, j]) for i in range(r, n)] for j in range(n)]), r


def svd(a):
    """u, singular values, vh with full matrices; a = u s vh."""
    return mp.svd_c(a, full_matrices=True)


def cnp(a):
    return np.array([[complex(a[i, j]) for j in range(a.cols)] for i in range(a.rows)]).reshape(a.rows, a.cols)


def load(labels, terms, mapp, zf, points, line, law, values="-", seed=None):
    import m2_redo_point as mq
    import m2_redo_w as mw
    import real_w_map as rm
    import wide2_chosen as w

    p, ex = mw.setup(labels, terms, mapp, zf)
    r = [json.loads(s) for s in open(points)][int(line)]
    signs = dict(zip(mq.KNOWN, r.get("signs of the known products", [1] * 4), strict=True))
    f = mq.full(p, ex, w.XI, r["seed"], r["law"], signs, r.get("known", True))
    x = {p.c.name.index(k): mp.mpc(mp.mpf(a), mp.mpf(b)) for k, (a, b) in r["x"].items()}
    f.law, f.values = law, {} if values == "-" else mq.fit(p.c, json.load(open(values)))
    return p, ex, f, x, r


def masses(labels, terms, mapp, zf, points, line, values, law, draws, out):
    from allorders_point import small

    t0 = time.time()
    p, ex, full, x, r = load(labels, terms, mapp, zf, points, line, law, values)
    c = p.c
    import real_w_map as rm

    many = rm.realmany(full, ex)
    on = sorted(x)
    z = small(c, on)
    st = p.t["st"]
    gens = roots(c)
    cls = lambda t, ph: [j for j in st.get(t, []) if c.phase[j] == ph]  # noqa: E731
    ns = [j for j, t in enumerate(c.type) if t == "1" and c.phase[j]]
    hu, hd = p.h1[0], p.l2[0]
    rows = {}

    def find(f, top):
        rows[tuple(f)] = [] if sum(c.phase[j] for j in f) % 2 else [[*f, *(on[q] for q in y)] for n in range(top + 1) for y in z.terms(f, n)]

    blocks = {}
    for a, b in (("Qb", "Q"), ("ub", "u"), ("db", "d"), ("eb", "e"), ("H", "L")):
        for ph in (0, 1):
            ro, co = cls(a, ph), cls(b, ph)
            if co:
                blocks[f"{b}{ph}"] = ro, co
                for i in ro:
                    for j in co:
                        find((i, j), 6)
    for t in ("T0,0,2,0", "T1,1,0,0"):
        blocks[t] = st[t], st[t]
        find((st[t][0], st[t][0]), 6)
    for a, i in enumerate(ns):
        for j in ns[a:]:
            find((i, j), 6)
    fam = {t: cls(t, ph) for t, ph in (("Q", 0), ("u", 1), ("d", 1), ("e", 1), ("L", 0))}
    for a, b, h in (("Q", "u", hu), ("Q", "d", hd), ("L", "e", hd)):
        for i in fam[a]:
            for j in fam[b]:
                find((i, j, h), 5)
    for i in fam["L"]:
        for n in ns:
            find((i, hu, n), 5)

    def val(f):
        t = mp.mpc(0)
        for g in rows[f]:
            co = many.coef(g)
            for j in g[len(f):]:
                co *= x[j]
            t += co
        return t * (2 if len(f) == 2 and f[0] == f[1] else 1)

    gold = {k: directions(c, gens, x, fs) for k, fs in {**{(k, s): blocks[k][s] for k in blocks for s in (0, 1)}, "N": ns}.items()}
    even = [j for j, t in enumerate(c.type) if t == "1" and not c.phase[j]]
    head = {"points": points.split("/")[-1], "line": int(line), "law": law, "positive and negative hidden roots": len(gens), "rank of the Goldstone directions on the odd singlets, on the even ones": [comp(gold["N"], len(ns))[1], comp(directions(c, gens, x, even), len(even))[1]]}
    print(json.dumps(head), f"{time.time() - t0:.0f} s", flush=True)
    keep = dict(full.r)
    for d in range(int(draws)):
        full.r = dict(keep)
        full.draw = d
        full.rng = np.random.default_rng(7000 + d)
        o = {**head, "draw": d, "blocks": {}}
        light = {}
        for k, (ro, co) in blocks.items():
            a = mp.matrix(max(len(ro), 1), len(co))
            for i, u in enumerate(ro):
                for j, v in enumerate(co):
                    a[i, j] = val((u, v))
            gl, gr = gold[k, 0], gold[k, 1]
            pl, nl = comp(gl, len(ro)) if ro else (mp.eye(1), 0)
            pr, nr = comp(gr, len(co))
            ward = [max((abs(mp.fsum(a[i, j] * g[j] for j in range(len(co)))) for g in gr for i in range(a.rows)), default=0), max((abs(mp.fsum(a[i, j] * g[i] for i in range(len(ro)))) for g in gl for j in range(len(co))), default=0)]
            b = pl.T * a * pr
            _, s, vh = svd(b)
            s = [s[i] for i in range(len(s))]
            top = max(s) if s else 0
            null = [i for i in range(b.cols) if i >= len(s) or s[i] <= TINY * top]
            light[k] = pr * mp.matrix([[mp.conj(vh[i, j]) for i in null] for j in range(b.cols)]) if null else mp.matrix(len(co), 0)
            o["blocks"][k] = {"shape": [len(ro), len(co)], "Goldstones": [nl, nr], "largest |M g|": [mp.nstr(w, 3) for w in ward], "singular values": [mp.nstr(q, 6) for q in sorted(s, reverse=True)][: len(ro)],
                              "heavy pairs without mass": len(null) - (len(co) - nr - (len(ro) - nl)), "light": len(null)}
        o["mu, GeV"] = float(abs(val((hu, hd))) * MS)
        lt = {t: cnp(light[f"{t}{ph}"]) for t, ph in (("Q", 0), ("u", 1), ("d", 1), ("e", 1), ("L", 0))}
        for nm, a, b, h in (("up", "Q", "u", hu), ("down", "Q", "d", hd), ("lepton", "L", "e", hd)):
            y = mp.matrix([[val((i, j, h)) for j in fam[b]] for i in fam[a]])
            m = light[a + str(c.phase[fam[a][0]])].T * y * light[b + str(c.phase[fam[b][0]])]
            s = svd(m)[1]
            o[f"Yukawas {nm}"] = [mp.nstr(s[i], 5) for i in range(len(s))]
        del lt
        # neutral odd fields
        n = len(ns)
        mn = mp.matrix(n, n)
        for a, i in enumerate(ns):
            for b in range(a, n):
                mn[a, b] = mn[b, a] = val((i, ns[b]))
        g = gold["N"]
        o["N"] = {"largest |M g| / |g|": mp.nstr(max(mp.sqrt(mp.fsum(abs(mp.fsum(mn[a, b] * v[b] for b in range(n))) ** 2 for a in range(n))) / mp.sqrt(mp.fsum(abs(q) ** 2 for q in v)) for v in g), 3)}
        pn, k = comp(g, n)
        b = pn.T * mn * pn
        _, s, vh = svd(b)
        s = [s[i] for i in range(len(s))]
        zero = [i for i in range(len(s)) if s[i] <= TINY * s[0]]
        s0 = mp.svd_c(mn, compute_uv=False)
        half = mn.copy()
        for i in range(n):
            half[i, i] = mn[i, i] / 2
        s1 = mp.svd_c(half, compute_uv=False)
        o["N"]["the same with the diagonal not doubled, as the first code"] = sum(1 for i in range(n) if s1[i] <= TINY * s1[0])
        o["N"] |= {"odd singlets": n, "Goldstones": k, "without Majorana mass, Goldstones not taken out": sum(1 for i in range(n) if s0[i] <= TINY * s0[0]), "without Majorana mass": len(zero), "singular values": [mp.nstr(q, 4) for q in s]}
        yn = mp.matrix([[val((i, hu, j)) for j in ns] for i in fam["L"]])
        o["N"]["L H_u N entries that are not zero"] = sum(1 for i in range(yn.rows) for j in range(n) if abs(yn[i, j]) > 1e-30)
        k0 = light["L0"].T * yn * pn * mp.matrix([[mp.conj(vh[i, j]) for i in zero] for j in range(b.cols)])
        s1 = mp.svd_c(k0, compute_uv=False) if zero else []
        o["N"]["Dirac masses of the light doublets with the N without mass, GeV"] = [mp.nstr(s1[i] * VH, 4) for i in range(len(s1))]
        k1 = light["L0"].T * yn * pn.conjugate() * mp.matrix([[mp.conj(vh[i, j]) for i in zero] for j in range(b.cols)])
        s1 = mp.svd_c(k1, compute_uv=False) if zero else []
        o["N"]["the same with the conjugate of the complement, as real_w_second_masses.py wrote it"] = [mp.nstr(s1[i] * VH, 4) for i in range(len(s1))]
        # the single matrix: L (5), H (2), N, gauginos of the odd generators (coupling sqrt 2 g times the conjugate direction)
        hs, ls = blocks["L0"]
        nl, nh, lam = len(ls), len(hs), len(g)
        big = mp.matrix(nl + nh + n + lam, nl + nh + n + lam)
        v = mp.mpf(VH) / mp.mpf(MS)

        def put(i, j, q):
            big[i, j] = big[j, i] = q

        for a, i in enumerate(hs):
            for b_, j in enumerate(ls):
                put(nl + a, b_, val((i, j)))
        for a in range(nl):
            for b_ in range(n):
                put(a, nl + nh + b_, v * yn[a, b_])
        for a in range(n):
            for b_ in range(n):
                big[nl + nh + a, nl + nh + b_] = mn[a, b_]
            for q, w in enumerate(g):
                put(nl + nh + a, nl + nh + n + q, mp.sqrt(2) * G * mp.conj(w[a]))
        uu, s, _ = svd(big)
        s = [s[i] for i in range(len(s))]
        res = sorted((float(s[q] * MS * 1e9), round(float(mp.fsum(abs(uu[b_, q]) ** 2 for b_ in range(nl))), 3)) for q in range(len(s)))
        o["single matrix"] = {"size": len(s), "gauginos": lam, "below 1e-30 of the largest": sum(1 for q in s if q <= TINY * s[0]), "lightest: mass in eV, weight on L": res[:14]}
        o["seconds"] = round(time.time() - t0)
        with open(out, "a") as h:
            h.write(json.dumps(o) + "\n")
        print(json.dumps(o), flush=True)


def score(labels, terms, mapp, zf, points, line, values, law, src, out):
    """The thirteen checks with the thresholds of wide2_chosen_checks.py, from the records of `masses` in SRC with this law and line; proton operators and forces with its functions."""
    import wide2_chosen_checks as wc
    from a2cubed_28_joint import Forces
    from allorders_point import small

    p, ex, full, x, r = load(labels, terms, mapp, zf, points, line, law, values)
    c = p.c
    on = sorted(x)
    xd = np.zeros(p.n, complex)
    for j in on:
        xd[c.of[j]] = complex(x[j])
    spec, unb, fo = wc.spectrum(c), wc.unbroken(c, np.abs(xd) > 0), Forces()
    keep = dict(full.r)
    for s in open(src):
        o = json.loads(s)
        if o["law"] != law or o["line"] != int(line) or o["points"] != points.split("/")[-1]:
            continue
        full.r, full.draw, full.rng = dict(keep), o["draw"], np.random.default_rng(7000 + o["draw"])
        ops = wc.operators(p, full, small(c, on), xd[[c.of[j] for j in on]], on, 4)
        given, chosen = [], []
        for k, b in o["blocks"].items():
            t = {"Q": "Q", "u": "u", "d": "d", "e": "e", "L": "L"}.get(k[:-1], k)
            if k == "L1":
                continue
            m = [float(v) * MS for v in b["singular values"]]
            heavy = [v for v in m if v > 1e-14 * MS]                           # below: zero up to the double precision of the coefficients
            given += [(wc.EXTRA[t], v) for v in heavy]
            chosen += [wc.EXTRA[t]] * (len(m) - len(heavy))
        up, dn, le = ([float(v) for v in o["Yukawas " + n]] for n in ("up", "down", "lepton"))
        kap = max(ops["QQQL"]["largest size at that order"], ops["uude"]["largest size at that order"])
        need = kap * 2.7e-3 / 1e-31 / MS
        d = min(v for t, v in given if t == "d")
        trip = max(ops["QQD"]["largest size at that order"] * ops["QLDbar"]["largest size at that order"], ops["ueD"]["largest size at that order"] * ops["udDbar"]["largest size at that order"])
        fit = wc.forces_fit(fo, given, chosen, min(max(need, 1e3), 5e11))
        nu = [m for m, w in o["single matrix"]["lightest: mass in eV, weight on L"] if w > 0.05][:3]
        cub = max(abs(ex.value([i, j, p.h1[0]]) or 0) for i in p.yuk["up"][0] for j in p.yuk["up"][1])
        q = {"law": law, "draw": o["draw"], "mu, GeV": o["mu, GeV"], "chosen pairs": chosen, "lightest given pair, GeV": min(v for _, v in given), "y_t": up[0], "largest cubic up entry": float(cub), "charm/top": up[1] / up[0], "up/top": up[2] / up[0], "bottom/top": dn[0] / up[0], "strange/bottom": dn[1] / dn[0] if dn[0] else None,
             "tau/bottom": le[0] / dn[0] if dn[0] else None, "mu/tau": le[1] / le[0] if le[0] else None, "forces: miss, x, m_S, free masses": fit, "proton: QQQL, uude, QQD, QLDbar, ueD, udDbar (least vevs, size)": [[ops[k]["least vevs"], ops[k]["largest size at that order"]] for k in ("QQQL", "uude", "QQD", "QLDbar", "ueD", "udDbar")],
             "m_S asked by the direct operators, GeV": need, "m_S asked by the triplets, GeV": trip * 2.7e-3 / 1e-31 / d, "three lightest states with weight on L, eV": nu}
        st = {1: spec["three net families"] and unb["of them on fields with Standard Model charge (4 = only those of the Standard Model)"] <= 4, 2: not spec["types with fractional charge"], 3: True, 4: fit[0] <= 0.5, 5: fit[0] <= 0.5, 6: max(need, q["m_S asked by the triplets, GeV"]) <= 1e12, 7: True, 8: True,
              9: up[0] / cub >= 0.4, 10: up[2] / up[0] > 1e-10, 11: 1e-3 <= q["bottom/top"] <= 0.1, 12: bool(dn[0]) and 0.1 <= q["tau/bottom"] <= 10, 13: any(0.03 <= m <= 0.5 for m in nu)}
        q |= {"passes": [k for k, v in st.items() if v], "count": sum(map(bool, st.values()))}
        with open(out, "a") as h:
            h.write(json.dumps(q, default=float) + "\n")
        print(json.dumps(q, default=float), flush=True)


def weigh(labels, terms, mapp, zf, points, line, values, prod, out):
    """How much each unknown coefficient of the matter terms moves mu and the light Yukawas: size of its term between the light states with modulus r = 1 (largest of its monomials),
    that is coefficient (1.12 Lambda)^(k-3); light states of draw 0 of law C. PROD: products with the unknown left (m2_redo_matter.py zeros)."""
    import m2_redo_point as mq
    from allorders_point import small

    p, ex, full, x, r = load(labels, terms, mapp, zf, points, line, "C", values)
    c = p.c
    full.draw, full.rng = 0, np.random.default_rng(7000)
    on = sorted(x)
    z = small(c, on)
    xd = np.zeros(p.n, complex)
    for j in on:
        xd[c.of[j]] = complex(x[j])
    st, info = p.t["st"], json.load(open(prod))["products"]
    fixed = {tuple(sorted(k)) for k in full.values} | set(mq.KNOWN)
    hu, hd = p.h1[0], p.l2[0]
    cls = lambda t, ph: [j for j in st.get(t, []) if c.phase[j] == ph]  # noqa: E731
    gens = roots(c)

    def null(a, b, ph):
        ro, co = cls(a, ph), cls(b, ph)
        m = np.array([[sum(full.coef([i, j, *(on[q] for q in y)]) * np.prod([xd[c.of[on[q]]] for q in y]) for n in range(7) for y in z.terms((i, j), n)) for j in co] for i in ro], complex).reshape(len(ro), len(co))
        g = directions(c, gens, x, co)
        m = np.r_[m, np.array([[complex(q).conjugate() for q in v] for v in g]).reshape(-1, len(co))]
        _, s, vt = np.linalg.svd(m)
        return vt[int((s > 1e-12 * s[0]).sum()) :].conj().T if len(ro) else np.eye(len(co))

    lt = {"Q": null("Qb", "Q", 0), "u": np.eye(len(cls("u", 1))), "d": null("db", "d", 1), "e": null("eb", "e", 1), "L": null("H", "L", 0)}
    fam = {"Q": cls("Q", 0), "u": cls("u", 1), "d": cls("d", 1), "e": cls("e", 1), "L": cls("L", 0)}
    todo = {"mu": ([hu], [hd], None, np.eye(1), np.eye(1), 6), "up": (fam["Q"], fam["u"], hu, lt["Q"], lt["u"], 5), "down": (fam["Q"], fam["d"], hd, lt["Q"], lt["d"], 5), "lepton": (fam["L"], fam["e"], hd, lt["L"], lt["e"], 5)}
    res = {}
    for name, (ra, cb, h, la, lb, top) in todo.items():
        mats, unk = {}, {}
        for a, i in enumerate(ra):
            for b, j in enumerate(cb):
                f = [i, j, *([] if h is None else [h])]
                for n in range(top + 1):
                    for y in z.terms(f, n):
                        g = [*f, *(on[q] for q in y)]
                        ids = tuple(sorted(c.comp[q][0] for q in g))
                        v = full.coef(g) * np.prod([xd[c.of[on[q]]] for q in y])
                        mats.setdefault(ids, np.zeros((len(ra), len(cb)), complex))[a, b] += v
        tot = np.linalg.norm(la.T @ sum(mats.values()) @ lb, 2)
        for ids, m in mats.items():
            k = ",".join(map(str, ids))
            if len(ids) > 4 and info.get(k, {}).get("unknown") and ids not in fixed:
                big = max(abs(full.coef(list(g))) * mq.sym(g) for g in mq.products(c, ids) if c.vector(list(g)) is not None)
                unk[k] = float(np.linalg.norm(la.T @ m @ lb, 2) * (mq.GST * mq.LAM) ** (len(ids) - 3) / big) if big else 0.0
        o = sorted(unk.items(), key=lambda q: -q[1])
        res[name] = {"largest light entry in this draw": float(tot), "from exact or known terms alone": float(np.linalg.norm(la.T @ (sum(m for i, m in mats.items() if ",".join(map(str, i)) not in unk) + 0 * next(iter(mats.values()))) @ lb, 2)), "unknown products": len(o),
                     "largest, with r = 1": [[k, info[k]["twist"], v] for k, v in o[:8]]}
        print(name, json.dumps(res[name]), flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    {"masses": masses, "score": score, "weigh": weigh}[sys.argv[1]](*sys.argv[2:])
