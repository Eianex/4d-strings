# ruff: noqa: E501
"""Masses and Yukawas with coefficients that respect the whole hidden group (task sym-coefficients); the invariants come from sym_invariants.py.

ranks  POINT OUT.json [SEEDS]   every mass matrix and Yukawa at the point in 50 digits, the published draw as it was (component by component) and made symmetric (nearest combination of invariants)
filling CERT DIR LAW N OUT.gz   a filling of the second program (s551d_checks.count), all tensors
thirteen POINT OUT.json DRAWS  checks 3 to 13 of 551D40AD725A as drawn and with invariant coefficients
aligned OUT.json CERT ...      B565D9970A05: the exact alignment of the doublets of one hidden SU(2) at the stored vacua, and the masses that no selection rule allows after one rotation
lowest OUT.json                the same model: the order at which those masses can appear
w      POINT                   is the stored W a restriction of invariants of the whole group? Family by family: misfit of its coefficients; F at the point with the nearest admissible W
"""

import gzip
import json
import sys

import a2cubed_alist_ceiling as ce
import a2cubed_filters_all as al
import goldstone_review as gr
import mpmath as mp
import numpy as np
import real_551d_mp as rm
import sym_invariants as si

DATA = str(si.ru.DATA) + "/"
X1, Z3, Z4 = "/tmp/551d-real/X.pkl", "/tmp/b565-redo/ZC.pkl", "/tmp/c14c-chosen/CZ177.pkl"
# point: (code of the model, table, certificate, name in it, vevs of another file)
POINTS = {
    "M1 main": ("551D40AD725A", X1, "real_551d_cert_Z0_A0_degree7.json.gz", "", None),
    "M1 A2": ("551D40AD725A", X1, "rsym_551d_levers_cert.json.gz", "A2", None),
    "M1 28": ("551D40AD725A", X1, "rsym_551d_levers_cert.json.gz", "28", None),
    "M1 B2": ("551D40AD725A", X1, "real_551d_cert_Z0_A0_degree7.json.gz", "", "joint_551d_point_B2.json"),
    "M1 degree 8": ("551D40AD725A", X1, "real_551d_cert_Z0_A0_degree8.json.gz", "", None),
    "M3": ("B565D9970A05", Z3, "b565_redo_cert_draw2000_lawU.json.gz", "", None),
    "M4": ("C14C91A0588D", Z4, "c14c_chosen_cert_degree10_high1001.json.gz", "", None),
}


class Model:
    """Table, potential, physics object, vevs and the families of a stored point."""

    def __init__(self, point):
        import b565_top_rule_true as tz
        import b565_top_rule_walk as tw
        import c14c_chosen as cc
        import real_551d as rl

        self.name = point
        self.key, path, cert, name, vevs = POINTS[point]
        cert = json.load(gzip.open(DATA + cert, "rt"))
        name = next(q for q in cert["points"] if name in q)
        t = cert["table"]
        self.k = k = t["degree"]
        if self.key == "551D40AD725A":
            self.d, self.m, self.p = rl.build(path, t["variant"], t["wdraw"], k, show=False)
        elif self.key == "C14C91A0588D":
            self.d, self.m, self.p = cc.setup(path, t["seed"], t["high"], k)
        else:
            import b565_redo as br

            br.law("U")
            self.d, self.m, self.p = br.setup(path, t["high"])
        d, m = self.d, self.m
        m.c = tz.sharp(m)
        keys = [str(tuple(q)) for q in d["keys"]]
        self.y = [mp.mpc(0)] * d["n"]
        v = cert["points"][name]["v"]
        if vevs:
            q = json.load(open(DATA + vevs))
            v = (q[0] if isinstance(q, list) else q)["v (re, im)"]
        for f, z in zip(cert["fields"], v, strict=True):
            self.y[keys.index(str(f["name"]))] = rm.read(z)
        vac = ce.pr.Vac(self.key)
        self.c, self.gens = vac.ru, si.stored_generators(self.key)
        if d["net N"] == 3:
            val = al.even(vac.c, np.array(d["chi"]), 3)[0]
            x = {q: int(val[i]) for q, i in vac.c.top.items()}
            legs = lambda t: cc.legs_of(d, self.c, x, t)  # noqa: E731
        else:
            legs = lambda t: tw.legs_of(d, self.c, t)  # noqa: E731
        self.legs = legs
        self.mono, slots = si.table_monos(d, self.c, legs, self.gens, k)
        self.sym = si.Sym(self.c, self.gens, self.mono, slots)
        # the stored W as known numbers of the rows of the table
        self.w = {}
        at = {tuple(r): z for r, z in zip(np.asarray(m.x).tolist(), m.c, strict=True) if sum(r) <= k}
        for r in np.flatnonzero(d["ten"] == d["names"].index("W")):
            if self.mono[r] is not None:
                e = np.bincount(d["pos"][r][d["pos"][r] < d["n"]], minlength=d["n"])
                self.w[int(r)] = at.pop(tuple(e.tolist()), np.clongdouble(0))
        assert not at, len(at)
        v = d["value"]
        self.exact = {int(r): np.clongdouble(v[r]) for r in np.flatnonzero((~np.isnan(v)) & (d["ten"] > 0)) if self.mono[r] is not None}

    def f(self, coef):
        """F with the W coefficients coef {row: value}."""
        n, y, out = self.d["n"], self.y, [mp.mpc(0)] * self.d["n"]
        for r, z in coef.items():
            if z == 0:
                continue
            pos = [a for a in self.d["pos"][r] if a < n]
            for i, a in enumerate(pos):
                w = rm.mpc(z)
                for b in (*pos[:i], *pos[i + 1:]):
                    w *= y[b]
                out[a] += w
        return out


def w(point):
    mp.mp.dps = 50
    s = Model(point)
    rows, worst, new, free, fams, unk = set(s.w), [], {}, 0, 0, 0
    for f in s.sym.families(s.k, rows):
        r = [int(q) for q in f.rows if int(q) in rows]
        hard = {q: s.w[q] for q in r}
        c, miss, _, _ = f.fit(hard, {}, np.zeros(len(f.rows)))
        fams += 1
        unk += f.b.shape[1]
        ix = [i for i, q in enumerate(f.rows) if int(q) in rows]
        free += np.linalg.matrix_rank(f.b[ix].astype(float), 1e-9) if f.b.shape[1] else 0
        worst.append((miss, f.degree, [s.mono[q][0] for q in r], [complex(np.round(complex(z), 4)) for z in hard.values()], [complex(np.round(complex(z), 4)) for z in c[ix]], f.b.shape))
        new |= {int(f.rows[i]): c[i] for i in ix}
    worst.sort(key=lambda z: -z[0])
    print(point, "degree", s.k, "| W terms", len(rows), "families", fams, "unknowns seen by W", free, "| families whose stored coefficients are not admissible (misfit > 1e-6):", sum(q[0] > 1e-6 for q in worst), "terms in them", sum(len(q[2]) for q in worst if q[0] > 1e-6), "largest misfit", worst[0][0])
    for q in worst[:5]:
        if q[0] > 1e-6:
            print("   ", q)
    fold, fnew = s.f(s.w), s.f(new)
    top = max(abs(z) for z in s.y) ** 2
    print("    |F| at the point: stored W", mp.nstr(gr.norm(fold), 3), " nearest admissible W", mp.nstr(gr.norm(fnew), 3), " (largest vev^2", mp.nstr(top, 3), ")", flush=True)


def draw(s, law, seed):
    """The coefficients of the published draw (law A, B of 551D40AD725A; U of B565D9970A05; - of C14C91A0588D), cut at the order of the point."""
    import b565_degree9_solve as so
    import climb_551d as cl

    if s.key == "551D40AD725A":
        cl.law(law)
    s.p.draw(np.random.default_rng(seed))
    so.cut(s.p, s.d, s.k)
    return s.p.c.astype(np.clongdouble)


def live(s):
    """Rows of the table with every vev of the monomial on."""
    on = np.array([z != 0 for z in s.y] + [True])
    return {int(r) for r in np.flatnonzero(on[s.d["pos"]].all(1)) if s.mono[r] is not None}


def symmetric(s, c0, fams):
    """c0 -> nearest admissible coefficients with the stored W and the exact degree 3 and 4 terms: (c, statistics)."""
    c, st = c0.copy(), {"largest misfit of W": 0.0, "largest misfit of the exact terms": 0.0, "terms": 0, "free": 0, "terms forced to zero": 0}
    move = norm = 0.0
    for f in fams:
        rows = [int(q) for q in f.rows]
        v, a, b, free = f.fit({q: s.w[q] for q in rows if q in s.w}, {q: s.exact[q] for q in rows if q in s.exact}, c0[rows])
        c[rows] = v
        st["largest misfit of W"] = max(st["largest misfit of W"], a)
        st["largest misfit of the exact terms"] = max(st["largest misfit of the exact terms"], b)
        new = [i for i, q in enumerate(rows) if q not in s.w and q not in s.exact]
        move += float((np.abs(v[new] - c0[rows][new]) ** 2).sum())
        norm += float((np.abs(c0[rows][new]) ** 2).sum())
        st["terms"] += len(new)
        st["free"] += free
        st["terms forced to zero"] += int((np.abs(v[new]) < 1e-20).sum())
    st["relative move of the drawn terms"] = (move / max(norm, 1e-300)) ** 0.5
    return c, st


def masses(s, c, cache):
    """All blocks at the point in multiprecision: {name: singular values in units of M_s, least first}, the light states used by the Yukawas, |M g| of the eaten e."""
    d, y, ph = s.d, s.y, s.d["phase"]
    n3 = 3 if d["net N"] == 3 else 2
    t = gr.tensors(d, y, c, [q for q in d["names"] if q not in ("W", "MN", "yn", "A", "Ap", "B", "Bp", "F", "R")], cache)
    r, co = ({q: np.array(z) for q, z in d[k].items()} for k in ("rows", "cols"))
    out, li = {}, {}
    for q in d["kinds"]:
        m = t["M" + q]
        if q in ("W3", "octet"):
            out[q] = [abs(2 * z) for z in m.ravel()]
            continue
        g = ([gr.act(a, y) for a, _ in d["vec"]], [gr.act(b, y) for _, b in d["vec"]]) if q == "e" else ([], [])
        left = []
        for p in sorted(set(r[q]) | set(-co[q] % n3)):
            i, j = np.flatnonzero(r[q] == p), np.flatnonzero(-co[q] % n3 == p)
            if not len(j):
                assert not len(i)
                continue
            a = m[np.ix_(i, j)]
            f2, e2 = gr.frame([[x[b] for b in j] for x in g[0]], len(j))
            f1, e1 = gr.frame([[x[b] for b in i] for x in g[1]], len(i)) if len(i) else (np.zeros((0, 0), object), 0)
            if e1 or e2:
                big = [e for e in g[0] if gr.norm([e[b] for b in j]) > mp.mpf("1e-30")]
                out[f"{q} eaten in block {p} (columns, rows), |M g| / |M| |g|"] = [e2, e1, max((float(gr.norm(a @ np.array([e[b] for b in j], object)) / (gr.norm(a) or 1) / gr.norm(e)) for e in big), default=0.0)]
            name = f"{q} block {p}"
            if q == "L" and p == ph["Hu"] % n3:
                name = "L block of Hu, Hd (the least is mu)"
            if not len(i):
                left.append((j, f2))
                continue
            a = f1.T @ a @ f2
            u, sv, w = rm.svd(a)
            out[name] = sorted(sv)
            if q == "L" and p == ph["Hu"] % n3:
                k = min(a.shape)
                li["hu"], li["hd"] = rm.conj(u[:, k - 1]), rm.conj(w[k - 1])
            if a.shape[1] > a.shape[0]:
                left.append((j, f2 @ rm.conj(w).T[:, a.shape[0]:]))
        if q == "L":
            left = [z for z in left if (co[q][z[0]] % n3 == ph["L"] % n3).all()]
        col = np.full((m.shape[1], sum(z.shape[1] for _, z in left)), mp.mpc(0), dtype=object)
        a = 0
        for j, z in left:
            col[j, a:a + z.shape[1]] = z
            a += z.shape[1]
        li[q] = col
    il = np.flatnonzero(co["L"] == ph["L"])
    ll = li["L"][il]
    if d["net N"] == 3 and ph["L"] == ph["Hd"]:
        raise AssertionError("L and Hd in one class")
    lq = li.get("Q", np.array([[mp.mpc(a == b) for b in range(d["shape"]["yu"][0])] for a in range(d["shape"]["yu"][0])], object))
    ld = li["d"][np.flatnonzero(co["d"] == ph["d"])] if d["shape"]["yd"][1] != d["shape"]["Md"][1] else li["d"]
    yu = np.einsum("abc,ai,c->ib", t["yu"], lq, li["hu"])
    yd = np.einsum("abc,ai,bj,c->ij", t["yd"], lq, ld, li["hd"])
    ye = np.einsum("abc,ai,bj,c->ij", t["ye"], ll, li["e"], li["hd"])
    out |= {"light Q, d, L, e": [int(z.shape[1]) for z in (lq, ld, ll, li["e"])], "yu": sorted(rm.svd(yu)[1]), "yd": sorted(rm.svd(yd)[1]), "ye": sorted(rm.svd(ye)[1]), "top weight": float(abs(li["hu"][d["cubic"][0]]) ** 2)}
    return out


def show(out):
    g = lambda z: float(mp.nstr(mp.mpf(z), 4))  # noqa: E731
    ms = gr_ms()
    return {q: (z if q.startswith(("light", "top")) or "eaten" in q else [g(x) for x in z] if q[0] == "y" else [g(x * ms) for x in z]) for q, z in out.items()}


def gr_ms():
    import a2cubed_alist_walk as aw

    return mp.mpf(aw.MS)


def ranks(point, out, seeds=3, laws=""):
    mp.mp.dps = 50
    s = Model(point)
    laws = laws or {"551D40AD725A": "AB"}.get(s.key, "U")
    on = live(s)
    fams = list(s.sym.families(s.k, on))
    print(point, "degree", s.k, "families with a live term", len(fams), "largest space", max(f.size for f in fams), "zeros of the rules used", sum(len(f.zero) for f in fams), flush=True)
    res, cache = {"point": point, "model": s.key, "degree": s.k, "unit": "GeV for masses", "draws": {}}, {}
    for law in laws:
        for seed in range(100, 100 + int(seeds)):
            c0 = draw(s, law, seed)
            c1, st = symmetric(s, c0, fams)
            row = {"statistics": st, "before": show(masses(s, c0, cache)), "after": show(masses(s, c1, cache))}
            res["draws"][f"{law} {seed}"] = row
            print(law, seed, json.dumps(st), flush=True)
            for q in row["after"]:
                print("   ", q, "\n        before", row["before"].get(q), "\n        after ", row["after"][q], flush=True)
            json.dump(res, open(out, "w"), indent=0, default=float)


def filling(cert, folder, law, number, out):
    """The filling (LAW, NUMBER) of s551d_checks.count for every tensor, keyed by states; FOLDER: its files of terms. The exact terms are left out (they are in the table)."""
    import s551d_second as sd

    f62 = [int(i) for i in sd.bt.setup(cert)[2]]
    both = [json.load(gzip.open(f"{folder}/{q}.json.gz", "rt")) for q in ("tensor_terms", "check_terms")]
    rng, got = np.random.default_rng(7740 + int(number)), []
    for t in both:                                                       # the same calls in the same order as s551d_checks.count
        u, ph = rng.uniform(0, 1, len(t["rows"])), rng.uniform(0, 2 * np.pi, len(t["rows"]))
        co = (0.5 + u if law == "A" else 3.0 ** (2 * u - 1)) * np.exp(1j * ph)
        for z, r in zip(co, t["rows"], strict=True):
            lg = t["legs"][r[0]]
            got.append([r[0], [int(lg[a][i][1]) for a, i in enumerate(np.unravel_index(r[1], [len(q) for q in lg]))], sorted(f62[i] for i in r[-1]), z.real, z.imag])
    with gzip.open(out, "wt") as h:
        json.dump({"law": law, "draw": int(number), "terms": got}, h)
    print(len(got), "terms")


def placed(s, file):
    """A file of filling() on the rows of the table (exact terms from the table), and what found no place."""
    d, c, n = s.d, np.zeros(len(s.d["ten"]), np.clongdouble), s.d["n"]
    legs = {t: s.legs(t) for t in d["names"]}
    ids = [int(i) for i in d["ids"]]
    at = {}
    for r in range(len(d["ten"])):
        t = d["names"][d["ten"][r]]
        if t != "W":
            st = [legs[t][a][i] for a, i in enumerate(np.unravel_index(d["ent"][r], d["shape"][t]))]
            if t in ("A", "F", "MN"):
                st = sorted(st[: 2 if t != "F" else 3]) + st[2 if t != "F" else 3:]
            at[t, tuple(int(i) for i in st), tuple(sorted(ids[a] for a in d["pos"][r] if a < n))] = r
    lost = {}
    used = set()
    for t, st, v, x, y in json.load(gzip.open(file, "rt"))["terms"]:
        if t in ("A", "F", "MN"):
            st = sorted(st[: 2 if t != "F" else 3]) + st[2 if t != "F" else 3:]
        r = at.get((t, tuple(st), tuple(v)))
        if r is None:
            if len(st) + len(v) <= s.k:
                lost[t] = lost.get(t, 0) + 1
        else:
            c[r] = complex(x, y)
            used.add(r)
    deg = np.array([len(legs[d["names"][t]]) if t else 0 for t in d["ten"]]) + (d["pos"] < n).sum(1)
    for r, z in s.exact.items():
        c[r] = z
    c[deg > s.k] = 0
    need = {}
    for r in live(s):
        if d["ten"][r] and r not in used and r not in s.exact and deg[r] <= s.k:
            need[d["names"][d["ten"][r]]] = need.get(d["names"][d["ten"][r]], 0) + 1
    print("filling: terms placed", len(used), "without a row of the table, by tensor", lost, "| live rows without a number", need, flush=True)
    return c


def thirteen(point, out, *draws):
    """Checks 3 to 13 (ten items) of 551D40AD725A in multiprecision, as drawn and with invariant coefficients. DRAWS: A:100, B:101 (this code) or a file of filling()."""
    import a2cubed_b8_walk as bw  # noqa: F401
    import b565_degree9_three as th
    import climb_551d as cl
    import s551d_checks as sk

    mp.mp.dps = 50
    rm.ZERO = mp.mpf("1e-25")                                            # the invariants are exact to 1e-31
    s = Model(point)
    sk.FMS = 10 ** np.arange(3.4, 12.01, 0.2)                            # the grid of 551d-joint
    fams, f0 = list(s.sym.families(s.k, live(s))), sk.base_grid(2)
    rm.Terms.tensors = lambda self, c: gr.tensors(self.d, self.y_, c, [q for q in self.d["names"] if q != "W"], self.cache_)
    tm = rm.Terms(s.d, s.p, s.y)
    tm.y_, tm.cache_ = s.y, {}
    rm.cd.K = s.k
    res = {"point": point, "items": list(rm.cd.ITEMS), "draws": {}}
    for z in draws:
        if ":" in z:
            c0 = draw(s, z[0], int(z[2:]))
        else:
            c0 = placed(s, z)
        c1, st = symmetric(s, c0, fams)
        row = {"statistics": st}
        for tag, c in (("before", c0), ("after", c1)):
            for thr in (False, True):
                cl.thresholds(thr)
                th.STORE["c", 0, s.k] = c
                q = rm.measure(s.d, s.p, tm, s.y, s.k, 0, nu=not thr)
                if not thr:
                    ne = q.pop("neutral")
                    q["neutral"] = {k: ne[k] for k in ("N without mass", "light states eV", "seesaw alone eV", "Dirac with the massless N, eV", "lightest N with mass, GeV (pivot)", "eaten")}
                    it = rm.cd.items(q)
                    pairs = {t: 10.0 ** np.array(v) for t, v in q["log pair masses GeV"].items()}
                    two, ms = sk.chosen_two(f0, pairs), 10 ** (min(max(q["dim 5"], 9.0), 12.0) - 1e-9)
                    given = float(sk.miss_grid(f0, pairs)[:, sk.FMS >= ms].min())      # masses as generated, m_S at least what proton dimension 5 asks (count of 551d-joint)
                    row[tag] = {"items": it, "of thirteen": sum(it) + 2, "forces of the second program, octet and W3 chosen (miss, log10 octet, W3, x, m_S)": two, "forces of the second program, masses as generated": given,
                                "of thirteen, masses as generated": sum(it) + 2 - it[1] + (given <= 0.5), "13 with the stricter rule": rm.cn.passes(ne), "numbers": q}
                else:
                    row[tag] |= {"forces, octet and W3 chosen, with string thresholds": q["forces, octet and W3 chosen"]}
            cl.thresholds(False)
            q = row[tag]["numbers"]
            print(z, tag, row[tag]["of thirteen"], dict(zip([i.split()[0] for i in res["items"]], [int(i) for i in row[tag]["items"]], strict=True)),
                  {k: float(f"{q[k]:.3g}") for k in ("mu GeV", "forces, octet and W3 chosen", "dim 5", "dim 6", "least coloured GeV", "least colourless GeV", "y_t", "charm/top", "up/top", "bottom/top", "tau/bottom", "mu/tau", "e/tau")},
                  "| masses as generated", row[tag]["of thirteen, masses as generated"], round(row[tag]["forces of the second program, masses as generated"], 3), "| chosen", np.round(row[tag]["forces of the second program, octet and W3 chosen (miss, log10 octet, W3, x, m_S)"], 2).tolist(), "thr", round(row[tag]["forces, octet and W3 chosen, with string thresholds"], 2), "massless N", q["neutral"]["N without mass"], "Dirac eV", max(q["neutral"]["Dirac with the massless N, eV"], default=0), "seesaw", q["neutral"]["seesaw alone eV"][-1], flush=True)
        res["draws"][z.split("/")[-1]] = row
        json.dump(res, open(out, "w"), indent=0, default=float)
    cl.law("A")


def series(g, a, v, t, up):
    """exp(t E_a) v (up) or exp(t F_a) v on vectors {state: number}, with the entries of the frame; nilpotent, exact."""
    ent = {i: mp.mpf(int(np.sign(x))) * mp.sqrt(g.sq[a][i]) for i, x in g.coef[a].items()}
    src = {j: i for i, j in g.up[a].items()} if up else g.up[a]
    out, term, k = dict(v), v, 0
    while any(term.values()):
        k += 1
        term = {i: (term[src[i]] * ent[src[i] if up else i] * t / k if i in src else mp.mpc(0)) for i in v}
        out = {i: out[i] + term[i] for i in v}
    return out


def aligned(out="", *files):
    """B565D9970A05: every stored vacuum against the alignment of the doublets of the third simple root (an SU(2) that is a hidden root with hypercharge zero): five even doublets
    parallel, the sixth not. One rotation of the complexified group turns off nine vevs (exactly, 1e-30); then the terms of the table that are left by selection rules ALONE."""
    mp.mp.dps = 50
    s = Model("M3")
    d, g, ids = s.d, s.sym.g, [int(i) for i in s.d["ids"]]
    keys = [str(tuple(q)) for q in d["keys"]]
    res = []
    for file in files:
        cert = json.load(gzip.open(DATA + file, "rt"))
        names = [str(f["name"]) for f in cert["fields"]]
        if sorted(names) != sorted(keys):
            print(file, "other fields:", len(names))
            continue
        for tag, pt in cert["points"].items():
            v = {i: mp.mpc(0) for i in range(len(g.orb))}
            for f, z in zip(names, pt["v"], strict=True):
                v[ids[keys.index(f)]] = rm.read(z)
            pair = [(i, j) for i, j in g.up[2].items() if v[i] != 0 and v[j] != 0 and len(g.members[g.orb[i]]) == 2]          # v_i lower, v_j upper component
            ratio = [v[i] / v[j] * int(np.sign(g.coef[2][i])) for i, j in pair]
            best = max(range(len(pair)), key=lambda a: sum(abs(ratio[a] - q) < mp.mpf("1e-25") * abs(q) for q in ratio))
            same = [pair[a] for a, q in enumerate(ratio) if abs(ratio[best] - q) < mp.mpf("1e-25") * abs(q)]
            other = [q for q in pair if q not in same]
            ent = lambda i: int(np.sign(g.coef[2][i])) * mp.sqrt(g.sq[2][i])  # noqa: E731
            i, j = same[0]
            v = series(g, 2, v, -v[i] / (ent(i) * v[j]), False)
            if other:
                i, j = other[0]
                v = series(g, 2, v, -v[j] / (ent(i) * v[i]), True)
            on = [a for a in range(d["n"]) if abs(v[ids[a]]) > mp.mpf("1e-28")]
            flag = np.zeros(d["n"] + 1, bool)
            flag[[*on, d["n"]]] = True
            live_ = flag[d["pos"]].all(1)
            row = {"file": file, "point": tag, "doublets on": len(pair), "parallel": len(same), "vevs before, after the rotation": [sum(rm.read(z) != 0 for z in pt["v"]), len(on)], "generic rank by selection rules": {}}
            for t in ("MQ", "Md", "Me", "ML", "MW3", "Moctet"):
                a = np.zeros(d["shape"][t])
                r = np.flatnonzero(live_ & (d["ten"] == d["names"].index(t)))
                a.ravel()[d["ent"][r]] = np.random.default_rng(1).normal(size=len(r))
                row["generic rank by selection rules"][t] = [int(np.linalg.matrix_rank(a)), *d["shape"][t]]
            res.append(row)
            print(json.dumps(row), flush=True)
    if out:
        json.dump(res, open(out, "w"), indent=0)


def lowest(out="", seconds=60):
    """B565D9970A05, rotated frame of `aligned`: least total degree of a term for the entries without mass, by an integer programme with the rules of charge, twist, H-momentum and
    right momentum (necessary conditions: a lower bound), and the full rule on the solution found ("" = allowed)."""
    import a2cubed_51_check_rules as ru
    from scipy.optimize import Bounds, LinearConstraint, milp

    s = Model("M3")
    c, ids = s.c, [int(i) for i in s.d["ids"]]
    on = [ids[a] for a in range(s.d["n"]) if s.y[a] != 0 and ids[a] not in (90, 96, 98, 141, 208, 233, 235, 237, 240)]
    steps = [(p, e) for p in range(3) for e in sorted({e for e, _ in c.steps[p]})]
    n, k = len(on), len(steps)
    res = []

    def one(legs):
        a = [([*c.q[on][:, x], *[0] * k, 0, 0], -c.q[legs][:, x].sum()) for x in range(22)]
        a += [([*c.n[on][:, 0], *[0] * k, -6, 0], -c.n[legs][:, 0].sum()), ([*c.n[on][:, 1], *[0] * k, 0, -3], -c.n[legs][:, 1].sum())]
        a += [([*c.r[on][:, p], *[-6 * (q == p) for q, _ in steps], 0, 0], 6 - c.r[legs][:, p].sum()) for p in range(3)]
        a += [([*c.pr[on][:, x], *[e[x] for _, e in steps], 0, 0], -c.pr[legs][:, x].sum()) for x in range(len(steps[0][1]))]
        b = np.array([z for _, z in a], float)
        r = milp(np.r_[np.ones(n), np.zeros(k + 2)], constraints=LinearConstraint(np.array([z for z, _ in a], float), b, b), integrality=np.ones(n + k + 2),
                 bounds=Bounds(np.r_[np.zeros(n + k), -200, -200], np.r_[np.full(n + k, 40.0), 200, 200]), options={"time_limit": float(seconds)})
        if r.x is None:
            return {"status": r.message}
        m = [int(i) for i in (*legs, *np.repeat(on, np.rint(r.x[:n]).astype(int)))]
        return {"least total degree": len(m), "proved bound": round(r.mip_dual_bound) + 2, "full rule": c.allowed(m, True), "term": m}

    for op, rows, cols in (("octet octet", (0,), (0,)), ("W3 W3", (0,), (0,)), ("db d", (0, 1, 4), (1, 2, 3)), ("H L", (0, 2), (1, 2))):
        a, b = ru.legs(c, op)
        for i in rows:
            for j in cols:
                res.append({"entry": [op, i, j], **one([a[i][1], b[j][1]])})
                print(json.dumps(res[-1]), flush=True)
    if out:
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    {f.__name__: f for f in (w, ranks, aligned, lowest, filling, thirteen)}[sys.argv[1]](*sys.argv[2:])
