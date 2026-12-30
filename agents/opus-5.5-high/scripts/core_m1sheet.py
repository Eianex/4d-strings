# ruff: noqa: B023, E501, E731, E741
r"""core-m1sheet: one sheet for P1 and P2 of M1 (551D40AD725A) AFTER they are solved to eight fields  (report core-m1sheet.md, R13660 to R13679)

prep TAG       : eight-field solution of core_pairtest.json plus the three small values that it induces (94.1, 87.1, 124.0) -> data/core_m1sheet.json   (needs WORK/four.pkl of `core_review1_terms.py four 8`)
list K         : mass products and Yukawas of the 37 fields to K values (charges only: the same list for P1 and P2)
extra K        : the same with ONE of the three small values, to K values
longer TAG KINDS : the largest products of any length of every entry (Q d e L 8 W), as `lists` of core_m1both.py
masses TAG     : eight draws; every mass, spread over the draws, least number of values, largest products; the same without the three small values
forces TAG     : miss of the three forces with these masses, factor 1 and 3 and least factor; what every pair pushes
light TAG SEED : neutrinos
rows PART K | zeros PARTS K : products of the proton couplings and d masses (program of core_proton.py), 37 fields;  floor TAG : least m_S and the products that set it
Conventions of core_m1both.py, core_forces1.py and core_proton.py: size 2.5 per value, one loop, gauginos 3 TeV, every mass between value / 3 and 3 x value, never free.
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<folder> PYTHONPATH=../../../src:. python core_m1sheet.py <command>     (each about a minute)
"""
import itertools
import json
import sys
import time
import warnings
from collections import Counter

import core_fair1 as c
import core_m1both as b
import numpy as np

cf, OLD = b.cf, json.loads(b.OUT.read_text())
c.OUT = c.HERE / "core_m1sheet.json"
c.STORE = json.loads(c.OUT.read_text()) if c.OUT.exists() else {}
SMALL = ("94.1", "87.1", "124.0")
N37 = OLD["P1"]["names"]
assert OLD["P2"]["names"] == N37


def prep(tag):
    import core_review1 as c1
    import mpmath as mp
    z = json.loads((c.HERE / "core_pairtest.json").read_text())[tag]["8"]
    y, n = np.array([float(t) for t in z["log values, phases"]]), 37
    assert z["names"] == N37
    c1.values = lambda: (list(OLD[tag]["raw"]), [mp.exp(mp.mpc(y[i], y[n + i])) for i in range(n)])
    import core_m1vac as v
    p, x = v.Point(0, 8), np.exp(y[:n] + 1j * y[n:])
    use = [j for j in p.eq if p.eq[j] and v.ct.NAME[j] not in ("87.1", "124.0")]
    print(tag, "equations to eight fields", len(use), "largest |F| / terms", f"{max(np.divide(*map(abs, p.F(v.ct.NAME[j], x))) for j in use):.0e}")
    s = [-p.on_field(x)[0], -p.F("124.0", x)[0] / p.v(x, "111.0"), -p.F("87.1", x)[0] / p.v(x, "111.0")]
    old = np.array(OLD[tag]["log values"], float)
    r = np.exp(y[:n] - old[:, 0])
    print("   small values", {k: f"{abs(q):.1e}" for k, q in zip(SMALL, s, strict=True)}, "| values moved by", f"{r.min():.2f} to {r.max():.2f}", {k: round(float(q), 2) for k, q in zip(N37, r, strict=True) if q < .8 or q > 1.25})
    c.store(tag, names=[*N37, *SMALL], raw=[*OLD[tag]["raw"], *(int(c.back[c.at[k]]) for k in SMALL)], exact_zeros=OLD[tag]["exact_zeros"],
            **{"log values": [[repr(float(y[i])), repr(float(y[n + i]))] for i in range(n)] + [[repr(float(np.log(abs(q)))), repr(float(np.angle(q)))] for q in s]})


def lists(K):
    on = [c.at[x] for x in N37]
    o, reach = c.listing(on, int(K), list(c.B), 600)
    c.keep("base.pkl", (o, reach))
    print("complete to", reach, {k: len(v) for k, v in o.items()})


def extra(K):
    """products with one of the three small values: K values, the small one included"""
    on, t0 = [c.at[x] for x in N37], time.time()
    t, pos = c.gr.Terms(str(c.SCR / "L.pkl"), 0, N37), {j: i for i, j in enumerate(c.ct.neu)}
    lat = c.m.lattice(c.ct.neu[on])
    w, out = c.reduce(lat, c.m.t), {k: [] for k in c.B}
    for s in SMALL:
        j = int(c.ct.neu[c.at[s]])
        for k in c.B:
            for f in itertools.product(*[c.T[x] for x in c.B[k]]):
                if (k != "ye" or f[0] <= f[2]) and c.reduce(lat, sum(c.m.x[i] for i in (*f, j))) == w:
                    for q in range(int(K)):
                        out[k] += [(f, tuple(sorted([pos[t.on[i]] for i in r] + [c.at[s]]))) for r in t.rows([*f, j], q)]
    c.keep("extra.pkl", out)
    print("with one small value, to", K, "values", {k: len(v) for k, v in out.items()}, round(time.time() - t0), "s")


def longer(tag, kinds):
    on, z, t0, new = [c.at[x] for x in N37], c.STORE[tag], time.time(), 0
    base, fn = c.get("base.pkl")[0], c.WORK / f"longer{tag}.pkl"
    out = c.get(fn.name) if fn.exists() else {}
    s = b.sizes(on, np.array(z["log values"], float)[:37, 0])
    lat = c.m.lattice(c.ct.neu[sorted(on)])
    w = c.reduce(lat, c.m.t)
    for k in kinds:
        have, out[k] = {(f, tuple(sorted(r))) for f, r in base[k]}, []
        for f in itertools.product(*[c.T[x] for x in c.B[k]]):
            if c.reduce(lat, sum(c.m.x[j] for j in f)) == w:
                for v, r in b.Entry(on, f, 30)(s, 15 if k in "8W" else 3, 2, 8.5):
                    if k in "8" and not new:
                        print("   largest octet product of any length", f"{b.gev(v):.1e} GeV", len(r), "values", [c.nm[i] for i in r])
                        new = 1
                    if (f, tuple(sorted(r))) not in have:
                        out[k].append((f, tuple(sorted(r))))
                        have.add(out[k][-1])
        print(tag, k, "longer products added", len(out[k]), round(time.time() - t0), "s", flush=True)
    c.keep(fn.name, out)


def join(tag, small=True):
    L, l, e = c.get("base.pkl")[0], c.get(f"longer{tag}.pkl"), c.get("extra.pkl")
    c.keep(f"long{tag}.pkl", {k: [*L[k], *l.get(k, []), *(e[k] if small else [])] for k in c.B})


KEYS = ("8", "W", "tuned", "Q", "d", "e", "L", "up", "down", "leptons", "mixing")


def top(s, k, M, i, scale=1., most=4):
    """largest products in the i-th mass of the matrix M of kind k"""
    u, w, v = np.linalg.svd(M)
    sh, o = [c.T[t] for t in c.B[k]], []
    for f, r in s.o[k]:
        a = abs(u[sh[0].index(f[0]), i] * v[i, sh[1].index(f[1])]) * scale
        if a > 1e-12 * scale:
            o.append((a * abs(s.q.coef([*f, *(c.ct.neu[q] for q in r)], 2) * np.prod([s.x[q] for q in r])), f, r))
    o = sorted(o, key=lambda z: z[0], reverse=True)
    return [(float(f"{a:.2g}"), " ".join(c.m.c.name[j] for j in f), " ".join(c.nm[q] for q in r)) for a, f, r in o[:most]]


def masses(tag):
    out = {}
    for small in (False, True):
        join(tag, small)
        s = c.At(tag)
        R = [s.draw(k) for k in range(100, 108)]
        print(tag, "with the three small values" if small else "37 values only", "| least number of values", c.Orders(s.o)(s.on) if small else "")
        for k in KEYS:
            print("  ", k, [c.rng2([r[k][i] for r in R]) for i in range(len(R[0][k]))], flush=True)
        out[small] = [{k: [float(f"{x:.3g}") for x in v] for k, v in r.items()} for r in R]
    name, lead = c.m.c.name, {}
    for k in "QdeL8W":
        M, sh = s.C[k], [c.T[t] for t in c.B[k]]
        if k in "8W":
            lead[k] = [top(s, k, M, 0, 2 * c.MS)]
        else:
            lead[k] = [top(s, k, M, i, c.MS) for i in range(min(M.shape))]
        for i, v in enumerate(lead[k]):
            print("  ", k, i, *v, sep=" | ")
    for k, h in (("yu", s.hu), ("yd", s.hd)):
        y = np.einsum("quh,h->qu", s.C[k], h)
        A = s.l["Q"].T @ y @ (np.eye(y.shape[1]) if k == "yu" else s.l["d"])
        u, w, v = np.linalg.svd(A)
        L, Rr = u.conj().T @ s.l["Q"].T, v.conj().T if k == "yu" else s.l["d"] @ v.conj().T
        sh = [c.T[t] for t in c.B[k]]
        for i in range(3):
            o = []
            for f, r in s.o[k]:
                a = abs(L[i, sh[0].index(f[0])] * Rr[sh[1].index(f[1]), i] * h[sh[2].index(f[2])])
                if a > 1e-14:
                    o.append((a * abs(s.q.coef([*f, *(c.ct.neu[q] for q in r)], 3) * np.prod([s.x[q] for q in r])), " ".join(name[j] for j in f), " ".join(c.nm[q] for q in r)))
            o = sorted(o, reverse=True)[:3]
            lead[f"{k} {i}"] = [(float(f"{a:.2g}"), f, r) for a, f, r in o]
            print("  ", k, i, f"{w[i]:.1e}", *lead[f"{k} {i}"], sep=" | ")
    c.store(tag, draws=out[True], **{"draws, 37 values only": out[False], "largest products, draw 107": lead})


def listed(r):
    return [(k, q) for k in "QdeL" for q in r[k]] + [("8o", r["8"][0]), ("W", r["W"][0])]


def forces(tag):
    R, o = c.STORE[tag]["draws"], {}
    for ms in (1e7, 1e8, 1.5e8, 1e9, 5e9, 1e10):
        v = {f: [cf.best(listed(r), ms, 3e3, b.GRID, up=f, down=f)[0] for r in R] for f in (1, 3)}
        o[f"{ms:.1e}"] = {str(f): [round(min(q), 2), round(max(q), 2), sum(x < .5 for x in q)] for f, q in v.items()}
        print(tag, f"m_S {ms:.1e}", o[f"{ms:.1e}"], flush=True)
    need = [next((f for f in np.arange(1, 6, .1) if cf.best(listed(r), 1.5e8, 3e3, b.GRID, up=f, down=f)[0] < .5), 9) for r in R]
    print("   least factor for a miss under 0.5 at m_S 1.5e8:", [round(float(f), 1) for f in need])
    # what each pair pushes, in units of 1/alpha at equal levels: colour - 3/5 Y and weak - 3/5 Y
    rows = []
    lab = [f"{k}{i}" for k in "QdeL" for i in range(len(R[0][k]))] + ["8", "W"]
    x = cf.best(listed(R[0]), 1.5e8, 3e3)[2]
    r, topm = cf.high(1.5e8, 3e3, x)
    r = r * np.array([.3, .5, .5])
    print(f"   m_S 1.5e8, 1/alpha of the string {2 * x:.0f}, string scale {topm:.1e} GeV | gaps to close: colour - Y {r[2] - r[0]:+.2f}, weak - Y {r[1] - r[0]:+.2f}, colour - weak {r[2] - r[1]:+.2f}")
    P = np.array([[np.array(cf.PUSH[k]) * np.array([.3, .5, .5]) * max(0., np.log(topm / q)) / 2 / np.pi for k, q in listed(z)] for z in R])
    for i, n in enumerate(lab):
        d = [P[:, i, 2] - P[:, i, 0], P[:, i, 1] - P[:, i, 0]]
        m = [listed(z)[i][1] for z in R]
        rows.append((n, f"{min(m):.1e} to {max(m):.1e}", [round(float(t), 2) for t in (d[0].min(), d[0].max())], [round(float(t), 2) for t in (d[1].min(), d[1].max())]))
        print("     ", *rows[-1], sep=" | ")
    S = P.sum(1)
    print("   all pairs together: colour - Y", c.rng2(S[:, 2] - S[:, 0]), "weak - Y", c.rng2(S[:, 1] - S[:, 0]))
    c.store(tag, forces=o, **{"least factor": [round(float(f), 1) for f in need], "gaps": {"1/alpha": 2 * x, "colour - Y": round(float(r[2] - r[0]), 2), "weak - Y": round(float(r[1] - r[0]), 2)}, "pushes": rows, "pushes together": {"colour - Y": [round(float(t), 2) for t in S[:, 2] - S[:, 0]], "weak - Y": [round(float(t), 2) for t in S[:, 1] - S[:, 0]]}})


def light(tag, seed=100):
    f = c.At.draw
    c.At.draw = lambda x, _: f(x, int(seed))
    c.neutrinos(tag, 9)
    c.At.draw = f
    z = c.STORE[tag]
    c.store(tag, neutrinos=z.get("neutrinos", {}) | {f"draw {seed}": {"three light, eV": z.pop("neutrinos_eV"), "lightest N, GeV": z.pop("lightest_N_GeV")}})


# ---------------------------------------------------------------- the proton, program and convention of core_proton.py
def pro():
    import core_proton as p
    p.points = lambda name: {t: (z["names"], np.array(z["log values"], float), True, z["exact_zeros"]) for t, z in c.STORE.items() if t in ("P1", "P2")}
    (c.WORK / "M1").mkdir(exist_ok=True)
    for f in ("L.pkl", "f.pkl", "zc.json"):
        if not (c.WORK / "M1" / f).exists():
            (c.WORK / "M1" / f).symlink_to(c.SCR / f)
    p.OUT = c.OUT                                                  # nothing of the old file is written
    p.store = lambda **a: c.store("proton", **a)
    return p


def rows(part, K, secs=50, names=37):
    """couplings and masses with the 37 fields (names=40: with the three small values, short products)"""
    p = pro()
    q = p.points
    if int(names) == 37:
        p.points = lambda n: {t: (v[0][:37], *v[1:]) for t, v in q(n).items()}
    p.rows("M1", "0" if int(names) == 37 else "1", part, K, secs) if int(names) == 37 else small_rows(p, part, int(K), float(secs))


def zeros(parts, K, secs=60):
    """exact zero rule (generic_count_zeros.py) on those products"""
    p = pro()
    q = p.points
    p.points = lambda n: {t: (v[0][:37], *v[1:]) for t, v in q(n).items()}
    p.zeros("M1", "0", parts, K, secs)


def small_rows(p, part, K, secs):
    fn, t0 = c.WORK / "M1.small.rows.pkl", time.time()
    d, s = (c.get(fn.name) if fn.exists() else {}), p.String("M1", c.STORE["P1"]["names"])
    for q in part.split(","):
        F = list(s.todo(q))
        for k in range(1, K + 1):
            if (q, k) not in d and time.time() - t0 < secs:
                d[q, k] = {f: z for f in F if (z := [tuple(int(i) for i in r) for r in s.p.t.rows(list(f), k) if sum(i > 36 for i in r) == 1])}
                print(q, k, "values, one of them small:", sum(map(len, d[q, k].values())), round(time.time() - t0), "s", flush=True)
    c.keep(fn.name, d)


def floor(tag, seeds=8):
    """least m_S; which coefficient, which heavy d pair and which products set it"""
    import m1_m4_physics as ph
    p = pro()
    names, y, _, _ = p.points("M1")[tag]
    s, d = p.String("M1", names), dict(c.get("M1.0.rows.pkl"))
    for (q, k), z in c.get("M1.small.rows.pkl").items():
        o = d.setdefault((q, k), {})
        d[q, k] = {f: [*o.get(f, []), *z.get(f, [])] for f in {*o, *z}}
    x = np.exp(y[:, 0] + 1j * y[:, 1]) * [s.p.ex.s[j] for j in s.p.t.on]
    dead = {k for k, v in json.loads((c.WORK / "M1.0.zeros.json").read_text()).items() if v == "zero"}
    nm, out = s.p.t.c.name, []
    odd = p.parity(s, x)
    for seed in p.SEEDS[:int(seeds)]:
        q = ph.Physics(None, None, None, seed, True, s.p)
        g = lambda t: sum(p.matrices(s, d, q, x, t, dead, 99).values())
        M = {t: g(t) for t in "QdeL"}
        l = {t: p.light(M[t]) for t in "Qde"}
        il, ih = [i for i, j in enumerate(s.T["L"]) if odd[j]], [i for i, j in enumerate(s.T["H"]) if odd[j]]
        n = p.light(M["L"][np.ix_(ih, il)])
        l["L"] = np.zeros((len(s.T["L"]), n.shape[1]), complex)
        l["L"][il] = n
        z = {t: g(t) for t in ("ued", "udd", "QQd", "QLd", "uude", "QQQL")}
        U, w, V = np.linalg.svd(M["d"])                             # M = U w V; heavy pair a: db ~ U[:, a], d ~ V[a]
        ue, ud = np.einsum("abh,bj->ajh", z["ued"], l["e"]), np.einsum("abh,bj->ajh", z["udd"], l["d"])
        qq, ql = np.einsum("abh,ai,bj->ijh", z["QQd"], l["Q"], l["Q"]), np.einsum("abh,ai,bj->ijh", z["QLd"], l["Q"], l["L"])
        r = {"d pairs": [float(f"{v * c.MS:.2g}") for v in w], "light": {t: v.shape[1] for t, v in l.items()}}
        big = {}
        for t, A, B, e in (("uude", ue, ud, "abcd,ck,dl->albk"), ("QQQL", qq, ql, "")):
            a = [np.einsum("ijh,h->ij", A, U[:, h].conj())[:, :, None, None] * np.einsum("klg,g->kl", B, V[h].conj())[None, None] / w[h] for h in range(len(w))]
            if t == "uude":
                a = [(v - v.transpose(2, 1, 0, 3)) / 2 for v in a]
                dr = np.einsum(e, z[t], l["d"], l["e"])
            else:
                dr = np.einsum("abcd,ai,bj,ck,dl->ijkl", z[t], l["Q"], l["Q"], l["Q"], l["L"], optimize=True)
            tot = sum(a) + dr
            big[t] = float(abs(tot).max())
            r[t] = {"k": float(f"{big[t]:.3g}"), "floor, GeV": float(f"{p.floors(big[t]):.2g}"), "direct": float(f"{abs(dr).max():.2g}"), "by heavy d pair": [float(f"{abs(v).max():.2g}") for v in a]}
        out.append(r)
        print(tag, seed, r, flush=True)
    # the last draw: products that make the lightest d pair, and its couplings
    h = len(w) - 1
    def best(t, vec, most=4):
        o = []
        for (a, _), zz in d.items():
            if a == t:
                for f, rr in zz.items():
                    f0 = [s.T[u].index(j) for u, j in zip(p.PART[t], f, strict=True)]
                    e = np.prod([abs(v[i]) if v.ndim == 1 else np.linalg.norm(v[i]) for v, i in zip(vec, f0, strict=True)])
                    if e > 1e-9:
                        o += [(e * abs(q.coef([*f, *(s.p.t.on[i] for i in m)], len(f)) * np.prod(x[list(m)])), " ".join(nm[j] for j in f), " ".join(names[i] for i in m)) for m in rr]
        return [(float(f"{a:.2g}"), f, m) for a, f, m in sorted(o, reverse=True)[:most]]
    one = lambda t: np.ones(len(s.T[t]))
    lead = {"mass of the lightest d pair, in M_s": best("d", (U[:, h], V[h])), "u e db": best("ued", (one("u"), l["e"], U[:, h])), "u d d": best("udd", (one("u"), l["d"], V[h])), "u d d, exchanged": best("udd", (one("u"), V[h], l["d"]))}
    for k, v in lead.items():
        print("  ", k, *v, sep=" | ")
    k = [max(r["uude"]["k"], r["QQQL"]["k"]) for r in out]
    print(tag, "floor", f"{p.floors(min(k)):.1e} to {p.floors(max(k)):.1e} GeV | with the family factor 0.04 {p.floors(min(k), .04):.1e} to {p.floors(max(k), .04):.1e} | QQQL alone", c.rng2([r["QQQL"]["floor, GeV"] for r in out]))
    c.store(tag, proton={"draws": out, "lead, last draw": lead, "floor, GeV": [float(f"{p.floors(v):.2g}") for v in (min(k), max(k))]})


B10 = ("3.0", "35.1", "48.0", "56.0", "59.1", "60.0", "115.1", "118.0", "123.0", "131.0")


def off(tag, seeds=4):
    """one of the ten fields of B switched off: what changes, by charges (D = 0, forces, least number of values); and the masses with the OTHER VALUES NOT MOVED, no solution, only a tendency"""
    s = c.At(tag)
    s.o = {k: [(f, r) for f, r in v if not any(c.nm[i] in SMALL for i in r)] for k, v in s.o.items()}
    x0, out = dict(s.x), {}
    for n in (None, *B10):
        on = [c.at[q] for q in N37 if q != n]
        s.x = {i: (0. if c.nm[i] == n else v) for i, v in x0.items()}
        oo = {k: [(f, r) for f, r in v if n is None or c.at[n] not in r] for k, v in s.o.items()}
        cone = c.ct.cone(on)
        R = [s.draw(k) for k in range(100, 100 + int(seeds))]
        x = np.zeros(len(c.FL), complex)
        for i in on:
            x[c.back[i]] = x0[i]
        sv = np.linalg.svd(np.array(c.moved(x)), compute_uv=False)
        g = lambda k, i: float(f"{np.median([r[k][i] for r in R]):.1e}")
        ok = all(min(r[k]) > 1e3 for r in R for k in "QdeL8W")
        need = [next((f for f in np.arange(1, 6, .25) if cf.best(listed(r), 1.5e8, 3e3, b.GRID[::2], up=f, down=f)[0] < .5), 9) for r in R] if ok else None
        out[str(n)] = z = {"D = 0 with all the others on": cone is not None and len(cone) == len(on), "hidden generators broken": int((sv > 1e-9 * sv[0]).sum()), "extra U(1) on matter": c.ct.leftover(on)[0], "one-term equations to four fields": [c.nm[i] for i in c.single(set(on), c.W3)],
                           "pairs without a product in the list": c.Orders(oo).unpaired(on), "light masses, values": c.Orders(oo)(on), "octet, GeV": g("8", 0), "Q pair": g("Q", 0), "lightest d pair": g("d", -1), "lightest L pair": min(g("L", i) for i in range(len(R[0]["L"]))), "least factor": need and [float(f) for f in need]}
        print(tag, "off", n, z, flush=True)
    c.store(tag, **{"one field of B off, other values not moved": out})


def two(tag):
    """the two pairs that the forces and the proton ask for: entries behind the lightest d pair, off fields that could give it a short mass, and the forces with those two masses moved by hand"""
    s = c.At(tag)
    s.draw(100)
    T, nm = c.T, c.m.c.name
    ib, jd = [i for i, j in enumerate(T["db"]) if nm[j] in ("46.0", "50.0")], [i for i, j in enumerate(T["d"]) if nm[j] in ("22.0", "102.0")]
    print("db x d, GeV", [nm[T["db"][i]] for i in ib], [nm[T["d"][j]] for j in jd], [[f"{abs(s.C['d'][i, j]) * c.MS:.1e}" for j in jd] for i in ib])
    for i in ib:
        for j in jd:
            r = [len(r) for f, r in s.o["d"] if f == (T["db"][i], T["d"][j])]
            print("   values of the products", nm[T["db"][i]], nm[T["d"][j]], sorted(Counter(r).items()))
    t = c.gr.Terms(str(c.SCR / "L.pkl"), 0, c.nm)
    pos = {j: i for i, j in enumerate(c.ct.neu)}
    on = {c.at[q] for q in N37}
    for a, bb in (("50.0", "22.0"), ("50.0", "102.0"), ("46.0", "22.0")):
        f = [next(j for j in T["db"] if nm[j] == a), next(j for j in T["d"] if nm[j] == bb)]
        for k in (1, 2, 3):
            w = [[pos[t.on[i]] for i in r] for r in t.rows(f, k)]
            w = [z for z in w if len(set(z) - on) < 2]
            print("   short masses with at most one new field on", a, bb, k, "values", len(w), [" ".join(c.nm[i] + ("" if i in on else "*") for i in z) for z in w[:8]])
    R = c.STORE[tag]["draws"]
    for q, d in ((1, 1), (15, 1), (1, 3500), (15, 3500), (10, 3500), (5, 1000)):
        P = []
        for r in R:
            z = {k: list(v) for k, v in r.items()}
            z["Q"][0] /= q
            z["d"][-1] *= d
            P.append(cf.best(listed(z), 1.5e8, 3e3, b.GRID)[0])
        print(f"   {tag} Q pair / {q}, lightest d pair x {d}: miss at m_S 1.5e8, no margin", c.rng2(P), sum(x < .5 for x in P), "of 8", flush=True)
        c.store(tag, **{"by hand": c.STORE[tag].get("by hand", {}) | {f"Q / {q}, d x {d}": [round(min(P), 2), round(max(P), 2)]}})


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    c.load()
    k = sys.argv[1]
    {"list": lists}.get(k, globals().get(k))(*sys.argv[2:])
