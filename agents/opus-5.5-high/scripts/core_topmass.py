# ruff: noqa: E501, E731, E741
r"""core-topmass: does M1 (551D40AD725A) give the mass of the top?  (report core-topmass.md, R15560 to R15579)

products        : at P1 and P2 with field 104.0 on, every product Q u H_u of up to four values, with the size used until now
two SECS SEED   : coefficients with no or two half-turn fields (control: the exact cubic; five and six fields), two orders of the points
four CASE SECS SEED NTH : a six-field coefficient with four half-turn fields (engine of core_m1ideal.py), arrangement NTH of those four; top, or a control
rule            : the exact zero rule on them
control | points TAG | premise TAG | table TAG | band KIND TAG | summary : the top mass
Coefficients: mu / Lambda^(n-3), so that W = g_st (g_st Lambda)^(n-3) coefficient x fields; one state of every colour and weak multiplet.
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<folder> PYTHONPATH=../../../src:. python core_topmass.py <command>     (inputs: data/core_octet_inputs.tar.gz)
"""
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1] / "data"
OUT = HERE / "core_topmass.json"
TAGS = ("P1+0.05", "P2+0.2,56=0.01")
TWO = {"cubic 34 98 51": ("34.0 98.0 51.0", ""), "41 36 14 | 3 89": ("41.0 36.0 14.0", "3.0 89.0"), "34 42 14 | 2 89": ("34.0 42.0 14.0", "2.0 89.0"), "126 98 14 | 52 109 120": ("126.0 98.0 14.0", "52.0 109.0 120.0")}
FOUR = {"top": ("41.0 42.0 14.0", "52.0 109.0 131.0"), "pair0": ("34.0 36.0 37.0", "1.0 10.0 80.1"), "pair1": ("34.0 36.0 37.0", "1.0 10.1 80.0"),
        "other": ("34.0 36.0 37.0", "44.0 89.0 124.0")}          # controls: pair0 and pair1 are tied by a hidden SU(2)


def store(key, new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    d[key] = d.get(key, {}) | new
    OUT.write_text(json.dumps(d, indent=0) + "\n")


def names(charged, values):
    """the fields as names known to core_m1vac.M1: one state of every multiplet, charges adding to zero"""
    import core_m1vac as v
    import higher_couplings_amplitude  # noqa: F401
    m, by = v.M1(), defaultdict(list)
    DATA = Path(v.__file__).resolve().parents[1] / "data"
    for f in json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]:
        by[f"{f['m']}.{f['h']}"].append(tuple(f["charge"]))
    rest = sum(np.array(by[n][0]) for n in values.split()) if values else 0
    for c in itertools.product(*(by[n] for n in charged.split())):
        if (sum(map(np.array, c)) + rest == 0).all() and all(m.rule.at.get(q) for q in c):
            new = [f"{'abc'[i]}{n}" for i, n in enumerate(charged.split())]
            for n, q in zip(new, c, strict=True):
                m.idx[n] = m.rule.at[q][0]
            return " ".join(new) + (" " + values if values else "")
    raise ValueError(charged)


def products():
    import core_dpair as D
    import m1_m4_physics as ph
    D.base()
    c, nm = D.c, D.nm
    S = json.loads((c.HERE / "core_dpair.json").read_text())
    for tag in TAGS:
        z = S[tag]
        G, y = c.gr.Terms(str(c.SCR / "L.pkl"), 0, z["names"]), np.array(z["log values"], float)
        v = dict(zip(z["names"], np.exp(y[:, 0]), strict=True))
        q, out = ph.Physics(None, None, None, 100, True, c.mv.Zero(str(c.SCR / "L.pkl"), z["names"], 3)), []
        for f in itertools.product(c.T["Q"], c.T["u"], c.T["H"]):
            for k in range(5):
                for r in G.rows(list(f), k):
                    n, a = [nm[G.on[i]] for i in r], abs(q.coef([*f, *(G.on[i] for i in r)], 3))
                    out.append((float(a * np.prod([v[i] for i in n])), " ".join(nm[i] for i in f), " ".join(n), float(a), [round(float(v[i]), 4) for i in n]))
        out.sort(reverse=True)
        print(tag, f"sum of squares of the values {sum(x * x for x in v.values()):.2f}, largest {max(v.values()):.2f}")
        for a, f, n, w, u in out[:9]:
            print(f"   {a:.4f}  {f} | {n or '-'}  coefficient used until now {w:.2f}  values {u}")
        store("products", {tag: [[f, n, u] for a, f, n, w, u in out]})
        store("squares", {tag: float(sum(x * x for x in v.values()))})


def two(secs="20", seed="1"):
    import core_m1vac as v
    for k, (a, b) in TWO.items():
        w, r = names(a, b), []
        if not b:
            r = [abs(complex(v.M1().amp.cubic(tuple(v.M1().idx[x] for x in w.split()))))]
            print(k, "| exact table 0.8909 | here", r)
            continue
        o = sorted({(round(v.margin(q), 2), tuple(q)) for s in range(4) for f in (0, 1) for q in [v.order(w, s, f)] if v.table(q)}, reverse=True)
        for g, q in o[:2]:
            x, e, n = v.integral(list(q), float(secs), int(seed))
            r.append([x, e])
            print(k, "| margin", g, f"| {x:.4f} +- {e:.4f}", n, "samples", flush=True)
        store("two", {f"{k} seed {seed}": r})


def four(case="top", secs="20", seed="1", nth="0"):
    import core_m1ideal as I
    import core_m1vac as v
    I.store = lambda key, new: store(key, new)
    w, m = names(*FOUR[case]).split(), v.M1()
    t = [x for x in w if m.amp.al.tw[m.idx[x]]]
    tag = case + (nth if nth != "0" else "")
    I.TEN[case] = (" ".join(t), " ".join(x for x in w if x not in t))
    if not (I.WORK / f"{tag}.pkl").exists():
        print(case, "half-turn fields", t)
        I.table(case, int(nth))
    if (I.WORK / f"{tag}.pkl").exists() and float(secs):
        I.ten(tag, secs, seed)
        e, r = I.Eng(tag), np.random.default_rng(5)                  # size of the integrand itself, without cancellations, from the plain sampler
        z, d = I.mc.Sampler(e.n + 1, (0, 1), False, r).draw(20000)
        f = e.corr(z[0], list(z[1:])).real / d / (2 * np.pi * I.LAM)**(e.n + 1)
        print("   integral of the modulus, about", round(float(np.nanmean(abs(f))), 3))


def rule():
    """the line's exact zero rule on the products of the up matrix"""
    import core_m1vac as v
    m = v.M1()
    charge = {i[0]: q for q, i in m.rule.at.items()}
    for k, (a, b) in {**TWO, **FOUR}.items():
        w = [m.idx[x] for x in names(a, b).split()]
        print(k, "| half-turn fields", int(sum(m.amp.al.tw[i] for i in w)), "| rule:", m.rule([charge[i] for i in w]))


# ---------------------------------------------------------------- from the string to the top
TOP, L16, GST0, LAM = 172.6, 1 / 16 / np.pi**2, 1.12, 2.235260532105804
C5, C6, CUB = 2**(-1 / 3), 2**(-2 / 3), 2**(-1 / 6)                       # sizes found by `two` (0.7937, 0.6300) and the exact cubic
B1, B2 = np.array([33 / 5, 1., -3.]), np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25., 24.], [11 / 5, 9., 14.]])


def pairs(tag, f=1.):
    import core_forces1 as cf
    r = json.loads((cf.HERE / "core_dpair.json").read_text())[tag]["draws"]
    return [(np.array(cf.PUSH[k]) * (.6, 1, 1), f * float(np.median([q[k][i] for q in r]))) for k in "QdeL8W" for i in range(len(r[0][k]))]


def low(mt, ms, tanb, a3=.1180, mg=3e3):
    """g1 g2 g3 y_t at m_S: Standard Model to 3 TeV (two loops), then with gauginos and higgsinos"""
    import core_m1scale as M
    from e6_high_scale import standard
    from scipy.integrate import solve_ivp
    z, b = standard(mt, 125.13, a3)(np.log(mg)), np.arctan(tanb)
    g = np.array([z[1] * np.sin(b), z[1] * np.cos(b), .6**.5 * z[0] * np.sin(b), .6**.5 * z[0] * np.cos(b)])
    return solve_ivp(M.split_rhs, (np.log(mg), np.log(ms)), np.r_[z, g], rtol=1e-6, atol=1e-8).y[:4, -1]


def up(z, ms, tanb, P, loops=2, n=60):
    """(g1, g2, g3, y_t) at the string scale 5.27e17 GeV g_st, supersymmetric, two loops, pairs one loop at their masses; nan if the top coupling blows up"""
    e = 5.4e17
    m, S = np.log([max(q, ms) for _, q in P]) if P else np.zeros(0), np.array([p for p, _ in P]).reshape(-1, 3)
    c = np.array([[13 / 15, 3., 16 / 3]])

    def f(t, x):
        g, y2 = x[:3]**2, x[3]**2
        b = B1 + (S[m < t].sum(0) if len(S) else 0)
        dg = x[:3] * L16 * (g * b + (loops > 1) * L16 * g * (B2 @ g - np.array([26 / 5, 6., 4.]) * y2))
        dy = x[3] * L16 * (6 * y2 - (c @ g)[0] + (loops > 1) * L16 * (-22 * y2**2 + y2 * (16 * g[2] + 6 * g[1] + 6 / 5 * g[0]) + 2743 / 450 * g[0]**2 + 7.5 * g[1]**2 - 16 / 9 * g[2]**2 + g[0] * g[1] + 136 / 45 * g[0] * g[2] + 8 * g[1] * g[2]))
        return np.r_[dg, dy]
    x, t = np.r_[z[:3], z[3] / np.sin(np.arctan(tanb))], np.log(ms)
    for _ in range(2):                                                   # the scale depends on the coupling found
        x, t, h = np.r_[z[:3], z[3] / np.sin(np.arctan(tanb))], np.log(ms), (np.log(e) - np.log(ms)) / n
        for _ in range(n):
            k1 = f(t, x)
            k2 = f(t + h / 2, x + h / 2 * k1)
            k3 = f(t + h / 2, x + h / 2 * k2)
            x, t = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + f(t + h, x + h * k3)), t + h
            if not x[3] < 6:
                return np.full(4, np.nan)
        e = 5.27e17 * 2**.5 * x[1]
    return x


def solve(y, ms=4e7, tag=TAGS[0], tanb=None, dh=0., a3=.1180, f=1., loops=2, rel=None):
    """(top mass, tan beta, Higgs mass off by, couplings at the string).  y(g_st) = coupling at the string; tan beta >= 1 from the Higgs mass 125.13 + dh, together with the top; rel: number instead of y, in units of g_2"""
    import core_m1scale as M
    from scipy.optimize import brentq
    P = pairs(tag, f) if tag else []

    def top(tb):
        def g(mt):
            x = up(low(mt, ms, tb, a3), ms, tb, P, loops)
            if np.isnan(x[3]):
                return 5.
            s = (x[1] + x[2]) / 2
            return x[3] - (rel * s if rel else y(2**.5 * s))
        return brentq(g, 5., 230., xtol=.05)

    def higgs(tb, mt):                                                    # > 0: the light Higgs would come out lighter than 125.13 + dh, tan beta must grow
        return M.gap(ms, 3e3, 125.13 + dh, tb, mt, a3)
    if tanb:
        t = tb = tanb
        mt = top(t)
    elif higgs(1.0001, top(1.0001)) <= 0:
        tb = 1.
        mt = top(1.0001)
    else:
        tb = brentq(lambda q: higgs(q, top(q)), 1.0001, 40., xtol=5e-3) if higgs(40., top(40.)) < 0 else 40.
        mt = top(tb)
    return mt, tb, up(low(mt, ms, tb, a3), ms, tb, P, loops)


def matrix(tag, gst, hu=0., phase=1., six=0.):
    """largest numbers of the up matrix (34, 41, 126) x (36, 42, 98) at the point: product of values x coefficient x g_st (g_st Lambda)^k; hu: share of field 51.0 in H_u; six: size of the coefficient that came out zero"""
    v = {(f, n): float(np.prod(u)) for f, n, u in json.loads(OUT.read_text())["products"][tag]}
    a = lambda q, n, k, c: c * (gst * LAM)**k * v[f"{q} 14.0", n]
    m = np.array([[0, a("34.0 42.0", "2.0 89.0", 2, C5), phase * CUB * hu**.5],
                  [a("41.0 36.0", "3.0 89.0", 2, C5), a("41.0 42.0", "52.0 109.0 131.0", 3, six), 0],
                  [0, 0, a("126.0 98.0", "52.0 109.0 120.0", 3, C6)]], complex)
    return gst * np.linalg.svd(m, compute_uv=False)


def control():
    from e6_high_scale import standard
    z = standard(173.34, 125.15, .1184)(np.log(1.22e19))
    print("Standard Model at the Planck mass: y_t", round(z[3], 4), "g_3", round(z[2], 4), "g_2", round(z[1], 4), "lambda", round(z[4], 4), "| 1307.3536: y_t 0.3825, g_3 0.4873, g_2 0.5059, lambda -0.0143")
    x = up(low(TOP, 1e7, 2.006), 1e7, 2.006, pairs(TAGS[0]), 1)
    print("one loop above m_S, tan beta 2.006, 1e7 GeV: y_t at the string", round(x[3], 4), "| core_tan1.py 0.503;  1/alpha_2, 1/alpha_3", np.round(4 * np.pi / x[1:3]**2, 1), "| 23.7, 23.1")
    x = up(low(TOP, 1e7, 2.006), 1e7, 2.006, pairs(TAGS[0]), 2)
    print("two loops: y_t", round(x[3], 4), "1/alpha_2, 1/alpha_3", np.round(4 * np.pi / x[1:3]**2, 1))


def show(k, r, y=None):
    mt, tb, x = r
    print(f"{k:58s} top {mt:6.1f} GeV | tan beta {tb:4.2f} | at the string y_t {x[3]:.3f}, y_t / g {x[3] / (x[1] + x[2]) * 2:.2f}, g {(x[1] + x[2]) / 2:.3f} (weak {x[1]:.3f}, colour {x[2]:.3f})", flush=True)
    return [round(float(q), 4) for q in (mt, tb, *x)]


def table(tag=TAGS[0]):
    """the same running with other couplings, in units of the common force g"""
    out = {}
    for c in (.3, .5, .7, .891, 1.2, 2**.5 * CUB, 2.):
        for ms in (1.5e7, 1e8):
            out[f"{c:.3f} g, m_S {ms:.1e}"] = show(f"{tag} {c:.3f} g, m_S {ms:.1e}", solve(None, ms, tag, rel=c))
    store("table " + tag, out)


def points(tag=TAGS[0]):
    """reading A: the point's own light Higgs"""
    out = {}
    share = {TAGS[0]: .004, TAGS[1]: .001}[tag]
    for k, a in {"central": {}, "old, guessed coefficient 1": {"six": 1.}, "coefficient at three errors (0.0045)": {"six": .0045}, "field 51.0 at its largest share": {"hu": share}}.items():
        print("   up matrix, g_st 1.12:", np.round(matrix(tag, 1.12, **a) / 1.12, 4))
        out[k] = show(f"{tag} {k}", solve(lambda g, a=a: matrix(tag, g, **a)[0], 4e7, tag))
    store("A " + tag, out)


def premise(tag=TAGS[0]):
    """reading B: the light Higgs entirely field 51.0, exact cubic 2^(-1/6) g_st = 1.26 g"""
    store("B " + tag, {"central": show(f"{tag} exact cubic", solve(lambda g: CUB * g, 4e7, tag))})


def band(kind="A", tag=TAGS[0]):
    """every spread of the criterion one at a time, their sum in quadrature with 2 GeV, and all of them together upwards.  The kinetic spread: each of the three fields changes its normalisation by up to
    d = (sum of squares of the values) (1.217e18 GeV g_st)^2 / M_P^2, modular weight one: an estimate of size, not a calculation"""
    d = json.loads(OUT.read_text())["squares"][tag] * (1.217 * 1.03 / 2.435)**2
    k, hu, more = (1 + d)**1.5, {TAGS[0]: .004, TAGS[1]: .001}[tag], {TAGS[0]: .0184, TAGS[1]: .0474}[tag]

    def y(q=1., wide=False, weak=0.):
        def h(g):
            g = g * (1 + weak)
            c = CUB * g if kind == "B" else matrix(tag, g, hu=hu if wide else 0.)[0]
            return q * (np.hypot(c, more * g) if wide and kind == "A" else c)
        return h
    V = {"m_S 1.5e7": {"ms": 1.5e7}, "m_S 1e8": {"ms": 1e8}, "Higgs theory +1 GeV": {"dh": 1.}, "Higgs theory -1 GeV": {"dh": -1.}, "alpha_3 +": {"a3": .1189}, "alpha_3 -": {"a3": .1171},
         "pair masses x 3": {"f": 3.}, "pair masses / 3": {"f": 1 / 3}, "g +2 %": {"y": y(weak=.02)}, "g -2 %": {"y": y(weak=-.02)}, "kinetic up": {"y": y(k)}, "kinetic down": {"y": y(1 / k)}, "51.0 share and longer products": {"y": y(1., True)}}
    base = {"y": y(), "ms": 4e7, "tag": tag}
    c, out, lo, hi = solve(**base), {}, 4., 4.
    print(kind, tag, f"kinetic d = {d:.2f}, factor {k:.2f} | central {c[0]:.1f} GeV, tan beta {c[1]:.2f}, y_t / g {c[2][3] / (c[2][1] + c[2][2]) * 2:.3f}")
    for n, v in V.items():
        s = solve(**{**base, **v})[0] - c[0]
        out[n], lo, hi = round(float(s), 1), lo + min(s, 0)**2, hi + max(s, 0)**2
    top = solve(**{**base, "y": y(k, True, .02), "ms": 1.5e7, "a3": .1189, "f": 1 / 3})
    r = [round(float(x), 1) for x in (c[0], c[0] - lo**.5, c[0] + hi**.5, top[0] + 2)]
    print("  ", out, "\n   band", r[1:3], "| all upwards together", r[3], flush=True)
    store("band " + kind, {tag: {"central, low, high, all upwards": r, "shifts": out}})


def summary():
    """weighted mean of the runs of the coefficient that comes out zero, and the Higgs mass that goes with each top"""
    from core_m1scale import gap
    from scipy.optimize import brentq
    d = json.loads(OUT.read_text())
    r = np.array([x[:2] for k, x in d["ten"].items() if k.startswith("top")])
    w = 1 / r[:, 1]**2
    print("runs", len(r), f"mean {(w @ r[:, 0]) / w.sum():.4f} +- {w.sum()**-.5:.4f}")
    for k in ("A", "B"):
        for t in TAGS:
            mt, tb = d[f"{k} {t}"]["central"][:2]
            print(k, t, f"top {mt:.1f}, tan beta {tb:.2f}: Higgs", round(brentq(lambda h, mt=mt, tb=tb: gap(4e7, 3e3, h, max(tb, 1.), mt, .1180), 40., 150., xtol=.01), 1), "GeV")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
