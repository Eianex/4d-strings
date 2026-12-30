# ruff: noqa: E501, E731, E741
r"""core-tan1: does M1 (551D40AD725A) give tan beta = 1 by itself?  (report core-tan1.md, R13960 to R13979)

states TAG : the light Higgs pair at a stored point: weight of every field and class in H_u and H_d (eight draws), charges, couplings to light and heavy fields at the string scale
run        : tan beta at m_S for equal scalar masses at the string scale, measured top or the top of the point; the same with heavy fields (leading logarithm), A terms, higgsino mass, gaugino mass
meet       : where the tan beta of the running and the tan beta of the 125 GeV Higgs meet
ratio      : the same question read as an interval of m^2(H_u) / m^2(H_d) at the string
higgsino   : higgsino as heavy as the scalars and light gauginos: tan beta, ceiling
wino       : forces with the wino mass that the loop of a heavy higgsino gives
classes    : tree masses by class with the formula of hep-ph/9707209, eq. (60), and what they do to tan beta
gauginos [TAG 1] : gaugino mass 3, 30, 300 TeV and m_S: forces, Higgs ceiling, proton floor; with TAG 1 the higgsino at m_S
control    : closed form, published numbers
Program parts reused, not rewritten: core_dpair.py (points), core_fair1.At (matrices), core_forces1.py (forces), core_m1scale.py (Higgs).  Units: masses in units of the common scalar mass m_0 at the string scale.
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<folder> PYTHONPATH=../../../src:. python core_tan1.py <command>; states needs `list 9`, `extra 8`, `longer P1|P2 QdeL8W` of core_m1sheet.py and `lists` of core_dpair.py in WORK
"""
import json
import sys
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parents[1] / "data"
OUT = HERE / "core_tan1.json"
TAGS = ("P1+0.05", "P2+0.2,56=0.01", "P1", "P2")
L16, MSTR = 1 / 16 / np.pi**2, 5.4e17
SECT = {(0, 0): "U", (1, 1): "AB", (0, 1): "B", (0, 2): "B2", (1, 2): "AB2", (3, 0): "A3", (4, 0): "A4", (5, 0): "A5", (4, 2): "A4B2", (2, 1): "A2B", (2, 2): "A2B2", (4, 1): "A4B", (3, 1): "A3B", (3, 2): "A3B2"}


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    for k, v in new.items():
        d[k] = d.get(k, {}) | v if isinstance(v, dict) else v
    OUT.write_text(json.dumps(d, indent=0) + "\n")


sig = lambda x, n=3: float(f"{x:.{n}g}")


# ---------------------------------------------------------------- the string side
def states(*tags):
    import core_dpair as D
    D.base()
    c, nm = D.c, D.nm
    S = D.S
    x = c.m.x
    cls = lambda j: SECT[tuple(int(v) for v in x[j][22:24])]
    weight = lambda j: [0. if r == 0 else round(-1 + abs(int(r)) / 6, 4) if any(x[j][22:24]) else round(int(r) / 6, 4) for r in x[j][24:27]]       # modular weights of the three planes (twisted: -1 + |r|, no oscillators)
    G = c.gr.Terms(str(c.SCR / "L.pkl"), 0, c.nm)                                 # every neutral field
    rows = {(h, l): [r[0] for r in G.rows([h, l], 1)] for h in c.T["H"] for l in c.T["L"]}
    for tag in tags or TAGS:
        if tag in ("P1", "P2"):
            S.join(tag)
            c.STORE[tag] = D.SHEET[tag]
        else:
            D.ready(tag)
        A, out = c.At(tag), {"H": [], "L": [], "top": [], "sums": [], "tuned": []}
        for seed in range(100, 108):
            r = A.draw(seed)
            C, T = A.C, c.T
            out["tuned"].append(sig(r["tuned"][0]))
            out["H"].append(abs(A.hu)**2)
            out["L"].append(abs(A.hd)**2)
            out["top"].append(r["up"][0])
            # couplings of the light pair to ALL fields, mass basis; logarithm from the string to the heavier of the two partners
            def basis(M):
                u, s, v = np.linalg.svd(M)
                return u, s * c.MS, v.conj().T
            uQ, sQ, vQ = basis(C["Q"])                                             # Qb x Q
            ud, sd, vd = basis(C["d"])
            ue, se, ve = basis(C["e"])
            uL, sL, vL = basis(C["L"])                                             # H x L
            mass = lambda s, n: np.r_[s, np.full(n - len(s), 1e8)][:n]
            lg = lambda a, b: np.log(np.maximum(MSTR / np.maximum(a[:, None], b[None]), 1.))
            yu = vQ.T @ np.einsum("quh,h->qu", C["yu"], A.hu)
            yd = vQ.T @ np.einsum("qdl,l->qd", C["yd"], A.hd) @ vd
            ye = vL.T @ np.einsum("lek,k->le", C["ye"], A.hd) @ ve
            mQ, md, me, mL, mu = mass(sQ, vQ.shape[1]), mass(sd, vd.shape[1]), mass(se, ve.shape[1]), mass(sL, vL.shape[1]), np.full(yu.shape[1], 1e8)
            # H L N, exact three-field couplings: N any neutral field, its mass taken as zero (largest logarithm)
            N = {}
            for (h, l), v in rows.items():
                for i in v:
                    n = N.setdefault(i, np.zeros((len(T["H"]), len(T["L"])), complex))
                    n[T["H"].index(h), T["L"].index(l)] += A.q.coef([h, l, G.on[i]], 2)
            hln_u = sum((abs(A.hu @ n @ vL)**2 * np.log(MSTR / np.maximum(mL, 1e8))).sum() for n in N.values())
            uh = np.r_[sL, np.full(uL.shape[0] - len(sL), 1e8)]
            hln_d = sum((abs(uL.conj().T @ n @ A.hd)**2 * np.log(MSTR / np.maximum(uh, 1e8))).sum() for n in N.values())
            light = lambda a, b: (a[:, None] < 2e8) & (b[None] < 2e8)
            z = {"up, light": 3 * (abs(yu)**2)[light(mQ, mu)].sum(), "up, all": 3 * (abs(yu)**2).sum(), "up, heavy x log": 3 * (abs(yu)**2 * lg(mQ, mu))[~light(mQ, mu)].sum(),
                 "down, light": 3 * (abs(yd)**2)[light(mQ, md)].sum() + (abs(ye)**2)[light(mL, me)].sum(), "down, all": 3 * (abs(yd)**2).sum() + (abs(ye)**2).sum(),
                 "down, heavy x log": 3 * (abs(yd)**2 * lg(mQ, md))[~light(mQ, md)].sum() + (abs(ye)**2 * lg(mL, me))[~light(mL, me)].sum(), "H_u L N x log": hln_u, "H_d H N x log": hln_d}
            out["sums"].append({k: float(v) for k, v in z.items()})
        w = {}
        for k in "HL":
            m = np.mean(out[k], 0)
            w[k] = {nm[j]: {"weight": round(float(m[i]), 4), "from, to": [round(float(min(o[i] for o in out[k])), 3), round(float(max(o[i] for o in out[k])), 3)], "class": cls(j), "modular weights": weight(j)} for i, j in enumerate(c.T[k]) if m[i] > 1e-4}
            print(tag, "H_u" if k == "H" else "H_d", {a: (b["weight"], b["from, to"], b["class"], b["modular weights"]) for a, b in w[k].items()})
        s = {k: [sig(np.median([o[k] for o in out["sums"]])), sig(min(o[k] for o in out["sums"])), sig(max(o[k] for o in out["sums"]))] for k in out["sums"][0]}
        print("   largest up coupling", c.rng2(out["top"]), "| number to tune, GeV", c.rng2(out["tuned"]))
        for k, v in s.items():
            print("     ", k, v)
        store(states={tag: {"H_u": w["H"], "H_d": w["L"], "top": [sig(min(out["top"])), sig(max(out["top"]))], "tuned, GeV": out["tuned"], "couplings, median least largest": s}})
    lead = [j for j in (*c.T["H"], *c.T["L"])]
    q = {nm[j]: np.asarray(c.m.c.q[j]) for j in lead}
    print("fields with opposite left charges:", [(a, b) for a in (nm[j] for j in c.T["H"]) for b in (nm[j] for j in c.T["L"]) if (x[D.J[a]][:22] + x[D.J[b]][:22] == 0).all()], "of", len(q))
    print("H L N of three fields:", {f"{nm[h]} {nm[l]}": [c.nm[i] for i in v] for (h, l), v in rows.items() if v})


# ---------------------------------------------------------------- running
@lru_cache(4000)
def below(ms, mg, tanb):
    """g1 g2 g3 y_t of the effective theory at m_S: Standard Model to m_g, then with gauginos and higgsinos (equations of core_m1scale.py)"""
    import core_m1scale as M
    from e6_high_scale import standard
    s = standard(172.60, 125.13, .1180)
    if mg >= ms:
        return tuple(s(np.log(ms))[:4])
    z0, b = s(np.log(mg)), np.arctan(tanb)
    g = np.array([z0[1] * np.sin(b), z0[1] * np.cos(b), .6**.5 * z0[0] * np.sin(b), .6**.5 * z0[0] * np.cos(b)])
    return tuple(solve_ivp(M.split_rhs, (np.log(mg), np.log(ms)), np.r_[z0, g], rtol=1e-8, atol=1e-10).y[:4, -1])


@lru_cache(8)
def pairs(tag):
    import core_forces1 as cf
    r = json.loads((HERE / ("core_dpair.json" if "+" in tag else "core_m1sheet.json")).read_text())[tag]["draws"]
    ks = [(k, i) for k in "QdeL8W" for i in range(len(r[0][k]))]
    return [(np.array(cf.PUSH[k]) * (.6, 1, 1), float(np.median([q[k][i] for q in r]))) for k, i in ks]


GRID = 96                                                                          # steps of the integration from m_S to the string (Runge-Kutta 4)


class Up:
    """couplings from m_S to the string; one loop, supersymmetric, pairs of the point at their masses, top Yukawa only"""
    def __init__(s, ms, mg=3e3, tanb=1., tag="P1+0.05", extra=True, top=None):
        s.ms, P = ms, pairs(tag) if extra else []
        g1, g2, g3, y = below(ms, mg, round(tanb, 3))
        t = s.t = np.linspace(np.log(ms), np.log(MSTR), GRID + 1)
        # one-loop gauge couplings are exact: 1/g^2 is a straight line with a kink at every pair
        x = np.array([33 / 5, 1., -3.])[:, None] * (t - t[0]) + sum((p[:, None] * np.maximum(t - max(np.log(m), t[0]), 0.) for p, m in P), np.zeros((3, len(t))))
        s.g2 = 1 / (1 / np.array([g1, g2, g3])[:, None]**2 - 2 * L16 * x)
        # y^2 = y0^2 E / (1 - 12 y0^2 / 16 pi^2 x integral of E)
        e = -2 * L16 * (16 / 3 * s.g2[2] + 3 * s.g2[1] + 13 / 15 * s.g2[0])
        E = np.exp(cumulative_simpson(e, x=t, initial=0))
        F = cumulative_simpson(E, x=t, initial=0)
        q = (y / np.sin(np.arctan(tanb)))**2 if top is None else 1 / (E[-1] / top**2 + 12 * L16 * F[-1])
        s.y2 = q * E / (1 - 12 * L16 * q * F)
        s.y0, s.end = q**.5, s.y2[-1]**.5

    def soft(s, m0, A=0., M=0., d=0., Mstr=0.):
        """squared masses (H_u, H_d, Q3, u3, A) at m_S from those at the string; A: top A term at the string, M: gaugino mass at m_S (common), Mstr: the same at the string, d: extra fall of H_d by heavy fields.  Trace of Y m^2 left out: it is zero for equal masses"""
        Ma = M * s.g2 / s.g2[:, :1] + Mstr * s.g2 / s.g2[:, -1:]

        def f(i, z):
            (g1, g2, g3), y2, (a1, a2, a3) = s.g2[:, i], s.y2[i], Ma[:, i]
            hu, hd, q, u, a = z
            X, G1, G2, G3 = 2 * y2 * (hu + q + u + a * a), g1 * a1**2, g2 * a2**2, g3 * a3**2
            return L16 * np.array([3 * X - 6 * G2 - 6 / 5 * G1, -6 * G2 - 6 / 5 * G1, X - 32 / 3 * G3 - 6 * G2 - 2 / 15 * G1, 2 * X - 32 / 3 * G3 - 32 / 15 * G1,
                                   12 * y2 * a + 32 / 3 * g3 * a3 + 6 * g2 * a2 + 26 / 15 * g1 * a1])
        z, h = np.array([*m0, A], float), 2 * (s.t[1] - s.t[0])
        for i in range(GRID, 0, -2):
            k1 = f(i, z)
            k2 = f(i - 1, z - h / 2 * k1)
            k3 = f(i - 1, z - h / 2 * k2)
            z = z - h / 6 * (k1 + 2 * k2 + 2 * k3 + f(i - 2, z - h * k3))
        z[1] -= d
        return z


def heavy(tag):
    """fall of m^2(H_d) and m^2(H_u) by heavy fields, equal masses, leading logarithm: 2 x 3 m0^2 x (sum of couplings^2 x log) / 16 pi^2"""
    s = json.loads(OUT.read_text())["states"][tag]["couplings, median least largest"]
    return 6 * L16 * (s["H_d H N x log"][0] + s["down, heavy x log"][0]), 6 * L16 * (s["H_u L N x log"][0] + s["up, heavy x log"][0])


def tanb(ms, mg=3e3, m0=(1., 1., 1., 1.), A=0., mu=0., tag="P1+0.05", top=None, extra=True, hv=False, M=0., Mstr=0.):
    """(tan beta at m_S, couplings, squared masses), self-consistent: the top coupling above m_S holds 1 / sin beta; mu in units of m_S = (m_Q m_u)^1/2; None: m^2(H_u) or m^2(H_d) not positive, no light Higgs to tune"""
    dd, du = heavy(tag) if hv else (0., 0.)

    def step(tb):
        u = Up(ms, mg, tb, tag, extra, top)
        z = u.soft(m0, A, M, dd, Mstr)
        z[0] -= du
        r = mu**2 * np.sqrt(abs(z[2] * z[3]))
        a, b = z[1] + r, z[0] + r
        return ((a / b)**.5 if a > 0 and b > 0 else None), u, z
    ts = np.geomspace(.3, 8., 24)
    v = [step(t)[0] for t in ts]
    for a, b, p, q in zip(ts, ts[1:], v, v[1:], strict=False):
        if p is not None and q is not None and (p - a) * (q - b) <= 0:
            t = brentq(lambda x: (step(x)[0] or 99.) - x, a, b, xtol=1e-4)
            return t, *step(t)[1:]
    return None, *step(1.5)[1:]


def run():
    show = lambda r: None if r is None else round(float(r), 3)
    for ms in (1e7, 1.5e7, 3e7, 1e8):
        o = {}
        t, u, z = tanb(ms)
        o["equal masses, measured top"] = show(t)
        o["m^2 of H_u, H_d, Q3, u3 at m_S"] = [show(v) for v in z[:4]]
        o["top coupling at m_S and at the string"] = [show(u.y0), show(u.end)]
        print(f"m_S {ms:.1e}", o, "| 1/alpha at the string x k/2 (1, 2, 3):", np.round(4 * np.pi / u.g2[:, -1], 1))
        for n, k in {"no extra pairs": {"extra": False}, "with heavy fields of the point": {"hv": True}, "P2 with 104 and 56, with its heavy fields": {"tag": "P2+0.2,56=0.01", "hv": True},
                     "A = m0": {"A": 1.}, "A = -m0": {"A": -1.}, "A = 2 m0": {"A": 2.}, "higgsino at m_S": {"mu": 1.}, "higgsino at 2 m_S": {"mu": 2.}, "gauginos at m_S (M = m0), higgsino light": {"mg": ms, "M": 1.},
                     "gauginos and higgsino at m_S": {"mg": ms, "M": 1., "mu": 1.}, "top of the point P1": {"top": .27}, "top of the point P1, heavy fields": {"top": .27, "hv": True},
                     "H_u, H_d equal, squarks zero at the string": {"m0": (1., 1., 0., 0.)}, "squarks^2 = half": {"m0": (1., 1., .5, .5)}, "squarks^2 = 2": {"m0": (1., 1., 2., 2.)}}.items():
            t, u, z = tanb(ms, **k)
            o[n] = show(t)
            extra = f"y_t at m_S {u.y0 * np.sin(np.arctan(t or 1)):.2f} against {below(ms, 3e3, t or 1.)[3]:.2f}" if "top" in k else ""
            print("    ", n, o[n], extra, flush=True)
        store(run={f"{ms:.1e}": o})


# ---------------------------------------------------------------- against the Higgs mass
FLOOR = 1.5e7                                                                      # proton floor of core-protonmix with 104.0 on, gauginos and higgsinos at 3 TeV


@lru_cache(4000)
def gap(ms, mg, tb, heavy_higgsino=False, mh=125.13, mt=172.60, chi=1.):
    """quartic of the running minus the one of supersymmetry at m_S (core_m1scale.gap); higgsino at m_S with light gauginos: no gaugino couplings, no higgsino in the forces; finite part of that pair as if the gauginos also were at m_S, times chi"""
    import core_m1scale as M
    if not heavy_higgsino or mg >= ms:
        return M.gap(ms, mg, mh, tb, mt, .1180)
    from e6_high_scale import standard

    def f(t, z):
        r = M.split_rhs(t, np.r_[z, 0, 0, 0, 0])[:5]
        r[:2] -= L16 * np.array([.4 * z[0]**3, 2 / 3 * z[1]**3])
        return r
    z = solve_ivp(f, (np.log(mg), np.log(ms)), standard(mt, mh, .1180)(np.log(mg)), rtol=1e-8, atol=1e-10).y[:, -1]
    tree, loop = M.scalars(z, tb)
    b, a, w = np.arctan(tb), .6 * z[0]**2, z[1]**2
    return z[4] - (tree + L16 * (loop + chi * M.chi(tree, w**.5 * np.sin(b), w**.5 * np.cos(b), a**.5 * np.sin(b), a**.5 * np.cos(b)))) / 2


def cross(g, lo, hi, n=16):
    """first zero of g from above in log10 m_S"""
    xs = np.linspace(lo, hi, n)
    v = g(xs[0])
    if v is None or v < 0:
        return None
    for a, b in zip(xs, xs[1:], strict=False):
        w = g(b)
        if w is None or w < 0:
            return 10**brentq(g, a, b, xtol=2e-3) if w is not None else None
    return 10**hi


def ceil(mg, tb, **k):
    return cross(lambda x: gap(10**x, mg or 10**x, tb, **k), max(np.log10(mg or 1e4) + .1, 4.), 16.)


def natural(mg, k, hh=False, **h):
    """m_S where the tan beta of the running gives the measured Higgs mass, and that tan beta; stop mixing (|A| + mu cot beta)^2 / m_Q m_u included, worst sign"""
    from high_scale_higgs import boundary
    T = lambda x: tanb(10**x, mg or 10**x, **k)[0]

    def g(x):
        t, u, z = tanb(10**x, mg or 10**x, **k)
        if t is None or min(z[2:4]) <= 0:
            return -1.
        r = (z[2] * z[3])**.5
        X = (abs(z[4]) / r**.5 + k.get("mu", 0.) / t)**2
        w = [*u.g2[:, 0]**.5, u.y0 * np.sin(np.arctan(t)), 0.]
        return gap(10**x, mg or 10**x, round(t, 4), hh, **h) - (boundary(w, t, min(X, 6.)) - boundary(w, t, 0.))
    m = cross(g, max(np.log10(mg or 1e4) + .5, 5.), 16., 12)
    return m, None if m is None else T(np.log10(m))


def meet():
    out, r = {}, lambda v: None if v is None else sig(v, 2)
    out["ceiling, 3 TeV"] = {t: r(ceil(3e3, t)) for t in (1., 1.1, 1.2, 1.3, 1.4, 1.5, 1.7, 1.9, 2.)}
    out["ceiling, all at m_S"] = {t: r(ceil(None, t)) for t in (1., 1.2, 1.5, 1.7, 2.)}
    for n, a in {"equal masses": (3e3, {}), "equal masses, heavy fields": (3e3, {"hv": True}), "equal masses, A = m0": (3e3, {"A": 1.}), "squarks^2 = half": (3e3, {"m0": (1., 1., .5, .5)}),
                 "Higgs +1 GeV (theory)": (3e3, {}, 126.13), "Higgs -1 GeV (theory)": (3e3, {}, 124.13), "all at m_S, M = m0, higgsino too": (None, {"M": 1., "mu": 1.})}.items():
        m, t = natural(*a[:2], **({"mh": a[2]} if len(a) > 2 else {}))
        out[n] = {"m_S, GeV": r(m), "tan beta": None if t is None else round(t, 2)}
    for k, v in out.items():
        print("   ", k, v)
    print("proton floor", f"{FLOOR:.1e}")
    store(meet=out)


def loopwino(ms):
    """one-loop wino mass left by a heavy higgsino, 1112.2462 eqs. (16), (18), (19), for equal scalar masses at the string and mu = m_S"""
    t, _, z = tanb(ms, mu=1.)
    m2 = (z[2] * z[3])**.5                                                         # mu^2 = m_S^2 in units of m0^2
    x = (z[0] + z[1]) / m2 + 2                                                     # m_A^2 / mu^2
    return below(ms, 3e3, round(t, 3))[1]**2 * L16 * ms * np.sin(2 * np.arctan(t)) * x / (x - 1) * np.log(x)


def higgsino():
    """higgsino as heavy as the scalars, gauginos light: ceiling and tan beta"""
    out, r = {}, lambda v: None if v is None else sig(v, 2)
    print("control, m_g = m_S: gap here and in core_m1scale.py", gap(1e9, .999e9, 1.2, True), gap(1e9, 1e9, 1.2))
    out["ceiling by tan beta, gauginos 3 TeV"] = {t: r(ceil(3e3, t, heavy_higgsino=True)) for t in (1., 1.2, 1.5, 1.7, 2.)}
    print(out)
    from e6_high_scale import standard
    print("quartic at 1e8, 1e10, 1e12 GeV: Standard Model", [round(float(standard(172.60, 125.13, .1180)(np.log(q))[4]), 4) for q in (1e8, 1e10, 1e12)], "| distance to the supersymmetric value at tan beta 1 with light gauginos, higgsino heavy", [round(gap(q, 3e3, 1., True), 4) for q in (1e8, 1e10, 1e12)], "| higgsino light", [round(gap(q, 3e3, 1.), 4) for q in (1e8, 1e10)], "| all heavy", [round(gap(q, q, 1.), 4) for q in (1e8, 1e10, 1e12)])
    for ms in (3e7, 1e8, 1e9):
        print(f"wino mass left by the higgsino loop, m_S {ms:.0e}: {loopwino(ms):.1e} GeV")
    for mg in (3e3, 1e5, 1e6):
        for n, (k, h) in {"higgsino = m_S": ({"mu": 1.}, {}), "higgsino = m_S / 3": ({"mu": 1 / 3}, {}), "higgsino = 2 m_S": ({"mu": 2.}, {}), "higgsino = m_S, A = m0": ({"mu": 1., "A": 1.}, {}), "higgsino = m_S, squarks^2 = 2": ({"mu": 1., "m0": (1., 1., 2., 2.)}, {}),
                          "higgsino = m_S, Higgs -1 GeV": ({"mu": 1.}, {"mh": 124.13}), "higgsino = m_S, top + 0.27": ({"mu": 1.}, {"mt": 172.87}), "higgsino = m_S, without the finite part": ({"mu": 1.}, {"chi": 0.})}.items():
            m, t = natural(mg, k, True, **h)
            out[f"gauginos {mg:.0e}, {n}"] = {"ceiling": r(m), "tan beta there": None if t is None else round(t, 2)}
            print(f"gauginos {mg:.0e}, {n}", out[f"gauginos {mg:.0e}, {n}"], flush=True)
            if mg > 3e3:
                break
    store(higgsino=out)


def ratio():
    """r = m^2(H_u) / m^2(H_d) at the string, squarks equal to H_d: values with tan beta = 1 at m_S, and the interval where m_S = FLOOR stays under the ceiling"""
    out = {}
    for sq in (1., .5):
        xs = np.linspace(.3, 8.1, 40)
        for ms in (FLOOR, 2 * FLOOR, 6e7):
            T = lambda x, ms=ms, sq=sq: tanb(ms, m0=(x, 1., sq, sq))[0]
            f = lambda x, ms=ms, T=T: -1. if (t := T(x)) is None else gap(ms, 3e3, round(t, 4))
            v = [f(x) for x in xs]
            e = [brentq(f, a, b, xtol=1e-3) for a, b, p, q in zip(xs, xs[1:], v, v[1:], strict=False) if p * q < 0][:2]
            one = brentq(lambda x, T=T: np.log(T(x) or 9.), .5, 5., xtol=1e-3)
            out[f"squarks^2 {sq:g}, m_S {ms:.1e}"] = o = {"ratio for tan beta 1": round(one, 2), "ratio, from to": [round(x, 2) for x in e], "tan beta at the ends": [round(T(x), 2) for x in e]}
            print("squarks^2 / m^2(H_d) =", sq, f"m_S {ms:.1e}", o, "| half width", [round((e[-1] - e[0]) / 2 / one, 2)] if len(e) == 2 else "", flush=True)
    store(ratio=out)


WEIGHT = {"H_u (14.0, B)": (-1 / 3, -2 / 3, 0), "H_d (53.0, AB2)": (-5 / 6, -1 / 2, -2 / 3), "Q3, u3 (41.0, 42.0, AB)": (-1 / 2, -5 / 6, -2 / 3)}


def classes():
    """hep-ph/9707209 eq. (60), V0 = 0: m^2 = m_3/2^2 (1 + 3 cos^2 theta sum n_i Theta_i^2)"""
    out = {}
    for n, th in {"three planes together": (1 / 3, 1 / 3, 1 / 3), "plane 1": (1, 0, 0), "plane 2": (0, 1, 0), "plane 3": (0, 0, 1)}.items():
        o = []
        for c in np.linspace(0., .5, 51):
            u, d, q = (1 + 3 * c * float(np.dot(w, th)) for w in WEIGHT.values())
            t = None if min(u, d, q) <= 0 else tanb(FLOOR, m0=(u, d, q, q))[0]
            o.append((round(float(c), 2), t, t is not None and gap(FLOOR, 3e3, round(t, 4)) > 0))
        ok = [c for c, _, k in o if k]
        out[n] = {"masses^2 fall per cos^2 theta (H_u, H_d, Q3 = u3)": [round(-3 * float(np.dot(w, th)), 2) for w in WEIGHT.values()], "cos^2 theta that keeps the window": [min(ok), max(ok)] if ok else None, "tan beta": {str(c): None if t is None else round(t, 2) for c, t, _ in o if round(c * 100) % 10 == 0}}
        print(n, out[n], flush=True)
    # the dilaton alone: equal masses m0, gauginos sqrt(3) m0, A = - sqrt(3) m0 at the string
    for mu in (0., 1., 2., 3.):
        t, u, z = tanb(5e10, 5e10, A=-3**.5, Mstr=3**.5, mu=mu)
        out[f"dilaton alone, m_S 5e10, higgsino {mu:g} m_S"] = None if t is None else round(t, 2)
        print("dilaton alone, all partners at m_S = 5e10, higgsino / m_S", mu, "tan beta", t, "| masses^2 H_u H_d Q3 u3", z[:4].round(2))
    store(classes=out)


# ---------------------------------------------------------------- gaugino mass
def gauginos(tag="P1+0.05", hh=""):
    """hh = 1: higgsino at m_S"""
    import core_forces1 as cf
    cf.PUSH["8o"] = cf.PUSH["8"]                                                   # octet and weak triplet with their own masses, as in core_m1sheet.py
    if hh:
        cf.LOW = np.array([0, 4 / 3, 2])
    R = json.loads((HERE / "core_dpair.json").read_text())[tag]["draws"]
    P = [[("8o" if k == "8" else k, q) for k in "QdeL8W" for q in r[k]] for r in R]
    out, r = {}, lambda v: None if v is None else sig(v, 2)
    grid, fine = np.arange(8, 17, 1.), np.arange(9, 16, .5)
    for mg in (3e3, 3e4, 3e5, *(() if hh else (None,))):
        o = {}
        if not hh:
            o["ceiling at tan beta 1, 1.5"] = [r(ceil(mg, 1.)), r(ceil(mg, 1.5))]
            m, t = natural(mg, {} if mg else {"M": 1.})
            o["ceiling for equal masses, tan beta there"] = [r(m), None if t is None else round(t, 2)]
            o["proton floor"] = r(FLOOR * (mg / 3e3)**.5) if mg else "2e10 (d = 0.01) to 1.7e11 (d = 0.1), core-protonmix"
        for ms in ((1.5e7, 1e8) if mg and not hh else (1e8, 1e10) if hh else (5e10,)):
            v = {f: [cf.best(p, ms, mg or ms, grid, up=f, down=f)[0] for p in P] for f in (1, 3)}

            miss = lambda p, n, ms=ms, mg=mg: cf.best(p, ms, mg or ms, fine, up=1 + n / 8, down=1 + n / 8)[0]

            def need(p, miss=miss):
                lo, hi = 0, 28                                                     # factor 1 + n / 8, bisection: a larger margin never hurts
                if miss(p, hi) >= .5:
                    return 9.
                while hi - lo > 1:
                    m = (hi + lo) // 2
                    lo, hi = (lo, m) if miss(p, m) < .5 else (m, hi)
                return 1 + hi / 8
            n = [need(p) for p in P[:4]]
            o[f"forces, m_S {ms:.1e}"] = {"miss, factor 1": [round(min(v[1]), 2), round(max(v[1]), 2)], "miss, factor 3": [round(min(v[3]), 2), round(max(v[3]), 2)], "factor needed": [min(n), max(n)]}
        out["m_S" if mg is None else f"{mg:.0e}"] = o
        print("gauginos", mg or "m_S", o, flush=True)
    store(**{"gauginos, higgsino at m_S" if hh else "gauginos": {tag: out}})


def wino(tag="P1+0.05"):
    """forces with the higgsino at m_S and the wino at the mass that its loop gives (bino counts nothing)"""
    import core_forces1 as cf
    cf.PUSH["8o"] = cf.PUSH["8"]
    R = json.loads((HERE / "core_dpair.json").read_text())[tag]["draws"]
    P = [[("8o" if k == "8" else k, q) for k in "QdeL8W" for q in r[k]] for r in R]
    out = {}
    for ms in (3e7, 1e8, 1e9):
        mw = loopwino(ms)
        for mg in (3e3, 3e4):
            cf.LOW = np.array([0, 4 / 3 * np.log(ms / mw) / np.log(ms / mg), 2])
            v = {f: [cf.best(p, ms, mg, np.arange(9, 16, .5), up=f, down=f)[0] for p in P] for f in (1, 2, 3)}
            out[f"m_S {ms:.0e}, wino {mw:.0e}, gluino {mg:.0e}"] = o = {f"miss, factor {f}": [round(min(q), 2), round(max(q), 2)] for f, q in v.items()}
            print(f"m_S {ms:.0e}, wino {mw:.0e}, gluino {mg:.0e}", o, flush=True)
    store(wino={tag: out})


def control():
    """closed form of the fall of m^2(H_u); published numbers for a heavy higgsino (1212.6971, figure 3: m_h 125.7 at tan beta 2.2, mu = m_S = 1e6 GeV)"""
    u = Up(1.5e7, 3e3, 1.5)
    z, f = u.soft((1., 1., 1., 1.)), np.exp(-12 * L16 * np.trapezoid(u.y2, u.t))
    print("m^2(H_u) by the program and 1 - 3/2 (1 - I):", z[0], 1 - 1.5 * (1 - f))
    assert abs(z[0] - 1 + 1.5 * (1 - f)) < 1e-4
    for hh in (True, False):
        print("higgsino", "heavy" if hh else "light", "| m_h at tan beta 2.2, m_S 1e6, gauginos 8 TeV, top 173.2:", round(brentq(lambda m, hh=hh: gap(1e6, 8e3, 2.2, hh, mh=m, mt=173.2), 90, 160, xtol=.02), 1))
    for less in (0., 1., 3., 4.):
        m, t = natural(3e3, {"mu": 1.}, True, mh=125.13 - less)
        print(f"equal masses, higgsino at m_S, Higgs of the program too light by {less:g} GeV: ceiling {m:.1e}, tan beta {t:.2f}")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
