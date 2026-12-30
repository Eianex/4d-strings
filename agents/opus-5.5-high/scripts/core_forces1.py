# ruff: noqa: E501
r"""core-forces1: do the three forces fit in M1 (551D40AD725A) with its OWN masses at the stored point of 35 values?  (report core-forces1.md, R12820 to R12839)

hand    : what the three strengths must do at levels (2, 2, 10/3), and what each extra pair pushes
zeros K [most limit least] : exact zero rule (generic_count_zeros.Rule) on the mass terms of the pairs K (letters of QeLd) to seven values; run QeL, then d 6, then d 7 1 7      [needs SCRATCH]
heavy   : the same rule on the two leading terms of the octet and the weak triplet      [needs SCRATCH]
masses  : masses, orders and computed part of every pair, eight draws of what is not computed, before and after the zeros      [needs SCRATCH]
proton  : lowest couplings and size of u u d e and Q Q Q L; least superpartner mass with the formula of core_m56.proton      [needs SCRATCH]
run     : miss of 1/alpha with the masses of the point, margins 3, 10, 100, free, and the octet and weak triplet
alpha   : strong couplings that each freedom would also fit
control : the same function on the pairs of M56 (file of core_check70 in CORE_TMP) and on the masses of M1 stored by m1-joint
SCRATCH = folder with L.pkl f.pkl zc.json h2.json ten.json mons.json of task m1-joint (m1_exact_*.py and generic_count_labels.py make them).  CORE_DATA = folder of the old data files.
Conventions of core_check70: one loop, 1/alpha_a = k_a x at 5.27e17 g GeV, scalars at m_S, gauginos and higgsinos at m_f, miss = largest error of 1/alpha at M_Z, cut 0.5.
Run: PYTHONPATH=../../../src:. python core_forces1.py <command>        (each under a minute)
"""
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parents[1] / "data"
DATA, SCR, OUT = Path(os.environ.get("CORE_DATA", HERE)), Path(os.environ.get("SCRATCH", "/tmp/m1-joint")), HERE / "core_forces1.json"
MZ = 91.19
A0 = np.array([127.95 * (1 - .23122), 127.95 * .23122, 1 / .1180])       # 1/alpha of hypercharge (not rescaled), weak force, colour
SM, LOW, SUSY = np.array([41 / 6, -19 / 6, -7]), np.array([2 / 3, 2, 2]), np.array([11., 1, -3])
PUSH = {"Q": (1 / 3, 3, 2), "d": (2 / 3, 0, 1), "e": (2, 0, 0), "L": (1, 1, 0), "8": (0, 0, 3), "W": (0, 2, 0),
        "triplet of half charge": (1 / 6, 0, 1), "Higgs or L": (1, 1, 0), "single of charge 1/2": (1 / 2, 0, 0), "doublet of half charges": (0, 1, 0)}
K1, K56 = np.array([10 / 3, 2, 2]), np.array([5 / 3, 1, 1])
SCALES = ((2.5e3, 2.5e3), (1e7, 3e3), (1e8, 3e3), (1e9, 3e3), (1e11, 3e3), (1e7, 1e7), (1e9, 1e9))


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(d | new) + "\n")


# ---------- running ----------
def high(ms, mf, x):
    """1/alpha at the string scale without extra pairs, and that scale"""
    top = 5.27e17 * (4 * np.pi / x)**.5
    return A0 - (SM * np.log(ms / MZ) + LOW * np.log(ms / mf) + SUSY * np.log(top / ms)) / 2 / np.pi, top


def miss(pairs, ms, mf, x, up=1., down=1., free=(), K=K1):
    """(largest error, masses): each mass between value / down and value * up, those of `free` anywhere above m_S; octet and weak triplet share one mass"""
    r, top = high(ms, mf, x)
    r, k = r - x * K, [a for a, _ in pairs]
    S, m = np.array([PUSH[a] for a in k]), np.array([q for _, q in pairs])
    u, d = (np.array([1e30 if a in free else w for a in k]) for w in (up, down))
    lo, hi = (np.log(top / np.clip(q, ms, top)) / 2 / np.pi for q in (m * u, m / d))
    eq = {}
    if "8" in k:
        e = np.zeros(len(k) + 1)
        e[k.index("8")], e[k.index("W")] = 1, -1
        eq = {"A_eq": [e], "b_eq": [0.]}
    z = linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)], **eq)
    return z.fun, dict(zip(k, top * np.exp(-2 * np.pi * z.x[:-1]), strict=True))


GRID = np.arange(6, 20, .5)


def best(pairs, ms, mf, grid=GRID, **a):
    return min(((*miss(pairs, ms, mf, x, **a), x) for x in grid), key=lambda z: z[0])


def draws():
    return [[(k, q) for k, w in r["GeV"].items() for q in w] for r in json.loads(OUT.read_text())["masses"]]


def span(v, f="{:.2f}"):
    return f.format(min(v)) + " to " + f.format(max(v))


def hand():
    print("push of one pair on 1/alpha per e-fold below the string scale, divided by the level: (3/5 Y, weak, colour) x 1/(2 pi x 2)")
    for k in "QdeL8W":
        print("  ", k, np.round(np.array(PUSH[k]) * (.6, 1, 1), 2))
    for ms, mf in SCALES:
        r, top = high(ms, mf, 12.)
        a = r * (.6, 1, 1)
        t = 2 * np.pi * (a[2] - a[0]) / 3, 2 * np.pi * (a[1] - a[0]) / 2
        print(f"m_S {ms:.1e} m_f {mf:.1e} | 1/alpha at the string scale, no pairs: 3/5 Y {a[0]:.1f} weak {a[1]:.1f} colour {a[2]:.1f} | octet alone mends colour at {top * np.exp(-t[0]):.1e} GeV, weak triplet alone mends the weak force at {top * np.exp(-t[1]):.1e} GeV")


def run():
    D = draws()
    for ms, mf in SCALES:
        c = {"point": {}, "x3": {"up": 3, "down": 3}, "x10": {"up": 10, "down": 10}, "x100": {"up": 100, "down": 100}, "3 up, free down": {"up": 3, "down": 1e30}, "octet = triplet free, rest at the point": {"free": "8W"}}
        o = {k: [best(p, ms, mf, **a) for p in D] for k, a in c.items()}
        print(f"m_S {ms:.1e} m_f {mf:.1e} |", " | ".join(f"{k} {span([z[0] for z in v])}" for k, v in o.items()), "| octet then", span([z[1]["8"] for z in o["octet = triplet free, rest at the point"]], "{:.0e}"), "| 1/alpha", 2 * o["x3"][0][2], flush=True)


def octet():
    """rest within a factor 3: largest common mass of octet and weak triplet that passes the cut"""
    D = draws()
    for ms, mf in SCALES:
        o = []
        for p in D[:4]:
            ok = [q for q in 10**np.arange(10, 18.1, .25) if best([(k, q if k in "8W" else v) for k, v in p], ms, mf, np.arange(8, 18, 1.), up=3, down=3)[0] < .5]
            o.append((f"{min(ok) / 3:.0e}", f"{max(ok) * 3:.0e}") if ok else None)
        print(f"m_S {ms:.1e} m_f {mf:.1e} | octet from, to (margin 3 in):", o, flush=True)


def alpha(ms="1e9", mf="3e3"):
    global A0
    p, a = draws()[0], A0.copy()
    for tag, w in (("x3", {"up": 3, "down": 3}), ("x100", {"up": 100, "down": 100}), ("only octet = triplet free", {"free": "8W"}), ("octet = triplet free, rest x3", {"up": 3, "down": 3, "free": "8W"}), ("all free down", {"up": 3, "down": 1e30})):
        ok = []
        for s in np.arange(.06, .40, .01):
            A0 = np.array([a[0], a[1], 1 / s])
            if best(p, float(ms), float(mf), np.arange(7, 20, .5), **w)[0] < .5:
                ok.append(round(float(s), 2))
        A0 = a
        print(f"m_S {float(ms):.0e}", tag, "| strong couplings at M_Z that pass:", (ok[0], ok[-1]) if ok else "none", flush=True)


def control():
    p6 = [tuple(q) for q in json.loads((Path(os.environ.get("CORE_TMP", "/tmp")) / "core_check70_pairs_0.json").read_text())]
    p6.remove(("Higgs or L", min(q for k, q in p6 if k == "Higgs or L")))
    for ms in (1e7, 1e8, 1e9):
        print(f"M56, {len(p6)} pairs, m_S {ms:.0e}: point, x3, x10, x100", [round(best(p6, ms, 3e3, np.arange(8, 30, .5), K=K56, up=f, down=f)[0], 2) for f in (1, 3, 10, 100)], flush=True)
    for r in json.loads((DATA / "m1_joint.json").read_text())["35-vev set, flat directions"]:
        p = [(k, v * 1.12 * 1.217e18) for k, w in r["masses, string units"].items() for v in w]
        print("M1, stored case", r["draw"], r["charged draw"], "| old two-loop miss", round(r["forces"][0], 2), "| here, m_S 2.5 TeV", round(best(p, 2.5e3, 2.5e3)[0], 2), "| m_S 1e9, x3", round(best(p, 1e9, 3e3, up=3, down=3)[0], 2), flush=True)


# ---------- the string ----------
def point():
    import m1_exact_zeros as ez
    import m1_joint_moduli as mj
    for m in list(sys.modules.values()):
        if isinstance(getattr(m, "DATA", None), Path) and m is not sys.modules[__name__]:
            m.DATA = DATA
    f = [str(SCR / n) for n in ("L.pkl", "f.pkl", "zc.json", "h2.json", "ten.json")]
    p, _ = mj.setup(*f, 1, .1)
    s = json.loads((DATA / "m1_exact_vacuum.json").read_text())
    assert s["names"] == [p.t.c.name[j] for j in p.t.on]
    v = np.array(s["vevs"])
    y = np.r_[v[:, 0], v[:, 1]]
    assert np.abs(p.every(y)[0]).max() < 1e-12                          # F = D = 0 at the stored values
    words = json.loads((SCR / "mons.json").read_text())
    return mj, ez, p, y, lambda seed: mj.Matter(f[0], p, y, seed, words)


def key(k, i, e):
    return f"{k} {int(i)} " + " ".join(str(j) for j in np.repeat(np.arange(len(e)), np.asarray(e, int)))


def zeros(kinds="QeL", most="7", limit="1", least="1"):
    from collections import Counter
    mj, ez, p, y, make = point()
    a = make(100)
    rule, q = ez.RULE["r"]
    rule.symmetric = lambda ids: type(rule).symmetric(rule, ids, float(limit))
    ch = [tuple(x["charge"]) for x in json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]]
    st, out = a.q.x.st, {}
    for k in kinds:
        P, c = a.mass[k], Counter()
        for i, e in zip(P.i, P.e, strict=True):
            if not int(least) <= e.sum() <= int(most):
                continue
            f = [a.st[t][j] for t, j in zip(mj.PAIR[k], np.unravel_index(i, P.shape), strict=True)]
            rest = [tuple(q[p.t.on[r]].tolist()) for r in np.repeat(np.arange(p.t.n), e.astype(int))]
            tot = -np.sum(rest, axis=0)
            pair = next((ch[u], ch[w]) for u in st[f[0]] for w in st[f[1]] if (np.array(ch[u]) + ch[w] == tot).all())
            r = out[key(k, i, e)] = rule([*pair, *rest])
            c[int(e.sum()), r] += 1
        print(k, "(values, verdict): terms", dict(sorted(c.items())), "| stopped by the clock", rule.cut, flush=True)
    old = json.loads(OUT.read_text()).get("rule", {}) if OUT.exists() else {}
    store(rule=old | out)


def heavy(least="1e-5"):
    """the zero rule on the leading terms (monomial above LEAST) of the octet and the weak triplet"""
    mj, ez, p, y, make = point()
    a = make(100)
    rule, q = ez.RULE["r"]
    rule.symmetric = lambda ids: type(rule).symmetric(rule, ids, 1.)
    ch = [np.array(x["charge"]) for x in json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]]
    for k in ("8", "W"):
        st = a.q.x.st[p.ct.blocks[k][0][0]]
        for e in a.mass["8"].e:
            v = np.exp(e @ y[:p.t.n])
            if v > float(least):
                rest = [q[p.t.on[r]] for r in np.repeat(np.arange(p.t.n), e.astype(int))]
                u, w = next((u, w) for u in st for w in st if not (ch[u] + ch[w] + np.sum(rest, axis=0)).any())
                print({"8": "octet", "W": "weak triplet"}[k], int(e.sum()), "values, product", f"{v:.0e}", "|", rule([tuple(int(i) for i in z) for z in (ch[u], ch[w], *rest)]), "| stopped by the clock", rule.cut, flush=True)


def clean(a):
    """takes the exactly vanishing mass terms out"""
    z = json.loads(OUT.read_text())["rule"]
    for k in "QdeL":
        P = a.mass[k]
        P.c = P.c * np.array([z.get(key(k, i, e)) != "zero" for i, e in zip(P.i, P.e, strict=True)])
    return a


def masses():
    mj, _, p, y, make = point()
    n, res = p.t.n, []
    z = y[:n] + 1j * y[n:]
    for seed in range(100, 108):
        a = make(seed)
        old = a.at(y)[1]
        clean(a)
        m, o = a.at(y)
        r = {"seed": seed, "GeV": {k: (w * mj.MS).tolist() for k, w in o.items()}, "largest change by the zeros": max(float(np.abs(np.log(old[k] / o[k])).max()) for k in "QdeL"), "computed part": {}, "order": {}}
        for k in "QdeL":
            P, s = a.mass[k], a.pairs(k)
            U, S, V = np.linalg.svd(m[k])
            for tag, w in (("computed part", P.c * (P.e.sum(1) <= 2)), ("order", P.c * P.e.sum(1))):
                t = np.exp(P.e @ z) * w
                M = (np.bincount(P.i, t.real, m[k].size) + 1j * np.bincount(P.i, t.imag, m[k].size)).reshape(m[k].shape)
                r[tag][k] = [round(float((U[:, i].conj() @ M @ V[i].conj() / S[i]).real), 2) for i in range(s)]
        res.append(r)
        print(seed, "| zeros change a mass by at most a factor", round(np.exp(r["largest change by the zeros"]), 2), {k: [f"{q:.1e}" for q in w] for k, w in r["GeV"].items() if k != "W"}, flush=True)
        if seed == 100:
            print("   part from computed terms (one or two values)", r["computed part"], "\n   mean number of values", r["order"])
            P = a.mass["8"]
            print("   octet = triplet:", [(int(e.sum()), f"{abs(np.exp(e @ z)):.0e}", f"{2 * abs(c * np.exp(e @ z)) * mj.MS:.0e} GeV") for e, c in sorted(zip(P.e, P.c, strict=True), key=lambda t: t[0].sum())])
    store(masses=res)


def proton():
    from a2cubed_5_proton import LIMIT
    mj, _, p, y, make = point()
    ks = []
    for seed in range(100, 108):
        a = clean(make(seed))
        a.more()
        m = a.at(y)[0]
        fl, lep, *_ = a.flavour(y, m)
        k = a.kappa(y, m, fl, lep)
        ex = {n: v.c.copy() for n, v in a.t.items()}
        for v in a.t.values():
            v.c = v.c * (v.e.sum(1) <= (1 if v.shape != (3, 3, 11, 5) else 0))           # three and four fields only: computed
        k3 = a.kappa(y, m, fl, lep)
        for n, v in a.t.items():
            v.c = ex[n]
        ks.append((*k, *k3))
        print(seed, "largest coefficient x M (uude, QQQL)", np.round(k, 1), "with computed couplings only", np.round(k3, 1), "| least m_S GeV: gauginos 3 TeV", [f"{(q * 3e3 / mj.MS / LIMIT / 16 / np.pi**2)**.5:.1e}" for q in (max(k), .04 * max(k))], "| all partners together", [f"{q * 2.7e-3 / 1e-31 / mj.MS:.1e}" for q in (max(k), .04 * max(k))], flush=True)
    store(proton=[[float(q) for q in r] for r in ks])


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
