# ruff: noqa: E501, E731, B023
r"""core-m1scale: is there ONE superpartner scale m_S for everything M1 (551D40AD725A) needs at its 37-value point?  (report core-m1scale.md, R13280 to R13299)

power  : exact integers: in every product of the fields that are on, field 60.0 appears 1, 4, 7 ... times; the class mod 3 of every other neutral field; check by listing to ten fields
size   : W at a true equilibrium (first products with four 60.0): least number of fields, largest products, spread over drawn values and coefficients; gravitino mass
higgs  : Higgs mass that supersymmetry gives against m_S, tan(beta) = 1 (the least), gauginos and higgsinos at m_S or lighter; largest m_S that fits the measured mass; published controls
table  : m_S | miss of the three forces with the point's own masses | Higgs mass | proton
Conventions: W and values in units of the string mass MS (canonical fields, so exp(K/2) is inside the coefficients), gravitino = W MS^3 / MP^2;  size law of core-fair1: coefficient 2.5^(n-3) for n fields;
forces: core_forces1.miss (one loop, levels 10/3, 2, 2);  Higgs: high_scale_higgs (two loops below, one-loop matching) plus the one-loop split equations of 1108.6077 between gauginos and m_S.
Run: PYTHONPATH=../../../src:. python core_m1scale.py power | size 37 | size 38 | size 41 | higgs | table        (each about a minute or less; LABELS = L.pkl of task m1-joint for power and size)
"""
import json
import sys
from math import gcd
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "data" / "core_m1scale.json"
FAIR = OUT.with_name("core_fair1.json")
MS, MP = 1.12 * 1.217e18, 2.435e18
GEV = MS**3 / MP**2                                                    # gravitino mass in GeV for W = 1


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(d | new, indent=0) + "\n")


# ------------------------------------------------------------------ selection rules as integer equations
def system(fields):
    """rows over the unknowns: powers of the fields, sector multiples a b, whole numbers m1 m2 m3 and k1 k2 k3 of the right side; right hand side"""
    import core_review1_terms as t
    n, x = len(fields), t.PR[fields]
    rows, rhs = [], []

    def add(powers, extra, v):
        r = [int(q) for q in powers] + [0] * 8
        for i, c in extra.items():
            r[n + i] = c
        rows.append(r)
        rhs.append(v)
    for k in range(22):
        add(t.P[fields, k], {}, 0)
    add(t.SEC[fields, 0], {0: -6}, 0)
    add(t.SEC[fields, 1], {1: -3}, 0)
    for k in range(3):
        add(t.RB[fields, k], {2 + k: 6}, -6)
    for i in (0, 1):                                                    # n1 + n2 - 2 n3 = m - 3 n3
        add(x[:, 2 * i] + x[:, 2 * i + 1], {2 + i: -t.UR, 5 + i: 3 * t.UR}, 0)
    add(x[:, 4] + x[:, 5], {4: t.UR, 7: -3 * t.UR}, 0)                  # -(x4 + x5) / UR = m - 3 n3
    return rows, rhs


def kernel(rows):
    """integer basis of the solutions of rows . v = 0, by exact column operations"""
    n = len(rows[0])
    a, u = [[r[j] for r in rows] for j in range(n)], [[int(i == j) for i in range(n)] for j in range(n)]
    free = list(range(n))
    for k in range(len(rows)):
        while True:
            z = sorted((j for j in free if a[j][k]), key=lambda j: abs(a[j][k]))
            if len(z) < 2:
                break
            for j in z[1:]:
                q = a[j][k] // a[z[0]][k]
                a[j], u[j] = [p - q * r for p, r in zip(a[j], a[z[0]], strict=True)], [p - q * r for p, r in zip(u[j], u[z[0]], strict=True)]
        if z:
            free.remove(z[0])
    return [u[j] for j in free]


def step(fields, i):
    """the power of field i in two allowed products can differ only by multiples of this number"""
    g = 0
    for v in kernel(system(fields)[0]):
        g = gcd(g, v[i])
    return g


def power():
    import core_review1_terms as t
    on = list(t.ON)
    s = on.index(t.NAME.index("60.0"))
    print("fields on", len(on), "| powers of 60.0 in two allowed products differ by multiples of", step(on, s), "| the same without 60.0 but any other field:", {step(on, i) for i in range(len(on)) if i != s})
    first = {r.count(s) for r in t.pure(8)}
    more = {k: (len(p), sorted({r.count(s) for r in p})) for k in range(3, 11) for p in [t.pure(k)]}
    print("least products (eight fields) hold 60.0", first, "times | listed, fields: (products, powers of 60.0)", more)
    cl = {}
    for j in t.NEU:                                                      # class of a field: c with (power of 60.0) + c (power of j) = 1 mod 3 in every product
        if j not in on:
            K = kernel(system([*on, j])[0])
            cl[j] = [c for c in range(3) if all((v[s] + c * v[len(on)]) % 3 == 0 for v in K)]
    every = [*on, *(j for j in cl if len(cl[j]) == 1)]
    c = [int(i == s) for i in range(len(on))] + [cl[j][0] for j in every[len(on):]]
    joint = all(sum(a * b for a, b in zip(c, v, strict=False)) % 3 == 0 for v in kernel(system(every)[0]))
    names = {k: [t.NAME[j] for j in every[len(on):] if cl[j] == [k]] for k in range(3)}
    print("class of the other", len(cl), "neutral fields (60.0 has 1, the other 36 on have 0):", {k: len(v) for k, v in names.items()}, "| without a single class:", len(cl) - len(every) + len(on), "| one rule for all of them together, sum of classes = 1 mod 3:", joint)
    print("   class 1:", " ".join(names[1]), "\n   class 2:", " ".join(names[2]), "\n   124.0, 94.1, 79.0, 87.1:", [cl[t.NAME.index(n)] for n in ("124.0", "94.1", "79.0", "87.1")])
    store(power={"step of the power of 60.0": step(on, s), "products by number of fields": {str(k): v for k, v in more.items()}, "classes": names, "one rule for all": joint})


def least(fields, s, count, cost, rng=None):
    from scipy.optimize import Bounds, LinearConstraint, milp
    rows, rhs = system(fields)
    n = len(fields)
    r = [0] * (n + 8)
    for i in np.atleast_1d(s):                                          # s: the class 1 fields
        r[i] = 1
    A, b = np.array([*rows, r], float), np.array([*rhs, count], float)
    z = milp(np.r_[cost, np.zeros(8)], constraints=LinearConstraint(A, b, b), integrality=np.ones(n + 8), bounds=Bounds(np.r_[np.zeros(n + 5), np.zeros(3)], np.r_[np.full(n, 12), np.full(8, 200)]), options={"time_limit": 20})
    return None if z.x is None else np.rint(z.x[:n]).astype(int)


def size(which="37"):
    import core_review1_terms as t
    on, v = list(t.ON), abs(t.X)
    s, rng, res = on.index(t.NAME.index("60.0")), np.random.default_rng(5), {}
    new = [t.NAME.index(n) for n in ("124.0", "94.1", "79.0", "87.1")]
    cases = {"37": ("37 values", on, v, [s]), "38": ("38 values, 124.0 = 0.02", [*on, new[0]], np.r_[v, .02], [s]),
             "41": ("41 values of core-m1vac: 124.0, 94.1, 79.0, 87.1 = 0.001, 0.005, 0.003, 0.001", [*on, *new], np.r_[v, .001, .005, .003, .001], [s, 38, 39, 40])}
    for tag, f, a, s in (cases[which],):
        w = lambda e, q=a: float(np.exp(np.sum(e * np.log(q)) + (e.sum() - 3) * np.log(t.SCALE)))
        for c in (0, 1, 2, 3, 4, 7):
            short, big = least(f, s, c, np.ones(len(f))), least(f, s, c, -np.log(np.clip(a * t.SCALE, None, .98)))
            if short is None:
                print(tag, "| class 1 fields (60.0 ...)", c, "times | none")
                continue
            ids = lambda e: [f[i] for i in np.repeat(np.arange(len(f)), e)]
            print(tag, "| class 1 fields (60.0 ...)", c, "times | least fields", short.sum(), f"size {w(short):.1e}", "| largest product: fields", big.sum(), f"size {w(big):.1e}", "| rules of the other program", [t.right(ids(q)) is not None for q in (short, big)], " ".join(f"{t.NAME[f[i]]}^{k}" for i, k in enumerate(big) if k) if c == 4 else "")
            if c == 4:
                m = []
                for _ in range(60):                                    # values moved by up to the 0.36 ... 1.8 of core-review1, coefficient of modulus drawn, 60.0 included
                    q = a * np.exp(rng.uniform(np.log(.36), np.log(1.8), len(a)))
                    e = least(f, s, 4, -np.log(np.clip(q * t.SCALE, None, .98)))
                    m.append(3 * w(e, q) * abs(complex(*rng.normal(size=2))) / 2**.5)
                p = np.percentile(m, [5, 50, 95])
                res[tag] = {"three times the shortest": 3 * w(short), "three times the largest": 3 * w(big), "5, 50, 95 per cent": p.tolist()}
                print("   W = -3 x (that product):", f"shortest {3 * w(short):.1e} -> {3 * w(short) * GEV:.0e} GeV, largest {3 * w(big):.1e} -> {3 * w(big) * GEV:.0e} GeV | with moved values and drawn coefficient, 5, 50, 95 per cent:", [f"{x:.0e}" for x in p], "->", [f"{x * GEV:.0e} GeV" for x in p], flush=True)
    q = np.array([np.prod(t.X[list(r)]) * t.SCALE**5 for r in t.pure(8)])      # first power only, not an equilibrium: the estimate of core-review1 with its range
    m = abs(rng.normal(size=(4000, 4, 2)) @ [1, 1j] / 2**.5 @ q)
    p = np.percentile(m, [5, 50, 95])
    print("first power, eight fields, as if F(60.0) = 0 were not asked: W", [f"{x:.0e}" for x in p], "->", [f"{x * GEV:.0e} GeV" for x in p])
    print("W needed:", {f"{q:.0e} GeV": f"{q / GEV:.0e}" for q in (1e7, 1e9, 1e10, 1e11, 1e13, 1e15)})
    store(**{"size " + which: res | {"first power, 5, 50, 95 per cent": p.tolist(), "gravitino GeV for W = 1": GEV}})


# ------------------------------------------------------------------ Higgs
def split_rhs(t, z):
    """1108.6077 appendix, one loop for what gauginos and higgsinos add, two loops for the rest; quartic V = lambda |H|^4 (half of theirs)"""
    from e6_high_scale import L, sm_rhs
    g1, g2, g3, y, lam, u2, d2, u1, d1 = z
    r = np.array([*sm_rhs(t, z[:5]), 0, 0, 0, 0])
    l2, c = 2 * lam, 3 * y * y - 9 / 20 * g1**2
    s = d1**2 + u1**2 + 3 * d2**2 + 3 * u2**2
    r[:3] += L * np.array([.4 * g1**3, 2 * g2**3, 2 * g3**3])
    r[3] += L * y * s / 2
    r[4] += L / 2 * (2 * l2 * s - d1**4 - u1**4 - 5 * d2**4 - 5 * u2**4 - 4 * d1 * u1 * d2 * u2 - 2 * (d1**2 + u2**2) * (u1**2 + d2**2))
    r[5] = L * (d1 * u1 * d2 + u2 * (.75 * u1**2 + .5 * d1**2 + 2.75 * u2**2 + d2**2 + c - 33 / 4 * g2**2))
    r[6] = L * (d1 * u1 * u2 + d2 * (.75 * d1**2 + .5 * u1**2 + 2.75 * d2**2 + u2**2 + c - 33 / 4 * g2**2))
    r[7] = L * (3 * d1 * d2 * u2 + u1 * (2 * d1**2 + 1.25 * u1**2 + 1.5 * d2**2 + 2.25 * u2**2 + c - 9 / 4 * g2**2))
    r[8] = L * (3 * u1 * d2 * u2 + d1 * (2 * u1**2 + 1.25 * d1**2 + 1.5 * u2**2 + 2.25 * d2**2 + c - 9 / 4 * g2**2))
    return r


def scalars(z, tanb):
    """boundary of high_scale_higgs without its gaugino and higgsino part (chi, taken at their own mass): tree, one loop"""
    g1, g2 = z[:2]
    b = np.arctan(tanb)
    a, w = .6 * g1**2, g2**2
    c2, s4 = np.cos(2 * b), np.sin(4 * b)
    tree = (w + a) * c2**2 / 4
    return tree, -9 / 100 * g1**4 - 3 / 10 * g1**2 * w - (3 / 4 - c2**2 / 6) * w**2 - 3 / 16 * (a + w)**2 * s4**2


def chi(l2, u2, d2, u1, d1):
    return (-7 / 12 * (d1**4 + u1**4) - 9 / 4 * (d2**4 + u2**4) - 3 / 2 * d1**2 * u1**2 - 7 / 2 * d2**2 * u2**2 - 8 / 3 * d1 * u1 * d2 * u2 - 7 / 6 * (d1**2 * d2**2 + u1**2 * u2**2) - (d1**2 * u2**2 + u1**2 * d2**2) / 6
            - 4 / 3 * (d1 * u2 + u1 * d2) * (d1 * d2 + u1 * u2) + 2 / 3 * d1 * u1 * (l2 - 2 * (d1**2 + u1**2)) + 2 * d2 * u2 * (l2 - 2 * (d2**2 + u2**2)) + l2 * (d1**2 + u1**2) / 3 + l2 * (d2**2 + u2**2))


def gap(ms, mf, mh, tanb, mt, a3):
    """lambda(m_S) of the running minus the one supersymmetry asks (normalisation lambda |H|^4)"""
    from e6_high_scale import L, standard
    from high_scale_higgs import boundary
    from scipy.integrate import solve_ivp
    s = standard(mt, mh, a3)
    if mf >= ms:
        return s(np.log(ms))[4] - boundary(s(np.log(ms)), tanb)
    z0, b = s(np.log(mf)), np.arctan(tanb)
    want = lambda z: np.array([z[1] * np.sin(b), z[1] * np.cos(b), .6**.5 * z[0] * np.sin(b), .6**.5 * z[0] * np.cos(b)])
    g = want(z0)
    for _ in range(12):
        y0 = np.r_[z0, g]
        y0[4] -= L * chi(2 * z0[4], *g) / 2
        z = solve_ivp(split_rhs, (np.log(mf), np.log(ms)), y0, rtol=1e-8, atol=1e-10).y[:, -1]
        q = want(z) / z[5:]
        g = g * q
        if abs(q - 1).max() < 1e-6:
            break
    tree, loop = scalars(z, tanb)
    return z[4] - (tree + L * loop) / 2


def mass(ms, mf, tanb=1., mt=172.60, a3=.1180):
    from scipy.optimize import brentq
    return brentq(lambda m: gap(ms, mf, m, tanb, mt, a3), 105, 150, xtol=1e-2)


def band(ms, mf, tanb=1.):
    """least Higgs mass and one standard error (top 0.27, alpha_3 0.0009; measured mass 0.11)"""
    m = mass(ms, mf, tanb)
    d = (mass(ms, mf, tanb, mt=172.87) - m, mass(ms, mf, tanb, a3=.1189) - m, .11)
    return m, float(np.hypot(np.hypot(*d[:2]), d[2]))


def top(mf, n=0., mt=172.60, a3=.1180, mh=125.13):
    """largest m_S that fits the Higgs, tan(beta) = 1, n standard errors away; mf = None: all partners at m_S.  None if even m_S = mf is too large"""
    from scipy.optimize import brentq
    q = lambda x: 10**x if mf is None else mf
    lo = 3.6 if mf is None else np.log10(mf) + .05
    x = lo
    for err in ((0.,) if not n else (0., 1.)):                          # the error is taken at the central solution
        goal = mh + (n * band(10**x, q(x))[1] if err else 0.)
        f = lambda y: gap(10**y, q(y), goal, 1., mt, a3)                 # positive while the running quartic is above the one asked
        if f(lo) < 0:
            return None
        x = next((brentq(f, y - .5, y, xtol=.01) for y in np.arange(lo + .5, 17.4, .5) if f(y) < 0), 17.)
    return float(x)


def higgs():
    print("control, all partners at m_S, inputs of 1307.3536: log10 of the largest m_S", round(top(None, mt=173.34, a3=.1184, mh=125.15), 2), "| high_scale_higgs 10.1, 1407.4081 about 10.3")
    print("control, gauginos and higgsinos at 1 TeV, inputs of 1108.6077 (173.2, 0.1184): largest m_S for 126 and 127 GeV: log10", round(top(1e3, mt=173.2, a3=.1184, mh=126.), 2), round(top(1e3, mt=173.2, a3=.1184, mh=127.), 2), "| published: 'below a few 1e8', 'about 1e8' for 127")
    r = {}
    for mf in (3e3, 1e5, 1e6, 1e7, 1e8, None):
        r[str(mf)] = [top(mf, n) for n in (0., 1., 2.)]
        print("gauginos and higgsinos at", "m_S" if mf is None else f"{mf:.0e} GeV", "| largest m_S, central, one, two standard errors:", ["none" if x is None else f"{10**x:.1e}" for x in r[str(mf)]], flush=True)
    store(higgs_largest_log10_mS=r)


# ------------------------------------------------------------------ all together
def proton(mf, ms=None):
    """least m_S (GeV) per stored draw: k / MS x loop x f <= LIMIT, f = mf / m_S^2 for light gauginos, 1 / (2 m_S) when equal; second, older normalisation 2.7e-3 / 1e-31 for equal masses"""
    from a2cubed_5_proton import LIMIT
    k = [max(v) for v in json.loads(FAIR.read_text())["A"]["proton"]]
    if mf is None:
        return [q / MS / LIMIT / 32 / np.pi**2 for q in k], [q * 2.7e-3 / 1e-31 / MS for q in k]
    return [(q * mf / MS / LIMIT / 16 / np.pi**2)**.5 for q in k], None


def forces(ms, mf, f):
    """miss of 1/alpha at M_Z, eight stored draws; pairs lighter than m_S push below it with their fermions only (two thirds)"""
    import core_forces1 as cf
    A0, v = cf.A0.copy(), []
    for r in json.loads(FAIR.read_text())["A"]["draws"]:
        p = [(k, q) for k in "QdeL" for q in r[k]] + [(k, r["8"][0]) for k in "8W"]
        cf.A0 = A0 - sum((2 / 3 * np.array(cf.PUSH[k]) * np.log(ms / q) for k, q in p if q < ms), np.zeros(3)) / 2 / np.pi
        v.append(cf.best(p, ms, mf, np.arange(10, 20, .5), up=f, down=f))
    cf.A0 = A0
    return round(min(z[0] for z in v), 2), round(max(z[0] for z in v), 2), sorted({float(2 * z[2]) for z in v})


def table():
    low, eq = proton(3e3)[0], proton(None)
    print("proton, least m_S: gauginos at 3 TeV", f"{min(low):.1e} to {max(low):.1e}", "| all partners at m_S", f"{min(eq[1]):.1e} to {max(eq[1]):.1e} (older normalisation)", f"{min(eq[0]):.1e} to {max(eq[0]):.1e}", "| times 0.04 for the family change", f"{.04 * min(eq[1]):.0e} to {.04 * max(eq[0]):.0e}")
    res = []
    for ms, mf in ((1e7, 3e3), (1e9, 3e3), (5e9, 3e3), (2e10, 3e3), (1e9, None), (2e10, None), (5e11, None), (1e13, None), (1e14, None), (8e14, None)):
        f = mf or ms
        a, b, h = forces(ms, f, 1), forces(ms, f, 3), band(ms, f)
        lo = low if mf else eq[1] + eq[0]
        res.append({"m_S": ms, "gauginos": f, "miss, own masses": a[:2], "miss, factor 3": b[:2], "1/alpha": b[2], "least Higgs mass": h, "proton": sum(ms >= q for q in lo) / len(lo)})
        print(f"m_S {ms:.0e} gauginos {f:.0e} | miss, own masses {a[0]} to {a[1]}, factor 3 {b[0]} to {b[1]} | 1/alpha of the string {b[2][0]} to {b[2][-1]} | Higgs at least {h[0]:.1f} +- {h[1]:.1f} GeV, {(h[0] - 125.13) / h[1]:+.1f} errors | proton passes in {sum(ms >= q for q in lo)} of {len(lo)}", flush=True)
    print("Higgs and proton together, by the mass of gauginos and higgsinos: largest m_S of the Higgs (one, two errors) against least m_S of the proton (easiest, hardest draw)")
    H = json.loads(OUT.read_text())["higgs_largest_log10_mS"]
    for k, v in H.items():
        p = proton(None if k == "None" else float(k))
        p = [q for w in p if w for q in w]
        print("  ", "m_S" if k == "None" else f"{float(k):.0e}", "|", ["none" if x is None else f"{10**x:.1e}" for x in v[1:]], "|", f"{min(p):.1e} {max(p):.1e}", "| with the factor 0.04 for the family change", f"{min(p) * (.04 if k == 'None' else .2):.1e} {max(p) * (.04 if k == 'None' else .2):.1e}")
    store(table=res, proton={"gauginos 3 TeV": low, "all at m_S, older normalisation": eq[1], "all at m_S": eq[0]})


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
