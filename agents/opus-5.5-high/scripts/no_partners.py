# ruff: noqa: E501, E741, N803, N806
r"""Forces, proton and Higgs without superpartners, for strings (task no-partners).

One loop.  A field R (6Y = y) and its conjugate move the two combinations of 1/alpha that do not see the string coupling (levels 2, 2, 10/3) by the integers (k, l) of R8446 times N ln(M_s/m) / 6, with
    N = 4 for a pair of fermions (or one real fermion multiplet), N = 1 for one complex scalar (or one real scalar multiplet), N = -21 for a heavy vector with the scalar it has eaten; N = 6 is the supersymmetric pair of triangle.py.
So the six inequalities of R8660 keep their integers: only the targets T1, T2 change (no superpartners) and each logarithm carries the weight N / 6.
targets     T1, T2, one and two loops (Standard Model only)
polygon     six sums with the new targets and what the contents without weak-colour multiplets lack
integers    contents with one common mass: K = sum N k, Lam = sum N l; K ln = 6 T1, Lam ln = 6 T2; the mass and alpha_3 that follow
control     Giudice and Romanino hep-ph/0406088, table 1 (A = l, B = k + l in units of a fermion pair) and Barger, Jiang, Langacker and Li hep-ph/0503226, table 1
levels      k_Y that all-integral electric charges allow (Schellekens' condition as in hep-th/9602045: k_3/3 + k_2/4 + k_Y/4 integer) against the k_Y/k_2 of the Standard Model alone
models      stored spectra (data/no_partners_contents.json): least miss with fermions only, with scalars, largest possible mass of the lightest extra field
proton      which scalars and which vectors couple to two Standard Model fermions with two different baryon numbers; whether light extra fermions leave baryon number; masses that the lifetime asks for
higgs       quartic of the Standard Model at the string scale against the D term, g_2^2/5 cos^2(2 beta)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (two minutes); output data/no_partners.json
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import triangle as tr  # noqa: E402
from relations3_forces import INV, LEVEL, MZ, SM  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data"
N = {"fermion": 4, "scalar": 1, "vector": -21}
TYPES = {"Q": (0, 1, 2, 1), "u": (1, 0, 1, -4), "d": (1, 0, 1, 2), "L": (0, 0, 2, -3), "e": (0, 0, 1, 6), "T": (0, 0, 3, 0), "O": (1, 1, 1, 0), "X": (0, 1, 2, -5), "S": (2, 0, 1, 4), "S'": (2, 0, 1, -2), "E": (0, 0, 3, 6)}
ALIAS = {"(2, 0, 1, 4)": "S", "(2, 0, 1, -2)": "S'", "(0, 0, 3, 6)": "E"}


def slope(t):
    """(b3, b2, bY) of a supersymmetric pair R + Rbar, or of one real multiplet."""
    p, q, w, y = t
    d3 = (p + 1) * (q + 1) * (p + q + 2) // 2
    t3 = Fr(d3 * (p * p + q * q + p * q + 3 * p + 3 * q), 24)
    n = 1 if (p, y) == (q, 0) and w % 2 else 2
    return n * t3 * w, n * Fr(w * (w * w - 1), 12) * d3, n * Fr(y * y, 36) * d3 * w


def kl(name):
    b3, b2, by = slope(TYPES[name])
    return (Fr(8, 3) * b3 - b2 - by) / 2, b2 - b3


KL = {t: kl(t) for t in TYPES}


def total(content):
    """(K, Lam) of {(type, spin): number}."""
    return tuple(sum(n * N[s] * KL[t][i] for (t, s), n in content.items()) for i in (0, 1))


# ---------------------------------------------------------------- targets
_TWO = None


def light(big, loops=1):
    """1/alpha (3, 2, Y) of the Standard Model at the scale big."""
    global _TWO
    if loops == 1:
        return INV - SM * log(big / MZ) / 2 / pi
    if _TWO is None:
        from e6_high_scale import standard
        _TWO = standard(172.6, 125.13, 0.118)
    g1, g2, g3 = _TWO(log(big))[:3]
    return 4 * pi / np.array([g3**2, g2**2, 0.6 * g1**2])


def target(big, loops=1):
    r = light(big, loops)
    return np.array([-pi * (r[1] + r[2] - 8 / 3 * r[0]), 2 * pi * (r[1] - r[0])])


# ---------------------------------------------------------------- integers
def column(content):
    """b (3, 2, Y) of the extra fields of a content."""
    return sum(n * N[s] / 6 * np.array([float(z) for z in slope(TYPES[t])]) for (t, s), n in content.items())


def run(content, m, mt=172.60, a3=0.1180, mh=125.13):
    """Two-loop evolution (g_1, g_2, g_3, y_t, lambda) of the Standard Model up to m and with the extra fields above (two-loop gauge terms, their Yukawa couplings set to zero): function of ln(scale), and the last scale."""
    from e6_high_scale import sm_rhs, standard
    from e6_z6i_forces import beta2
    b = column(content)[::-1] * np.array([0.6, 1, 1])
    bb = sum(n * beta2(TYPES[t], "F" if s == "fermion" else "S") for (t, s), n in content.items())
    loop = 1 / (16 * pi**2)

    def rhs(t, z):
        g = z[:3] ** 2
        return np.array(sm_rhs(t, z)) + np.r_[z[:3] * g * loop * (b + loop * (bb @ g)), 0, 0]
    s = solve_ivp(rhs, (log(m), log(1.2e18)), standard(mt, mh, a3)(log(m)), rtol=1e-7, atol=1e-9, dense_output=True, events=_strong)
    return s.sol, exp(s.t[-1])


def _strong(t, z):
    return 1.5 - max(z[:3])


_strong.terminal = True


def meet(content, m):
    """(x, 1/alpha_Y - (10/3) x, 1/alpha_3 - 2 x) where 1/alpha_2 = 2 x at the string scale of x; None if a force gets strong first."""
    sol, top = run(content, m)
    inv = lambda big: 4 * pi / (sol(log(big))[:3] ** 2 * np.array([0.6, 1, 1]))  # noqa: E731
    f = lambda x: inv(tr.string_mass(x))[1] - 2 * x  # noqa: E731
    lo = max(5.27e17**2 * 4 * pi / top**2, 2.5) * 1.001
    if lo > 25 or f(lo) < 0 or f(25) > 0:
        return None
    x = brentq(f, lo, 25, xtol=1e-6)
    a = inv(tr.string_mass(x))
    return x, a[0] - 10 / 3 * x, a[2] - 2 * x


def one_mass(content, floor=1e3):
    """Common mass of the extra fields and string coupling fixed by alpha_1 and alpha_2, two loops: (m, x, M_s, 1/alpha_3 - 2 x, the alpha_3(M_Z) that would close it at one loop); None if there is no such mass above floor."""
    old = None
    for e in np.arange(log(floor), log(3e17), 2.0):
        now = meet(content, exp(e))
        if now is None:
            if old is not None:
                return None
            continue
        if old is not None and old[1][1] * now[1] < 0:
            e = brentq(lambda t: meet(content, exp(t))[1], old[0], e, xtol=1e-4)
            x, _, d = meet(content, exp(e))
            return float(exp(e)), float(x), tr.string_mass(x), float(d), float(1 / (1 / 0.118 - d))
        old = e, now
    return None


def small(most, kinds="QudLeTO", spins=("fermion",)):
    items = [(t, s) for t in kinds for s in spins]
    for n in range(1, most + 1):
        for c in itertools.combinations_with_replacement(items, n):
            yield dict(Counter(c))


def parts(content):
    """Every choice of light fermions among the extra ones of a model."""
    items = [(k, n) for k, n in content.items() if k[1] == "fermion"]
    for c in itertools.product(*(range(n + 1) for _, n in items)):
        yield {k: n for (k, _), n in zip(items, c, strict=True) if n}


def integers(some, tol=0.4):
    """Of a list of contents with one common mass above 1 TeV: those whose third force misses by at most tol in 1/alpha_3 (string thresholds of R6269 are up to 0.4), the number tried and the number with a mass."""
    hits, tried, mass = [], 0, 0
    for c in some:
        tried += 1
        K, Lam = total(c) if c else (0, 0)
        if K < 13 or not -0.35 * K <= Lam <= 0.2 * K:                         # K ln(M_s/m) = 6 T1 needs K > 13 above 1 TeV; Lam / K = T2 / T1 is near -0.13
            continue
        r = one_mass(c)
        if r is None:
            continue
        mass += 1
        if abs(r[3]) < tol:
            q = quartic(c, r[0], big=r[2])
            hits.append({"fields": " ".join(f"{v}{t}{'' if s == 'fermion' else '~'}" for (t, s), v in c.items()), "number": sum(c.values()), "K, Lam": (int(K), int(Lam)), "mass": float(f"{r[0]:.1e}"), "x": round(r[1], 1), "M_s": float(f"{r[2]:.2g}"),
                         "miss in 1/alpha_3": round(r[3], 2), "lambda(M_s)": round(q["lambda"], 4), "D term": round(q["D term"], 4), "g_2^2": round(q["g_2^2"], 3)})
    return hits, tried, mass


# ---------------------------------------------------------------- published cases
def giudice():
    """alpha_3(M_Z) and unification scale of the rows of table 1 of hep-ph/0406088 at one loop, new matter at M_Z, k_Y = 5/3."""
    out = []
    for A, B, a3, mg in ((-.5, 3.25, .121, 6.2e18), (-.25, 2.75, .115, 5e17), (0, 2.5, .120, 2e17), (.25, 2, .115, 2.4e16), (.5, 1.75, .120, 1.1e16), (.75, 1.25, .115, 1.9e15)):
        n23, n21 = 2 * A, 2 * (A + 3 * B) * 2 / 5                            # N_2 - N_3, N_2 - N_1 (b = N / 3)
        b21 = -19 / 6 - 41 / 10 + n21 / 3
        t = (INV[1] - 0.6 * INV[2]) / b21                                    # 1/a2 - b2 t = 1/a1 - b1 t
        a = 1 / (INV[1] - (-19 / 6 + 7 + n23 / 3) * t)
        out.append((A, B, round(a, 4), a3, float(f"{MZ * exp(2 * pi * t):.1e}"), mg))
    return out


def barger():
    """Scale where alpha_2 = alpha_3 and relative miss of alpha_1 for the Standard Model alone, one loop: here and hep-ph/0503226."""
    t = (INV[1] - INV[0]) / (SM[1] - SM[0])
    r = INV - SM * t
    return {"M_U": (float(f"{MZ * exp(2 * pi * t):.2g}"), 1.4e17), "k_Y/k_2 there": round(float(r[2] / r[1]), 3), **{f"miss for k_Y = {k}": (round(abs(float(r[2] / r[1]) / float(k) - 1) * 100, 1), p) for k, p in ((Fr(4, 3), 3.5), (Fr(5, 4), 3.0), (Fr(32, 25), 0.6), (Fr(5, 3), 22.8))}}


def levels(top=12, low=1.20, high=1.30):
    """Levels (k, k, k_Y) without fractional charges, k <= top, with k_Y / k in the window of the Standard Model alone."""
    out = []
    for k in range(1, top + 1):
        for n in range(1, 5 * k):
            ky = 4 * n - Fr(4 * k, 3) - k
            if low * k <= ky <= high * k:
                out.append((k, str(ky), round(float(ky / k), 3)))
    return out


# ---------------------------------------------------------------- models
XS = np.arange(0.5, 25, 0.5)
SAFE = 1.7e15                                                                  # least mass of a scalar triplet of type d with couplings g_2 (proton)


def fit(caps, x, loops=2, vectors=()):
    """Least largest error of the three 1/alpha at this x, for extra fields {(type, spin): total logarithm at most}."""
    big = tr.string_mass(x)
    keys = [k for k, c in caps.items() if c > 0]
    a = np.array([[N[s] / 6 * float(z) / 2 / pi for z in slope(TYPES[t])] for t, s in keys]).reshape(-1, 3).T
    r = light(big, loops) - LEVEL * x                                      # sum b L / 2 pi = r
    A = np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]])
    s = linprog(np.r_[np.zeros(len(keys)), 1], A_ub=A, b_ub=np.r_[r, -r], bounds=[(0, caps[k]) for k in keys] + [(0, None)], method="highs")
    return s.fun, {k: v for k, v in zip(keys, s.x, strict=False)}


def miss(content, spins, floor=1e3, loops=2, xs=XS, other=None):
    """(least miss, x) with every extra field of the given spins between floor and M_s; other: {(type, spin): its own floor}."""
    best = 99.0, None
    for x in xs:
        big = tr.string_mass(x)
        e, _ = fit({k: n * max(0, log(big / max(floor, (other or {}).get(k, 0)))) for k, n in content.items() if k[1] in spins}, x, loops)
        if e < best[0]:
            best = float(e), float(x)
    return best


TIES = {"610, region": ({"Q": 1, "u": 1, "e": 1}, {"d": 10, "L": 10}, {"O": 1, "X": 1, "T": 1}),    # equal labels of the mass terms: `labels` (there the sextet pair S is called S')
        "2532, inner point": ({"T": 1, "O": 1}, {"S": 1, "E": 1}, {"Q": 1}, {"T": 1}, {"u": 1}, {"e": 2}, {"d": 3}, {"L": 5})}


def labels(model, point, groups, cache="/tmp/charge-rule"):
    """Whether the mass terms of the types in each group carry the same labels (all charges, momenta, sector). Needs the cache of e6_region_masses."""
    import e6_region_masses as em
    m = em.example(model, cache, point)
    out = {}
    for g in groups:
        c = [Counter((tuple(int(z) for z in m.red(m.F[i]["L"] + m.F[j]["L"])), (m.F[i]["a"] + m.F[j]["a"]) % 6, (m.F[i]["al"] + m.F[j]["al"]) % 2) for i in m.f.get(a, []) for j in m.f.get(a + "b", [])) for a in g]
        out[" ".join(g)] = [sum(z.values()) for z in c], all(z == c[0] for z in c)
    return out


def tied(groups, spread, x, floor=1e3, loops=2, scalars=None, above=1e15, low=None):
    """Least miss at this x when the fermion pairs of each group {type: number} have logarithms that differ by at most `spread`; scalars {type: number} are free above `above`; low {type: its own floor}."""
    big = tr.string_mass(x)
    top = log(big / floor)
    keys = [(i, t) for i, g in enumerate(groups) for t in g]
    size = [4 * groups[i][t] for i, t in keys] + list((scalars or {}).values())
    keys += [(f" scalar {t}", t) for t in scalars or {}]
    a = np.array([[n / 6 * float(z) / 2 / pi for z in slope(TYPES[t])] for n, (_, t) in zip(size, keys, strict=True)]).T
    r = light(big, loops) - LEVEL * x
    rows = [np.r_[v, -1] for v in a] + [np.r_[-v, -1] for v in a]
    rhs = [*r, *(-r)]
    for p, (i, _) in enumerate(keys):
        for q, (j, _) in enumerate(keys):
            if i == j and p != q:
                v = np.zeros(len(keys) + 1)
                v[p], v[q] = 1, -1
                rows.append(v)
                rhs.append(spread)
    s = linprog(np.r_[np.zeros(len(keys)), 1], A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(0, min(top, log(big / (low or {}).get(t, floor))) if isinstance(i, int) else log(big / above)) for i, t in keys] + [(0, None)], method="highs")
    return s.fun, {f"{t}{i}": float(v) for (i, t), v in zip(keys, s.x, strict=False)}


def highest(content, spins, eps=0.3, loops=2, other=None):
    """Largest M such that the forces meet (error eps) with every extra field above M: the lightest extra field weighs at most this."""
    if miss(content, spins, loops=loops, other=other)[0] > eps:
        return None
    lo, hi = 3.0, 17.0
    while hi - lo > 0.02:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if miss(content, spins, 10**mid, loops, np.arange(0.5, 25, 1), other)[0] <= eps else (lo, mid)
    return float(f"{10**lo:.1e}")


def contents():
    out = {}
    for name, r in json.loads((DATA / "no_partners_contents.json").read_text()).items():
        c = {}
        for s in N:
            for t, n in r[s + "s"].items():
                t = ALIAS.get(t, t)
                c[t, s] = n - (t == "L" and s == "scalar")                    # one Higgs doublet stays light
        out[name] = c
    return out


def models():
    rows = {}
    for name, c in contents().items():
        f = {k: n for k, n in c.items() if k[1] == "fermion"}
        s = {k: n for k, n in c.items() if k[1] == "scalar"}
        rows[name] = {"K, Lam of the fermions": tuple(map(str, total(f))), "K, Lam of the scalars": tuple(map(str, total(s))), "least miss, fermions": miss(c, ("fermion",)), "least miss, with scalars": miss(c, ("fermion", "scalar")),
                      "lightest extra at most, fermions": highest(c, ("fermion",)), "with scalars": highest(c, ("fermion", "scalar"))}
        if name[0] != "Z":
            safe = {("d", "scalar"): SAFE}
            rows[name]["d scalars above 1.7e15: least miss, lightest extra at most"] = miss(c, ("fermion", "scalar"), other=safe), highest(c, ("fermion", "scalar"), other=safe)
        print(name, rows[name], flush=True)
    return rows


# ---------------------------------------------------------------- baryon number
FERMI = {"q": (3, 2, 1), "uc": (-3, 1, -4), "dc": (-3, 1, 2), "l": (1, 2, -3), "ec": (1, 1, 6)}  # left-handed; colour, weak, 6Y
BARYON = {"q": Fr(1, 3), "uc": Fr(-1, 3), "dc": Fr(-1, 3), "l": Fr(0), "ec": Fr(0)}
LEPTON = {"q": 0, "uc": 0, "dc": 0, "l": 1, "ec": -1}
COLOUR = {(3, 3): (-3, 6), (-3, -3): (3, -6), (3, -3): (1, 8), (-3, 3): (1, 8), (1, 1): (1,), (1, 3): (3,), (3, 1): (3,), (1, -3): (-3,), (-3, 1): (-3,)}


def mediators(kind):
    """{(colour, weak, 6Y): {(B, L): fermion pairs}} of the bosons with a renormalisable coupling to two Standard Model fermions (scalars: psi psi phi; vectors: psi+ psi V), a representation and its conjugate counted together."""
    out = {}
    for (a, x), (b, y) in itertools.combinations_with_replacement(FERMI.items(), 2) if kind == "scalar" else itertools.product(FERMI.items(), repeat=2):
        s = 1 if kind == "scalar" else -1
        for c in COLOUR[s * x[0] if abs(x[0]) > 1 else 1, y[0]]:
            for w in {abs(x[1] - y[1]) + 1, x[1] + y[1] - 1}:
                rep, q = (c, w, s * x[2] + y[2]), (s * BARYON[a] + BARYON[b], s * LEPTON[a] + LEPTON[b])
                conj = (c if c in (1, 8) else -c, w, -rep[2])
                rep, q = max((rep, q), (conj, (-q[0], -q[1])))
                if rep[2] == 0 and rep == conj:
                    q = max(q, (-q[0], -q[1]))
                out.setdefault(rep, {}).setdefault(q, []).append(f"{a}{'' if s > 0 else '+'} {b}")
    return out


def dangerous(kind):
    """The bosons that couple to two pairs of fermions with different B."""
    return {r: {f"B = {q[0]}, L = {q[1]}": v for q, v in d.items()} for r, d in sorted(mediators(kind).items()) if len({q[0] for q in d}) > 1}


HEAVY = {"Q": (3, 2, 1), "u": (-3, 1, -4), "d": (-3, 1, 2), "L": (1, 2, -3), "e": (1, 1, 6), "X": (3, 2, -5), "E": (1, 3, 6), "S": (6, 1, -4), "S'": (6, 1, 2), "T": (1, 3, 0), "O": (8, 1, 0)}


def kept(kinds):
    """With light extra fermions of these kinds and the Higgs doublet as the only light scalar: is there a baryon number, with its usual value on the Standard Model, kept by every coupling psi psi H, psi psi H+ and every mass?"""
    f = {k: (v, BARYON[k]) for k, v in FERMI.items()}
    for k in kinds:
        c, w, y = HEAVY[k]
        f[k] = ((c, w, y), None)
        if k not in "TO":
            f[k + "bar"] = ((c if c in (1, 8) else -c, w, -y), None)
    names = [k for k, v in f.items() if v[1] is None]
    rows = []
    for (a, (x, _)), (b, (y, _)) in itertools.combinations_with_replacement(f.items(), 2):
        prod = COLOUR.get((x[0], y[0]), (1,) if abs(x[0]) > 3 and x[0] in (-y[0], 8) and y[0] in (-x[0], 8) else ())
        if 1 not in prod:
            continue
        if (x[2] + y[2] == 0 and x[1] == y[1]) or (abs(x[2] + y[2]) == 3 and abs(x[1] - y[1]) == 1):
            rows.append((a, b))
    if not names:
        return True, len(rows)
    A = np.array([[(a == n) + (b == n) for n in names] for a, b in rows], float)
    r = np.array([-float(sum(f[z][1] or 0 for z in (a, b))) for a, b in rows])
    s = np.linalg.lstsq(A, r, rcond=None)[0]
    return bool(np.allclose(A @ s, r)), len(rows)


def proton():
    x = 23.6
    big = tr.string_mass(x)
    g2 = 4 * pi / light(big, 2)[1]
    unit = g2 / 2 * big**2 * 2 / (48 * pi**2)                                  # g_a^2 M_s^2 / (48 pi^2) with g_a^2 = g^2 / 2 = g_2^2: levels 2
    lim = 2.4e34
    out = {"M_s": big, "g_2^2": g2, "least scalar mass (GeV) for a product of couplings, limit 2.4e34 years": {str(c): tr.mass6(c, lim) for c in (g2, 0.01, 1e-4)}}
    out["least scalar mass, couplings like the masses of s and d"] = tr.mass6(tr.yukawa2(0), lim)
    out["one-loop unit sqrt(g_2^2 M_s^2 / 48 pi^2) (GeV)"] = sqrt(unit)
    out["least number of units for couplings g_2"] = tr.mass6(g2, lim) ** 2 / unit
    out["lifetime (years) with exchange at M_s and coupling g_2"] = lim * (big / tr.mass6(g2, lim)) ** 4
    return out


# ---------------------------------------------------------------- Higgs quartic
def quartic(content=None, mass=1e3, big=None, **data):
    """lambda (V = lambda |H|^4), g_2^2, (g_2^2 + g_Y^2) / 8, y_t at the scale big."""
    z = run(content or {("Q", "fermion"): 0}, mass, **data)[0](log(big))
    return {"lambda": float(z[4]), "g_2^2": float(z[1] ** 2), "D term": float((z[1] ** 2 + 0.6 * z[0] ** 2) / 8), "y_t": float(z[3])}


def higgs(cases):
    big = tr.string_mass(23.6)
    c = quartic(big=big)
    out = {"Standard Model at M_s": c, "one sigma": {n: round(quartic(big=big, **{n: v}).get("lambda") - c["lambda"], 4) for n, v in (("mt", 172.60 + 0.27), ("a3", 0.1189), ("mh", 125.24))}}
    out["top mass for lambda(M_s) = 0"] = brentq(lambda m: quartic(big=big, mt=m)["lambda"], 165, 175)
    out["with the extra fermions of question 1"] = {}
    for name, (content, m, x) in cases.items():
        q = quartic(content, m, big=tr.string_mass(x))
        r = q["cos^2 2 beta"] = q["lambda"] / q["D term"]
        q["tan beta"] = float(np.tan(pi / 2 - np.arccos(sqrt(r)) / 2)) if 0 <= r <= 1 else None
        q["top mass for lambda = 0"] = brentq(lambda mt, content=content, m=m, x=x: quartic(content, m, mt=mt, big=tr.string_mass(x))["lambda"], 160, 185)
        out["with the extra fermions of question 1"][name] = q
    return out


def main():
    res = {"note": __doc__, "k, l": {t: tuple(map(str, v)) for t, v in KL.items()}}
    res["targets"] = [{"x": x, "M_s": float(f"{tr.string_mass(x):.3g}"), "1/alpha (3, 2, Y), two loops": light(tr.string_mass(x), 2).round(2).tolist(), "T one loop": target(tr.string_mass(x)).round(1).tolist(), "T two loops": target(tr.string_mass(x), 2).round(1).tolist(),
                       "k_Y/k_2, two loops": round(float(light(tr.string_mass(x), 2)[2] / light(tr.string_mass(x), 2)[1]), 3), "facets, two loops": {n: round(float(np.dot(v, target(tr.string_mass(x), 2))), 1) for n, v in tr.FACETS.items()}} for x in (8, 16, 20, 23.6)]
    res["facets"] = {n: {t: str(v[0] * KL[t][0] + v[1] * KL[t][1]) for t in KL} for n, v in tr.FACETS.items()}
    res["controls"] = {"hep-ph/0406088 (A, B, alpha_3 here, there, M here, there)": giudice(), "hep-ph/0503226 (here, there)": barger()}
    res["levels without fractional charges near the Standard Model alone"] = levels()
    m = contents()
    for name, c in (("fermions, at most five", small(5)), ("fermions and scalars, at most four", small(4, spins=("fermion", "scalar"))), ("610, region", parts(m["610 gauge"])), ("2532, inner point", parts(m["2532 inner"]))):
        hits, tried, some = integers(c)
        res["integers: " + name] = {"tried": tried, "with a mass above 1 TeV": some, "third force within 0.4": hits}
        print(name, tried, some, len(hits), *sorted(hits, key=lambda h: h["number"])[:12], sep="\n  ", flush=True)
    res["proton"] = {"scalars": {str(k): v for k, v in dangerous("scalar").items()}, "vectors": {str(k): v for k, v in dangerous("vector").items()}, "baryon number kept with every extra fermion of the lists light": {"QudLeTO": kept(["Q", "u", "d", "L", "e", "T", "O"]), "and X, E, S, S'": kept(list(HEAVY))}, **proton()}
    cases = {}
    for name, c in (("2Q 2d", {"Q": 2, "d": 2}), ("Q T O", {"Q": 1, "T": 1, "O": 1}), ("3Q d O", {"Q": 3, "d": 1, "O": 1}), ("4Q 4d", {"Q": 4, "d": 4})):
        c = {(t, "fermion"): n for t, n in c.items()}
        r = one_mass(c)
        cases[name + f" at {r[0]:.1e} GeV, third force misses by {r[3]:.2f}"] = (c, r[0], r[1])
    res["higgs"] = higgs(cases)
    big = tr.string_mass(16)
    res["higgs"]["2Q 2d by mass"] = {f"1e{e}": round(quartic({("Q", "fermion"): 2, ("d", "fermion"): 2}, 10.0**e, big=big)["lambda"], 4) for e in (4, 6, 8, 10, 12, 14)}
    print(json.dumps({k: res[k] for k in ("targets", "facets", "controls", "levels without fractional charges near the Standard Model alone", "proton", "higgs")}, indent=1))
    res["ties"] = {}
    for name, g in TIES.items():
        sc = {t: n for (t, s), n in m[{"6": "610 gauge", "2": "2532 inner"}[name[0]]].items() if s == "scalar" and n}
        best = lambda **k: round(min(tied(g, x=x, **k)[0] for x in np.arange(0.5, 25, 0.5)), 2)  # noqa: B023, E731
        res["ties"][name] = {"least miss by largest ratio inside a group, 10^n": {n: best(spread=n * log(10)) for n in (0, 2, 4, 6, 8, 10, 11, 12)}, "equal masses, scalars above": {f"{a:.0e}": best(spread=0, scalars=sc, above=a) for a in (1e4, 1e8, 1e12, 1e14, 1e15, 9.1e15)},
                             "equal masses, every pair above": {f"{a:.0e}": best(spread=0, floor=a) for a in (1e3, 1e8, 1e9, 1e10, 1e12)},
                             "equal masses, only Q, T and O above": {f"{a:.0e}": best(spread=0, low={"Q": a, "T": a, "O": a}) for a in (1e8, 1e9, 1e10, 1e12)}}
        print(name, res["ties"][name], flush=True)
    res["models"] = models()
    (DATA / "no_partners.json").write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    main()
