"""Hidden forces and the dilaton in the models without supersymmetry 610, 2532 and E.

`factors`  simple factors of the gauge group from the massless vectors; level = 2/(root norm).
`beta`     one-loop b in d(1/alpha)/d ln mu = b/2 pi, b = 11/3 C2 - 2/3 T(Weyl) - 1/6 T(real
           scalars), with T = sum over weights of (coroot label)^2/4 (1/2 for a triplet). Three
           cases: all the massless states; only the fermions that are chiral under SM x hidden
           group (scalars and vector-like pairs removed); no matter.
`scales`   Lambda = M exp(-2 pi/(alpha b)), 1/alpha(level k) = (k/2)/alpha_GUT, colour level 2,
           M = 5.27e17 GeV x g_s with g_s^2 = 2 g_GUT^2 (heterotic scale in the DR scheme).
`balance`  Einstein frame, x = g_s^2: V/(M_P^4/16) = x^2 (v + s c r exp(-A)), A = 32 pi^2 k/(b x),
           v = V_one-loop/M_s^4, M_s^2 = 1/alpha' = x M_P^2/4, r = (M/M_s)^4 = (5.27/12.2)^4,
           c Lambda^4 the size of the strong energy, s its sign. Stationary in x:
           2 v + s c r (2 + A) exp(-A) = 0, so s v < 0. There V'' (in ln x) =
           x^2 s c r A (1 + A) exp(-A): a minimum iff s > 0, and then V < 0 (`kind`).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_hidden_forces.py   (seconds)
"""

import itertools
import json
import math
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
M_P, UNIT = 2.435e18, 5.27e17


def load(name):
    return json.loads((DATA / f"{name}.json").read_text())


# ------------------------------------------------------------------ states: {6 q: number}

def model_610(point):
    raw = load("e6_no_susy_orbits")
    gi = np.array(raw["ginv"])
    name = "e6_region_610" if point in ("gauge", "sm") else "e6_susy_boundary"
    x = load(name)
    rows = x["points" if point in ("gauge", "sm") else "spectra"][point]["states6"]
    f, s, v = Counter(), Counter(), Counter()
    for a, _, r, *q, n in rows:
        q = tuple(q)
        if r == 0:
            s[q] += n
            if a in (1, 2):
                s[tuple(-t for t in q)] += n
        elif abs(r) == 2 and r > 0:
            v[q] += n
        elif abs(r) == 1 and (a in (1, 2) or r > 0):
            f[tuple(t * r for t in q)] += n
    six_y = (0, 0, 0, 0, -3, -4, 1, -2, 5, -1, -6, 0, 0, 0)
    m = next(x for x in raw["models"] if x["index"] == 610)
    d = np.array(m["d"])
    colour = [np.array(t) for t in raw["simple"][2]]
    weak = next(r for r in positive(raw["simple"][1]) if r @ d % 2 == 0)
    return gi, f, s, v, np.array(six_y), colour, weak


def positive(simple):
    a, b = (np.array(t) for t in simple)
    return [a, b, a + b]


def model_2532(prefix):
    x = next(t for t in load("e6_charge_rule") if t["index"] == 2532)
    raw = load("e6_no_susy")
    gi, simple = np.array(raw["ginv"]), np.round(raw["roots"]).astype(int)
    f, s = (Counter({tuple(q): n for n, *q in x[prefix + k]}) for k in ("fermions", "scalars"))
    d, v = np.array(x["d"]), Counter()
    for i, t in enumerate(simple):
        for r in positive(t):
            # at the inner point only colour and the weak root stay (report model-2532)
            keep = r @ d % 2 == 0 and (not prefix or i != 1)
            if keep:
                v[tuple(6 * r)] += 1
                v[tuple(-6 * r)] += 1
    return gi, f, s, v, np.array(x["6Y"]), list(simple[2]), np.array(x["weak_root"])


def model_e():
    raw = load("e6_frozen_design")
    m = next(t for t in raw["models"] if t["d"] == "00100001110110")

    def read(rows, div=1):
        return Counter({tuple(int(6 * Fr(t)) for t in q.split()): n // div for q, n in rows})
    f, s, v = read(m["weyl"]), read(m["scalars"]), read(m["vectors"], 2)
    return (np.array(raw["ginv"]), f, s, v, np.array(m["6Y"]), [np.array(t) for t in m["colour"]],
            np.array(m["weak"]))


# ------------------------------------------------------------------ groups and beta functions

def factors(v, gi):
    """[(level, simple roots, C2)] of the simple factors (only A1 and A2 appear)."""
    roots = [np.array(q) / 6 for q in v if any(q)]
    left, out = set(range(len(roots))), []
    while left:
        todo, comp = [left.pop()], []
        while todo:
            i = todo.pop()
            comp.append(i)
            near = [j for j in left if abs(roots[i] @ gi @ roots[j]) > 1e-6]
            left -= set(near)
            todo += near
        a = roots[comp[0]]
        level = float(2 / (a @ gi @ a))
        if len(comp) == 2:
            simple = [a]
        else:
            assert len(comp) == 6
            simple = [a, next(roots[j] for j in comp if
                              abs(2 * a @ gi @ roots[j] + a @ gi @ a) < 1e-6)]
        out.append((round(level, 6), simple, len(simple) + 1))
    return out


def labels(q, simple, gi):
    return [int(round(2 * (np.array(q) / 6) @ gi @ r / (r @ gi @ r))) for r in simple]


RHO = {1: [((0,), 1), ((2,), -1)],
       2: [((0, 0), 1), ((2, -1), -1), ((-1, 2), -1), ((3, 0), 1), ((0, 3), 1), ((2, 2), -1)]}


def dim_index(hw):
    """(dimension, index) of an SU(2) or SU(3) representation."""
    if len(hw) == 1:
        n = hw[0] + 1
        return n, Fr(n * (n * n - 1), 12)
    p, q = hw
    n = (p + 1) * (q + 1) * (p + q + 2) // 2
    return n, Fr(n * (p * p + q * q + p * q + 3 * p + 3 * q), 24)


def multiplets(states, facs, y, gi):
    """{(6Y, highest weight per factor): number}."""
    w = Counter()
    for q, n in states.items():
        h = round(float(np.array(q) @ y) / 6)
        w[(h, *(tuple(labels(q, s, gi)) for _, s, _ in facs))] += n
    out = {}
    for key in list(w):
        if all(min(k) >= 0 for k in key[1:]):
            m = 0
            for t in itertools.product(*(RHO[len(s)] for _, s, _ in facs)):
                k = (key[0], *(tuple(a + b for a, b in zip(u, x, strict=True))
                               for u, (x, _) in zip(key[1:], t, strict=True)))
                m += math.prod(e for _, e in t) * w[k]
            if m:
                out[key] = m
    assert sum(n * math.prod(dim_index(h)[0] for h in k[1:]) for k, n in out.items()) \
        == sum(states.values())
    return out


def bar(key):
    return (-key[0], *(k[::-1] for k in key[1:]))


def beta(facs, ferm, scal, i):
    """(b with everything, b with the chiral fermions, b without matter) of the factor i."""
    def t(mult):
        return sum((n * math.prod(dim_index(h)[0] for j, h in enumerate(k[1:]) if j != i)
                    * dim_index(k[1 + i])[1] for k, n in mult.items()), Fr(0))
    net = {k: n - ferm.get(bar(k), 0) for k, n in ferm.items()}
    net = {k: n for k, n in net.items() if n > 0}
    pure = Fr(11, 3) * facs[i][2]
    return (pure - Fr(2, 3) * t(ferm) - Fr(1, 6) * t(scal), pure - Fr(2, 3) * t(net), pure,
            t(ferm), t(scal), {k: n for k, n in net.items() if any(k[1 + i])})


# ------------------------------------------------------------------ scales and balance

def string_scale(alpha):
    """g_s^2 = 2 g_GUT^2 for colour at level 2; the scale in GeV."""
    x = 8 * math.pi * alpha
    return x, UNIT * math.sqrt(x)


def confine(level, b, alpha):
    x, m = string_scale(alpha)
    return m * math.exp(-32 * math.pi**2 * level / (4 * float(b) * x)) if b > 0 else 0.


def landau(level, b, alpha):
    """Scale where a coupling with b < 0 diverges, above M."""
    x, m = string_scale(alpha)
    return m * math.exp(-8 * math.pi**2 * level / (float(b) * x))


RATIO = (UNIT / (M_P / 2)) ** 4


def balance(v, level, b, c=1.):
    """[(alpha_GUT, exponent A)] with 2 |v| = c r (2 + A) exp(-A); smallest coupling only."""
    f, lo, hi = lambda a: c * RATIO * (2 + a) * math.exp(-a) - 2 * abs(v), 0., 700.
    if f(0) < 0:
        return None
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    x = 32 * math.pi**2 * level / (float(b) * lo)
    return round(x / (8 * math.pi), 4), round(lo, 3)


def needed(level, b, alpha, c=1.):
    """|v| that the strong energy would balance at alpha_GUT."""
    x = 8 * math.pi * alpha
    a = 32 * math.pi**2 * level / (float(b) * x)
    return c * RATIO * (2 + a) * math.exp(-a) / 2


def kind(v, level, b, s):
    """Second derivative of V in ln x at the stationary point: a minimum or a maximum."""
    sol = balance(v, level, b)
    if sol is None or s * v > 0:
        return "no stationary point"
    x, eps = 8 * math.pi * sol[0], 1e-3

    def pot(t):
        z = x * math.exp(t)
        return z**2 * (v + s * RATIO * math.exp(-32 * math.pi**2 * level / (float(b) * z)))
    return ("minimum" if pot(eps) + pot(-eps) > 2 * pot(0) else "maximum") + f", V/v x^2 = " \
        f"{pot(0) / (v * x * x):.2f}"


def main():
    alpha = 1 / 25
    x, m = string_scale(alpha)
    print(f"alpha_GUT = 1/25: g_s^2 = {x:.3f}, M = {m:.2e} GeV, 1/sqrt(alpha') = "
          f"{math.sqrt(x) * M_P / 2:.2e} GeV")
    models = {"610, whole group": (model_610("gauge"), -0.001637),
              "610, SM point": (model_610("sm"), None),
              "610, N_b = N_f point": (model_610("0124567"), -1.464e-8),
              "2532, rational point": (model_2532(""), .016748),
              "2532, inner point": (model_2532("inner_"), .020553), "E": (model_e(), .0263772)}
    for name, ((gi, f, s, v, y, colour, weak), pot) in models.items():
        facs = factors(v, gi)
        for i, (lev, simple, _) in enumerate(facs):
            # model E: Y lies partly in the SU(3) of the weak force; keep only the SU(2) of the SM
            if any(abs(r @ y) > 1e-6 for r in simple):
                assert any(abs(r @ gi @ weak) > 1e-6 for r in simple)
                facs[i] = (lev, [weak], 2)
        ferm, scal = multiplets(f, facs, y, gi), multiplets(s, facs, y, gi)
        print(f"\n{name}: Weyl {f.total()}, scalars {s.total()}, charged vectors "
              f"{sum(n for q, n in v.items() if any(q))}, factors",
              [(f"SU({c2})", lev) for lev, _, c2 in facs])
        for i, (lev, simple, c2) in enumerate(facs):
            sm = any(abs(r @ gi @ t) > 1e-6 for r in simple for t in (*colour, weak))
            b = beta(facs, ferm, scal, i)
            tag = "SM  " if sm else "hidden"
            print(f"  {tag} SU({c2}) level {lev:g}: T(Weyl) {b[3]}, T(real scalars) {b[4]}; "
                  f"b = {b[0]} all, {b[1]} chiral only, {b[2]} no matter; Lambda (GeV) =",
                  [f"{confine(lev, z, alpha):.1e}" if z > 0 else
                   f"none (pole at {landau(lev, z, alpha):.1e})" if z < 0 else "none"
                   for z in b[:3]], "chiral:", b[5])
            if not sm and pot:
                for z in sorted({z for z in b[:3] if z > 0}):
                    print(f"      b = {z}: |v| balanced at 1/25: {needed(lev, z, alpha):.1e}; "
                          f"actual v = {pot:.2e} would need (alpha_GUT, A) =", balance(pot, lev, z),
                          "| strong energy < 0:", kind(pot, lev, z, -1), "| > 0:",
                          kind(pot, lev, z, 1))


if __name__ == "__main__":
    main()
