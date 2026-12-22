"""Model P (model A of reports/parent-first.md): an attempt to break it, and its selection rules.

Commands, with DIR a folder with orb0.pkl (child cached there):
    check     Hamiltonian enumeration at the points `generic`, `zero` (N_b = N_f) and `valley`
              (local minimum of V at fixed gravitino mass); exact hypercharge, electric charges,
              Green-Schwarz, SU(2) anomaly, charge rule at every mass level, lightest gravitino
    exact     the exact modular engine at `zero` and `valley`, state by state (5 min)
    pairs     the 144 modular pairs at `zero`
    wall      from the valley to larger gravitino mass: where the first tachyon appears
    rules     Yukawas, masses of the extra pairs, proton, B - L (stored labels; DIR not used)
    vacua N   N seconds of random minimal D-flat sets of vevs that allow all the pair masses
Labels of the selection rules: e6_model_p_labels.py. Energy: e6_model_p_energy.py.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_model_p.py DIR COMMAND
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy as ns
import e6_parent_first as pf
import e6_region_masses as em
import numpy as np
import sympy as sp

DATA = Path(__file__).resolve().parents[1] / "data"
NEED = {"d": 4, "L": 4, "e": 2}
BL = np.array([6, -6, 0, 0, 2, -4, -2, 0, 0, 4, 0, -6, 0, 0]) / 6           # B - L on the charges


def get(folder):
    """(e6_parent_first.Child, {point: plane})."""
    f, raw = Path(folder) / "model_p.pkl", json.loads(pf.DATA.read_text())["models"]["A"]
    if not f.exists():
        f.write_bytes(pickle.dumps(pf.stored(pf.Starts(folder), raw)))
    c = pickle.loads(f.read_bytes())
    planes = {k: p["plane"] for k, p in raw["points"].items()}
    planes["valley"] = json.loads((DATA / "e6_model_p.json").read_text())["valley"]["plane"]
    return c, {k: sp.Matrix([[sp.Rational(x) for x in r] for r in p]) * c.nb
               for k, p in planes.items()}


# ------------------------------------------------------------------ checks

def lists(m):
    """Exact lists (six times the pairings): left-handed fermions, scalars, gauge roots."""
    ferm, scal, roots = Counter(), Counter(), []
    for a, al in itertools.product(range(4), (0, 1)):
        for (q, r), n in m.states(a, al).items():
            q, s = tuple(map(int, q)), -int(r[0])
            bar = tuple(-x for x in q)
            if s == 0:
                scal[q] += n
                if a in (1, 2):
                    scal[bar] += n
            elif abs(s) == 3 and (a in (1, 2) or s > 0):
                ferm[q if s > 0 else bar] += n
            elif s == 6 and any(q):
                roots.append(q)
    return ferm, scal, roots


def exact_charges(c, m):
    g, i = c.par.form, c.i
    gram = i * g * i.T
    inv = gram.inv()
    sm = [sp.Matrix([[sp.Rational(int(round(12 * float(x))), 12) for x in v]]) for v in c.sm]
    big, a, b, weak = sm

    def ip(x, y):
        return (x * gram * y.T)[0]

    def pair(q, x):
        return sum((Fr(int(u), 6) * Fr(int(z.p), int(z.q)) for u, z in zip(q, x, strict=True)),
                   Fr(0))
    y = big - (a + 2 * b) / 3 - weak / 2
    assert all(ip(y, z) == 0 for z in (a, b, weak))
    space, vec = c.space, big * i
    h = (vec * c.basis.inv() * (space.gram_l - space.gram_r) * sp.Matrix([list(space.h)]).T)[0]
    d = (vec * g * c.delta.T)[0]
    ferm, scal, roots = lists(m)
    wrong, den = Counter(), set()
    for q, n in (*ferm.items(), *scal.items()):
        la, lb, lw, y6 = (*(pair(q, x) for x in (a, b, weak)), 6 * pair(q, y))
        assert all(x.denominator == 1 for x in (la, lb, lw, y6))
        den.add(pair(q, big).denominator)
        for s in (1, -1):
            wrong[s] += n * bool((y6 + 3 * lw + s * 2 * (la - lb)) % 6)
    lin = [sp.Rational(sum(n * q[j] for q, n in ferm.items()), 6) for j in range(14)]
    for j, k, z in itertools.combinations_with_replacement(range(14), 3):
        cubic = sp.Rational(sum(n * q[j] * q[k] * q[z] for q, n in ferm.items()), 216)
        assert 12 * cubic == lin[j] * gram[k, z] + lin[k] * gram[j, z] + lin[z] * gram[j, k]
    odd = 0
    for q in roots:
        x, w = list(inv * sp.Matrix(q) / 6), Counter()
        for p, n in ferm.items():
            w[2 * pair(p, x) / Fr(int((sp.Matrix([q]) * inv * sp.Matrix(q))[0]), 36)] += n
        odd += int(w[1] - w[3]) % 2
    return {"F^2, F.h, F.delta": [str(x) for x in (ip(big, big), h, d)], "Y^2": str(ip(y, y)),
            "denominators of F.q": sorted(den), "wrong electric charge, colour +, -":
            (wrong[1], wrong[-1]), "Green-Schwarz": "exact", "Tr q": [int(x) for x in lin],
            "Tr Y, Tr Y^3": [str(sum(n * pair(q, y)**k for q, n in ferm.items())) for k in (1, 3)],
            "roots": len(roots), "SU(2) with an odd number of doublets": odd}


def gravitini(m, top=.45):
    """Masses / M_s below about 0.95 of spin 3/2 candidates that pass h, in all the sectors.
    With theta or theta^3 the left zero-point energy is -1/2: no spacetime oscillator."""
    assert abs(m.el[1] + .5) < 1e-9 and abs(m.el[3] + .5) < 1e-9
    out = {}
    for a, al in itertools.product((0, 2), (0, 1)):
        rs = [x for x in m.right(a, al, top) if abs(abs(x[0][0]) - .5) < 1e-9]
        p, l2, r2 = m.momenta(a, al, .6, .6)
        ph = (p @ m.g @ m.delta - al * (m.ip(m.delta, m.delta) - 1) / 2) if len(p) else None
        got = set()
        for r, e0 in rs if len(p) else ():
            ok = (np.abs(l2 - r2 - 2 * e0) < 1e-7) & (r2 / 2 + e0 < top / 2)
            ok &= (m.s**a * pf.vh.e(ph - r @ pf.vh.W)).real > 0
            got |= {round(float(x), 4) for x in np.sqrt(np.maximum(2 * r2[ok] + 4 * e0, 0))}
        out[a, al] = sorted(got)
    return out


def check(folder):
    c, w = get(folder)
    for name, plane in w.items():
        m = c.model(plane)
        print(name)
        pf.report(c, plane, m)
        for k, v in exact_charges(c, m).items():
            print("  ", k, v)
        print("   spin 3/2, masses / M_s by sector", gravitini(m), flush=True)


def pairs(folder):
    c, w = get(folder)
    c.model(w["zero"])
    split = ns.Split(*pf.engine(c))
    bad = [p for p in itertools.product(range(6), (0, 1), range(6), (0, 1))
           if split.closure([p]) > 1e-9]
    print("modular pairs not covariant:", bad, "of 144")


def wall(folder):
    c, w = get(folder)
    g, (w1, w2) = c.par.form, (w["valley"].row(0), w["valley"].row(1))
    null = sp.Matrix([list(map(int, c.null))]) * c.nb
    for y2 in ("1/16", "1/14", "2/25", "1/12", "1/8"):
        y2 = sp.Rational(y2)
        x = w1 + (-1 / y2 - (w1 * g * w1.T)[0]) / 2 / (w1 * g * null.T)[0] * null
        m = c.model(sp.Matrix.vstack(x, w2))
        low = {}
        for a, al in itertools.product(range(4), (0, 1)):
            for (q, _), n in m.states(a, al, below=True).items():
                key = tuple(int(round(float(x))) for x in pf.content(Counter({q: 1}), c.sm).popitem()[0])  # noqa: E501
                low[a, al, key] = low.get((a, al, key), 0) + n
        print("y_n^2", y2, "m / M_s", round(float((2 * y2)**.5), 3), "tachyons by (sector, "
              "Standard Model content)", low, flush=True)


# ------------------------------------------------------------------ selection rules

def model(point="generic"):
    raw = json.loads((DATA / "e6_model_p.json").read_text())
    lab = raw["labels"]
    rows = lab["rows"] + (lab["extra_valley"] if point == "valley" else [])
    y6 = np.array(lab["y6"])
    return em.Model("P " + point, rows, np.array(lab["gi"]), np.array(lab["colour"]),
                    np.array(lab["weak"]), y6, None, False)


def closed(m, s):
    return {j for i in s for j in (i, m.bar[i])}


def yukawas(m, on=frozenset()):
    return {k: em.rank(m.some_order(m.f[a], m.f[b], on, h), m.f[a], m.f[b])
            for k, (a, b, h) in m.higgs.items()}


def masses(m, on):
    return {k: em.rank(m.some_order(m.f[k], m.f[k + "b"], on), m.f[k], m.f[k + "b"])
            for k in NEED}


def low_masses(m, on):
    """With one or two vevs."""
    return {k: em.rank({**m.cubic(a, b, on), **m.quartic(a, b, sorted(on), on)}, a, b)
            for k in NEED for a, b in ((m.f[k], m.f[k + "b"]),)}


def bl(x):
    return round(float(x["q"] @ BL), 3)


def rules():
    for point in ("generic", "valley"):
        print(point, "cubic couplings of scalars allowed:", dict(model(point).trilinears()))
    m = model()
    print("fermions", em.content(m))
    print("one and two vevs", em.tables(m))
    print("chiral multiplets in the odd sectors", {al: {k: v for k, v in b.items()
          if k not in ("g", "chiral")} for al, b in em.branes(m).items()})
    q, n, y = (np.array([z[k] for z in m.F]) for k in ("q", "n", "Y"))
    b = q @ BL
    print("B - L: Tr, Tr^3, with Y", [round(float(x), 9) for x in
                                      (n @ b, n @ b**3, n @ (b * b * y), n @ (b * y * y))])
    for k in ("Q", "u", "d", "db", "L", "Lb", "e", "eb"):
        print("  ", k, dict(Counter(bl(m.F[i]) for i in m.f[k])))
    print("   neutral", dict(Counter(bl(z) for z in m.F
                                     if (z["col"], z["t3"], z["Y"]) == ((0, 0), 0, 0))))
    v = em.Vacuum(m, NEED, bulk=True)
    print("neutral chiral fields", dict(Counter((m.S[i]["k"], bl(m.S[i])) for i in v.fields)))
    print("proton without vevs, four fermions and any order", em.proton(m),
          em.proton_some_order(m, []))
    sets = {"all": v.fields, "B - L = 0": [i for i in v.fields if not bl(m.S[i])]}
    for ks in (((3, 0),), ((1, 0), (3, 0)), ((0, 0), (3, 0), (5, 1))):
        sets[f"B - L = 0, sectors {ks}"] = [i for i in sets["B - L = 0"] if m.S[i]["k"] in ks]
    for (name, s), an in itertools.product(sets.items(), (0, 1, -1)):
        s = em.flat_fields(m, s, an)
        if s and (an == 0 or name == "all"):
            on = closed(m, s)
            print(f"{name}: anomalous term {an}, D-flat fields {len(s)}, rank broken",
                  np.linalg.matrix_rank([m.S[i]["q"] for i in s], 1e-6))
            print("   Yukawas", yukawas(m, on), "pairs", low_masses(m, on), masses(m, on),
                  "proton", em.proton_some_order(m, on), flush=True)


def vacua(seconds, seed=1):
    """Random minimal D-flat sets that still allow a mass for every extra pair: which of the four
    baryon-number violating contacts are allowed at some order?"""
    m, rng, start, out = model(), np.random.default_rng(seed), time.time(), Counter()
    fields, seen = em.Vacuum(m, NEED, bulk=True).fields, set()
    while time.time() - start < seconds:
        s = list(fields)
        for i in rng.permutation(fields):
            t = [x for x in s if x != i]
            t = em.flat_fields(m, t, 0) if t else []
            if t and len(t) < len(s) and masses(m, closed(m, t)) == NEED:
                s = t
        if tuple(sorted(s)) in seen:
            continue
        seen.add(tuple(sorted(s)))
        on = closed(m, s)
        key = len(s), str(em.proton_some_order(m, on)), str(yukawas(m, on))
        out[key] += 1
        print(key, flush=True)
    print("minimal sets", sum(out.values()))


def main():
    folder, command = sys.argv[1:3]
    if command == "check":
        check(folder)
    if command == "exact":
        c, w = get(folder)
        for name in ("zero", "valley"):
            print(name, "largest number of differences or tachyons", pf.exact(c, w[name]))
    if command == "pairs":
        pairs(folder)
    if command == "wall":
        wall(folder)
    if command == "rules":
        rules()
    if command == "vacua":
        vacua(float(sys.argv[3]))


if __name__ == "__main__":
    main()
