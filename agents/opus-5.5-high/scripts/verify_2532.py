"""Check of the non-supersymmetric model 2532 (transposition orbit 0, shift 2532, eps = -1).

`exact`    integers and fractions only, on the stored states of ../data/e6_charge_rule.json: roots,
           hypercharge witness, levels, charge vector F, electric charge of every state with ONE
           sign of the triality, Green-Schwarz relation, global SU(2) anomaly, content.
`modular`  Z(a, 1; 1, 0)(tau) = Z(1, 0; 0, 1)(-1/tau - a), a = 0, 2, 3, at a generic tau. Left:
           the trace of theta over the sector theta^a h with the phases of
           verify_610_hamiltonian.py, the ones that project the tachyons. Right: the trace of h over
           the sector theta. Only one sign s remains free; it is the discrete torsion.
`signs`    the Green-Schwarz relation when the sign of theta is reversed in one h sector only: it
           fails, so the fermions fix the operator that removes the tachyons.
`states`   the eight sectors at the rational and at the inner point: states against the stored ones,
           tachyon candidates before and after the projections, with the bound of the enumeration.
`triplets` why R6049 does not apply: net weak triplets and the residual of its identity.
Run (3 min): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../verify_2532.py ORB0.pkl
Without the file only `exact` and `triplets` run (10 s). --pairs adds the 144 pairs of the exact
engine for eps = +1 and -1 (15 min); --engine its eight sectors for eps = -1 (15 min).
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy as ns
import e6_no_susy_orbits as eo
import numpy as np
import sympy as sp

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_charge_rule.json"
R = range(14)
NAMES = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3),
         "e": (0, 0, 0, 6), "(3,2)_-5": (1, 0, 1, -5)}


def load():
    return next(x for x in json.loads(DATA.read_text()) if x["index"] == 2532)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def metric():
    """(inverse Gram matrix, Gram matrix, simple roots of the three SU(3)) of orbit 0, exact."""
    gi, roots, _ = ns.load()
    gi = [[Fr(float(x)).limit_denominator(720) for x in r] for r in gi]
    g = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in gi]).inv()
    return gi, [[Fr(int(x.p), int(x.q)) for x in g.row(i)] for i in R], \
        [[[int(round(x)) for x in r] for r in f] for f in roots.tolist()]


def multiplets(weights):
    """{(l1, l2, lw, 6Y): number} from the number of states of each weight."""
    out, w = {}, defaultdict(Counter)
    for (*k, y), n in weights.items():
        w[y][tuple(k)] += n
    for y, c in w.items():
        for l1, l2, lw in list(c):
            if min(l1, l2, lw) >= 0:
                m = sum(e * (c[l1 + i, l2 + j, lw] - c[l1 + i, l2 + j, lw + 2])
                        for (i, j), e in ns.RHO)
                if m:
                    out[l1, l2, lw, y] = m
    return dict(sorted(out.items()))


def net(spec):
    """Positive part of (number of k) - (number of its conjugate)."""
    out = {k: m - spec.get((k[1], k[0], k[2], -k[3]), 0) for k, m in spec.items()}
    return {k: m for k, m in sorted(out.items()) if m > 0}


def exact(name=""):
    """Exact checks of the states stored under `name`fermions, `name`scalars ("" or "inner_")."""
    x, (gi, g, simple) = load(), metric()

    def ip(a, b):
        return sum(a[i] * gi[i][j] * b[j] for i in R for j in R if a[i] and b[j])
    f, y = x["F"], [Fr(v, 6) for v in x["6Y"]]
    gf = [dot(r, f) for r in g]
    d = [Fr(v, 2) for v in x["representative"]]
    systems = [[a, b, [u + v for u, v in zip(a, b, strict=True)]] for a, b in simple]
    unbroken = [[r for r in s if dot(r, x["d"]) % 2 == 0] for s in systems]
    weak = x["weak_root"]
    assert weak in unbroken[x["weak_factor"]] or [-v for v in weak] in unbroken[x["weak_factor"]]
    # orientation: simple roots a, b of colour such that F = t/3 + T3 + Y as vectors of I

    def co(r):
        return [2 * dot(q, r) / ip(r, r) for q in gi]
    good = []
    allr = [[s * v for v in r] for r in systems[x["colour_factor"]] for s in (1, -1)]
    for a, b in itertools.permutations(allr, 2):
        if 2 * ip(a, b) == -ip(a, a):
            t = [(u + 2 * v) / 3 for u, v in zip(co(a), co(b), strict=True)]
            if [u + v / 2 + w for u, v, w in zip(t, co(weak), y, strict=True)] == f:
                good.append((a, b))
    a, b = good[0]
    res = {"unbroken positive roots per SU(3)": [len(s) for s in unbroken],
           "F = t/3 + T3 + Y, choices": len(good), "F^2": dot(f, gf), "F.delta": dot(gf, d),
           "k_Y": 2 * dot(y, [dot(r, y) for r in g]),
           "levels": (2 / ip(a, a), 2 / ip(weak, weak)),
           "Y orthogonal to the unbroken roots": all(dot(y, r) == 0 for s in unbroken for r in s)}

    def labels(q):                                              # q = 6 x charges
        out = [2 * ip(q, r) / (6 * ip(r, r)) for r in (a, b, weak)] + [dot(q, y)]
        assert all(v.denominator == 1 for v in out)
        return tuple(map(int, out))
    ferm = [(n, q) for n, *q in x[name + "fermions"]]
    scal = [(n, q) for n, *q in x[name + "scalars"]]
    for kind, states in (("fermions", ferm), ("scalars", scal)):
        w, bad = Counter(), Counter()
        for n, q in states:
            l1, l2, lw, h = labels(q)
            assert dot(f, q) == 2 * (l1 + 2 * l2) + 3 * lw + h
            bad["F"] += n * (dot(f, q) % 6 != 0)
            for s in (1, -1):
                bad[s] += n * ((h + 3 * lw + 2 * s * (l1 - l2)) % 6 != 0)
            w[l1, l2, lw, h] += n
        res[kind] = sum(n for n, _ in states), dict(bad), multiplets(w)
    # anomalies, with charges times 6
    lin = [sum(n * q[i] for n, q in ferm) for i in R]
    cubic = np.einsum("n,ni,nj,nk->ijk", np.array([n for n, _ in ferm]),
                      *[np.array([q for _, q in ferm])] * 3).tolist()
    res["Green-Schwarz exact"] = all(
        12 * cubic[i][j][k] == 36 * (lin[i] * g[j][k] + lin[j] * g[i][k] + lin[k] * g[i][j])
        for i, j, k in itertools.combinations_with_replacement(R, 3))
    res["Tr q"] = [str(Fr(v, 6)) for v in lin]
    res["Tr Y, Tr Y^3"] = (sum(n * dot(q, y) for n, q in ferm),
                           sum(n * dot(q, y) ** 3 for n, q in ferm))
    odd = []
    for s in unbroken:
        for r in s:
            w = Counter()
            for n, q in ferm:
                w[2 * ip(q, r) / (6 * ip(r, r))] += n
            odd.append(int(sum(m * (w[j] - w[j + 2]) for j, m in ((1, 1), (3, 10)))) % 2)
    res["2 T index mod 2 of every SU(2)"] = odd
    return res


def summary(spec):
    pairs = {k: (spec.get(v, 0), spec.get((v[1], v[0], v[2], -v[3]), 0))
             for k, v in NAMES.items()}
    known = set(NAMES.values()) | {(v[1], v[0], v[2], -v[3]) for v in NAMES.values()}
    return pairs, {k: n for k, n in spec.items() if k not in known}


def triplets(name=""):
    """(net colour x weak content, [6Y of the net weak triplets], coefficients c and residual of the
    best fit: sum of the net quark doublets = sum_i c_i T_i + traces of the anomalies)."""
    x, (gi, roots, _) = load(), ns.load()
    q = np.array([r[1:] for r in x[name + "fermions"]]) / 6
    n = np.array([r[0] for r in x[name + "fermions"]])
    colour, weak = roots[x["colour_factor"]], np.array(x["weak_root"], float)
    mu = ns.multiplets(q, n, gi, colour, weak)
    free = np.linalg.svd(np.array([*colour, weak]) @ gi)[2][3:].T        # charges k = q gi free
    y6 = np.linalg.lstsq(gi @ free, np.array(x["6Y"], float), rcond=None)[0]

    def trace(f):
        return sum(np.array(k) * m * f(r, j) for (r, j, k), m in mu.items())
    t = [(np.array(k), m) for (r, j, k), m in mu.items() if r == (0, 0) and j == 2]
    rows = np.array([trace(lambda r, j: ns.DIM[r] * (j + 1)),
                     trace(lambda r, j: ns.INDEX[r] * (j + 1)),
                     trace(lambda r, j: ns.DIM[r] * (0, 1, 4, 10)[j])])
    span = np.linalg.svd(rows)[2][:np.linalg.matrix_rank(rows, 1e-6)]
    a = np.array([k - (k @ span.T) @ span for k, _ in t if np.linalg.norm(k) > 1e-6]).T
    b = trace(lambda r, j: j == 1 and ns.DIM[r] == 3)
    b = b - (b @ span.T) @ span
    c = np.linalg.lstsq(a, b, rcond=1e-9)[0]
    return ns.content(mu), sorted((round(float(k @ y6), 6) + 0., m) for k, m in t), \
        c.round(4).tolist(), float(np.linalg.norm(a @ c - b))


# ------------------------------------------------------------------ with the orbifold

def fermi(m, a, al, theta, h, tau):
    """Sum over r in V - S + a v + al w of e(r.(theta v + h w)) q^(r^2/2)."""
    import verify_610_hamiltonian as vh
    n, tot, c = np.arange(-7, 8), 0, a * m.v + al * vh.W
    for half, sign in ((0., 1), (.5, -1)):
        for z in (1., -1.):                                     # projector on the parity of sum(n)
            prod = 1
            for i in range(4):
                r = n + half + c[i]
                prod = prod * (z ** np.abs(n) * np.exp(1j * np.pi * tau * r**2)
                               * vh.e(r * (theta * m.v[i] + h * vh.W[i]))).sum()
            tot += sign * prod / 2 * (1 if z > 0 or half else -1)
    return tot


def modular(m, lat, tau=.13 + 1.07j):
    """{a: relative violation}."""
    import e6_vacuum_energy as ve
    import verify_610_hamiltonian as vh
    frame, g = ve.Frame(lat), np.array(lat.G.tolist(), float)
    ig = m.ib @ m.g @ m.ib.T
    hd, dd = (m.ib @ m.g @ v for v in (m.h, m.delta))
    hc, dc = (np.linalg.solve(ig, v) for v in (hd, dd))
    assert np.abs(ig - g).max() < 1e-9

    def rest(t):                        # fixed planes, spacetime
        return ve.eta(t) ** -14 * np.conj(ve.eta(t)) ** -4 * abs(ve.eta(t)) ** -4 / t.imag
    out = {}
    for a in (0, 2, 3):
        t = -1 / tau - a
        right = m.s * m.deg[1] * sum(frame.theta(x + hc, dd, t) for x in m.glue) * rest(t)
        right *= m._osc(m.phil, 1, 0, t) * np.conj(
            m._osc(m.phir, 1, 0, t) * fermi(m, 1, 0, 0, 1, t))
        base = a * hc + dc
        if a:
            sums = m.gauss(a, m.glue @ m.ib)
            left = m.k[a] * sum(c * frame.theta(base + x, hd, tau)
                                for x, c in zip(m.glue, sums, strict=True) if abs(c) > 1e-6)
        else:
            left = frame.theta(base, hd, tau)
        left *= m.s * vh.e(-m.ip(m.delta, m.h)) * rest(tau)
        left *= m._osc(m.phil, a, 1, tau) * np.conj(
            m._osc(m.phir, a, 1, tau) * fermi(m, a, 1, 1, 0, tau))
        out[a] = float(abs(left - right) / abs(right))
    return out


def left_handed(a, states, out=None):
    out = Counter() if out is None else out
    for (q, r), n in states.items():
        r0 = -r[0]
        if abs(r0) == 3 and (a in (1, 2) or r0 > 0):
            out[tuple(int(v) * (1 if r0 > 0 else -1) for v in q)] += n
    return out


def scalars(a, states, out):
    for (q, r), n in states.items():
        if r[0] == 0:
            out[tuple(map(int, q))] += n
            if a in (1, 2):
                out[tuple(-int(v) for v in q)] += n


def signs(st):
    """Violation of the Green-Schwarz relation with theta -> -theta in one h sector only."""
    m, out = st.model, {}
    for flip in (None, 0, 2, 3):
        name, ferm, k = "none" if flip is None else f"theta^{flip} h", Counter(), dict(m.k)
        try:
            for a, al in itertools.product(range(4), (0, 1)):
                m.s, m.k = -1, dict(k)
                if al and a == flip:
                    if a:
                        m.k[a] = -m.k[a]
                    else:
                        m.s = 1                                  # s only enters theta if a = 0
                left_handed(a, m.states(a, al), ferm)
        except AssertionError:
            out[name] = "multiplicities not integer"
            continue
        finally:
            m.k, m.s = k, -1
        q = np.array(list(ferm)) / 6
        out[name] = eo.anomaly(q, np.array(list(ferm.values())), st.gi)[1]
    return out


def states(st, x):
    import e6_charge_rule as cr
    m, start = st.model, (st.model.gl, st.model.gr)
    for name, eps in (("", np.zeros(16)), ("inner_", np.array(x["inner_eps"]))):
        m.gl, m.gr = start if not name else cr.boosted(m, eps.reshape(8, 2))
        for s in (-1, 1):
            m.s = s
            ferm, scal, cand, tach, lines = Counter(), Counter(), 0, 0, []
            for a, al in itertools.product(range(4), (0, 1)):
                low = m.states(a, al, below=True)
                cand, tach = cand + m.raw, tach + sum(low.values())
                now = m.states(a, al)
                lines.append((m.raw, sum(now.values())))
                left_handed(a, now, ferm)
                scalars(a, now, scal)
            stored = [Counter({tuple(q): n for n, *q in x[name + z]})
                      for z in ("fermions", "scalars")]
            print(name or "rational", "s", s, "tachyon candidates", cand, "after projection", tach,
                  "Weyl", sum(ferm.values()), "scalars", sum(scal.values()), "equal to the stored",
                  [ferm, scal] == stored, "(raw, kept) per sector", lines, flush=True)
    m.gl, m.gr = start
    m.s = -1


def projection(st):
    """The candidates of the sector theta^2 h: p_R, whether theta fixes p, eigenvalue of theta."""
    import verify_610_hamiltonian as vh
    m = st.model
    p, l2, r2 = m.momenta(2, 1, -2 * m.el[2], 1 / 3)
    r, er = min(m.right(2, 1, 0.), key=lambda z: z[1])
    ok = np.abs(l2 - r2 - 2 * er + 2 * m.el[2]) < 1e-6
    ok &= r2 < -2 * er - 1e-6
    p = p[ok]
    sign = vh.e(p @ m.g @ m.delta - (m.ip(m.delta, m.delta) - 1) / 2 - r @ vh.W).real
    p = p[sign > 0]
    fix = np.abs(p @ m.act - p).max(1) < 1e-6
    th = m.k[2] * m.gauss(2, p - 2 * m.h - m.delta) * vh.e(
        (p - m.delta) @ m.g @ m.h - r @ m.v)
    return len(p), int(fix.sum()), sorted({float(v) for v in r2[ok].round(9)}), \
        Counter(complex(z) for z in np.round(th, 9))


def main(files):
    for name in ("", "inner_"):
        print(name or "rational")
        for k, v in exact(name).items():
            print("  ", k, v)
        print("   net content, 6Y of the net weak triplets, fit of R6049:", triplets(name))
    if not files:
        return
    import e6_charge_rule as cr
    import verify_610_hamiltonian as vh
    x, st = load(), cr.Start(files[0])
    rep = np.array(x["representative"])
    st.model = m = vh.Model(st.orb, rep, -1)
    m.seen = Counter()
    print("F.h", round(float(np.array(x["F"]) @ st.g @ st.h), 9), "2 delta.h",
          round(2 * m.ip(m.delta, m.h), 9))
    print("modular violation of the traces of theta with h:", modular(m, st.orb.lats[1]))
    print("Green-Schwarz violation with one sign reversed:", signs(st))
    print("candidates of theta^2 h (number, fixed by theta, p_R^2, theta for s = +1):",
          projection(st))
    states(st, x)
    pairs = list(itertools.product(range(6), (0, 1), range(6), (0, 1)))
    if "--pairs" in sys.argv:
        for eps in (-1, 1):
            print("144 pairs, eps", eps, ns.Split(st.orb, rep, eps).closure(pairs), flush=True)
    if "--engine" in sys.argv:
        split, all_, low = ns.Split(st.orb, rep, -1), {}, 0
        for key in itertools.product(range(4), (0, 1)):
            low += sum(ns.sector(split, *key, below=True).values())
            all_[key] = ns.sector(split, *key)
            split.vecs.clear()
        mine = Counter()
        for q, n in ns.weyl(all_).items():
            mine[tuple(int(6 * Fr(v)) for v in q)] += n
        print("exact engine, eps -1: tachyons", low, "fermions equal to the stored ones",
              mine == Counter({tuple(q): n for n, *q in x["fermions"]}))


if __name__ == "__main__":
    main([v for v in sys.argv[1:] if not v.startswith("--")])
