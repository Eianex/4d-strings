"""R460-R464: the light spectrum of the R432 vacuum (which keeps su(3)_B x su(2)_7), hypercharge
directions for the chiral (3bar, 2), the flipped 3-3-1 test there, and the theta^3 helicity.

Author: opus-5.5-high (2026-12-16). Note: notes/core-23.md. Only the primes 2 and 3.

Part A (R460): light spectrum. The R412 method (core_nineteen, Part C) for any set of
single-weight vevs: the chiral multiplets (core_nineteen.chiral_weights, Kac frame) are decomposed
into irreps of the unbroken non-abelian factors; the broken factors' Dynkin labels and the u(1)^7
charges are kept as abelian "rest" charges. Eaten: one chiral field per broken generator (the vev
fields for the broken Cartan directions, and E_{-+alpha} phi for the broken roots: the doublet
partners of the vevs). A mass term X Y prod_i phi_i^{a_i} is allowed if X, Y are conjugate under
the unbroken non-abelian factors, the rest charges add to -sum a_i q(phi_i) (gauge invariance,
fixes a), the sectors add to 0 mod 6 (Z6 twist), and for a cubic term the bosonic H-momenta add
to (1, 1, 1) (R389 rules; necessary, not complete). Generic coefficients: the light fields are
the kernel of a random mass matrix, class by class. Checks: every anomaly of the light spectrum
under the unbroken group vanishes (cubic and mixed u(1)^5, gravity, T(R) q, su(3) cubic, Witten).

Part B (R461-R462): hypercharge. Y is a linear functional on g0 weights that commutes with
su(3)_B (colour) and su(2)_7 (weak) and annihilates the vevs: Y = sum_f a_f . labels_f + b . u,
a_f only on the other unbroken factors. As a vector y of Gamma (x) Q (Kac-frame metric, roots of
Gamma of norm 2) its normalisation is k_Y = 2 |y|^2 (R330: same convention, k = 1 for T3 of a
level-one su(2), k = 5/3 for the SU(5) hypercharge). The levels of su(3)_B and su(2)_7 are
2 / |alpha|^2 for their (projected) roots. Conditions: Y(3bar, 2) = 1/6 (Q_L after the outer
automorphism 3 <-> 3bar of su(3)_B; Y -> -Y is a relabelling), then quark-singlet hypercharges for
the colour triplets and the minimum of k_Y over what is left free (the R330 minimum, exact).

Part C (R463): flipped 3-3-1 (arXiv:1606.01109) with su(3)_B = SU(3)_L in the R432 vacuum: a
U(1)_X in the unbroken abelian directions with X(L_e = 6) = -1/3, X(L = 3) = -2/3 (two),
X(Q = 3bar) = 1/3 (nine), after removing vectorlike pairs.

Conventions as core_eighteen / core_nineteen.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_eighteen as c18
from strings4d import core_fourteen as c14
from strings4d import core_nineteen as c19
from strings4d import core_twentyone as c21

F = Fraction
BALANCED = c21.BALANCED
SU2_7, SU3_A, SU3_B = 6, 7, 8  # core_fourteen factor indices of the balanced form


def _q(x) -> F:
    return c14._fr(x)


# ---------------------------------------------------------------- Part A: the light spectrum


@cache
def vacuum(states: tuple | None = None, key: tuple = BALANCED) -> dict:
    """The vevs (p, t, r_B) of `states` (default: R432), the broken factors (no root kept) and the
    unbroken ones."""
    states = states or c21._vacuum_states()
    st = c19.chiral_weights(key)
    vps = [next(s for s in st if s[1] == t and s[2] == rb and c18.charges(s[0], key) == ch)
           for ch, t, rb in states]
    fac = c14.g0_structure(key)["factors"]
    S = c18.vacuum_indices(states, key)
    kept = c18.unbroken(S, key)["roots_per_factor"]
    broken = [i for i, f in enumerate(fac) if kept[i] < len(f["all"])]
    assert all(kept[i] == 0 for i in broken), "partially broken factor"
    return {"vevs": vps, "broken": broken, "S": S,
            "unbroken": [i for i in range(len(fac)) if i not in broken], "factors": fac}


def rest(p, vd: dict, key: tuple = BALANCED) -> tuple:
    """Abelian charges after the breaking: (labels of the broken factors, u(1)^7 charges)."""
    lab, u = c14.weight_labels(p, key)
    return (*[F(x) for i in vd["broken"] for x in lab[i]], *u)


def ulab(p, vd: dict, key: tuple = BALANCED) -> tuple:
    lab, _ = c14.weight_labels(p, key)
    return tuple(lab[i] for i in vd["unbroken"])


@cache
def fields(states: tuple | None = None, key: tuple = BALANCED) -> tuple:
    """Chiral multiplets as irreps of the unbroken non-abelian factors: (labels, rest, t, r_B),
    one entry per field."""
    vd = vacuum(states, key)
    fds = [c14._factor_data(vd["factors"][i], c14._gm(key)) for i in vd["unbroken"]]
    ainv = [fd["cart"].inv() for fd in fds]

    def height(lab):
        return sum(sum(_q(x) for x in (sp.Matrix([list(lb)]) * ai))
                   for lb, ai in zip(lab, ainv, strict=True))

    groups: dict = {}
    for p, t, rb in c19.chiral_weights(key):
        groups.setdefault((t, rb), Counter())[(ulab(p, vd, key), rest(p, vd, key))] += 1
    out = []
    for (t, rb), w in sorted(groups.items()):
        w = Counter(w)
        while w:
            assert all(v > 0 for v in w.values())
            top = max(w, key=lambda x: height(x[0]))
            lab, rs = top
            m = w[top]
            out.extend([(lab, rs, t, rb)] * m)
            chars = [c14._irrep_weights(i, lab[j], key) for j, i in enumerate(vd["unbroken"])]
            for combo in itertools.product(*[c.items() for c in chars]):
                w[(tuple(c[0] for c in combo), rs)] -= m * math.prod(c[1] for c in combo)
            w = Counter({k: v for k, v in w.items() if v})
    return tuple(out)


def dims(lab, vd: dict, key: tuple = BALANCED) -> list:
    return [c14._dim(i, lab[j], key) for j, i in enumerate(vd["unbroken"])]


def conj(lab, vd: dict) -> tuple:
    return tuple(c14._conj_labels(vd["factors"][i], lab[j]) if vd["factors"][i]["rank"] > 1
                 else lab[j] for j, i in enumerate(vd["unbroken"]))


def _zero(vd: dict) -> tuple:
    return tuple((0,) * vd["factors"][i]["rank"] for i in vd["unbroken"])


def eaten(states: tuple | None = None, key: tuple = BALANCED) -> list:
    """One field per broken generator: the vev fields (broken Cartan directions, as many as the
    rank of their rest charges) and the doublet partners E_{-+alpha} phi of the broken roots."""
    vd = vacuum(states, key)
    fl = Counter(fields(states, key))
    vr = [(rest(p, vd, key), t, rb) for p, t, rb in vd["vevs"]]
    assert sp.Matrix([list(r) for r, _, _ in vr]).rank() == len(vr)
    z = _zero(vd)
    out = [(z, r, t, rb) for r, t, rb in vr]
    off = 0
    for i in vd["broken"]:
        assert vd["factors"][i]["rank"] == 1
        for sgn in (2, -2):  # E_{+alpha}, E_{-alpha} shift the su(2) label by +-2
            cand = []
            for r, t, rb in vr:
                r2 = list(r)
                r2[off] += sgn
                x = (z, tuple(r2), t, rb)
                if fl[x] - out.count(x) > 0:
                    cand.append(x)
            assert cand, "a broken root with no Goldstone partner"
            out.append(cand[0])
        off += 1
    return out


def coupling(x: tuple, y: tuple, vd: dict, key: tuple = BALANCED) -> tuple | None:
    """The exponents a if X Y prod phi_i^{a_i} passes the selection rules (module docstring)."""
    if conj(x[0], vd) != y[0]:
        return None
    vr = [(rest(p, vd, key), t, rb) for p, t, rb in vd["vevs"]]
    tot = [a + b for a, b in zip(x[1], y[1], strict=True)]
    try:
        sol = sp.Matrix([list(r) for r, _, _ in vr]).T.gauss_jordan_solve(
            sp.Matrix([-v for v in tot]))[0]
    except ValueError:
        return None
    if not all(a.is_integer and a >= 0 for a in sol) or sum(sol) < 1:
        return None
    a = [int(v) for v in sol]
    if (x[2] + y[2] + sum(ai * t for ai, (_, t, _) in zip(a, vr, strict=True))) % 6:
        return None
    if sum(a) == 1:
        rb = [x[3][i] + y[3][i] + sum(ai * r[i] for ai, (_, _, r) in zip(a, vr, strict=True))
              for i in range(3)]
        if rb != [1, 1, 1]:
            return None
    return tuple(a)


@cache
def light_spectrum(states: tuple | None = None, key: tuple = BALANCED, seed: int = 0) -> dict:
    """Generic-rank mass matrix. Returns the eaten fields, the allowed couplings by exponent, the
    light fields by unbroken quantum numbers {(labels, u(1)^n charges): multiplicity} and the
    u(1)^n basis (null space of the vev rest charges, as columns)."""
    vd = vacuum(states, key)
    ea = eaten(states, key)
    fl = list(fields(states, key))
    for x in ea:
        fl.remove(x)
    n = len(fl)
    rng = np.random.default_rng(seed)
    mass = np.zeros((n, n))
    allowed: Counter = Counter()
    eaten_coupled = 0
    for i in range(n):
        for j in range(i + 1, n):
            c = coupling(fl[i], fl[j], vd, key)
            if c is not None:
                allowed[c] += 1
                mass[i, j] = mass[j, i] = rng.normal()
    for x in ea:  # do the Goldstone fields have allowed mass terms? (they should not matter)
        eaten_coupled += sum(1 for y in fl if coupling(x, y, vd, key) is not None)
    vr = sp.Matrix([list(rest(p, vd, key)) for p, _, _ in vd["vevs"]])
    nm = sp.Matrix.hstack(*vr.nullspace())

    def un(rs):
        return tuple(sp.Matrix([list(rs)]) * nm)

    cls: dict = {}
    for i, f in enumerate(fl):
        cls.setdefault((f[0], un(f[1])), []).append(i)
    light: Counter = Counter()
    for c, idx in cls.items():
        jdx = cls.get((conj(c[0], vd), tuple(-x for x in c[1])), [])
        r = int(np.linalg.matrix_rank(mass[np.ix_(jdx, idx)])) if jdx else 0
        if len(idx) > r:
            light[c] = len(idx) - r
    return {"eaten": ea, "fields": n + len(ea), "allowed": dict(allowed), "light": light,
            "u1_basis": nm, "massive_fields": n - sum(light.values()),
            "eaten_coupled": eaten_coupled}


def _index(i: int, lb: tuple, vd: dict, key: tuple) -> F:
    """Dynkin index T(R) / T(fund) (sum of squared first labels over the weights)."""
    w = c14._irrep_weights(i, lb, key)
    fund = c14._irrep_weights(i, (1,) + (0,) * (vd["factors"][i]["rank"] - 1), key)
    return F(sum(m * x[0]**2 for x, m in w.items()), sum(m * x[0]**2 for x, m in fund.items()))


def su3_anomaly(lb: tuple, i: int = SU3_B, key: tuple = BALANCED) -> F:
    """Cubic anomaly A(R) of the su(3) irrep with Dynkin labels lb (A((1, 0)) = 1): the sum of
    the cubed first epsilon-coordinate over the weights, over that of the fundamental."""
    def cube(w):
        a, b = w
        return sum(m * F(2 * x[0] + x[1], 3)**3 for x, m in
                   c14._irrep_weights(i, (a, b), key).items())

    return cube(lb) / cube((1, 0))


def light_checks(states: tuple | None = None, key: tuple = BALANCED) -> dict:
    """Anomalies of the light spectrum under the unbroken group, su(3) and su(2) contents."""
    vd = vacuum(states, key)
    ls = light_spectrum(states, key)
    items = [(c, v, dims(c[0], vd, key), [_q(x) for x in c[1]]) for c, v in ls["light"].items()]
    nu = len(items[0][3])

    def tr(fn):
        return sum(v * fn(d, q, c) for c, v, d, q in items)

    cubic = max(abs(tr(lambda d, q, c, a=a, b=b, e=e: math.prod(d) * q[a] * q[b] * q[e]))
                for a in range(nu) for b in range(nu) for e in range(nu))
    grav = max(abs(tr(lambda d, q, c, a=a: math.prod(d) * q[a])) for a in range(nu))
    mixed = 0
    for j, i in enumerate(vd["unbroken"]):
        for a in range(nu):
            val = tr(lambda d, q, c, j=j, i=i, a=a: _index(i, c[0][j], vd, key) * q[a]
                     * math.prod(x for k, x in enumerate(d) if k != j))
            mixed = max(mixed, abs(val))
    su3, cub3 = {}, {}
    for name, fi in (("A", SU3_A), ("B", SU3_B)):
        j = vd["unbroken"].index(fi)
        dec: Counter = Counter()
        for c, v, d, _ in items:
            dec[c[0][j]] += v * math.prod(x for k, x in enumerate(d) if k != j)
        su3[name] = {k: m for k, m in dec.items() if k != (0, 0)}
        cub3[name] = sum(m * su3_anomaly(k, fi, key) for k, m in dec.items())
    witten = {}
    for j, i in enumerate(vd["unbroken"]):
        if vd["factors"][i]["rank"] == 1:
            witten[i] = sum(v * math.prod(x for k, x in enumerate(d) if k != j)
                            for c, v, d, _ in items if c[0][j][0] % 2) % 2
    return {"cubic_u1": cubic, "gravity": grav, "mixed": mixed, "su3": su3, "su3_cubic": cub3,
            "witten": witten, "light_fields": sum(ls["light"].values()),
            "light_dof": sum(math.prod(d) * v for c, v, d, _ in items)}


def charged_under(fis: tuple, states: tuple | None = None, key: tuple = BALANCED) -> Counter:
    """Light fields charged under every factor in fis: {(labels of fis, dims of the rest,
    u(1) charges): multiplicity}."""
    vd = vacuum(states, key)
    out: Counter = Counter()
    for c, v in light_spectrum(states, key)["light"].items():
        js = [vd["unbroken"].index(i) for i in fis]
        if all(any(c[0][j]) for j in js):
            d = dims(c[0], vd, key)
            out[(tuple(c[0][j] for j in js),
                 tuple(x for k, x in enumerate(d) if k not in js), c[1])] += v
    return out


# ------------------------------------------------------------------- Part B: hypercharge


def light_items(states: tuple | None = None, key: tuple = BALANCED) -> list:
    """[(labels, dims, u(1)^n charges as Fractions, multiplicity)] of the light fields."""
    vd = vacuum(states, key)
    return [(c[0], tuple(dims(c[0], vd, key)), tuple(_q(x) for x in c[1]), v)
            for c, v in sorted(light_spectrum(states, key)["light"].items(), key=str)]


def _dotg(a, b, gm) -> F:
    return sum((_q(a[i]) * gm[i][j] * _q(b[j]) for i in range(len(a)) for j in range(len(b))
                if a[i] and b[j]), F(0))


def y_vector(yc: tuple, states: tuple | None = None, key: tuple = BALANCED) -> tuple:
    """The vector y of Gamma (x) Q with mu . y = sum_k yc_k q_k(mu) (q_k the u(1)^n charges of
    light_spectrum), i.e. y = sum over rest coordinates of (u1_basis yc)_r times the dual vector
    of that coordinate (2 s / |s|^2 for a broken su(2) label, the u(1) row for a u(1) charge)."""
    vd = vacuum(states, key)
    gm = c14._gm(key)
    nm = light_spectrum(states, key)["u1_basis"]
    coef = [_q(x) for x in (nm * sp.Matrix([list(yc)]).T)]
    duals = []
    for i in vd["broken"]:
        s = vd["factors"][i]["simple"][0]
        duals.append(tuple(2 * _q(x) / _dotg(s, s, gm) for x in s))
    duals += [tuple(_q(x) for x in row) for row in c14.g0_structure(key)["u1"].tolist()]
    n = len(gm)
    return tuple(sum((cf * d[k] for cf, d in zip(coef, duals, strict=True)), F(0))
                 for k in range(n))


def k_of(yc: tuple, states: tuple | None = None, key: tuple = BALANCED) -> F:
    """k_Y = 2 |y|^2 (R330 normalisation)."""
    y = y_vector(yc, states, key)
    return 2 * _dotg(y, y, c14._gm(key))


def levels(key: tuple = BALANCED) -> dict:
    """Kac-Moody level 2 / |alpha|^2 of every simple factor of g0 (long roots)."""
    gm = c14._gm(key)
    return {i: min(F(2) / _dotg(a, a, gm) for a in f["all"])
            for i, f in enumerate(c14.g0_structure(key)["factors"])}


def check_y_vector(states: tuple | None = None, key: tuple = BALANCED, n: int = 40) -> bool:
    """mu . y equals sum yc_k q_k(mu) on chiral weights, for the basis vectors yc = e_k."""
    vd = vacuum(states, key)
    nm = light_spectrum(states, key)["u1_basis"]
    gm = c14._gm(key)
    for k in range(nm.shape[1]):
        yc = tuple(int(i == k) for i in range(nm.shape[1]))
        y = y_vector(yc, states, key)
        for p, _, _ in c19.chiral_weights(key)[:n]:
            q = (sp.Matrix([list(rest(p, vd, key))]) * nm)[k]
            if _dotg(p, y, gm) != _q(q):
                return False
    return True


def _colour_classes(states, key) -> dict:
    """The su(3)_B-charged light fields that are su(2)_7 singlets and singlets of every other
    non-abelian factor, by (su(3)_B labels, charges): multiplicity."""
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    out: Counter = Counter()
    for lab, d, q, v in light_items(states, key):
        if d[jb] == 3 and math.prod(d) == 3:
            out[(lab[jb], q)] += v
    assert jw is not None
    return dict(out)


def quark_doublet(states: tuple | None = None, key: tuple = BALANCED) -> list:
    """The light fields charged under su(3)_B and su(2)_7: [(labels, charges, multiplicity)]."""
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    return [(lab, q, v) for lab, d, q, v in light_items(states, key) if d[jb] > 1 and d[jw] > 1]


def _min_k(sol: sp.Matrix, params, states, key) -> tuple:
    """Exact minimum of k_Y over the free parameters of an affine family of yc."""
    if not params:
        yc = tuple(_q(x) for x in sol)
        return k_of(yc, states, key), yc
    ts = list(params)
    # k is quadratic in ts: build it from evaluations (exact), then solve grad = 0
    yv = [sp.Rational(x) for x in y_vector(tuple(sol.subs({t: 0 for t in ts})), states, key)]
    cols = []
    for t in ts:
        v = sol.subs({u: int(u == t) for u in ts}) - sol.subs({u: 0 for u in ts})
        cols.append([sp.Rational(x) for x in y_vector(tuple(v), states, key)])
    gm = sp.Matrix(c14._gm(key))
    y0 = sp.Matrix(yv)
    b = sp.Matrix.hstack(*[sp.Matrix(c) for c in cols])
    lam = (b.T * gm * b).solve(-(b.T * gm * y0))
    yc = sol.subs({t: lam[i] for i, t in enumerate(ts)})
    yc = tuple(_q(x) for x in yc)
    return k_of(yc, states, key), yc


def hypercharge_search(states: tuple | None = None, key: tuple = BALANCED) -> list:
    """Y in the unbroken u(1)^n with Y(3bar, 2) = 1/6 (Q_L after 3 <-> 3bar of su(3)_B) and
    quark-singlet hypercharges for every light colour triplet that is a singlet of everything
    else: su(3)_B (1, 0) [the SM 3bar after the relabelling]: 1/3 (d^c) or -2/3 (u^c); (0, 1)
    [SM 3]: -1/3 or 2/3 (conjugates). Every sign pattern is tried; each solvable pattern gives an
    affine family, and k_Y is minimised over it exactly. Returns [(pattern, k_min, yc at the
    minimum, free directions)]."""
    qd = quark_doublet(states, key)
    vd = vacuum(states, key)
    jb = vd["unbroken"].index(SU3_B)
    target = [q for lab, q, _ in qd if lab[jb] == (0, 1)]
    assert len(target) == 1
    cls = sorted(_colour_classes(states, key))
    opts = {(1, 0): (F(1, 3), F(-2, 3)), (0, 1): (F(-1, 3), F(2, 3))}
    rows0, rhs0 = [list(target[0])], [F(1, 6)]
    out = []
    for pat in itertools.product(*[opts[lab] for lab, _ in cls]):
        m = sp.Matrix(rows0 + [list(q) for _, q in cls])
        b = sp.Matrix(rhs0 + list(pat))
        try:
            sol, par = m.gauss_jordan_solve(b)
        except ValueError:
            continue
        k, yc = _min_k(sol, list(par), states, key)
        free = [tuple(_q(x) for x in sol.subs({u: int(u == t) for u in par})
                      - sol.subs({u: 0 for u in par})) for t in par]
        out.append((pat, k, yc, free))
    out.sort(key=lambda r: r[1])
    return out


def charges_under(yc: tuple, states: tuple | None = None, key: tuple = BALANCED) -> list:
    """[(labels, dims, Y, multiplicity)] of the light fields for Y = sum yc_k q_k."""
    return [(lab, d, sum((a * b for a, b in zip(yc, q, strict=True)), F(0)), v)
            for lab, d, q, v in light_items(states, key)]


def sm_reading(yc: tuple, states: tuple | None = None, key: tuple = BALANCED) -> dict:
    """Classify the light fields under su(3)_B x su(2)_7 x Y (other factors as multiplicity):
    counts of SM-like classes and of exotics, electric charges Q = T3 + Y of every state."""
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    sm = {((0, 1), 2, F(1, 6)): "Q", ((1, 0), 1, F(-2, 3)): "u^c", ((1, 0), 1, F(1, 3)): "d^c",
          ((0, 0), 2, F(-1, 2)): "L/H_d", ((0, 0), 2, F(1, 2)): "H_u", ((0, 0), 1, F(1)): "e^c",
          ((0, 0), 1, F(0)): "N", ((0, 1), 1, F(2, 3)): "bar u^c", ((0, 1), 1, F(-1, 3)):
          "bar d^c", ((1, 0), 2, F(-1, 6)): "bar Q", ((0, 0), 1, F(-1)): "bar e^c"}
    cnt: Counter = Counter()
    qel: Counter = Counter()
    for lab, d, y, v in charges_under(yc, states, key):
        other = math.prod(x for k, x in enumerate(d) if k not in (jb, jw))
        name = sm.get((lab[jb], d[jw], y))
        tag = name if name else f"exotic {d[jb]}_{d[jw]} Y={y}"
        cnt[tag] += v * other
        for t3 in ([F(1, 2), F(-1, 2)] if d[jw] == 2 else [F(0)]):
            qel[(d[jb], t3 + y)] += v * other * d[jb]
    return {"classes": dict(cnt), "electric": dict(qel)}


def k_min_doublet_only(states: tuple | None = None, key: tuple = BALANCED) -> tuple:
    """The smallest k_Y of any Y in the unbroken u(1)^n with Y(3bar, 2) = 1/6 (no other
    condition): the absolute R330 bound for this quark doublet."""
    vd = vacuum(states, key)
    jb = vd["unbroken"].index(SU3_B)
    q = next(q for lab, q, _ in quark_doublet(states, key) if lab[jb] == (0, 1))
    sol, par = sp.Matrix([list(q)]).gauss_jordan_solve(sp.Matrix([F(1, 6)]))
    return _min_k(sol, list(par), states, key)


def best_leptons(yc: tuple, free: list, states: tuple | None = None,
                 key: tuple = BALANCED) -> tuple:
    """Along yc + t f (f the free directions, one at most), the value of t that gives the largest
    number of colourless su(2)_7 doublets with Y = +-1/2 (lepton / Higgs candidates); returns
    (t, number of such doublets, yc(t))."""
    if not free:
        return F(0), None, yc
    assert len(free) == 1
    f = free[0]
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    cand: Counter = Counter()
    for _lab, d, q, v in light_items(states, key):
        if d[jw] != 2 or d[jb] != 1:
            continue
        other = math.prod(d) // 2
        y0 = sum((a * b for a, b in zip(yc, q, strict=True)), F(0))
        df = sum((a * b for a, b in zip(f, q, strict=True)), F(0))
        if df == 0:
            continue
        for tgt in (F(1, 2), F(-1, 2)):
            cand[(tgt - y0) / df] += v * other
    t, n = max(cand.items(), key=lambda kv: (kv[1], -abs(kv[0])))
    return t, n, tuple(a + t * b for a, b in zip(yc, f, strict=True))


def quantisation(yc: tuple, states: tuple | None = None, key: tuple = BALANCED) -> dict:
    """Electric charges Q = T3(su(2)_7) + Y against the SM rule Q = 2 t / 3 mod 1, t the
    triality of su(3)_B after the relabelling (our (0, 1) = SM 3: t = q - p mod 3).
    Returns the number of states that obey it, that break it, and the broken classes."""
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    ok, bad = 0, Counter()
    for lab, d, y, v in charges_under(yc, states, key):
        p, q = lab[jb]
        t = (q - p) % 3
        n = v * math.prod(d) // d[jw]
        for t3 in ([F(1, 2), F(-1, 2)] if d[jw] == 2 else [F(0)]):
            qq = t3 + y - F(2 * t, 3)
            if qq.denominator == 1:
                ok += n
            else:
                bad[(d[jb], t3 + y)] += n
    return {"ok": ok, "bad": sum(bad.values()), "bad_classes": dict(bad)}


def best_quantisation(yc: tuple, free: list, states: tuple | None = None,
                      key: tuple = BALANCED, dmax: int = 12) -> tuple:
    """Along yc + t f (one free direction), t = a / b (b <= dmax, |t| <= 3) with the fewest
    states that break charge quantisation; ties broken by the smaller k_Y.
    Returns (t, bad states, k_Y, yc(t))."""
    best = None
    ts = {F(a, b) for b in range(1, dmax + 1) for a in range(-3 * b, 3 * b + 1)}
    f = free[0] if free else (0,) * len(yc)
    for t in sorted(ts, key=lambda x: (abs(x), x)):
        y = tuple(a + t * b for a, b in zip(yc, f, strict=True))
        nb = quantisation(y, states, key)["bad"]
        if best is None or nb < best[1]:
            best = (t, nb, y)
    t, nb, y = best
    return t, nb, k_of(y, states, key), y


# ---------------------------------------------------------- Part C: flipped 3-3-1 in R432


def flipped331_r432(with_t3: bool = False, states: tuple | None = None,
                    key: tuple = BALANCED) -> dict:
    """Flipped 3-3-1 (Fonseca-Hirsch, arXiv:1606.01109) with su(3)_B = SU(3)_L in the R432
    vacuum: X = x . (u(1)^n charges [, T3 of su(2)_7 if with_t3]) with one sextet X = -1/3, two
    triplets X = -2/3 and nine antitriplets X = +1/3, in both orientations of su(3)_B ('6' =
    (2, 0) or (0, 2) of our labels). States of su(2)_7 doublets are counted per component.
    Exact over Q, every choice of distinct charge classes."""
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    cls: Counter = Counter()
    for lab, d, q, v in light_items(states, key):
        if not any(lab[jb]):
            continue
        assert math.prod(d) == d[jb] * d[jw], "su(3)_B field charged under another factor"
        for t3 in ([F(1, 2), F(-1, 2)] if d[jw] == 2 else [F(0)]):
            vec = tuple(q) + ((t3,) if with_t3 else ())
            cls[(lab[jb], vec)] += v
    out = []
    for six_lab in ((2, 0), (0, 2)):
        tri_lab = (1, 0) if six_lab == (2, 0) else (0, 1)
        anti_lab = (tri_lab[1], tri_lab[0])
        sixes = [k for k in cls if k[0] == six_lab]
        tris = [k for k in cls if k[0] == tri_lab]
        antis = [k for k in cls if k[0] == anti_lab]
        for s6 in sixes:
            for nt in range(1, 3):
                for tset in itertools.combinations(tris, nt):
                    if sum(cls[k] for k in tset) < 2:
                        continue
                    for na in range(1, len(antis) + 1):
                        for aset in itertools.combinations(antis, na):
                            if sum(cls[k] for k in aset) < 9:
                                continue
                            rows = [list(s6[1])] + [list(k[1]) for k in tset + aset]
                            rhs = [F(-1, 3)] + [F(-2, 3)] * nt + [F(1, 3)] * na
                            try:
                                sol, par = sp.Matrix(rows).gauss_jordan_solve(sp.Matrix(rhs))
                            except ValueError:
                                continue
                            out.append({"six": six_lab, "triplets": tset, "antitriplets": aset,
                                        "free": par.shape[0]})
    counts = Counter()
    for (lab, _), v in cls.items():
        counts[lab] += v
    return {"classes": len(cls), "counts": dict(counts), "solutions": out}


def sm_net(yc: tuple, states: tuple | None = None, key: tuple = BALANCED) -> dict:
    """Net chiral content under su(3)_B x su(2)_7 x Y only (every other factor as multiplicity):
    N(R) - N(Rbar) for each (su(3)_B labels, su(2)_7 dim, Y), positive entries only, and the
    su(3)_B and su(2)_7 x Y anomaly sums of the net content (all must vanish)."""
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    tot: Counter = Counter()
    for lab, d, y, v in charges_under(yc, states, key):
        tot[(lab[jb], d[jw], y)] += v * math.prod(d) // (d[jb] * d[jw])
    net: Counter = Counter()
    for (lb, w, y), m in tot.items():
        net[(lb, w, y)] += m
        net[((lb[1], lb[0]), w, -y)] -= m
    net = Counter({k: v for k, v in net.items() if v > 0 and (any(k[0]) or k[2])})
    dim3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (2, 0): 6, (0, 2): 6, (1, 1): 8}
    a3 = sum(m * w * su3_anomaly(lb, SU3_B, key) for (lb, w, y), m in net.items())
    y3 = sum(m * w * dim3[lb] * y**3 for (lb, w, y), m in net.items())
    y_grav = sum(m * w * dim3[lb] * y for (lb, w, y), m in net.items())
    return {"net": dict(net), "su3_cubic": a3, "Y_cubic": y3, "Y_gravity": y_grav}


def yukawas(yc: tuple, states: tuple | None = None, key: tuple = BALANCED) -> Counter:
    """Quark Yukawa couplings Q X H prod phi^a of the (3bar, 2) allowed by the R389 rules (gauge
    invariance with the vevs, Z6, H-momentum if cubic): X an su(3)_B (1, 0) field and H a
    colourless su(2)_7 doublet, both singlets of every other non-abelian factor. Counted by
    (Y(X), Y(H), degree)."""
    vd = vacuum(states, key)
    jb, jw = vd["unbroken"].index(SU3_B), vd["unbroken"].index(SU2_7)
    nm = light_spectrum(states, key)["u1_basis"]
    vr = [(rest(p, vd, key), t, rb) for p, t, rb in vd["vevs"]]
    vmat = sp.Matrix([list(r) for r, _, _ in vr]).T

    def y_of(f):
        q = sp.Matrix([list(f[1])]) * nm
        return sum((a * _q(b) for a, b in zip(yc, q, strict=True)), F(0))

    light = light_spectrum(states, key)["light"]
    fl = [f for f in set(fields(states, key)) if f not in eaten(states, key)
          and (f[0], tuple(sp.Matrix([list(f[1])]) * nm)) in light]
    qs = [f for f in fl if f[0][jb] == (0, 1) and f[0][jw] == (1,)]
    xs = [f for f in fl if f[0][jb] == (1, 0) and math.prod(dims(f[0], vd, key)) == 3]
    hs = [f for f in fl if f[0][jw] == (1,) and math.prod(dims(f[0], vd, key)) == 2]
    out: Counter = Counter()
    for qf in qs:
        for x in xs:
            for h in hs:
                tot = [a + b + cc for a, b, cc in zip(qf[1], x[1], h[1], strict=True)]
                try:
                    sol = vmat.gauss_jordan_solve(sp.Matrix([-v for v in tot]))[0]
                except ValueError:
                    continue
                if not all(a.is_integer and a >= 0 for a in sol):
                    continue
                a = [int(v) for v in sol]
                if (qf[2] + x[2] + h[2] + sum(ai * t for ai, (_, t, _) in
                                              zip(a, vr, strict=True))) % 6:
                    continue
                if sum(a) == 0 and [qf[3][i] + x[3][i] + h[3][i] for i in range(3)] != [1] * 3:
                    continue
                out[(y_of(x), y_of(h), 3 + sum(a))] += 1
    return out
