"""Supersymmetric models left by a pure gauge shift of order 2, after the fall of R6045.

R6085: in the seven transposition orbits every order-2 shift that commutes with theta is a gauge
shift e(p.delta), 2 delta in I. Dividing by it WITHOUT (-1)^F keeps N = 1. The quotient is the
Z6-II orbifold of the even unimodular neighbour Gamma_delta = Gamma_0 + (Gamma_0 + n),
Gamma_0 = {p in Gamma: p.delta integer}, and the torsion s = +-1 is the choice of shift h or h + c.

Index. X(q) = number of left-handed fermions of charge q minus those of charge -q. In the sectors
theta^a, e(p.delta) splits X into the part A[s] kept by the supersymmetric quotient and the rest,
kept by (-1)^F e(p.delta). In the sectors theta^a e(delta) both quotients keep the same charges,
B[s], with opposite helicity. Hence, for every charge and either torsion,
    X_susy[s] = A[s] + B[s],   X_nosusy[s] = X_0 - A[s] - B[s] = X_0 - X_susy[s],
X_0 the original orbit: families without supersymmetry = 3 - families of the supersymmetric twin.
`identity` tests it charge by charge. No translation is involved, so it replaces the formula of
R6045. With a half period (delta in I*) theta and theta e(delta) are exchanged: X_susy is even.

`Susy`     the Hamiltonian enumeration of verify_610_hamiltonian.py without the spacetime sign.
`Neighbour` the same model in the other description: orbifold of Gamma_delta by theta alone, with
           the modular engine front_a3 (supersymmetries, closure, tachyons, spectrum).
`dimension` dim (Gamma_delta/2 Gamma_delta)^theta and det of the theta-fixed lattice: 16 and 768
           mean that Gamma_delta has a true half period, 14 and 3072 that it has none.
`Wilson`   no shift at all: the orbit itself moved along the torus moduli of plane 3.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_susy_shifts.py [OPTION]
     no option: the stored models. --scan ORB5 OUT (35 min, goes on if interrupted)
     --save ORB0 ORB5 OUT (both models with the two methods), --identity ORB0 ORB5, --hidden ORB5
(ORB = pickle with orb, gi, factors, as in e6_no_susy_orbits.setup)
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import e6_charge_rule as cr
import e6_no_susy_orbits as eo
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from e6_order_two_shifts import fixed_dimension

from strings4d import front_a3 as fa


class Susy(vh.Model):
    """h = s^a e(p.delta - al delta^2/2): no shift of the right H-momentum, no (-1)^F."""

    def right(self, a, al, top):
        return super().right(a, 0, top)

    def states(self, a, al, below=False):
        # The parent subtracts e(r.W) and al (delta^2 - W^2)/2. W = 0 removes the first; the ip of
        # delta with itself is raised by W^2 = 1 to remove the second.
        keep, vh.W = vh.W, np.zeros(4)
        self._shift = True
        try:
            return super().states(a, al, below)
        finally:
            vh.W, self._shift = keep, False

    _shift = False

    def ip(self, x, y):
        extra = 1 if self._shift and x is self.delta and y is self.delta else 0
        return super().ip(x, y) + extra


class Start(cr.Start):
    """Same bookkeeping as e6_charge_rule.Start, supersymmetric model."""

    def compute(self, rep, s):
        """(fermions, scalars, vectors by charge, {(a, al): fermions}) of one shift."""
        if self.model is None:
            self.model = Susy(self.orb, rep, s)
        m = self.model
        m.s, m.delta, m.seen = s, np.array(rep, float) / 2 @ m.ib, Counter()
        ferm, scal, vec, part = Counter(), Counter(), Counter(), {}
        for a, al in itertools.product(range(4), (0, 1)):
            part[a, al] = Counter()
            for (q, r), n in m.states(a, al).items():
                r0 = -r[0]
                q = tuple(map(int, q))
                if r0 == 0:
                    scal[q] += n
                    if a in (1, 2):
                        scal[tuple(-x for x in q)] += n
                elif r0 == 6:
                    vec[q] += n
                elif abs(r0) == 3 and (a in (1, 2) or r0 > 0):
                    k = tuple(x * (1 if r0 > 0 else -1) for x in q)
                    ferm[k] += n
                    part[a, al][k] += n
        return ferm, scal, vec, part

    def index(self, part, rule):
        """{(a, al): families} from the net number of quark doublets Q in each sector."""
        out = {}
        for k, f in part.items():
            spec = self.content(f, rule)[0] if f else {}
            out[k] = {n: spec.get(x, 0) - spec.get((x[1], x[0], x[2], -x[3]), 0) for n, x in (
                ("Q", (1, 0, 1, 1)), ("u", (0, 1, 0, -4)), ("d", (0, 1, 0, 2)),
                ("L", (0, 0, 1, -3)), ("e", (0, 0, 0, 6)))}
        return out


# ------------------------------------------------------------------ the neighbour lattice

def neighbour(orb, rep):
    """(basis of Gamma_delta in the basis of Gamma, action of theta on it)."""
    g = orb.gram_l - orb.gram_r
    one = sp.eye(28)
    delta = sp.Matrix([[sp.Rational(int(x), 2) for x in rep]]) * orb.I.basis
    odd = [int(2 * x) % 2 for x in delta * g]
    j = odd.index(1)
    zero = sp.Matrix([2 * one.row(j) if i == j else one.row(i) - odd[i] * one.row(j)
                      for i in range(28)])
    norm = (delta * g * delta.T)[0]
    n = delta if norm % 2 == 0 else delta + one.row(j)       # the class of even norm
    if (n * g * n.T)[0] % 2:
        n = delta + next(one.row(i) for i in range(28) if odd[i] and (
            (delta + one.row(i)) * g * (delta + one.row(i)).T)[0] % 2 == 0)
    h, _, r = _rows(sp.Matrix.vstack(zero, n))
    p = h[:r, :]
    gram = p * g * p.T
    assert gram.det() == 1 and all(x.is_integer for x in gram)
    assert all(gram[i, i] % 2 == 0 for i in range(28))
    act = p * orb.A * p.inv()
    assert all(x.is_integer for x in act)
    return p, act, delta, one.row(j)


def _rows(m):
    den = sp.ilcm(*(sp.Rational(x).q for x in m))
    h, u, r = fa._int_row_reduce((den * m).tolist())
    return sp.Matrix(h) / den, u, r


def invariants(orb, rep):
    p, act, *_ = neighbour(orb, rep)
    return fixed_dimension(np.array(act.tolist(), int))


def compare(new, conv, spectrum):
    """Spectrum of the modular engine front_a3 for `new` against {6 q: number} counters.

    conv sends the charges of `new` to the basis of I of the orbit."""
    f, s, v = spectrum
    states = fa.spectrum(new)
    g, sc, ve = Counter(), Counter(), Counter()

    def six(q):
        x = 6 * conv @ np.array([float(t) for t in q])
        assert np.abs(x - np.round(x)).max() < 1e-6
        return tuple(np.round(x).astype(int).tolist())
    for st in states.values():
        for (q, r, _), n in st.items():
            if r[0] == 0:
                sc[six(q)] += n
            elif abs(r[0]) == 1:
                ve[six(q)] += n
    for q, n in fa.weyl_fermions(states).items():
        g[six(q)] += n
    pairs = list(itertools.product(range(6), repeat=2))
    return {"closure of the 36 pairs": float(new.closure_defect(pairs)),
            "supersymmetries": fa.supersymmetries(new, states), "tachyons": fa.tachyons(new),
            "Weyl fermions": g.total(), "scalars": sc.total(), "vectors, 2 helicities":
            ve.total(), "same fermions": g == f, "same up to the global helicity":
            Counter({tuple(-x for x in q): n for q, n in g.items()}) == f,
            "same scalars": sc == s,
            "same charged vectors": all(ve[q] == 2 * n for q, n in v.items() if any(q))}


def neighbour_model(orb, rep):
    """The two torsions of the quotient as orbifolds of Gamma_delta by theta alone.

    odd = vector of Gamma with odd.delta = 1/2 mod 1: e(p.odd) = 1 on Gamma_0 and -1 on the sector
    delta. Its projection c on I gives the shift h + c of the other torsion."""
    p, act, _, odd = neighbour(orb, rep)
    c = odd * sum((orb.A**k for k in range(6)), sp.zeros(28)) / 6
    h = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in orb.h]])
    return p, [fa.Orbifold(6, p * orb.gram_l * p.T, p * orb.gram_r * p.T, act,
                           list(x * p.inv()), orb.phiL, orb.phiR, orb.v) for x in (h, h + c)]


def check(path, rep, s, index=0):
    """Both descriptions of one shift; exact charges."""
    st = Start(path)
    rep = np.array(rep)
    d = rep % 2
    f, sc, v, part = st.compute(rep, s)
    rules = [r for r in st.rules(d) if broken(st, r[2], d)
             and cr.families(st.content(f, r)[0]) == 3 and st.content(f, r)[1] == 0]
    rule = rules[index]
    print("fermions, scalars, vectors", f.total(), sc.total(), v.total(), "rules", len(rules),
          "colour, weak", rule[1:3], "half period",
          invariants(st.orb, rep) == 16, "delta^2", rep @ st.g @ rep / 4)
    print("unbroken roots per factor", [sum(eo.even(x, d) for x in y) for y in st.roots])
    ex = exact(st, rule, f, sc, v)
    ex["F.delta"] = Fraction(int(round(rule[0] @ st.g @ rep)), 2)
    print({k: str(x) for k, x in ex.items()})
    ferm, scal = st.content(f, rule), st.content(sc, rule)
    print("families", cr.families(ferm[0]), ferm, "\nscalars", scal)
    print("index by sector", {k: x for k, x in st.index(part, rule).items() if any(x.values())},
          flush=True)
    p, models = neighbour_model(st.orb, rep)
    form = st.orb.gram_l - st.orb.gram_r
    res = []
    for w, new in enumerate(models):
        b = new.I.basis * p
        conv = np.array((st.orb.I.basis * form * b.T * (b * form * b.T).inv()).tolist(), float)
        res.append(compare(new, conv, (f, sc, v)))
        print("neighbour lattice, shift h" + " + c" * w, "det I", new.lats[1].det, res[-1],
              flush=True)
    return {"orbit": 5, "rep": rep.tolist(), "s": s, "exact": {k: str(x) for k, x in ex.items()},
            "engine": [{k: str(x) for k, x in y.items()} for y in res],
            "content": [[*k, n] for k, n in ferm[0].items()],
            "scalar content": [[*k, n] for k, n in scal[0].items()],
            "fermions": [[n, *q] for q, n in sorted(f.items())],
            "scalars": [[n, *q] for q, n in sorted(sc.items())]}


# ------------------------------------------------------------------ enumeration by structure

def representatives(st):
    """{class: (index, half period?, rules)}; a half period exists iff delta is in I*."""
    g, first = np.round(st.g).astype(int), {}
    for i, c in enumerate(st.label):
        first.setdefault(int(c), i)
    return {c: (i, not (g @ st.d[i] % 2).any(), st.rules(st.d[i])) for c, i in first.items()}


def broken(st, w, d):
    """True if delta leaves only an SU(2) of the factor w (level 2 SU(3))."""
    return sum(eo.even(x, d) for x in st.roots[w]) == 2


def scan(path, out):
    """Orbit 5 complete: the shifts with an F vector and without half period (168 classes).

    With a half period the index is 2 A[s], even: nothing to compute."""
    st = Start(path)
    reps = representatives(st)
    res = pickle.loads(Path(out).read_bytes()) if Path(out).exists() else {}
    print("classes (half period, F rule):", Counter((x[1], bool(x[2])) for x in reps.values()))
    for c, (i, half, rules) in sorted(reps.items()):
        if half or not rules:
            continue
        for s in (1, -1):
            if (c, s) in res:                                       # an interrupted run goes on
                continue
            t = time.time()
            ferm, scal, vec, part = st.compute(st.rep[i], s)
            q = np.array(list(ferm), float) / 6
            assert eo.anomaly(q, np.array(list(ferm.values())), st.gi)[1] < 1e-6
            found, seen = {}, set()
            for rule in rules:
                spec, tr = st.content(ferm, rule)
                n = cr.families(spec) if tr == 0 else 0
                key = rule[1], rule[2], broken(st, rule[2], st.d[i]), n
                if key not in seen:
                    seen.add(key)
                    found[key] = (rule, spec, st.index(part, rule) if n else None)
            res[c, s] = {"d": st.d[i].tolist(), "rep": st.rep[i].tolist(), "found": found,
                         "fermions": ferm, "scalars": scal, "vectors": vec}
            print(c, s, "fermions", sum(ferm.values()), "scalars", sum(scal.values()), "vectors",
                  sum(vec.values()), "(colour, weak, weak SU(2) alone, families)", sorted(found),
                  f"{time.time() - t:.0f} s", flush=True)
        Path(out).write_bytes(pickle.dumps(res))


# ------------------------------------------------------------------ Wilson lines without any shift

def rational(x, den=720):
    return sp.Matrix([[sp.Rational(Fraction(float(a)).limit_denominator(den)) for a in r]
                      for r in np.atleast_2d(x)])


def independent(m):
    return sp.Matrix.vstack(*[m.row(i) for i in m.T.rref()[1]])


class Wilson:
    """The supersymmetric orbit itself, moved along the 16 torus moduli of plane 3.

    A root b of a level-2 SU(3) is (p) + (theta p) with p^2 = 2 and a part x_b of norm 1 in the
    space where theta = -1. A move of the right plane that is not orthogonal to x_b gives mass to
    that gauge boson. `plane` keeps the roots of colour and one weak root and moves the rest."""

    def __init__(self, path, rule):
        self.st = st = Start(path)
        self.orb, self.rule = st.orb, rule
        self.m = st.model = Susy(st.orb, [0] * 14, 1)
        self.m.seen = Counter()
        o, one = st.orb, sp.eye(28)
        self.form = o.gram_l - o.gram_r
        self.neg = sum(((-1) ** k * o.A**k for k in range(6)), sp.zeros(28)) / 6
        p, l2, _ = self.m.momenta(0, 0, 2., 0.)
        p = p[abs(l2 - 2) < 1e-6]
        q = np.round(p @ self.m.g @ self.m.ib.T)
        need = [*st.simple[rule[1]], rule[3]]
        self.x = rational([p[(q == np.round(r)).all(1)][0] for r in need]) * self.neg
        self.w0 = independent(self.neg * -o.gram_r * self.form.inv())
        assert (self.w0.rows, one.rows) == (2, 28)
        assert not any(self.w0 * self.form * self.x.T)
        n = independent(self.neg)
        c = n * self.form * sp.Matrix.vstack(self.x, self.w0).T
        d = sp.Matrix.hstack(*c.T.nullspace()).T * n
        self.free = sp.Matrix.vstack(*[d.row(i) * sp.ilcm(*[x.q for x in d.row(i)])
                                       for i in range(d.rows)])

    def plane(self, coef, den):
        return self.w0 + sp.Matrix(coef) * self.free / den

    def right(self, w):
        neg = -(w * self.form * w.T)
        assert neg.is_positive_definite
        return (self.orb.gram_r - self.neg * self.orb.gram_r * self.neg.T
                + self.form * w.T * neg.inv() * w * self.form)

    def spectrum(self, w=None):
        """(fermions, real scalars, vectors) with 6 x charges."""
        gr = self.orb.gram_r if w is None else self.right(w)
        self.m.gr = np.array(gr.tolist(), float)
        self.m.gl = np.array((self.form + gr).tolist(), float)
        f, s, v = Counter(), Counter(), Counter()
        for a in range(4):
            for (q, r), n in self.m.states(a, 0).items():
                q, r0 = tuple(map(int, q)), -r[0]
                if r0 == 0:
                    s[q] += n
                    if a in (1, 2):
                        s[tuple(-x for x in q)] += n
                elif r0 == 6:
                    v[q] += n
                elif abs(r0) == 3 and (a in (1, 2) or r0 > 0):
                    f[tuple(x * (1 if r0 > 0 else -1) for x in q)] += n
        return f, s, v

    def engine(self, w, spectrum):
        """The same point with the modular engine: every number must agree."""
        gr, o = self.right(w), self.orb
        new = fa.Orbifold(6, self.form + gr, gr, o.A, o.h, o.phiL, o.phiR, o.v)
        assert new.I.basis == o.I.basis
        return compare(new, np.eye(14), spectrum)


def exact(st, rule, f, s, v):
    """Charges, levels, anomalies with fractions."""
    n = 14
    gi = [[Fraction(float(x)).limit_denominator(720) for x in r] for r in st.gi]
    g = [[int(round(x)) for x in r] for r in st.g.tolist()]
    big, c, _, root = rule
    root = [int(round(x)) for x in root]
    big = [int(round(x)) for x in big]
    y6 = np.round(6 * (np.array(big) - st.colour_part(rule[0], c) - st.gi @ rule[3])).astype(int)
    assert np.abs(y6 - 6 * (rule[0] - st.colour_part(rule[0], c) - st.gi @ rule[3])).max() < 1e-6

    def ip(a, b, m):
        return sum(a[i] * m[i][j] * b[j] for i in range(n) for j in range(n) if a[i] and b[j])
    out = {"F": big, "6Y": y6.tolist(), "F^2": ip(big, big, g),
           "k_Y": Fraction(2 * ip(y6.tolist(), y6.tolist(), g), 36),
           "F.h_theta": sum(ip([int(k == i) for k in range(n)], big, g) * x for i, x in
                            enumerate(st.orb.I.coords(st.orb.h))),
           "Y orthogonal to the roots": all(sum(a * b for a, b in zip(q, y6.tolist(), strict=True))
                                            == 0 for q in v),
           "weak root norm": ip(root, root, gi),
           "p.F integer for fermions, scalars": [sum(m for q, m in x.items() if sum(
               a * b for a, b in zip(q, big, strict=True)) % 6) for x in (f, s)]}
    q = np.array(list(f), dtype=np.int64)
    m = np.array(list(f.values()), dtype=np.int64)
    lin, gm = m @ q, np.array(g)
    cub = np.einsum("n,ni,nj,nk->ijk", m, q, q, q)
    u = np.einsum("i,jk->ijk", lin, gm)
    out["Green-Schwarz exact"] = bool(
        (12 * cub == 36 * (u + u.transpose(1, 0, 2) + u.transpose(1, 2, 0))).all())
    out["6 Tr q"] = lin.tolist()
    out["Tr 6Y, Tr (6Y)^3"] = [int(m @ (q @ y6)), int(m @ (q @ y6) ** 3)]
    return out


def wilson(path, coef, den):
    st = Start(path)
    w = Wilson(path, next(r for r in st.rules(None) if (r[1], r[2]) == (0, 1)))
    f0 = w.spectrum()[0]
    # among the rules with three families at the rational point take the first of (colour, weak)
    rule = next(r for r in st.rules(None) if cr.families(st.content(f0, r)[0]) == 3)
    w = Wilson(path, rule)
    plane = w.plane(coef, den)
    spec = f, s, v = w.spectrum(plane)
    print("fermions, scalars, vectors", f.total(), s.total(), v.total())
    print("roots", sum(n for q, n in v.items() if any(q)))
    ex = exact(st, rule, *spec)
    print({k: str(x) for k, x in ex.items()})
    ferm, scal = st.content(f, rule), st.content(s, rule)
    print("families", cr.families(ferm[0]), "fermions", ferm, "\nscalars", scal, flush=True)
    chk = w.engine(plane, spec)
    print(chk, flush=True)
    return {"orbit": 0, "plane": [[str(x) for x in r] for r in plane.tolist()],
            "exact": {k: str(x) for k, x in ex.items()},
            "engine": {k: str(x) for k, x in chk.items()},
            "content": [[*k, n] for k, n in ferm[0].items()],
            "scalar content": [[*k, n] for k, n in scal[0].items()],
            "fermions": [[n, *q] for q, n in sorted(f.items())],
            "scalars": [[n, *q] for q, n in sorted(s.items())]}


def identity(paths):
    """Largest violation of X_nosusy = X_0 - X_susy over the charges, for several shifts."""
    def index(f):
        out = Counter(f)
        for q, n in f.items():
            out[tuple(-x for x in q)] -= n
        return out
    for path, shifts in zip(paths, IDENTITY, strict=True):
        st, plain = Start(path), cr.Start(path)
        x0 = index(Wilson(path, st.rules(None)[0]).spectrum()[0])
        for name, rep in shifts.items():
            for s in (1, -1):
                a = index(st.compute(np.array(rep), s)[0])
                f, m = Counter(), plain.model or vh.Model(plain.orb, rep, s)
                plain.model = m
                m.s, m.delta, m.seen = s, np.array(rep, float) / 2 @ m.ib, Counter()
                for k in itertools.product(range(4), (0, 1)):
                    for (q, r), n in m.states(*k).items():
                        if abs(r[0]) == 3 and (k[0] in (1, 2) or r[0] < 0):
                            f[tuple(int(x) * (1 if r[0] < 0 else -1) for x in q)] += n
                b = index(f)
                print(name, "torsion", s, "violation", max(
                    abs(b[q] + a[q] - x0[q]) for q in {*a, *b, *x0}), "net charges", sum(
                        1 for q in x0 if x0[q]), sum(1 for q in a if a[q]),
                    sum(1 for q in b if b[q]), flush=True)


IDENTITY = ({"2532": (3, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0)},
            {"610": vh.D610, "three families": (-2, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1)})


def hidden(path, cases):
    """b = 3 C2 - T(chiral) of every simple factor; {name: (d or None, s)}; T counts gauginos."""
    st = Start(path)
    for name, (d, s) in cases.items():
        f = st.compute(np.array(d), s)[0] if d else Wilson(path, st.rules(None)[0]).spectrum()[0]
        x, row = np.zeros(14) if d is None else np.array(d) % 2, []
        for r in st.roots:
            un = [y for y in r if eo.even(y, x)]
            if un:
                c2, y = 3 if len(un) == 6 else 2, un[0]
                t = sum(Fraction(n * round(float(2 * (np.array(q) / 6) @ st.gi @ y
                                                 / (y @ st.gi @ y))) ** 2, 4) for q, n in f.items())
                row.append(f"SU({c2}) level {2 / (y @ st.gi @ y):.0f}: b = {4 * c2 - t}")
        print(name, row, flush=True)


COEF, DEN = [[1, 2, -1, 0, 1], [0, 1, 1, -2, 1]], 24
DATA = Path(__file__).resolve().parents[1] / "data" / "e6_susy_shifts.json"

def tally(path):
    """The complete enumeration of orbit 5 in numbers: [spectrum, number of classes, one shift]."""
    res, out = pickle.loads(Path(path).read_bytes()), {}
    for (c, s), x in res.items():
        for (_, _, alone, n), (_, spec, _) in x["found"].items():
            if alone and n == 3:
                k = tuple(x[y].total() for y in ("fermions", "scalars", "vectors"))
                content = [[*a, b] for a, b in spec.items()]
                out.setdefault(k, [set(), x["rep"], s, content])[0].add(c)
    count = Counter((y[2], y[3]) for x in res.values() for y in x["found"])
    print("cases", len(res), "(weak SU(2) alone, families):", sorted(count.items()))
    return [[list(k), len(v[0]), *v[1:]] for k, v in out.items()]


THREE = (-2, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1)


def report():
    raw = json.loads(DATA.read_text())
    for name, x in raw.items():
        print(name, x if name == "orbit 5" else {k: x[k] for k in x if k not in (
            "fermions", "scalars")})


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        report()
    elif args[0] == "--scan":
        scan(*args[1:])
    elif args[0] == "--identity":
        identity(args[1:])
    elif args[0] == "--hidden":
        hidden(args[1], {"orbit 5": (None, 1), "parent of 610, h": (vh.D610, 1),
                         "parent of 610, h + c": (vh.D610, -1), "three families": (THREE, -1)})
    elif args[0] == "--save":
        DATA.write_text(json.dumps({
            "orbit 5": tally(args[3]), "gauge shift": check(args[2], THREE, -1),
            "Wilson line": wilson(args[1], COEF, DEN)}, separators=(",", ":")) + "\n")
