"""Cubic couplings of the twisted scalars of model E (orbit 0, 2 delta = 00100001110110, s = -1).

Notation of verify_frozen_hamiltonian.py: u = theta h rotates only right-movers, sigma = -1 on the 8
left directions N = E8(2). The lattice {p : p_L = 0} is R = D4 + A2 and u acts on it as the Coxeter
element, so the right-moving internal theory is SO(8)_1 x SU(3)_1 and u is conjugate to the shift
rho/6 + rho/3. Three-point functions of twist fields are then those of exponentials.

Left   (sigma, sigma, 1): <T| V_p |T> = 2^(-p^2), p = p_N, times sqrt 2 for (|p> +- |-p>)/sqrt 2.
       The twisted module of V_N is one-dimensional for every glue class: no zero.
Right  (1, u^k, u^-k): |<T'| V_p |T>| = n^(-p^2/2) prod_k |1 - z^k|^((u^k p).p / 2) per unit vector.
       (u, u^2, u^-3): momenta p' in the frame of the shift.
Pictures: the vertex of h or theta^2 h (p_R != 0) in the picture 0 is p_R.psi e^(i p_R X).
       A complex psi has unit norm: factor |p_R^(plane)| / sqrt 2.
The potential is V_3 = (4/alpha') sum lambda phi_1 phi_2 phi_3 + c.c. in the units of R6060.

`frame`      explicit so(8): overlaps between the two frames, against the closed formula.
`right_rules` every combination allowed by the u eigenvalue has a non-zero coupling (table).
`couplings`  |lambda| for every triple allowed by `rule_count`.
`standard_model` gauge symmetry broken by the fields of the non-zero terms.
`bounce`     decay of the origin if one loop gave every scalar the mass^2 c g^2 M_s^2/(16 pi^2).

`invariants` known answer: model B is model 945, whose couplings with the torus moduli are exact.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts \\
python .../e6_model_e_cubic.py ORB0.pkl [--check ORB5.pkl]
"""

import argparse
import itertools
import json
import pickle
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import e6_no_susy as ns
import numpy as np
import verify_610_hamiltonian as vh
from e6_frozen_cubic import Currents, keeps_susy, rule_count, standard
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from verify_610_hamiltonian import e
from verify_frozen_hamiltonian import DATA, FrozenModel, null, num

RHO = np.array([3, 2, 1, 0])                                  # D4; the shift of u is RHO / 6
ROOTS = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=4) if np.abs(v).sum() == 2]
CLASS = {"0": (0, 0, 0, 0), "V": (1, 0, 0, 0), "S": (.5,) * 4, "C": (.5, .5, .5, -.5)}


def coset(name, box=3):
    base = np.array(CLASS[name])
    return [base + n for n in itertools.product(range(-box, box + 1), repeat=4) if sum(n) % 2 == 0]


def add(a, b):
    """Class of the sum."""
    x = np.array(CLASS[a]) + CLASS[b]
    return next(k for k, v in CLASS.items() if abs((x - v) % 1).max() < 1e-9
                and round((x - v).sum()) % 2 == 0)


def ground(k, name, norm):
    """Momenta p' of the sector u^k with p'^2 = norm."""
    return [p for p in (c + k * RHO / 6 for c in coset(name)) if abs(p @ p - norm) < 1e-9]


def phase(p):
    """u eigenvalue, in turns (up to a constant per sector)."""
    return float(p @ RHO / 6) % 1


def same(x):
    return abs((x + .5) % 1 - .5) < 1e-9


# ----------------------------------------------------------------- explicit so(8)
def frame():
    """|overlap|^2 of the weight vectors +-eps_i of the original torus with those of the frame
    where u = exp(2 pi i RHO/6), per u eigenvalue; and the closed formula."""
    u = np.zeros((8, 8))                                      # i = eps_i, i + 4 = -eps_i
    for a, b, s in ((0, 1, 1), (1, 2, 1), (2, 0, -1), (3, 3, -1)):
        u[b + (4 if s < 0 else 0), a] = u[b + (0 if s < 0 else 4), a + 4] = 1
    metric = np.roll(np.eye(8), 4, axis=0)
    assert (u.T @ metric @ u == metric).all()
    out = {}
    for start, n in ((0, 6), (3, 2)):
        for k in range(6):
            pr = sum(np.exp(-2j * np.pi * k * j / 6) * np.linalg.matrix_power(u, j)
                     for j in range(6)) / 6
            out[n, k] = float(np.real(pr[start, start]))      # |P_k p|^2
    # eigenvalue 3 (and 0): two frame weights +-eps'_1 span the space; both are null vectors
    pr = sum((-1) ** j * np.linalg.matrix_power(u, j) for j in range(6)) / 6
    val, vec = np.linalg.eigh(pr)
    v = vec[:, val > .5]
    q = v.T @ metric @ v                                      # quadratic form on the plane
    w, r = np.linalg.eigh(q)
    w = np.sqrt(w.astype(complex))
    lines = [v @ (r[:, 0] / w[0] + s * r[:, 1] / w[1]) for s in (1j, -1j)]
    lines = [x / np.linalg.norm(x) for x in lines]
    assert all(abs(x @ metric @ x) < 1e-12 for x in lines)
    degenerate = {n: [float(abs(x[i]) ** 2) for x in lines] for i, n in ((0, 6), (3, 2))}

    def closed(p, step, n):
        rot, c = np.eye(8)[:, p], n ** -.5
        for k in range(1, n):
            y = np.linalg.matrix_power(u, step * k) @ rot
            c *= abs(1 - np.exp(2j * np.pi * k / n)) ** ((y[p % 8] - y[(p + 4) % 8]) / 2)
        return float(c**2)
    return {"|P_k p|^2": out, "|<eps'_1|p>|^2": degenerate,
            "formula u": {6: closed(0, 1, 6), 2: closed(3, 1, 6)},
            "formula u^3 (norm of a row)": {6: closed(0, 3, 2), 2: closed(3, 3, 2)}}


def right_rules():
    """(couplings allowed by the u eigenvalue, those that are non-zero) for the three kinds."""
    count = {}
    grade = {1: [a for a in ROOTS if (a @ RHO) % 6 in (1, 5)],
             3: [a for a in ROOTS if (a @ RHO) % 6 == 3]}
    # u^k, class, norm of the massless ground states
    for name, k, norm in (("(1, u, u^-1)", 1, 14 / 36), ("(1, u^3, u^-3)", 3, .5)):
        ok = [0, 0]
        for a, x in itertools.product(CLASS, "VSC"):
            wts = [w for w in coset(x) if abs(w @ w - 1) < 1e-9]
            for p, q in itertools.product(ground(k, a, norm), ground(k, add(a, x), norm)):
                need = phase(q) - phase(p)
                if any(same(phase(w) - need) for w in wts):
                    ok[0] += 1
                    ok[1] += any(abs(w - (q - p)).max() < 1e-9 for w in wts)
        count[name] = tuple(ok)
    ok = defaultdict(lambda: [0, 0])
    for a, x in itertools.product(CLASS, "VSC"):
        for p, s in itertools.product(ground(1, a, 14 / 36), ground(2, x, 5 / 9)):
            for q in ground(3, add(a, x), .5):
                miss = q - p - s
                for t in (1, 3):
                    for sign in ((1, -1) if t == 1 else (1,)):
                        if same(phase(q) - phase(p) - phase(s) - sign * t / 6):
                            ok[t, sign][0] += 1
                            ok[t, sign][1] += any(abs(miss - g).max() < 1e-9 for g in grade[t])
    count["(u, u^2, u^-3)"] = {k: tuple(v) for k, v in ok.items()}
    return count


# ----------------------------------------------------------------- the model
class Cubic:
    def __init__(self, orb, model, gi):
        self.m = m = FrozenModel(orb, [int(x) for x in model["d"]], model["s"])
        self.gi, self.model = gi, model
        self.st, _ = m.run()
        self.cur = Currents(m, gi)
        r = null(orb.gram_l)
        self.r, gr = num(r), num(r * orb.gram_r * r.T)
        self.rinv = np.linalg.inv(gr)
        p, l2, r2 = m.momenta_of((1, 0), m.delta, 1., 1.)
        p = p[(abs(l2 - 1) < 1e-6) & (abs(r2 - 1) < 1e-6)]
        self.h = defaultdict(list)                            # charge -> momenta
        for x in p:
            self.h[self.q(x)].append(x)
        self.left = {}

    def q(self, p):
        return tuple(int(x) for x in np.round(6 * p @ self.m.g @ self.m.ib.T))

    def norms(self, p):
        """p_R^2 in the three planes."""
        out = []
        for i in (1, 2, 3):
            x = p @ sum(np.linalg.matrix_power(self.m.act, k) * np.cos(np.pi * i * k / 3)
                        for k in range(6)) / (3 if i < 3 else 6)
            out.append(float(x @ self.m.gr @ x))
        return out

    def cls(self, p):
        """Class of p_R in R*/R."""
        c = p @ self.m.gr @ self.r.T @ self.rinv
        return tuple(np.round(12 * (c % 1)).astype(int) % 12)

    def table(self, a, al):
        """{charge: [(p_N^2, planes of p_R^2)]} of the massless scalars of theta^a h^al."""
        if (a, al) not in self.left:
            m, b, h = self.m, a, (al - a) % 2
            top = -2 * (m.er[b] + min(float(np.dot(np.array(r), r)) / 72 for _, r in
                                      self.scalars(a, al)))
            p, l2, r2 = m.momenta_of((h, b), b * m.h + h * m.delta, 1. if h else 2., top)
            ok = (abs(l2 - (1 if h else 2)) < 1e-6) & (abs(r2 - top) < 1e-6)
            t = defaultdict(set)
            for x in p[ok]:
                n = x @ m.nproj
                t[self.q(x)].add((round(float(n @ m.gl @ n), 6),
                                  tuple(np.round(self.norms(x), 6))))
            self.left[a, al] = {k: sorted(v) for k, v in t.items()}
        return self.left[a, al]

    def scalars(self, a, al):
        return [k for k in self.st[a, al] if k[1][0] == 0]

    def at(self, key):
        """[(charge, r)] with the CPT conjugates."""
        a, al = key
        s, a = (1, a) if a <= 3 else (-1, 6 - a)
        return s, a, [(tuple(int(s * x) for x in q), tuple(int(s * x) for x in r))
                      for q, r in self.scalars(a, al)]

    def untwisted(self):
        """Non-zero cubics with an untwisted scalar: those of h need equal p_R (Currents.cubics);
        those of theta^3 h need p_R != 0 in the plane 2, and there p_R = 0. Must be 0."""
        p2 = max(x[1][1] for v in self.table(3, 1).values() for x in v)
        planes = {r[2] for _, r in self.scalars(0, 0)}
        assert planes == {6, -6} and p2 < 1e-6
        return len(self.cur.cubics())

    def triples(self):
        """[(sectors, (charge, r) x 3, r of psi)] allowed by the rules, as rule_count."""
        out = []
        for ks in rule_count(self.st):
            data = [self.at(k) for k in ks]
            for t in itertools.product(*(d[2] for d in data)):
                if any(sum(x[0][i] for x in t) for i in range(14)):
                    continue
                miss = tuple(-sum(x[1][i] for x in t) for i in range(4))
                if sorted(map(abs, miss)) == [0, 0, 0, 6]:
                    out.append((ks, t, miss))
        return out

    def eigen(self, q, x):
        """E^2 of the right-moving state of h, relative to a label of the same class with two
        orbits (there E = +-1); None if the class has no such label."""
        for q0, xs in self.h.items():
            if self.cls(xs[0]) == self.cls(x) and len(self.cur.chi.get(q0, {})) == 2:
                d = (np.array(q) - q0) / 6 @ self.gi @ self.hq
                return complex(np.round(e(-2 * d), 6))
        return None

    def couplings(self, terms=None):
        """[(sectors, triple, |lambda|)]."""
        m = self.m
        self.hq = m.h @ m.g @ m.ib.T                          # charges of the shift of u
        out = []
        for ks, t, miss in self.triples() if terms is None else terms:
            if (0, 0) in ks:
                out.append((ks, t, 0.))                       # see `untwisted`
                continue
            plane = next(i for i in (1, 2, 3) if miss[i])
            un = [i for i, k in enumerate(ks) if (k[0] + k[1]) % 2 == 0]
            assert len(un) == 1                               # the sector without sigma
            _, a, _ = self.at(ks[un[0]])
            s = 1 if ks[un[0]][0] <= 3 else -1
            pn = {x[0] for x in self.table(a, ks[un[0]][1])[tuple(s * i for i in t[un[0]][0])]}
            assert len(pn) == 1
            pn = pn.pop()
            left = 2. ** -pn * (2**.5 if pn else 1)
            if (0, 1) in ks:
                q = t[ks.index((0, 1))][0]
                e2 = self.eigen(q, self.h[q][0]) * e(2 * miss[plane] / 6 * m.v[plane])
                deg = abs(e2 - 1) < 1e-5
                k = next(x[0] for x in ks if x != (0, 1))
                assert deg or k == 3, "the eigenvalue must be +-1 for (1, u, u^-1)"
                amp = 0.
                for n in self.cur.chi[q].values():
                    six = n[1] > 1e-6                         # orbit of six or of two
                    f = (6 * (1 / 12 if deg else 1 / 6) if six else 2 * (1 / 4 if deg else 0))
                    amp += f * n[plane] / 2
                right = amp**.5
            else:
                key = next(x for x in ks if x[0] in (2, 4))
                s = 1 if key[0] == 2 else -1
                nr = {x[1] for x in self.table(2, key[1])[tuple(s * i for i in
                                                                t[ks.index(key)][0])]}
                assert nr == {(0., 0., round(1 / 3, 6))}
                right = (1 / 6) ** .5                         # |p_R|/sqrt 2, or mark/6 of -theta
            out.append((ks, t, float(left * right)))
        return out


def multiplet_check(cubic, items):
    """|lambda| must be constant on the orbits of the Weyl group of the gauge group acting on the
    three charges at once. Returns {(sectors, plane, |lambda|): (orbits, terms)} and failures."""
    gi = cubic.gi
    roots = [np.array(q) / 6 for q, (t, _) in cubic.cur.roots.items() if t == 0]
    val = {(ks, tuple(t)): x for ks, t, x in items}
    left, out, bad = dict(val), defaultdict(lambda: [0, 0]), 0
    while left:
        (ks, t), x = left.popitem()
        todo, size = [t], 1
        while todo:
            y = todo.pop()
            for r in roots:
                z = tuple((tuple(int(i) for i in np.round(
                    np.array(q) - 2 * (np.array(q) @ gi @ r) / (r @ gi @ r) * r)), h)
                    for q, h in y)
                if (ks, z) in left:
                    bad += abs(left.pop((ks, z)) - x) > 1e-6
                    todo.append(z)
                    size += 1
                else:
                    bad += (ks, z) not in val
        out[ks, round(x, 6), size][0] += 1
        out[ks, round(x, 6), size][1] += size
    return {k: tuple(v) for k, v in out.items()}, bad


def standard_model(c, items):
    """What the fields of the non-zero terms break."""
    sm, gi = standard(c.model, c.gi), c.gi
    terms = [t for _, t, x in items if x]
    q = np.array(sorted({x[0] for t in terms for x in t}))
    roots = [np.array(r) for r, (t, _) in c.cur.roots.items() if t == 0]
    left = [r for r in roots if abs(q @ gi @ r).max() < 1e-6]
    weyl = [[int(6 * Fr(y)) for y in x.split()] for x, _ in c.model["weyl"]]
    n = np.array([k for _, k in c.model["weyl"]])
    ker = null_space(np.vstack([q, np.array(left)]) / 6)      # U(1)s: covectors
    return {"terms": len(terms), "with the three fields neutral under the Standard Model":
            sum(all(sm(x[0]) == (0, 0, 0, 0) for x in t) for t in terms),
            "Cartan directions broken by all": int(np.linalg.matrix_rank(q)),
            "roots before, after": (len(roots), len(left)), "U(1) left": ker.shape[1],
            "largest |Tr| of them": float(abs(n @ np.array(weyl) @ ker / 6).max()),
            "broken by one term (rank, roots left)": dict(Counter(
                (int(np.linalg.matrix_rank([x[0] for x in t])),
                 sum(all(abs(np.array(x[0]) @ gi @ r) < 1e-6 for x in t) for r in roots))
                for t in terms))}


# ----------------------------------------------------------------- known answer
def invariants(orb):
    """sum_i sum_ab |M^i_ab|^2 per charge q, V_3 = phi_i chi_a^* M^i_ab chi_b, phi_i = 8 complex
    neutral scalars: ({(q^2, value): charges} for model B, the same for shift 945 with eps = -1).

    In 945 the phi_i are torus moduli and M is x_i |y| / sqrt 2 (R6060). In B they are the states
    alpha^i_(-1/2) |T> of theta^3 and M is a coupling of twist fields; with x = p_N,
    |<T| alpha^i_(1/2) V_x |T>|^2, normalised and summed over i, is 2 x^2 times the ground value."""
    raw = json.loads(DATA.read_text())
    gi, zero, out = np.array(raw["ginv"]), (0,) * 14, defaultdict(float)
    c = Cubic(orb, {"s": 1, **raw["models"][1]}, gi)
    terms = [t for t in c.triples() if any(x[0] == zero for x in t[1]) and (0, 0) not in t[0]]
    for _, t, x in c.couplings(terms):
        i = [y[0] for y in t].index(zero)
        if t[i][1] == (0, 3, 0, 3):                           # p_N^2 = 1 in all of them
            for j in {0, 1, 2} - {i}:
                out[t[j][0]] += 2 * x * x
    b = Counter((round(float(np.array(q) @ gi @ q) / 36, 6), round(v, 6)) for q, v in out.items())

    m = vh.Model(orb, ns.admissible(orb)[945], -1)
    m.seen, out = Counter(), defaultdict(float)
    minus = sum((-1) ** k * np.linalg.matrix_power(m.act, k) for k in range(6)) / 6
    for a, top in ((0, 1.), (2, 1 / 3)):
        alive = Counter()
        for (q, r), n in m.states(a, 1).items():
            alive[q] += n * (r[0] == 0)
        p, l2, r2 = m.momenta(a, 1, 2., top)
        orbits = defaultdict(dict)
        for x in p[(abs(l2 - 2) < 1e-6) & (abs(r2 - top) < 1e-6)]:
            q = tuple(int(i) for i in np.round(6 * x @ m.g @ m.ib.T))
            if not alive[q]:
                continue
            short_orbit = abs(x @ m.act @ m.act - x).max() < 1e-6
            if a == 0 and short_orbit and abs(e(2 * m.ip(x - m.delta, m.h)) - 1) > 1e-6:
                continue
            z = x @ minus
            orbits[q][min(tuple(np.round(x @ np.linalg.matrix_power(m.act, k), 5) + 0.)
                          for k in range(6))] = (z @ m.gl @ z) * (z @ m.gr @ z) / 2
        assert all(len(o) == alive[q] for q, o in orbits.items())
        for q, o in orbits.items():
            for sign in (1, -1) if a else (1,):
                out[tuple(sign * i for i in q)] += sum(o.values())
    return b, Counter((round(float(np.array(q) @ m.igi @ q) / 36, 6), round(v, 6))
                      for q, v in out.items() if v > 1e-9)


def bounce():
    """Euclidean action of the O(4) bounce of V = x^2/2 - x^3/3 in units M^2/delta^2."""
    def shoot(x0):
        hit = [lambda r, y: y[0], lambda r, y: y[1] - 1e-12 if r > .01 else -1]
        for f in hit:
            f.terminal = True
        return solve_ivp(lambda r, y: [y[1], -3 / r * y[1] + y[0] - y[0]**2], (1e-6, 40), [x0, 0],
                         events=hit, rtol=1e-10, atol=1e-12, max_step=.02)
    lo, hi = 1.5, 40.
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if len(shoot(mid).t_events[0]) else (mid, hi)
    s = shoot(lo)
    v = s.y[1]**2 / 2 + s.y[0]**2 / 2 - s.y[0]**3 / 3
    return float(2 * np.pi**2 * np.trapezoid(s.t**3 * v, s.t))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit", nargs="?")
    ap.add_argument("--check", help="orbifold of the orbit 5: known couplings of model 945")
    args = ap.parse_args()
    for k, v in frame().items():
        print(k, v)
    print("allowed by u, non-zero:", right_rules())
    if args.check:
        with open(args.check, "rb") as f:
            b, known = invariants(pickle.load(f)["orb"])
        print("invariants of B", dict(b), "| of 945", dict(known), "| equal:", b == known)
    if not args.orbit:
        return
    with open(args.orbit, "rb") as f:
        orb = pickle.load(f)["orb"]
    data = json.loads(DATA.with_name("e6_frozen_design.json").read_text())
    c = Cubic(orb, data["models"][0], np.array(data["ginv"]))
    items = c.couplings()
    tot = Counter((ks, round(x, 6)) for ks, _, x in items)
    for (ks, x), n in sorted(tot.items()):
        print(ks, "terms", n, "|lambda|", x, "lambda^2", Fr(x * x).limit_denominator(1000),
              "supersymmetric subgroup" if keeps_susy(ks) else "")
    print("gauge multiplets {(sectors, |lambda|, size): (number, terms)}, failures",
          multiplet_check(c, items))
    print("untwisted cubics of h", c.untwisted())
    for k, v in standard_model(c, items).items():
        print(" ", k, v)
    act = bounce()
    # canonical fields: V_3 = (4 / alpha' M_P)(lambda f1 f2 f3 + c.c.), M_P = 2 M_s / g; along
    # |f1| = |f2| = |f3| = chi / sqrt 6: delta = 6 lambda g M_s 2 / 6^1.5; mass^2 = c g^2 / 16 pi^2
    delta = 12 / 6**1.5 / 6**.5
    act /= 16 * np.pi**2 * delta**2
    print("bounce: S / c for lambda = 1/sqrt 6:", act)


if __name__ == "__main__":
    main()
