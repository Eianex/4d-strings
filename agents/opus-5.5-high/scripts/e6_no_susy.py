"""Orbit 0 without spacetime supersymmetry: the Z6 x Z2 orbifolds by h = (-1)^F e(p.delta) (R6048).

h acts on the Narain lattice Gamma of e6_thresholds.setup by a sign on spacetime fermions times a
gauge shift delta = d.(basis of I)/2, d in {0,1}^14, I the lattice fixed by theta. Right movers are
not shifted. The gravitino has p = 0, so every such h removes it. Conditions: delta^2 integer and
2 h_theta.delta integer. eps = +-1 is the discrete torsion.

Correction of 2026-12-22: `admissible` (3411 of 16383) tests the second condition on one
representative of delta mod I only. `complete` gives the 10239 consistent shifts, 765 of them
without a candidate to a permanent tachyon. In classes under the Weyl group of the gauge group
(`weyl_classes`): 1279, of which 961 meet `admissible`; for the shifts without candidate 81 and 59.

`Split.Z(a, al, b, be)` is the exact partition function with theta^a h^al along space and
theta^b h^be along time, built from front_a3.Orbifold. `closure` tests its modular covariance and
`sector` that every multiplicity of the projected spectrum is a nonnegative integer.

`survivors`: tachyons that no modulus of the torus can remove. They have no momentum in the (2, 2)
block B, so p_L lies in the rank 20 lattice orthogonal to B and to the right planes 1, 2:
p_L^2 = 1, r = 0 or p_L^2 = 5/3, r^2 = 2/3 in the h sector, and p_L^2 = 5/3 in theta^2 h.
262 of the 3411 shifts of `admissible` have none. These are candidates before the projection by
theta: a discarded shift can be free of tachyons for one eps (shift 2532, eps = -1, R6063).

`content`: chiral content under colour x weak for each choice of the two among the three SU(3).
`identity`: with three net families of quark doublets there is one net weak triplet T with
    sum_net 6 Y(Q) = -Y'(T)/2 + (a combination of the traces of Y over anomalies),  Y' = 6 Y(T),
so an anomaly-free Y with Y(Q) = 1/6 has Y(T) = -1.

The point of moduli space is the rational point of e6_thresholds. Data of the runs used in the
note: ../data/e6_no_susy.json (index in the list of `admissible`).
Run (about 1.5 min per shift with 3 processes, after the 5 min of setup):
PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_no_susy.py [--cache FILE] [--count]
    [--run INDEX EPS] [--save]
"""

import argparse
import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_no_susy.json"
RHO = [((0, 0), 1), ((2, -1), -1), ((-1, 2), -1), ((3, 0), 1), ((0, 3), 1), ((2, 2), -1)]
DIM = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (2, 0): 6, (0, 2): 6, (1, 1): 8}
INDEX = {(0, 0): 0, (1, 0): 1, (0, 1): 1, (2, 0): 5, (0, 2): 5, (1, 1): 6}


# ------------------------------------------------------------------ partition function

class Split:
    """The orbifold orb divided further by h = (-1)^F e(p.delta), delta = d.(basis of I)/2."""

    def __init__(self, orb, d, eps=1):
        self.orb, self.eps = orb, eps
        dl = [Fr(int(x), 2) for x in d]
        g, r = orb.I.G, orb.I.r
        gd = [sum(int(g[i, j]) * dl[j] for j in range(r)) for i in range(r)]
        self.norm = sum(x * y for x, y in zip(dl, gd, strict=True))
        hd = sum(x * y for x, y in zip(orb.I.coords(orb.h), gd, strict=True))
        if self.norm.denominator != 1 or (2 * hd).denominator != 1:
            raise ValueError("not level matched")
        gam = [sum(dl[i] * int(orb.I.basis[i, j]) for i in range(r)) for j in range(28)]
        self.co, self.vecs = {}, {}
        for lat in orb.lats.values():
            y = lat.coords(gam)
            self.co[id(lat)] = (y, [sum(int(lat.G[i, j]) * y[j] for j in range(lat.r))
                                    for i in range(lat.r)])

    def Z(self, a, al, b, be):
        a, al, b, be = a % 6, al % 2, b % 6, be % 2
        out = {}
        ph = fa.e2pi(-al * be * self.norm / 2) * self.eps ** (a * be + b * al)
        for key, lv in self.orb.Z(a, b).items():
            f = next(x for x in key[2] if x[1] == "F" and x[2] == 0)
            s, t = int(2 * f[3]), int(2 * f[4])                 # spin structure
            sign = (-1) ** (al * t + be * s + al * be)
            y, z = self.co[id(lv.lat)]
            n = lv.D
            mu = np.array([int(al * x * n) for x in y], dtype=np.int64)
            nu = np.array([int(be * x * n) for x in z], dtype=np.int64)
            c = lv.C * np.exp(-2j * np.pi * (lv.NU @ mu % (n * n)) / (n * n))
            out[key] = fa.LatVec(lv.lat, n, lv.MU + mu, lv.NU + nu, c * sign * ph).canon()
        return out

    def closure(self, pairs):
        """Largest violation of T and S covariance over the given (a, al, b, be)."""
        worst = 0.
        for a, al, b, be in pairs:
            z = self.Z(a, al, b, be)
            for op, w in (("T", (a, al, a + b, al + be)), ("S", (b, be, -a, -al))):
                worst = max(worst, fa._distance(self.orb.apply(z, op), self.Z(*w)))
        return worst


class _View:
    """What fa.Orbifold.expand needs, with the partition function of Split."""

    def __init__(self, split, al, be):
        o = split.orb
        self.gram_l, self.gram_r, self.I = o.gram_l, o.gram_r, o.I
        self._vec_cache = split.vecs
        self.Z = lambda a, b: split.Z(a, al, b, be)
        self._lattice_terms = lambda *x: fa.Orbifold._lattice_terms(self, *x)
        self._coset_vectors = lambda *x: fa.Orbifold._coset_vectors(self, *x)


def sector(split, a, al, below=False):
    """Massless (or tachyonic) states of the sector theta^a h^al: key of expand -> multiplicity."""
    acc = defaultdict(complex)
    for b, be in itertools.product(range(6), (0, 1)):
        for k, c in fa.Orbifold.expand(_View(split, al, be), a, b, below=below).items():
            acc[k] += c / 12
    out = {}
    for k, c in acc.items():
        c = -c if k[2][0].denominator == 2 else c
        n = round(c.real)
        if abs(c - n) > 1e-6 or n < 0:
            raise ArithmeticError((a, al, k, c))
        if n:
            out[k] = n
    return out


# ------------------------------------------------------------------ admissible shifts

def admissible(orb):
    """The d in {0,1}^14, not 0, with delta^2 and 2 h_theta.delta integers.

    Incomplete: the operator depends on delta mod I and 2 h_theta.delta does not, so shifts whose
    representative in {0,1}^14 fails are lost (see `complete`). Do not change the order: the shift
    numbers of the notes and data files are indices of this list."""
    g, h = orb.I.G, np.array([float(x) for x in orb.I.coords(orb.h)])
    d = np.array(list(itertools.product((0, 1), repeat=orb.I.r)))[1:]
    mix = d @ g @ h
    return d[(np.einsum("ni,ij,nj->n", d, g, d) % 4 == 0) & (np.abs(mix - np.round(mix)) < 1e-9)]


def complete(orb):
    """`complete_shifts` for an orbifold."""
    return complete_shifts(np.array(orb.I.G.tolist(), float),
                           np.array([float(x) for x in orb.I.coords(orb.h)]))


def complete_shifts(g, h):
    """(all d in {0,1}^r, not 0, that define a consistent h; a representative of each).

    g = Gram matrix of I, h = coordinates of h_theta. delta^2 integer is the only condition on the
    class of delta mod I. The representative is congruent to d mod 2, has 2 h_theta.delta integer
    and is the one to give to `Split`."""
    d = np.array(list(itertools.product((0, 1), repeat=len(g))))[1:]
    norm = np.einsum("ni,ij,nj->n", d, g, d) / 4
    d = d[np.abs(norm - np.round(norm)) < 1e-6]
    rep, step = d.copy(), 2 * g @ h

    def good(x):
        return np.abs(x - np.round(x)) < 1e-6
    todo = ~good(d @ g @ h)
    for j, s in itertools.product(range(len(g)), (1, -1)):
        now = todo & good(d @ g @ h + s * step[j])
        rep[now, j] += 2 * s
        todo &= ~now
    if todo.any():
        raise ArithmeticError("no representative with one step")
    return d, rep


def weyl_classes(d, simple, gi):
    """Labels of the classes of the rows of d (0 or 1) under the Weyl group of the gauge group.

    The reflection in a root r (given by its pairings with the basis of I) is a gauge rotation of
    the starting model, delta -> delta - (delta.r) coroot, so shifts in one class give the same
    model up to the sign eps."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    r = d.shape[1]
    weight = 1 << np.arange(r - 1, -1, -1)
    where = np.full(1 << r, -1)
    where[d @ weight] = np.arange(len(d))
    rows, cols = [], []
    for x in simple:
        co, y = 2 * (gi @ x) / (x @ gi @ x), np.round(x)
        if max(np.abs(co - np.round(co)).max(), np.abs(x - y).max()) > 1e-4:
            raise ArithmeticError("root or coroot not integral")
        new = (d - np.outer((d @ y).astype(int), np.round(co).astype(int))) % 2
        rows.append(np.arange(len(d)))
        cols.append(where[new @ weight])
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    if (cols < 0).any():
        raise ValueError("the list of shifts is not closed under the Weyl group")
    return connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)),
                                           shape=(len(d),) * 2), directed=False)[1]


def survivors(data, shifts):
    """Mask of the shifts without candidate to a tachyon common to the whole moduli space.

    Candidates are lattice vectors before the projection by theta: sufficient, not necessary."""
    import e6_thresholds as et
    import sympy as sp
    geo, form, c = et.geometry(data), data["form"], data["coords"]
    p, q = geo["pair"]
    b4 = sp.Matrix.vstack(p - q, geo["right"][3])
    b12 = sp.Matrix.vstack(geo["right"][1], geo["right"][2])

    def num(m):
        return np.array(m.tolist(), float)
    left = et.null(c * form * sp.Matrix.vstack(b4, b12).T) * c        # Gamma, purely left
    left = sp.Matrix(fa._lll(num(left * form * left.T)).tolist()) * left
    g = num(left * form * left.T)
    gi, fm, ln = np.linalg.inv(g), num(form), num(left)
    proj = num(sp.eye(30) - form * b12.T * (b12 * form * b12.T).inv() * b12)

    def crd(x):
        return x @ fm @ ln.T @ gi
    weight = 1 << np.arange(20)
    # vectors r + l of Gamma without momentum in B, one for each class r
    gen, reps = num(et.null(c * form * b4.T) * c), {}
    todo = [np.zeros(30)]
    while todo:
        v = todo.pop()
        k = tuple(np.round((crd(v @ proj) % 1) * 9).astype(int) % 9)
        if k in reps:
            continue
        reps[k] = v @ proj
        todo += [v + w for w in gen]
    keys = (shifts @ np.round(crd(num(data["orb"].I.basis * c))).astype(int) % 2) @ weight

    def hits(shift, norm):
        """Classes mod 2 of the d with |2 (shift + delta + l)|^2 = norm for some l."""
        x = crd(2 * shift)
        x0 = np.round(x)
        v = np.array(fa._short_shifted(g, x - x0, norm + 1e-3)).reshape(-1, 20).round()
        y = v + x - x0
        n = np.einsum("ni,ij,nj->n", y, g, y)
        return ((v[np.abs(n - norm) < 1e-6] - x0).astype(np.int64) % 2) @ weight
    h = num(sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in data["orb"].h]]) * c)[0]
    ok = ~np.isin(keys, hits(np.zeros(30), 4.))
    for k, v in reps.items():
        ok &= ~np.isin(keys, hits(v + 2 * h, 20 / 3))
        if any(k):
            ok &= ~np.isin(keys, hits(v, 20 / 3))
    return ok


# ------------------------------------------------------------------ fermions and hypercharge

def weyl(massless):
    """Left-handed fermions {(charges): number}; massless = {(a, al): states}."""
    out = Counter()
    for (a, _), states in massless.items():
        for (x, _, r), m in states.items():
            if abs(r[0]) != Fr(1, 2):
                continue
            s = 1 if r[0] > 0 else -1
            if a in (1, 2) or s > 0:                    # a = 4, 5 are the antiparticles of 2, 1
                out[tuple(str(s * Fr(y)) for y in x)] += m
    return out


def multiplets(q, n, gi, colour, root):
    """(charges orthogonal to colour x weak) of the net SU(3) x SU(2) multiplets of fermions q."""
    def label(x):
        return np.round(2 * (q @ gi @ x) / (x @ gi @ x)).astype(int)
    a, b, s = label(colour[0]), label(colour[1]), label(root)
    cons = np.array([*colour, root]) @ gi
    free = np.linalg.svd(cons)[2][3:].T                                # Y = free u
    rest, groups, out = np.round(q @ gi @ free, 8) + 0., defaultdict(Counter), {}
    for i in range(len(q)):
        groups[tuple(rest[i])][a[i], b[i], s[i]] += int(n[i])
    for k, w in groups.items():
        for r, j in itertools.product(DIM, range(4)):
            m = sum(e * (w[r[0] + x, r[1] + y, j] - w[r[0] + x, r[1] + y, j + 2])
                    for (x, y), e in RHO)
            if m:
                out[r, j, k] = m
    return out


def choices(model, roots):
    """(colour, weak, weak root) with colour and the weak root unbroken by delta."""
    d = np.array(model["d"])
    for c, w in itertools.permutations(range(3), 2):
        if not (roots[c] @ d % 2).any():
            for x in (roots[w][0], roots[w][1], roots[w][0] + roots[w][1]):
                if x @ d % 2 == 0:
                    yield c, w, x


def content(mult):
    """{(colour, dim weak): number, minus number of conjugates if colour is complex}."""
    out = Counter()
    for (r, j, _), m in mult.items():
        out[max(r, r[::-1]), j + 1] += m if r[0] >= r[1] else -m
    return dict(sorted((k, v) for k, v in out.items() if v))


def identity(mult):
    """(coefficient of the weak triplet, residual) of the identity for the net quark doublets."""
    def trace(f):
        return sum(np.array(k) * m * f(r, j) for (r, j, k), m in mult.items())
    doublets = trace(lambda r, j: j == 1 and DIM[r] == 3)
    charged = [np.array(k) for (r, j, k), _ in mult.items()
               if r == (0, 0) and j == 2 and np.linalg.norm(k) > 1e-6]
    if len(charged) != 1:
        raise ValueError("one charged weak triplet expected")
    rows = np.array([charged[0], trace(lambda r, j: DIM[r] * (j + 1)),
                     trace(lambda r, j: INDEX[r] * (j + 1)),
                     trace(lambda r, j: DIM[r] * {0: 0, 1: 1, 2: 4, 3: 10}[j])])
    # independent of the solution chosen for the traces: remove their span first
    basis = np.linalg.svd(rows[1:])
    span = basis[2][:np.linalg.matrix_rank(rows[1:], 1e-6)]
    x, y = (v - (v @ span.T) @ span for v in (rows[0], doublets))
    coef = x @ y / (x @ x)
    return coef, float(np.linalg.norm(y - coef * x))


def load():
    """Stored runs: (inverse Gram matrix, roots of the three SU(3), {(index, eps): model})."""
    raw = json.loads(DATA.read_text())
    models = {(m["index"], m["eps"]): m for m in raw["models"]}
    return np.array(raw["ginv"]), np.array(raw["roots"]), models


def fermions(model):
    q = np.array([[float(Fr(y)) for y in x.split()] for x, _ in model["weyl"]])
    return q, np.array([m for _, m in model["weyl"]])


def report():
    gi, roots, models = load()
    for (i, eps), m in models.items():
        q, n = fermions(m)
        print(f"shift {i} eps {eps:+d}: tachyons {m['tachyons']}, Weyl fermions {n.sum()}")
        seen = set()
        for c, w, x in choices(m, roots):
            mu = multiplets(q, n, gi, roots[c], x)
            net = content(mu)
            if (c, w) in seen:
                continue
            seen.add((c, w))
            line = f"   colour {c} weak {w}: " + ", ".join(
                f"{DIM[r]}x{j}: {v}" for (r, j), v in net.items())
            if abs(net.get(((1, 0), 2), 0)) == 3 and ((2, 0), 1) not in net and i != 1605:
                coef, res = identity(mu)
                line += f"  triplet identity {coef:.6f}, residual {res:.0e}"
            print(line)


if __name__ == "__main__":
    from multiprocessing import Pool

    import e6_thresholds as thresholds
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache")
    ap.add_argument("--count", action="store_true")
    ap.add_argument("--run", nargs=2, type=int)
    ap.add_argument("--save", action="store_true")
    args = ap.parse_args()
    if not (args.count or args.run):
        report()
        raise SystemExit
    data = thresholds.setup(args.cache)
    shifts = admissible(data["orb"])
    if args.count:
        print("admissible", len(shifts), "without candidate to a permanent tachyon",
              int(survivors(data, shifts).sum()))
        every, rep = complete(data["orb"])
        old, free = (every == rep).all(1), survivors(data, every)
        ginv, rts, _ = load()
        lab = weyl_classes(every, [x for f in rts for x in f], ginv)
        broken = sum((every @ f.T % 2).any(1).astype(int) for f in rts)
        print("complete", len(every), "without candidate", int(free.sum()), "classes",
              len(set(lab)), len(set(lab[free])), "of them met by `admissible`",
              len(set(lab[old])), len(set(lab[old & free])))
        new = free & ~np.isin(lab, lab[old])
        print("classes not met, by the smallest number of broken SU(3):",
              Counter(int(broken[lab == c].min()) for c in set(lab[new])))
    if args.run:
        idx, tors = args.run
        split = Split(data["orb"], shifts[idx], tors)

        def job(key):
            r = [sector(split, *key, below=z) for z in (True, False)]
            split.vecs.clear()
            return key, r
        with Pool(3) as pool:
            res = dict(pool.map(job, list(itertools.product(range(4), (0, 1))), chunksize=1))
        tach = sum(sum(t.values()) * (2 if k[0] in (1, 2) else 1) for k, (t, _) in res.items())
        ferm = weyl({k: v for k, (_, v) in res.items()})
        print("shift", idx, "eps", tors, "tachyons", tach, "Weyl fermions", sum(ferm.values()))
        if args.save:
            raw = json.loads(DATA.read_text())
            raw["models"] = [m for m in raw["models"] if (m["index"], m["eps"]) != (idx, tors)]
            raw["models"].append({"index": idx, "eps": tors, "d": shifts[idx].tolist(),
                                  "tachyons": tach,
                                  "weyl": [[" ".join(k), v] for k, v in sorted(ferm.items())]})
            DATA.write_text(json.dumps(raw, separators=(",", ":")) + "\n")
