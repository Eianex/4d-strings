"""Equivalences, readings and gauge-charge mass conditions of the models of e6_no_susy_orbits.py.

`shifts`     one lift d in Z^14 of every class delta = d.I/2 mod I with delta^2 and 2 h_theta.delta
             integer. `e6_no_susy.admissible` only keeps the classes whose lift in {0,1}^14 has the
             second property, one third of them.
`weyl_orbits` orbits of these classes under the Weyl group of the gauge group of the supersymmetric
             model: exact equivalences, up to the sign eps.
`spectrum`   massless states. In the sectors theta^k h survives if (-1)^F e(p.delta) eps^k = 1, p
             the full charge, k h_theta included (same result as the exact engine in 43 models);
             the four sectors theta^k h come from the exact engine.
`table`      {charge: (left-handed fermions, real scalars, vectors)}, N_b - N_f with gravity (+4).
`isometry`   linear map of the 14 charges that takes one massless spectrum to another, with the same
             Gram matrix, up to a global change of chirality. `same_data` checks that it also maps
             the charge lattice, h_theta and delta of one model to those of the other.
`readings`   hypercharges of e6_no_susy_orbits.hypercharge with k_Y and the states whose electric
             charge is not the standard one.
`masses`     for each type of vector-like pair, the largest number of pairs with a coupling
             psi psi' S to a Standard Model singlet scalar S of opposite charges. This is the
             only condition used, necessary, not sufficient (no point-group rule).
`edge`       massless scalars of the sectors h and theta^2 h whose mass changes at first order with
             the 16 torus moduli; `safe_directions` counts the moves that make none a tachyon.

Data ../data/e6_no_susy_sweep.json. Without arguments: reads them and prints the report (3 min).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_no_susy_sweep.py
     [--orbit I --cache DIR [--tachyons] [--spectra INDEX ...]
     [--edge INDEX ...]]   (INDEX in `admissible`)
"""

import argparse
import hashlib
import itertools
import json
import pickle
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy as ns
import e6_no_susy_orbits as eo
import numpy as np

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_no_susy_sweep.json"
WEIGHT = 1 << np.arange(14)


def start(i, cache):
    """setup(i) with the full supersymmetric spectrum."""
    import e6_orbit_spectra as es
    import e6_orbit_toral as et

    from strings4d import front_b25 as f25
    data, path = eo.setup(i, cache), Path(cache) / f"spec{i}.pkl"
    if not path.exists():
        m = es.model(json.loads(es.DATA.read_text())[i])
        a = next(iter(f25.chiral_shifts(m).values()))
        path.write_bytes(pickle.dumps(et.spectrum(m, et.toralise(m), a)[0]))
    return {**data, "spec": pickle.loads(path.read_bytes())}


# ------------------------------------------------------------------ shifts and Weyl orbits

def twist_charge(orb):
    return np.array([float(x) for x in orb.I.coords(orb.h)]) @ np.array(orb.I.G, float)


def shifts(orb):
    g, six = np.array(orb.I.G, int), np.round(6 * twist_charge(orb)).astype(int)
    d = np.array(list(itertools.product((0, 1), repeat=14)))[1:]
    d = d[np.einsum("ni,ij,nj->n", d, g, d) % 4 == 0]
    axis = next(i for i in range(14) if six[i] % 3)
    for _ in range(2):
        d[d @ six % 6 != 0, axis] += 2
    assert not (d @ six % 6).any()
    return d


def weyl_orbits(d, simple, gi):
    """Smallest index in the orbit of each shift."""
    key = {int(k): j for j, k in enumerate(d % 2 @ WEIGHT)}
    parent = list(range(len(d)))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for a in (x for f in simple for x in f):
        co = np.round(2 * gi @ a / (a @ gi @ a)).astype(int)
        image = (d - np.outer(np.round(d @ a).astype(int), co)) % 2
        for j, k in enumerate(image @ WEIGHT):
            x, y = find(j), find(key[int(k)])
            parent[max(x, y)] = min(x, y)
    return np.array([find(j) for j in range(len(d))])


# ------------------------------------------------------------------ spectra

def spectrum(data, d, eps=1):
    out, split = {}, ns.Split(data["orb"], d, eps)
    for k in range(4):
        out[k, 0] = {}
        for (q, r, x), n in data["spec"][k].items():
            p = sum(Fr(str(a)) * int(b) for a, b in zip(q, d, strict=True))
            assert p.denominator == 1
            if (int(p) + (r[0].denominator == 2) + k * (eps < 0)) % 2 == 0:
                out[k, 0][q, x, r] = n
        out[k, 1] = ns.sector(split, k, 1)
    return out


def table(states):
    out, diff = defaultdict(lambda: [0, 0, 0]), 4
    for (a, _), st in states.items():
        w = 2 if a in (1, 2) else 1                                # with the conjugate sector
        for (x, _, r), m in st.items():
            q = np.array([float(Fr(str(y))) for y in x])
            q6 = np.round(6 * q).astype(int)
            assert abs(6 * q - q6).max() < 1e-9
            plus, minus = tuple(map(int, q6)), tuple(map(int, -q6))
            if abs(r[0]) == Fr(1, 2):
                diff -= w * m
                if w == 2 or r[0] > 0:
                    out[plus if r[0] > 0 else minus][0] += m
                continue
            diff += w * m
            if r[0] == 0:
                out[plus][1] += m
                if w == 2:
                    out[minus][1] += m
            elif r[0] == 1:
                out[plus][2] += m
    return dict(out), diff


# ------------------------------------------------------------------ equivalence

def code(x):
    return int(hashlib.md5(repr(x).encode()).hexdigest()[:15], 16)


def colours(tab, gi, mirror=False):
    """Charges, their products and a label of each one that does not depend on the basis."""
    q = np.array(sorted({k for x in tab for k in (x, tuple(-y for y in x)) if any(x)}))
    lab, zero = [], (0, 0, 0)
    for x in q:
        a, b = tab.get(tuple(map(int, x)), zero), tab.get(tuple(map(int, -x)), zero)
        lab.append((b[0], a[0], *a[1:]) if mirror else (a[0], b[0], *a[1:]))
    ip = np.round(q @ gi @ q.T, 4)
    ip = np.round(12 * ip).astype(int)
    c = [code((x, int(ip[i, i]))) for i, x in enumerate(lab)]
    for _ in range(2):
        c = [code((c[i], sorted(Counter(zip(c, ip[i].tolist(), strict=True)).items())))
             for i in range(len(c))]
    return q, ip, np.array(c)


def extend(im, base, a, b, index):
    """Complete the images im of the first charges of base; a, b = output of `colours`."""
    n = len(im)
    if n == len(base):
        x = np.linalg.solve(a[0][base], b[0][im])
        j = [index.get(tuple(y), -1) for y in np.round(a[0] @ x).astype(int).tolist()]
        return x if min(j) >= 0 and (b[2][j] == a[2]).all() else None
    fits = b[2] == a[2][base[n]]
    for k, i in enumerate(im):
        fits &= b[1][i] == a[1][base[k], base[n]]
    for j in np.flatnonzero(fits):
        x = extend([*im, int(j)], base, a, b, index)
        if x is not None:
            return x
    return None


def isometry(ta, tb, gi):
    """Matrix X with (charges of ta).X = charges of tb, or None."""
    a = colours(ta, gi)
    for mirror in (False, True):
        b = colours(tb, gi, mirror)
        if sorted(a[2]) != sorted(b[2]):
            continue
        many, base = Counter(a[2].tolist()), []
        for i in sorted(range(len(a[0])), key=lambda i, m=many: m[a[2][i]]):
            if np.linalg.matrix_rank(a[0][[*base, i]], 1e-6) > len(base):
                base.append(i)
        x = extend([], base, a, b, {tuple(y): j for j, y in enumerate(b[0].tolist())})
        if x is not None:
            return x
    return None


def same_data(x, da, db, gi, hd):
    """The map preserves the Gram matrix, Z^14 and h_theta mod Z^14; delta_a goes to delta_b."""
    def integer(v):
        return np.abs(v - np.round(v)).max() < 1e-6
    return (np.abs(x @ gi @ x.T - gi).max() < 1e-9 and integer(x)
            and abs(abs(np.linalg.det(x)) - 1) < 1e-6 and integer(hd @ x - hd)
            and integer((np.round(x) @ db - da) / 2))


# ------------------------------------------------------------------ readings and masses

def split_table(tab):
    out = []
    for i in (0, 1):
        x = [(k, v[i]) for k, v in tab.items() if v[i]]
        out += [np.array([k for k, _ in x]) / 6, np.array([m for _, m in x])]
    return out


def fractional(ms, y):
    """States with electric charge other than the usual one for their colour."""
    return min(sum(m * ns.DIM[r] * (j + 1) for r, j, _, m, q in ms if abs(
        (s * (q @ y) + 3 * j - 2 * (r[0] - r[1]) + 3) % 6 - 3) > .01) for s in (1, -1))


def readings(tab, d, simple, gi):
    """[(colour, weak, counts, multiplets, scalar multiplets, [(k_Y, free, fermions, scalars, 6c)])]
    for the choices with three net quark doublets and no net sextet."""
    q, n, s, m = split_table(tab)
    for c, w, f, x in eo.choices({"gi": gi, "simple": simple}, d):
        ms = eo.multiplets(q, n, gi, f, x)
        net = ns.content({k[:3]: k[3] for k in ms})
        if abs(net.get(((1, 0), 2), 0)) != 3 or ((2, 0), 1) in net:
            continue
        counts, sc, out = eo.hypercharge(ms, [*f, x]), eo.multiplets(s, m, gi, f, x), []
        for sol in eo.hypercharge.last if len(counts) == 5 and counts[-1] else []:
            k, y = eo.level([sol], gi)
            out.append((k, 14 - len(sol.a), fractional(ms, y), fractional(sc, y), y))
        yield c, w, counts, ms, sc, sorted(out, key=lambda t: (t[2], round(t[0], 4), t[3]))


def matching(rows, cols, allowed):
    r = [k for k, m in rows for _ in range(m)]
    c = [k for k, m in cols for _ in range(m)]
    ok = [[allowed(tuple(-a - b for a, b in zip(x, y, strict=True))) for y in c] for x in r]
    match = [-1] * len(c)

    def augment(u, seen):
        for v in range(len(c)):
            if ok[u][v] and v not in seen:
                seen.add(v)
                if match[v] < 0 or augment(match[v], seen):
                    match[v] = u
                    return True
        return False
    return sum(augment(u, set()) for u in range(len(r)))


def masses(ms, sc, y):
    """{(colour rep, dim weak, 6Y): (number, conjugates, pairs with any S, with a charged S)}."""
    def key(k):
        return tuple(np.round(36 * np.array(k)).astype(int).tolist())
    single = {key(k) for r, j, k, _, q in sc if r == (0, 0) and j == 0 and abs(q @ y) < 1e-3}
    fields = defaultdict(list)
    for r, j, k, m, q in ms:
        fields[r, j + 1, round(float(q @ y)) + 0].append((key(k), m))
    out = {}
    for r, dim, h in sorted(fields, key=str):
        bar = (r[::-1], dim, -h)
        if bar in out or bar == (r, dim, h):
            continue
        a, b = fields[r, dim, h], fields.get(bar, [])
        out[r, dim, h] = (sum(m for _, m in a), sum(m for _, m in b),
                          matching(a, b, lambda s: s in single),
                          matching(a, b, lambda s: any(s) and s in single))
    return out


# ------------------------------------------------------------------ torus moduli

def edge(orb, d):
    """{sector: (charges, tensors)} of the massless scalars at the edge of a tachyonic region.

    Sector h: p_L^2 = 2, p_R^2 = 1. Sector theta^2 h: p_L^2 = 2, p_R^2 = 1/3. A move eps of the 16
    torus moduli changes p_R^2 by 2 t.eps, t = p_L x p_R on the block where theta = -1."""
    left, right, act = (np.array(x.tolist(), float) for x in (orb.gram_l, orb.gram_r, orb.A))
    form = left - right
    proj = sum((-1)**k * np.linalg.matrix_power(act, k) for k in range(6)) / 6
    axes = np.array(orb.I.basis.tolist(), float)
    h, out = np.array([float(x) for x in orb.h]), {}

    def block(g):
        w, u = np.linalg.eigh(proj @ g @ proj.T)
        return u[:, w > 1e-9] * np.sqrt(w[w > 1e-9])
    for a, lat, level, top in ((0, orb.lats[6], 1., 1.), (2, orb.lats[2], 5 / 3, 1 / 3)):
        b = np.array(lat.basis.tolist(), float)
        c = (np.array(d) / 2 @ axes + a * h) @ form @ b.T @ lat.dual_u_inv
        c = c - np.round(c)
        v = np.array(fa._short_shifted(lat.dual_maj, c, level + 2 * top + 1e-5))
        p = (v.reshape(-1, lat.r) + c) @ lat.dual_u @ np.array(lat.Ginv.tolist(), float) @ b
        x, y = (np.einsum("ni,ij,nj->n", p, g, p) for g in (left, right))
        p = p[(abs(x - y - level) < 1e-5) & (abs(y - top) < 1e-5)]
        t = np.einsum("ni,nj->nij", p @ block(left), p @ block(right)).reshape(len(p), -1)
        out[a] = p @ form @ axes.T, t
    return out


def safe_directions(tensors):
    """Dimension of {eps: t.eps >= 0 for all t}. When the t add up to zero, t.eps = 0 for all."""
    assert abs(tensors.sum(0)).max() < 1e-9
    return tensors.shape[1] - int(np.linalg.matrix_rank(tensors, 1e-6))


# ------------------------------------------------------------------ report

def report():
    raw = json.loads(DATA.read_text())
    base = json.loads(eo.DATA.read_text())
    gi, hd = np.array(base["ginv"]), np.array(raw["twist6"]) / 6
    simple = [[np.array(x, float) for x in f] for f in base["simple"]]
    d = {int(k): np.array(v) for k, v in raw["d"].items()}
    for a, b, x in raw["maps"]:
        assert same_data(np.array(x, float), d[a], d[b], gi, hd)
    print("explicit maps checked:", len(raw["maps"]), "classes:", raw["classes"])
    for m in raw["models"]:
        tab = {tuple(k): v for *k, v in ((*row[:14], row[14:]) for row in m["table"])}
        q, n, _, _ = split_table(tab)
        print(f"shift {m['index']}: Weyl fermions {n.sum()}, N_b - N_f = {m['difference']}, "
              f"anomaly violation {eo.anomaly(q, n, gi)[1]:.0e}")
        for c, w, counts, ms, sc, sols in readings(tab, d[m["index"]], simple, gi):
            print(f"  colour {c} weak {w}: solutions {counts}; with k_Y = 10/3:",
                  sum(abs(s[0] - 10 / 3) < 1e-3 for s in sols))
            if sols:
                k, free, f1, f2, y = sols[0]
                print(f"     k_Y {k:.4f}, free directions {free}, fractional fermions {f1}, "
                      f"scalars {f2}, 6c {np.round(y, 3).tolist()}")
                if not f1:
                    for t, v in masses(ms, sc, y).items():
                        print("     ", t, "number, conjugates, pairs, pairs with charged S", v)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--orbit", type=int)
    ap.add_argument("--cache")
    ap.add_argument("--tachyons", action="store_true")
    ap.add_argument("--spectra", type=int, nargs="*", default=[])
    ap.add_argument("--edge", type=int, nargs="*", default=[])
    args = ap.parse_args()
    if args.orbit is None:
        report()
        raise SystemExit
    data = start(args.orbit, args.cache)
    orb, gi = data["orb"], data["gi"]
    every, old = shifts(orb), ns.admissible(orb)
    first = weyl_orbits(every, data["simple"], gi)
    where = {int(k): int(x) for k, x in zip(every % 2 @ WEIGHT, first, strict=True)}
    reach = {where[int(k)] for k in old @ WEIGHT}
    roots = [r for f in data["simple"] for r in eo.root_system(f, gi)]
    sm = [int(j) for j in np.unique(first)
          if eo.has_colour_and_weak([r for r in roots if eo.even(r, every[j])], gi)]
    print("classes", len(every), "in admissible()", len(old), "Weyl orbits", len(set(first)),
          "with colour and weak", len(sm), "of them not in admissible()", len(set(sm) - reach))
    if args.tachyons:
        free = [j for j in sm if not eo.tachyons(orb, every[j])]
        print("without tachyon candidates", len(free), "not in admissible()",
              len(set(free) - reach), [every[j].tolist() for j in free])
    for j in args.edge:
        t = [x for _, x in edge(orb, old[j]).values()]
        print("shift", j, "safe directions: only sector h", safe_directions(t[0]),
              "with theta^2 h", safe_directions(np.vstack(t)))
    for j in args.spectra:
        tab, diff = table(spectrum(data, old[j]))
        q, n, _, _ = split_table(tab)
        print("shift", j, "Weyl orbit", where[int(old[j] @ WEIGHT)], "Weyl fermions", n.sum(),
              "N_b - N_f", diff, f"anomaly {eo.anomaly(q, n, gi)[1]:.0e}")
        Path(args.cache, f"table{args.orbit}_{j}.pkl").write_bytes(pickle.dumps((tab, diff)))
