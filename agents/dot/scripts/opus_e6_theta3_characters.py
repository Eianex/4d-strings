"""Resolve the semisimple characters of the E6 transposition's theta^3 spectrum."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Fr
from itertools import product
from types import MethodType

import sympy as sp
from opus_e6_full_currents import data, model

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d.leech import short_vectors_exact


def untwisted(m, d, orb):
    M, _, orbits, signs = d
    assert not any(m.ku[:, 12:24]) and not any(m.kw[:, 12:24])
    pair = [o for o in orbits if any((sp.Matrix([o[0]]) * m.coords)[:, 12:24])]
    assert sum(map(len, pair)) == 144
    acts = m.element[12:24, 12:24]
    roots6 = [sp.Rational(i, 6) for i in range(6)]
    xx = sp.Symbol("x")
    pol = acts.charpoly(xx).as_poly()
    mult = defaultdict(int)
    for d in (1, 2, 3, 6):
        f = sp.Poly(sp.cyclotomic_poly(d, xx), xx)
        while pol.rem(f).is_zero:
            pol = pol.exquo(f)
            for p in roots6:
                if int(p.as_numer_denom()[1]) == d:
                    mult[int(6 * p)] += 1
    assert pol.is_one and sum(mult.values()) == 12
    half = sp.S.Half
    rs = {}
    for hel in (half, -half):
        rs[hel] = Counter(
            int(6 * sum(x * sp.Rational(v) for x, v in zip(r, fa.Z6II_V, strict=True))) % 6
            for r in ((hel, *u) for u in product((half, -half), repeat=3))
            if sum(r) % 2 == 0
        )
        assert sorted(rs[hel].values()) == [1, 1, 1, 1]
        for n in range(6):
            assert sum(rs[hel][-x % 6] for x in (n, n + 3)) == sum(
                rs[hel][x % 6] for x in (n, n + 3)
            )
    h = sp.Matrix([orb.h])
    eigen = Counter(mult)
    for o in pair:
        step = sum(3 * signs[r] + 6 * (h * M * sp.Matrix(r))[0] for r in o) % 6
        assert step.q == 1
        eigen.update(i for i in range(6) if ((i * len(o) - step) % 6) == 0)
    assert sum(eigen.values()) == 156
    assert eigen[0] == eigen[3] == 24
    result = tuple(sum(n * eigen[-r % 6] for r, n in v.items()) for v in rs.values())
    assert result == (102, 102)
    assert eigen == {0: 24, 1: 27, 2: 27, 3: 24, 4: 27, 5: 27}
    return eigen, result


def exact_shell(m, orb):
    """Integer enumeration in the shifted dual of the 3-twist fixed lattice."""
    lat = orb.lats[3]
    F = lat.basis
    U = sp.Matrix(lat.dual_u.tolist())
    assert abs(U.det()) == 1
    D = U * lat.Ginv
    center = 3 * sp.Matrix([orb.h]) * m.gram * F.T * U.inv()
    pos = D * (lat.GL + lat.GR) * D.T
    ambient = D * F * m.coords
    out = Counter()
    for n in short_vectors_exact(pos.tolist(), 1, list(-center)):
        p = (sp.Matrix([n]) + center) * ambient
        r = p[:, 24:]
        if any(r):
            continue
        energy = (p * m.form * p.T)[0] / 2
        q = p[:, 12:24]
        pair = (q * m.form[12:24, 12:24] * q.T)[0] / 2
        out[pair, energy] += 1
    assert out == {(0, 0): 1, (0, sp.S.Half): 12, (sp.S.Half, sp.S.Half): 72}, out


def third_sector(m, orb):
    normal = orb._coset_vectors

    def refined(self, lat, D, dz, m0, cutL, cutR):
        B = (lat.basis * m.coords)[:, 12:24]
        G = B * m.form[12:24, 12:24] * B.T
        t = int(sp.ilcm(*(x.q for x in G)))
        mat = (G * t).tolist()
        out = []
        for key, Y, power, r, ch in normal(lat, D, dz, m0, cutL, cutR):
            pair = Fr(
                sum(
                    int(mat[i][j]) * y * z
                    for i, y in enumerate(Y)
                    for j, z in enumerate(Y)
                    if y and z
                ),
                2 * t * (D * lat.det) ** 2,
            )
            out.append((key, Y, power, r, ch + (pair,)))
        return out

    orb._coset_vectors = MethodType(refined, orb)
    raw = Counter()
    for (q, power, r), n in orb.expand(3, 0).items():
        if r[0].denominator == 2:
            raw[q[-1], power] += n
    assert set(raw) == {(0, 0), (0, Fr(1, 2)), (Fr(1, 2), Fr(1, 2))}
    assert abs(raw[(Fr(1, 2), Fr(1, 2))] + 288) < 1e-8
    spec = orb.sector(3)
    assert sum(n for (_, r, _), n in spec.items() if r[0].denominator == 2) == 118
    orb._coset_vectors = normal
    orb.__dict__.pop("_vec_cache", None)
    return spec


def characters(m, d, orb, s, fam_spec):
    M, _, orbits, signs = d
    X = (m.element**2)[12:18, 12:18]
    fixed = (X - sp.eye(6)).nullspace()
    assert X**3 == sp.eye(6) and len(fixed) in (0, 2, 4, 6)
    F = orb.I.basis
    Fa = F * m.coords
    h = sp.Matrix([orb.h])
    char = [Counter() for _ in range(3)]
    z = (0,) * 6
    char[0][z] = len(fixed)
    char[1][z] = char[2][z] = (6 - len(fixed)) // 2
    for o in orbits:
        rows = [r for r in o if any((sp.Matrix([r]) * m.coords)[:, 12:18])]
        if not rows:
            continue
        ph = sum(3 * signs[r] + 6 * (h * M * sp.Matrix(r))[0] for r in o) % 6
        assert ph % 2 == 0
        power = len(rows)
        q = tuple(F * M * sp.Matrix(rows[0]))
        for e in range(3):
            if (power * e - ph / 2) % 3 == 0:
                char[e][q] += 1
    assert [sum(c.values()) for c in char] == [24, 27, 27]
    assert char[2] == Counter({tuple(-x for x in q): n for q, n in char[1].items()})
    roots = {q for q, n in char[0].items() if any(q) and n}
    assert len(roots) == 18
    # Obtain the three six-root groups independently from the earlier exact
    # certificate design: sector-one triplet graph in the cached spectrum.
    fam = {tuple(map(sp.Rational, q)) for q, r, _ in fam_spec if r[0] == -1 / 2}
    sets = set()
    for t in fam:
        orbit = {t}
        todo = [t]
        for y in todo:
            add = {tuple(u + v for u, v in zip(y, r, strict=True)) for r in roots} & fam - orbit
            orbit |= add
            todo += sorted(add)
        sets.add(
            frozenset(
                r
                for y in orbit
                for r in roots
                if tuple(u + v for u, v in zip(y, r, strict=True)) in orbit
            )
        )
    assert len(sets) == 3 and {len(x) for x in sets} == {6}
    chars = (
        char[1:]
        + [Counter({**{q: 1 for q in st}, z: 2}) for st in sorted(sets, key=lambda x: sorted(x))]
        + [Counter({z: 1})]
    )
    V = Fa[:, 12:24] * m.form[12:24, 12:24] * Fa[:, 12:24].T * sp.Matrix(orb.I.G.tolist()).inv()
    assert V**2 == V
    for hel in (sp.S.Half, -sp.S.Half):
        obs = Counter()
        for (q, r, _), n in s.items():
            if r[0] == hel:
                obs[tuple(sp.Matrix([q[:-1]]) * V.T)] += n
        labels = sorted(set(obs).union(*(set(d) for d in chars)))
        A = sp.Matrix([[d[q] for d in chars] for q in labels])
        y = sp.Matrix([obs[q] for q in labels])
        vals, params = A.gauss_jordan_solve(y)
        target = [0, 1, 1, 1, 1, 8] if hel == sp.S.Half else [1, 0, 1, 1, 1, 8]
        assert vals == sp.Matrix(target) and not len(params)


MODEL = None
DATA = None


def one(a):
    orb = f25.orbifold(MODEL, a, "Z6-II")
    fam = orb.sector(1)
    eigen, matter = untwisted(MODEL, DATA, orb)
    exact_shell(MODEL, orb)
    s = third_sector(MODEL, orb)
    characters(MODEL, DATA, orb, s, fam)
    print(
        a,
        sorted(eigen.items()),
        matter,
        "theta3: T vs conjugate + three adjoints + 8 singlets",
        flush=True,
    )


def run(upstream, jobs):
    global MODEL, DATA
    MODEL = model(upstream)
    DATA = data(MODEL)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(one, f25.chiral_shifts(MODEL).values()))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("upstream")
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    run(args.upstream, args.jobs)
