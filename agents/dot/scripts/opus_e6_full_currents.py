"""Reconstruct the physical current OPE of Opus-b R5031 in the parent VOA."""

import argparse
import runpy
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import sympy as sp
from opus_two_codes_ternary_cycle import lifts

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d.leech import short_vectors_exact


def data(m):
    M, G = m.gram, m.action_in_basis(1)
    n = M.rows
    B = sp.Matrix(n, n, lambda i, j: M[i, j] if i > j else (M[i, i] / 2 if i == j else 0))
    d = (G * B * G.T - B).applyfunc(lambda x: int(x) % 2)
    a, _, _, _ = lifts(M, G, sp.eye(n))
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if d[i, j]]
    form = m.form[:24, :24]
    coords = m.form * m.coords.T * M.inv()
    roots = set()
    for i in range(0, 24, 6):
        g = form[i : i + 6, i : i + 6]
        for c in short_vectors_exact(g.tolist(), 2):
            r = sp.zeros(1, 24)
            r[:, i : i + 6] = sp.Matrix([c])
            if (r * form * r.T)[0] == 2 and not any((r * form * p.T)[0] for p in (m.ku, m.kw)):
                p = r.row_join(sp.zeros(1, 6))
                row = p * coords
                assert row * m.coords == p and all(x.q == 1 for x in row)
                roots.add(tuple(row))
    todo = roots.copy()
    orbits = []
    while todo:
        r = min(todo)
        o = [r]
        while (q := tuple(sp.Matrix([o[-1]]) * G)) != r:
            assert q in todo
            o.append(q)
        todo.difference_update(o)
        orbits.append(o)
    signs = {
        r: (sum(a[i] * r[i] for i in range(n)) + sum(r[i] * r[j] for i, j in pairs)) % 2
        for r in roots
    }
    return M, B, orbits, signs


K = sp.QQ.algebraic_field(sp.sqrt(-3))
Z = K.from_sympy((1 + sp.sqrt(-3)) / 2)
POW = [Z**j for j in range(6)]


def currents(m, d, shift):
    M, _, orbits, signs = d
    orb = f25.orbifold(m, shift, "Z6-II")
    F = sp.Matrix(orb.I.basis.tolist())
    h = sp.Matrix([orb.h])
    XM = F * M
    weights = defaultdict(list)
    for o in orbits:
        phases = []
        cumul = 0
        for r in o:
            phases.append(POW[cumul])
            q = 6 * (h * M * sp.Matrix(r))[0]
            assert q.q == 1
            cumul = (cumul + 3 * int(signs[r]) + int(q)) % 6
        if not cumul:
            v = tuple(XM * sp.Matrix(o[0]))
            assert all(tuple(XM * sp.Matrix(r)) == v for r in o)
            weights[v].append(([K.zero] * M.rows, dict(zip(o, phases, strict=True))))
    for b in F.tolist():
        weights[(0,) * F.rows].append(([K(int(i)) for i in b], {}))
    return orb, weights


def algebra(M, B):
    metric = {}
    cocycle = {}

    def product(x, y):
        key = (x, y)
        if key not in metric:
            metric[key] = int((sp.Matrix([x]) * M * sp.Matrix(y))[0])
        return metric[key]

    def eps(x, y):
        key = (x, y)
        if key not in cocycle:
            cocycle[key] = (-1) ** (int((sp.Matrix([x]) * B * sp.Matrix(y))[0]) % 2)
        return cocycle[key]

    def action(H, r):
        return sum((c * int(x) for c, x in zip(H, M * sp.Matrix(r), strict=True) if x), K.zero)

    def bracket(u, v):
        H, X = u
        T, Y = v
        out = {r: action(H, r) * val for r, val in Y.items()}
        for r, val in X.items():
            out[r] = out.get(r, K.zero) - action(T, r) * val
        C = [K.zero] * M.rows
        for r, x in X.items():
            for s, y in Y.items():
                k = product(r, s)
                if k not in (-1, -2):
                    continue
                z = x * y * eps(r, s)
                if k == -2:
                    assert tuple(-t for t in r) == s
                    C = [c + int(t) * z for c, t in zip(C, r, strict=True)]
                else:
                    t = tuple(a + b for a, b in zip(r, s, strict=True))
                    out[t] = out.get(t, K.zero) + z
        return C, {r: c for r, c in out.items() if c}

    def bilinear(u, v):
        H, X = u
        T, Y = v
        val = sum(
            (
                a * b * int(M[i, j])
                for i, a in enumerate(H)
                for j, b in enumerate(T)
                if a and b and M[i, j]
            ),
            K.zero,
        )
        return val + sum(
            (
                a * Y.get(tuple(-t for t in r), K.zero) * eps(r, tuple(-t for t in r))
                for r, a in X.items()
            ),
            K.zero,
        )

    return bracket, bilinear


def certificate(m, d, shift, spec):
    M, B, _, _ = d
    orb, weights = currents(m, d, shift)
    count = Counter({q: len(v) for q, v in weights.items()})
    target = Counter()
    vectors = fa.gauge_bosons(spec)
    assert set(vectors) == {0}
    for (q, _), n in vectors[0].items():
        target[tuple(sp.Rational(x) for x in q)] += n
    assert target == count, (shift, count, target)
    neutral = weights.pop((0,) * 6)
    assert all(len(v) == 1 for v in weights.values())
    E = {q: v[0] for q, v in weights.items()}

    def neg(q):
        return tuple(-x for x in q)

    bracket, metric = algebra(M, B)
    neutral_pairs = sum(
        bool(c[1] or any(c[0])) for c in (bracket(u, v) for u, v in combinations(neutral, 2))
    )
    H = {q: bracket(e, E[neg(q)]) for q, e in E.items()}

    def eigen(h, u):
        out, dct = bracket(h, u)
        assert not any(out)
        t = next(iter(u[1]))
        scalar = dct.get(t, K.zero) / u[1][t]
        assert dct == {r: c * scalar for r, c in u[1].items() if scalar}
        return scalar

    divisors = {q: eigen(H[q], e) for q, e in E.items()}
    assert all(divisors.values())

    # Parent block support: each physical coroot has a level-one
    # contribution from each of the two permuted E6 components.
    def block(r):
        r_amb = sp.Matrix([r]) * m.coords
        loc = {i // 6 for i, t in enumerate(r_amb[:24]) if t}
        assert len(loc) == 1
        return loc.pop()

    blocks = {block(r) for e in E.values() for r in e[1]}
    assert len(blocks) == 2
    for q, (cartan, root_terms) in H.items():
        co = [K.to_sympy(t) for t in cartan]
        amb = sp.Matrix([co]) * m.coords
        assert not any(amb[24:])
        for b in range(4):
            t = sp.zeros(1, 30)
            t[:, 6 * b : 6 * b + 6] = amb[:, 6 * b : 6 * b + 6]
            row = t * m.form * m.coords.T * M.inv()
            assert row * m.coords == t
            h = (
                [K.from_sympy(x) for x in row],
                {r: c for r, c in root_terms.items() if block(r) == b},
            )
            level = K.to_sympy(2 * metric(h, h) / (divisors[q] ** 2))
            assert level == int(b in blocks)
    print("Level-one parent contributions from blocks", sorted(blocks), flush=True)
    lev = {q: K.to_sympy(2 * metric(H[q], H[q]) / (divisors[q] ** 2)) for q in E}
    A = {(p, q): K.to_sympy(2 * eigen(H[p], E[q]) / divisors[p]) for p in E for q in E}
    assert all(x.q == 1 for x in A.values())
    parts = []
    groups = []
    todo = set(E)
    while todo:
        t = todo.pop()
        part = [t]
        for p in part:
            new = sorted(q for q in todo if A[p, q] or A[q, p])
            part.extend(new)
            todo.difference_update(new)
        sig = (
            len(part),
            sp.Matrix([[A[p, q] for q in part] for p in part]).rank(),
            tuple(sorted(Counter(lev[q] for q in part).items())),
        )
        parts.append(sig)
        groups.append(tuple(part))
    print(
        "OPE",
        shift,
        "neutral",
        len(neutral),
        "noncommuting pairs",
        neutral_pairs,
        "factors",
        sorted(parts),
        flush=True,
    )
    assert len(neutral) == 14 and neutral_pairs == 0
    assert parts == [(6, 2, ((2, 6),))] * 3
    I_dual = sp.Matrix(orb.I.G.tolist()).inv()
    assert all((sp.Matrix([q]) * I_dual * sp.Matrix(q))[0] == sp.Rational(2, 3) for q in E)
    assert all((A[q, p] == A[p, q]) and A[p, q] in (-2, -1, 0, 1, 2) for p in E for q in E)
    return groups


def rectangles(groups, spec):
    """Necessary condition for a state transforming under two simple factors."""

    def add(x, y):
        return tuple(a + b for a, b in zip(x, y, strict=True))

    out = {}
    for sector, states in spec.items():
        charges = defaultdict(set)
        for (q, r, _), n in states.items():
            if n and r[0].denominator == 2:
                charges[r].add(q)
        count = 0
        for support in charges.values():
            for q in support:
                found = False
                for a, b in combinations(groups, 2):
                    for u in a:
                        if add(q, u) not in support:
                            continue
                        for v in b:
                            if add(q, v) in support and add(add(q, u), v) in support:
                                found = True
                count += found
        out[sector] = count
    print("Bifundamental rectangle support", out, flush=True)
    return out


def model(path):
    test = runpy.run_path(str(Path(path) / "tests/test_opus_b_two_codes.py"))
    return test["_e6_d1_three_model"]((1, 1, 2))


def go(path, matter=False):
    m = model(path)
    d = data(m)
    for a in f25.chiral_shifts(m).values():
        orb = f25.orbifold(m, a, "Z6-II")
        spec = fa.spectrum(orb) if matter else {0: orb.sector(0)}
        groups = certificate(m, d, a, spec)
        if matter:
            out = rectangles(groups, spec)
            assert out[1] == out[5] == 0


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("upstream")
    p.add_argument("--matter", action="store_true")
    args = p.parse_args()
    go(args.upstream, args.matter)
