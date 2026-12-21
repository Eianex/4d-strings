"""Toral resolution of the E6 transposition's eight commuting U(1)s."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, permutations

import sympy as sp
from opus_e6_full_currents import data, model
from opus_two_codes_ternary_cycle import lifts
from opus_two_codes_ternary_levels import twist_data

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d.leech import short_vectors_exact


def toralize(m):
    M = m.gram
    G = m.action_in_basis(1)
    ident = sp.eye(28)
    B = sp.Matrix(28, 28, lambda i, j: M[i, j] if i > j else M[i, i] / 2 if i == j else 0)
    g0 = m.form[:6, :6]
    w = m.element[:6, :6]
    roots = []
    for v in short_vectors_exact(g0.tolist(), 2):
        r = sp.Matrix([v])
        if (r * g0 * r.T)[0] == 2 and all((r * g0 * k[:, :6].T)[0] == 0 for k in (m.ku, m.kw)):
            roots.append(r)

    def S(r):
        return sp.eye(6) - g0 * r.T * r

    for a, b, c, d in permutations(roots, 4):
        if (
            (a * g0 * b.T)[0] != -1
            or (c * g0 * d.T)[0] != -1
            or any((r * g0 * t.T)[0] for r in (a, b) for t in (c, d))
        ):
            continue
        if S(a) * S(b) * S(c) * S(d) == w:
            break
    else:
        raise AssertionError
    conv = m.form * m.coords.T * M.inv()
    A = [r.row_join(sp.zeros(1, 24)) * conv for r in (a, b, c, d)]
    g1 = m.form[6:12, 6:12]
    w1 = m.element[6:12, 6:12]
    r1 = []
    for v in short_vectors_exact(g1.tolist(), 2):
        r = sp.Matrix([v])
        if (r * g1 * r.T)[0] == 2 and all((r * g1 * k[:, 6:12].T)[0] == 0 for k in (m.ku, m.kw)):
            r1.append(r)
    for e, f in permutations(r1, 2):
        if (
            (e * g1 * f.T)[0] != -1
            or (e * g1 * (e * w1).T)[0] != 0
            or (e * g1 * (f * w1).T)[0] != 0
        ):
            continue
        u1 = (sp.eye(6) - g1 * e.T * e) * (sp.eye(6) - g1 * f.T * f)
        if all(r * u1 == r * w1**2 for r in (e, f)):
            break
    else:
        raise AssertionError
    A += [sp.zeros(1, 6).row_join(r).row_join(sp.zeros(1, 18)) * conv for r in (e, f)]
    assert all(x.q == 1 for r in A for x in r)
    T = [ident - M * r.T * r for r in A]
    U = T[0] * T[1] * T[2] * T[3] * T[4] * T[5]
    assert U * m.coords == m.coords * sp.diag(w, u1, sp.eye(18))
    R = U.inv() * G
    assert R**6 == ident and all(r * R**2 == r for r in A[4:])
    aa, _, _, _ = lifts(M, G, ident)
    ar, _, _, _ = lifts(M, R, ident)

    def q(X, al, r):
        D = (X * B * X.T - B).applyfunc(lambda x: int(x) % 2)
        return (
            sum(x * y for x, y in zip(al, r, strict=True))
            + sum(D[i, j] * r[i] * r[j] for i in range(28) for j in range(i + 1, 28))
        ) % 2

    def qu(r):
        v = 0
        for a, W in zip(A, T, strict=True):
            v += (r * M * a.T)[0] * (a * B * r.T)[0]
            r = r * W
        return v % 2

    def dp(r):
        return (q(G, aa, r) - qu(r) - q(R, ar, r * U)) % 2

    line = sp.Matrix([[dp(ident.row(i)) for i in range(28)]])
    assert all(
        dp(ident.row(i) + ident.row(j)) == (line[i] + line[j]) % 2
        for i in range(28)
        for j in range(i + 1, 28)
    )
    s0 = line * M.inv() / 2
    J = sp.Matrix.vstack(*A, *(r * R for r in A[4:]))
    Pa = M * J.T * (J * M * J.T).inv() * J
    delta = sum(A[:4], sp.zeros(1, 28)) / 3 + sum((r + r * R for r in A[4:]), sp.zeros(1, 28)) / 6
    fix = sum((R**i for i in range(6)), sp.zeros(28)) / 6
    s = (s0 * (ident - Pa)) * fix + delta
    assert s * R == s and all(x.q == 1 for x in 6 * s) and not any((s * m.coords)[:, 24:])
    assert not any((s0 * m.coords)[:, 24:])
    return R, s, tuple(line)


def spectrum(a):
    m, R, s, _ = MODEL
    o = f25.orbifold(m, a, "Z6-II")
    real = Counter(twist_data(R)) - Counter(twist_data(m.theta))
    angles = []
    for t, k in sorted(real.items()):
        if 0 < t < sp.S.Half:
            angles += [fa.Fr(t)] * k
        elif t == sp.S.Half:
            assert k % 2 == 0
            angles += [fa.Fr(t)] * (k // 2)
    n = fa.Orbifold(6, o.gram_l, o.gram_r, R, [0] * 28, angles, o.phiR, o.v)
    sh = sp.Matrix([o.h]) + s
    assert sh * R == sh
    assert n.I.signature == (12, 0) and all(x.q == 1 for x in 6 * sh)
    n.h = [fa.Fr(x) for x in sh]
    spec = fa.spectrum(n)
    F = n.I.basis
    K = o.I.basis
    P = K * m.gram * F.T * sp.Matrix(n.I.G.tolist()).inv()
    assert P * F == K
    # Rotation conjugation commutes with the old fixed Cartan (orthogonal to A2^2).
    oldspec = fa.spectrum(o) if COMPARE else None
    for k, s0 in spec.items() if oldspec is not None else ():
        flat = Counter()
        for (q, r, _), k0 in s0.items():
            flat[tuple(sp.Matrix([q]) * P.T), r] += k0
        exp = Counter()
        for (q, r, _), k0 in oldspec[k].items():
            exp[tuple(map(sp.Rational, q)), r] += k0
        assert flat == exp, (a, k)
    assert fa.supersymmetries(n, spec) == 1 and f25.anomaly_free(spec)
    assert tuple(sum(v.values()) for v in spec.values()) == (496, 162, 0, 236, 0, 162)
    return a, spec, n.I.G, F, P


def characters(a, spec, gram, F):
    m, _, _, _ = MODEL
    M, _, orbits, signs = DATA
    orig = f25.orbifold(m, a, "Z6-II")
    h = sp.Matrix([orig.h])
    FF = F * m.coords
    FFpair = FF[:, 12:24]
    V = FFpair * m.form[12:24, 12:24] * FFpair.T * sp.Matrix(gram.tolist()).inv()
    assert V**2 == V and V.rank() == 4, (V.rank(), V**2 == V, V)
    W = sp.eye(12) - V

    def spl(q):
        row = sp.Matrix([q])
        return tuple(row * V.T), tuple(row * W.T)

    X = (m.element**2)[12:18, 12:18]
    n0 = len((X - sp.eye(6)).nullspace())
    z = (0,) * 12
    chars0 = [Counter({z: n0}), Counter({z: (6 - n0) // 2}), Counter({z: (6 - n0) // 2})]
    for o in orbits:
        rows = [r for r in o if any((sp.Matrix([r]) * m.coords)[:, 12:18])]
        if not rows:
            continue
        ph = sum(3 * signs[r] + 6 * (h * M * sp.Matrix(r))[0] for r in o) % 6
        assert ph % 2 == 0
        q, hid = spl(tuple(F * M * sp.Matrix(rows[0])))
        assert not any(hid)
        for e in range(3):
            if (len(rows) * e - ph / 2) % 3 == 0:
                chars0[e][q] += 1
    assert [sum(c.values()) for c in chars0] == [24, 27, 27]
    roots = {q for q in chars0[0] if any(q)}
    f = {tuple(map(sp.Rational, q)) for q, r, _ in spec[1] if r[0] == -1 / 2}
    sets = defaultdict(list)
    while f:
        x = min(f)
        f.remove(x)
        orb = {x}
        todo = [x]
        for y in todo:
            add = {tuple(u + v for u, v in zip(y, r, strict=True)) for r in roots}
            nex = add & f
            f -= nex
            orb |= nex
            todo += sorted(nex)
        assert len(orb) == 3
        group = frozenset(
            r for y in orb for r in roots if tuple(u + v for u, v in zip(y, r, strict=True)) in orb
        )
        qi = {spl(q)[1] for q in orb}
        assert len(qi) == 1
        sets[group].append(qi.pop())
    assert len(sets) == 3 and all(len(g) == 6 and len(v) == 9 for g, v in sets.items())
    groups = sorted(sets, key=lambda x: sorted(x))
    # T at negative helicity uses char e=1, custom gauge labels absorb conjugations.
    chars = (
        chars0[1:] + [Counter({**{q: 1 for q in st}, z: 2}) for st in groups] + [Counter({z: 1})]
    )
    obs = defaultdict(Counter)
    for (q, r, _), n in spec[3].items():
        if r[0] == -1 / 2:
            p, j = spl(q)
            obs[j][p] += n
    result = defaultdict(list)
    for j, v in sorted(obs.items()):
        labs = sorted(set(v).union(*(set(d) for d in chars)))
        E = sp.Matrix([[d[q] for d in chars] for q in labs])
        x, params = E.gauss_jordan_solve(sp.Matrix([v[q] for q in labs]))
        assert not len(params) and all(t.q == 1 and t >= 0 for t in x)
        for k, n in enumerate(x):
            if n:
                result[k].extend([j] * int(n))
    assert [len(result[k]) for k in range(6)] == [1, 0, 1, 1, 1, 8]
    T = result[0][0]
    adj = [result[2 + i][0] for i in range(3)]
    labs = [sets[g] for g in groups]

    return a, T, adj, labs, result[5], V


def templates(chosen, normal):
    for js in combinations(range(9), 3):
        take = set(js)
        yield [chosen if i in take else normal for i in range(9)]


def solve_affine(A, B):
    try:
        x, p = A.gauss_jordan_solve(B)
    except ValueError:
        return None
    b = x.subs({v: 0 for v in p})
    D = x.jacobian(p) if len(p) else sp.zeros(len(x), 0)
    return b, D


def minimum(b, D, H):
    if D.cols:
        b -= D * (D.T * H * D).inv() * D.T * H * b
    return b


def hypercharge_templates(x, data):
    a, T, adj, labs, singlets, V = x
    shift, spec, gram, F, _ = data
    assert shift == a and not any(T) and not any(y for r in adj for y in r)
    GL = sp.Matrix(gram.tolist())
    Z = (0,) * 12
    W = sp.eye(12) - V
    hidden = sp.Matrix.hstack(*V.T.nullspace())
    assert hidden.cols == 8
    H = 2 * hidden.T * GL * hidden
    out = []
    color = []
    extra = list(singlets)
    for (q, r, _), n in spec[0].items():
        if r[0] == -1 / 2:
            v = sp.Matrix([q])
            pq = tuple(v * V.T)
            hq = tuple(v * W.T)
            if pq == Z and hq != Z:
                extra.extend([hq] * n)
    base_colors = {}
    for c in range(3):
        A = sp.Matrix(labs[c]) * hidden
        cases = []
        for i, C in enumerate(templates(sp.Rational(-2, 3), sp.Rational(1, 3))):
            sol = solve_affine(A, sp.Matrix(C))
            if sol is None:
                continue
            b, D = sol
            u = minimum(b, D, H)
            color.append((c, i, (u.T * H * u)[0] + sp.Rational(2, 3)))
            cases.append((i, b, D))
        base_colors[c] = cases
    print("color alone bound", Counter(v[2] for v in color), flush=True)
    for c, w in permutations(range(3), 2):
        r = 3 - c - w
        A = sp.Matrix(labs[w]) * hidden
        for i, b, D in base_colors[c]:
            E = A * D
            q0 = A * b
            for j, W0 in enumerate(templates(sp.Rational(2, 3), sp.Rational(-1, 3))):
                rhs = sp.Matrix(W0) - q0
                if not D.cols and any(rhs):
                    continue
                sol = solve_affine(E, rhs)
                if sol is None:
                    continue
                u, T0 = sol
                h0 = minimum(b + D * u, D * T0, H)
                y = hidden * h0
                ky = (h0.T * H * h0)[0] + sp.Rational(2, 3)
                charges = Counter()
                for p in labs[w]:
                    charges[(sp.Matrix([p]) * y)[0] + sp.Rational(1, 3)] += 1
                for p in labs[r]:
                    charges[(sp.Matrix([p]) * y)[0]] += 3
                for p in extra:
                    charges[(sp.Matrix([p]) * y)[0]] += 1
                net = {
                    q: charges[q] - charges[-q]
                    for q in {abs(t) for t in charges}
                    if q and charges[q] != charges[-q]
                }
                out.append((ky, net, c, w, i, j, tuple(y)))
    matches = Counter(v[0] for v in out if v[1] == {1: 3})
    print(
        a,
        "templates",
        len(out),
        "minimum within template",
        min(v[0] for v in out),
        "SM index by level",
        matches,
        flush=True,
    )
    assert len(out) == 162 and matches == {sp.Rational(10, 3): 18, sp.Rational(22, 3): 144}
    witness = next(v for v in out if v[0] == sp.Rational(10, 3) and v[1] == {1: 3})
    yy = sp.Matrix([witness[-1]])
    c, w = witness[2:4]
    assert Counter((yy * sp.Matrix(q))[0] for q in labs[c]) == {
        sp.Rational(-2, 3): 3,
        sp.Rational(1, 3): 6,
    }
    assert Counter((yy * sp.Matrix(q))[0] - sp.Rational(1, 6) for q in labs[w]) == {
        sp.Rational(-1, 2): 6,
        sp.Rational(1, 2): 3,
    }
    assert (yy * GL * yy.T)[0] == sp.Rational(4, 3)
    print(
        "C,W indices and hidden Y in ambient root coordinates",
        witness[2:4],
        tuple(yy * F * MODEL[0].coords),
        flush=True,
    )
    return out


MODEL = None
DATA = None
COMPARE = False


def one(a):
    spec = spectrum(a)
    charges = characters(*spec[:4])
    print(a, "full U1 charge of T", charges[1], "adjoints", charges[2], flush=True)
    return hypercharge_templates(charges, spec)


def run(upstream, jobs, compare):
    global MODEL, DATA, COMPARE
    m = model(upstream)
    MODEL = (m, *toralize(m))
    DATA = data(m)
    COMPARE = compare
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        return list(pool.map(one, f25.chiral_shifts(m).values()))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("upstream")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--compare", action="store_true", help="Also run the original projected CFT.")
    a = p.parse_args()
    run(a.upstream, a.jobs, a.compare)
