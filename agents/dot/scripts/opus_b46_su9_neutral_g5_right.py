"""Exact ordered right PCO sum for the isolated W18 genus-five component."""

import subprocess
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sp
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_neutral_g5_blocks import data
from opus_b46_su9_s_cover import current_components
from opus_b46_su9_w6_u_right import inputs


def opt_coeff(gram):
    w = sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    L = sp.diag(w.applyfunc(abs).T, w.T)
    z = (1 + sp.sqrt(-3)) / 2
    e = sp.eye(8)
    x = sum((e[:, i] for i in (0, 1, 2)), sp.zeros(8, 1))
    y = e[:, 4] - e[:, 5] + e[:, 6]
    p = [
        x + sp.sqrt(-3) * e[:, 3],
        (L - z * sp.eye(8)).nullspace()[0],
        (L - z**2 * sp.eye(8)).nullspace()[0],
        y + sp.sqrt(-3) * e[:, 7],
    ]
    p = [q.applyfunc(sp.simplify) for q in p]
    U = sp.Matrix.hstack(*p, *(q.conjugate() for q in p))
    ui = U.inv().applyfunc(sp.simplify)
    D = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
    DI = D.inv()
    labels = {}
    for i, j in combinations(range(8), 2):
        v = [0] * 4
        v[i % 4] += 1 if i < 4 else -1
        v[j % 4] += 1 if j < 4 else -1
        if sum(a * a for a in v) != 2:
            continue
        r = (0, 0) + tuple(-sp.Matrix([list(reversed(v))]) * DI)
        labels[r] = (i, j)
    assert len(labels) == 24
    sh = (U.T * U).applyfunc(sp.simplify)

    def mul(a, b):
        return (a * b - b * a).applyfunc(sp.expand)

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b, strict=True))

    def neg(a):
        return tuple(-x for x in a)

    def eps(a, b):
        x = sum(a[i] * b[i] * int(gram[i, i] // 2) for i in range(len(a))) + sum(
            a[i] * b[j] * gram[i, j] for i in range(len(a)) for j in range(i)
        )
        return 1 - 2 * (int(x) % 2)

    raw = {
        r: ((e[:, i] * e[:, j].T - e[:, j] * e[:, i].T) * sh).applyfunc(sp.expand)
        for r, (i, j) in labels.items()
    }
    roots = []
    for i in range(2, 6):
        roots.append(tuple(int(j == i) for j in range(6)))
    out = {}
    for r in roots:
        sr = tuple(reversed(-sp.Matrix([r[2:]]) * D))
        H = sp.diag(*sr, *neg(sr))
        P = raw[r]
        N = raw[neg(r)]
        assert mul(H, P) == 2 * P and mul(H, N) == -2 * N
        Z = mul(P, N)
        i = next(i for i in range(8) if H[i, i])
        c = sp.simplify(-H[i, i] / Z[i, i])
        assert (c * Z + H).applyfunc(sp.simplify) == sp.zeros(8)
        out[r] = P
        out[neg(r)] = c * N
    for sgn in (1, -1):
        for r in sorted(labels, key=lambda x: sgn * sum(x)):
            if not all(sgn * x >= 0 for x in r) or r in out:
                continue
            for b in roots:
                if sgn == -1:
                    b = neg(b)
                s = add(r, neg(b))
                if s in out:
                    out[r] = eps(s, b) * mul(out[s], out[b])
                    assert out[r] != sp.zeros(8)
                    break
            else:
                raise AssertionError(("not generated", r))
    assert set(out) == set(labels)
    for r, s in product(labels, repeat=2):
        t = add(r, s)
        if t in labels:
            assert mul(out[r], out[s]) == eps(r, s) * out[t], (r, s, t)
        elif t == (0,) * 6:
            v = tuple(reversed(-sp.Matrix([r[2:]]) * D))
            H = sp.diag(*v, *neg(v))
            assert mul(out[r], out[s]) == eps(r, s) * H
        else:
            assert mul(out[r], out[s]) == sp.zeros(8)
    solutions = []
    for D4_1, D4_3 in current_components():
        q = {}
        J = [sum(comp.values(), sp.zeros(8)) for comp in (D4_1, D4_3)]
        assert mul(*J).applyfunc(sp.simplify) == sp.zeros(8)
        assert all(sp.simplify(sp.trace(a * b)) == 0 for a, b in product(J, repeat=2))
        for plane, comp in ((0, D4_1), (2, D4_3)):
            for r, M in comp.items():
                V = (ui * M * U).applyfunc(sp.simplify)
                P = out[r]
                ix = next(i for i, x in enumerate(P) if x)
                c = sp.simplify(V[ix] / P[ix])
                assert c and (V - c * P).applyfunc(sp.simplify) == sp.zeros(8)
                q[plane, r] = c
        solutions.append(q)
    return eps, solutions


def factors(legs, pp, gram, roots, omission, eps, c):
    n = len(legs)
    gh = tuple(F(-1, 2) if i in omission[:2] else -1 for i in range(n))
    hra = tuple(
        tuple(v + (F(1, 2) if i in omission[:2] else 0) for v in x[2]) for i, x in enumerate(legs)
    )
    z = (0,) * 6

    @cache
    def pdot(a, b):
        return (sp.Matrix([a]) * gram * sp.Matrix(b))[0]

    def cross(a, v):
        j, r = a
        if j < 0:
            return 0
        x = pdot(r, tuple(pp[v])) + hra[v][j] - gh[v]
        assert x.is_Integer and x >= 0, (a, v, x)
        return int(x)

    def pcpc(a, b):
        j, r = a
        k, s = b
        return 0 if min(j, k) < 0 else int(pdot(r, s)) + int(j == k) - 1

    opts = tuple(
        ((-1, z),)
        if i in omission
        else tuple((j, r) for j, s in enumerate(roots) for r in s if cross((j, r), i) == 0)
        for i in range(n)
    )
    K = {}
    C = {}
    for i in range(n):
        for a, (j, r) in enumerate(opts[i]):
            C[i, a] = c.get((j, r), sp.S.One)
    for i, k in combinations(range(n), 2):
        for a, b in product(range(len(opts[i])), range(len(opts[k]))):
            v = opts[i][a]
            w = opts[k][b]
            ex = cross(v, k) + cross(w, i) + pcpc(v, w)
            j, r = v
            ell, s = w
            sg = eps(r, s) * (-1 if j > ell >= 0 else 1) * (-1 if cross(w, i) % 2 else 1)
            K[i, k, a, b] = (sg, ex)
    return opts, C, K


def exact_small(legs, pp, gram, roots, eps, c, positions):
    # Move the remaining scalar in picture -1 through all four choices.
    def f0(out, ex, i, j):
        if positions[i] is None:
            return out
        if positions[j] is None:
            return out * (-1) ** (ex % 2)
        return out * sp.sympify(positions[i] - positions[j]) ** ex

    out = []
    target = tuple(-sum(v[k] for v in pp) for k in range(6))
    for un in (1, 2, 3, 4):
        omit = (0, 5, un)
        opts, C, K = factors(legs, pp, gram, roots, omit, eps, c)
        q = 0
        feasible = 0
        for seq in product(*map(range, map(len, opts))):
            rs = [opts[i][a] for i, a in enumerate(seq)]
            if sorted(j for j, r in rs if j >= 0) != [0, 1, 2]:
                continue
            if tuple(sum(r[k] for j, r in rs) for k in range(6)) != target:
                continue
            feasible += 1
            g = sp.prod(C[i, a] for i, a in enumerate(seq))
            for i, j in combinations(range(6), 2):
                sign, e = K[i, j, seq[i], seq[j]]
                g = f0(sign * g, e, i, j)
            q += g
        # The base correlator uses all ETAs in canonical minus picture.
        out.append((un, feasible, sp.simplify(q)))
    return out


def evaluate(dat, omit, eps, c, mode, positions, engine, *, P=100000081):
    ns, legs, pp, gram, roots = dat
    opts, C, K = factors(legs, pp, gram, roots, omit, eps, c)
    assert sp.isprime(P) and P % 12 == 1
    i3 = pow(int(sp.primitive_root(P)), (P - 1) // 3, P)
    rho_at = (1 + 2 * i3) % P
    assert rho_at * rho_at % P == P - 3

    def mod(x):
        part = sp.expand(x)
        vals = part.as_real_imag()
        re, im = map(F, (vals[0], sp.simplify(vals[1] / sp.sqrt(3))))

        def cv(z):
            return z.numerator * pow(z.denominator, -1, P) % P

        return (cv(re) + rho_at * cv(im)) % P

    sc = lcm(*(x.denominator for p in pp for x in p))
    n = len(legs)
    target = tuple(int(-sum(p[j] for p in pp) * sc) for j in range(6))
    counts = tuple(int(-1 - sum(h[j] for g, u, h in legs)) for j in range(3))
    # Order first few restrictive legs for efficient enumeration, while
    # position and OPE signs still use the labelled worldsheet order.
    perm = sorted(range(n), key=lambda i: (len(opts[i]), i))
    lines = [f"{P} {n}", " ".join(map(str, counts + target))]
    for i in perm:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            inr = tuple(int(j == k) for k in range(3)) + tuple(int(sc * x) for x in r)
            lines.append(" ".join(map(str, (*inr, mod(C[i, a])))))
    for i, j in combinations(perm, 2):
        for a, b in product(range(len(opts[i])), range(len(opts[j]))):
            if i < j:
                s, e = K[i, j, a, b]
                d = positions[i] - positions[j]
            else:
                s, e = K[j, i, b, a]
                d = positions[j] - positions[i]
            lines.append(str(s * pow(d, e, P) % P))
    proc = subprocess.run(
        [str(engine)], input="\n".join(lines) + "\n", capture_output=True, text=True, check=True
    )
    s = proc.stdout.split()
    print(
        "evaluation",
        mode,
        positions,
        P,
        "root sqrt(-3)",
        rho_at,
        "count",
        s[0],
        "residue",
        s[1],
        flush=True,
    )
    return int(s[0]), int(s[1])


def cross_check(saved, right, mom, eps, coefficients):
    fibres, gram = inputs(saved, right, mom)
    b, x, a = sp.symbols("b x a")
    for mode, c in enumerate(coefficients):
        for g in ((3, 0), (3, 1)):
            legs, pp = fibres[2, g]
            root = tuple(-sum(v[j] for v in pp) if j < 2 else 0 for j in range(6))
            roots = ([r for j, r in c if j == 0], [root], [r for j, r in c if j == 2])
            zeta = (1 + (-1) ** (mode + (g == (3, 0))) * sp.sqrt(-3)) / 2
            want = b * (b - 1) * (x - zeta * a)
            polys = [
                q for _, _, q in exact_small(legs, pp, gram, roots, eps, c, (b, 0, x, a, None, 1))
            ]
            rat = sp.simplify(polys[0].subs({a: 0, b: 2, x: 3}) / 6)
            assert rat and all(sp.simplify(sp.together(q - rat * want)) == 0 for q in polys)
    print(
        "Both signed current frames reproduce both known W6 polynomials in all four pictures",
        flush=True,
    )


def run(saved, right, mom, *, control=True):
    dat = data(saved, right, mom)
    eps, coeff = opt_coeff(dat[3])
    roots = dat[4]
    assert all(not sum(r[j] for r in roots[1]) for j in range(6))
    for c in coeff:
        assert all(tuple(r for r in roots[j] if (j, r) in c) == roots[j] for j in (0, 2))
    if control:
        cross_check(saved, right, mom, eps, coeff)
    positions = [
        tuple(range(18, 0, -1)),
        (141, 120, 105, 90, 88, 65, 57, 51, 43, 38, 27, 17, 14, 9, 7, 5, 4, 0),
        (
            -8001,
            -7999,
            -2001,
            32000,
            -1999,
            3999,
            4001,
            19000,
            -5001,
            999,
            6999,
            12000,
            -4999,
            1001,
            7001,
            10000,
            16000,
            27000,
        ),
    ]
    with TemporaryDirectory() as path:
        engine = Path(path) / "pcosum"
        source = Path(__file__).with_suffix(".cpp")
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source), "-o", str(engine)],
            check=True,
        )
        profiles = []
        for mode, c in enumerate(coeff):
            vals = []
            for x in positions:
                a = evaluate(dat, (11, 15, 3), eps, c, mode, x, engine)
                b = evaluate(dat, (11, 15, 7), eps, c, mode, x, engine)
                assert a == b and a[0] == 3110400
                vals.append(a[1])
            profiles.append(vals)
    assert profiles == [[38920673, 30313517, 66085117], [18226999, 14350873, 81935377]]
    det = (profiles[0][0] * profiles[1][1] - profiles[1][0] * profiles[0][1]) % 100000081
    assert det == 86374955
    print("Nonzero and nonproportional right blocks, modular determinant", det, flush=True)
    return profiles


if __name__ == "__main__":
    run(*rebuild())
