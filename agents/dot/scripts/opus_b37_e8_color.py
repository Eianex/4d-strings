"""An explicit rootless D1=3 E8^3 example with two commuting SU(3)_6s.

Against Opus 8abc584. The two order-six E8 blocks were constructed from
pairs of orthogonal six-orbits with cross-Gram row (1,-1,-1,0,0,0).
A third E8 has two rotated and two fixed A2s; use the diagonal F plane.
"""

from collections import Counter
from fractions import Fraction
from itertools import product

import sympy as sp

# isort: split
from strings4d import front_a3 as fa

# isort: split
from strings4d import front_b25 as b25

# isort: split
from strings4d import front_b37 as b37

# isort: split
from strings4d import z6ii_chirality as zc

# isort: split
from strings4d.leech import _int_row_reduce

# isort: split
from strings4d.niemeier_completion import GluedModelNiemeier

# isort: split
from strings4d.rigid_wilson_lines import cartan

W = sp.Matrix(
    [
        [1, 0, 1, 1, 1, 1, 1, 1],
        [0, 0, 0, 0, 0, 0, 1, 0],
        [0, 1, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 1, 1, 0, 0],
        [0, 0, 1, 0, 0, 0, 0, 0],
        [-1, -1, -2, -2, -2, -2, -1, 0],
        [2, 2, 3, 4, 3, 2, 1, 0],
        [-2, -3, -4, -6, -4, -3, -2, -1],
    ]
)
W3 = sp.Matrix(
    [
        [1, 0, 0, 0, 0, 0, 0, 0],
        [-1, -2, -2, -3, -2, -1, 0, 0],
        [0, 0, 1, 0, 0, 0, 0, 0],
        [0, 1, 0, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 0, 0, 0],
        [0, 0, 0, 0, 0, 1, 0, 0],
        [1, 1, 2, 3, 2, 1, 1, 1],
        [-2, -3, -4, -6, -5, -4, -3, -2],
    ]
)
T = cartan("E", 8)
SHIFT = (0, 0, 1, 0, 1, 1)
ALPHA = (-2, -3, -4, -6, -5, -4, -3, -2)
BETA = (-1, -2, -2, -4, -3, -2, -1, -1)
ZETA = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


def pair_patterns():
    """All positive-semidefinite cross Grams of two orthogonal six-orbits."""
    cos2 = (2, 1, -1, -2, -1, 1)
    admissible = []
    for row in product((-1, 0, 1), repeat=6):
        if sum(row) != -1 or sum(x * x for x in row) > 4:
            continue
        # 2|DFT(row)_k|² <= 8 is the exact Schur complement test.
        norms = [
            sum(row[i] * row[j] * cos2[(k * (i - j)) % 6] for i in range(6) for j in range(6))
            for k in range(6)
        ]
        if max(norms) <= 8:
            admissible.append(row)
    reps = {}
    for row in admissible:
        sym = [row[i:] + row[:i] for i in range(6)]
        sym += [tuple(reversed(r)) for r in sym]
        key = min(sym)
        reps.setdefault(key, []).append(row)
    assert sorted(map(len, reps.values())) == [6, 6, 12]
    from sympy.matrices.normalforms import hermite_normal_form

    found = []
    for row in reps:
        B = sp.Matrix(6, 6, lambda i, j, row=row: row[(j - i) % 6])
        G = sp.BlockMatrix([[2 * sp.eye(6), B], [B.T, 2 * sp.eye(6)]]).as_explicit()
        ix = G.rref()[1]
        H = G.extract(ix, ix)
        cov = G[:, ix]
        basis = hermite_normal_form(cov.T).T
        J = basis * H.inv() * basis.T
        shift = [i // 6 * 6 + (i + 1) % 6 for i in ix]
        coords = cov * basis.inv()
        w = coords[list(ix), :].inv() * coords[shift, :]
        assert w * J * w.T == J and w**6 == sp.eye(len(ix))
        assert all((w**3 * J)[j, j] % 2 == 0 for j in range(len(ix)))
        _, u, r = _int_row_reduce((w - sp.eye(w.rows)).tolist())
        f = sp.Matrix(u[r:])
        detfixed = (f * J * f.T).det()
        found.append((len(ix), int(J.det()), int(detfixed)))
        print("pair pattern", row, "rank/det/fixed det", found[-1], flush=True)
    assert sorted(found) == [(8, 1, 12), (8, 16, 12), (12, 729, 108)]


def model():
    z = sp.zeros(1, 16)
    u = z.row_join(sp.Matrix([[-1, 0, -1, 0, -1, -1, 0, 0]]))
    v = z.row_join(sp.Matrix([[1, 0, 0, 0, 1, 0, 0, 0]]))
    m = GluedModelNiemeier("E8^3", u, v, sp.diag(W, W, W3))
    assert b37.is_six_a(m.element) and m.g_cubed_even()
    assert abs(m.gram.det()) == 1 and zc.invariant_basis(m, 1)[1].det() == 1728
    return m


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0] + a[1] * b[1])


def neg(a):
    return (-a[0], -a[1])


def conj(a):
    return (a[0] + a[1], -a[1])


def current_pair(h):
    b = sp.Matrix(8, 8, lambda i, j: T[i, j] if i < j else T[i, i] / 2 if i == j else 0)
    u = (b + W * b * W.T).applyfunc(lambda x: x % 2)
    u = sp.Matrix(8, 8, lambda i, j: u[i, j] if i < j else 0)
    _, bb, r = _int_row_reduce((W - sp.eye(8)).tolist())
    fixed = sp.Matrix(bb[r:])
    # Standard lift trivial on fixed lattice. The character is chosen
    # in the E8 block, which is an orthogonal unimodular factor of Gamma.
    ell = sp.Matrix([0, 0, 0, 0, 0, 0, 1, 0])
    assert all((f * u * f.T + f * ell)[0] % 2 == 0 for f in [fixed.row(j) for j in range(2)])

    def orbit(a):
        a = sp.Matrix([a])
        e = {}
        coef = (1, 0)
        for _ in range(6):
            e[tuple(a)] = coef
            n = (6 * a * T * h.T)[0]
            assert n.is_Integer
            phase = int(n + 3 * ((a * u * a.T + a * ell)[0] % 2)) % 6
            coef = mul(coef, ZETA[phase])
            a = a * W
        assert coef == (1, 0) and len(e) == 6 and tuple(a) in e
        rows = [sp.Matrix([z]) for z in e]
        assert sp.Matrix.vstack(*rows) * T * sp.Matrix.vstack(*rows).T == 2 * sp.eye(6)
        return e, sum(rows, sp.zeros(1, 8))

    def bracket(e, f):
        out = {}
        for a, x in e.items():
            for d, y in f.items():
                z = tuple(v + w for v, w in zip(a, d, strict=True))
                a1, d1 = sp.Matrix([a]), sp.Matrix([d])
                k = (a1 * T * d1.T)[0]
                if k == -1:
                    t = mul(x, y)
                    if (a1 * b * d1.T)[0] % 2:
                        t = neg(t)
                    out[z] = add(out.get(z, (0, 0)), t)
                else:
                    assert k != -2  # these brackets have no Cartan terms
        return {z: x for z, x in out.items() if x != (0, 0)}

    def dual(e):
        # Frenkel-Kac convention [e_a,e_-a] = -a.
        return {tuple(-r for r in a): neg(conj(x)) for a, x in e.items()}

    e, h1 = orbit(ALPHA)
    f, h2 = orbit(BETA)
    assert h1 * T * h2.T == sp.Matrix([[-6]])
    assert h1 * T * h1.T == h2 * T * h2.T == sp.Matrix([[12]])
    # Orthogonal orbit gives [E,F]=sum roots, coefficient modulus 1.
    # Exact Q(zeta6) Serre and crossed-bracket tests prove full A2,
    # not just its action on the family subspace.
    assert not bracket(e, dual(f)) and not bracket(f, dual(e))
    x = bracket(e, f)
    assert len(x) == 6 and not bracket(e, x) and not bracket(f, x)
    print("A2 level6 coroots", list(h1), list(h2), "third orbit", len(x), flush=True)
    return h1, h2


def den_a2():
    # rho - w rho for A2, signs from three positive roots.
    out = Counter({(0, 0): 1})
    for r in [(2, -1), (-1, 2), (1, 1)]:
        new = Counter(out)
        for a, n in out.items():
            new[tuple(x - y for x, y in zip(a, r, strict=True))] -= n
        out = new
    return {a: n for a, n in out.items() if n}


def decomposition(weights, weak_a2):
    d = den_a2()
    d2 = d if weak_a2 else {(0,): 1, (-2,): -1}
    out = Counter()
    for a, n in weights.items():
        for (p, s), (q, t) in product(d.items(), d2.items()):
            v = tuple(x + y for x, y in zip(a, p + q, strict=True))
            if min(v) >= 0:
                out[v] += n * s * t
    return {k: v for k, v in sorted(out.items()) if v}


def main():
    pair_patterns()
    m = model()
    ib, ig = zc.invariant_basis(m, 1)
    h = sp.Matrix([SHIFT]) * ib / 6
    hs = []
    for i in [0, 1]:
        for s in current_pair(h[:, 8 * i : 8 * i + 8]):
            hs.append(sp.zeros(1, 8 * i).row_join(s).row_join(sp.zeros(1, 22 - 8 * i)))
    shifts = b25.chiral_shifts(m)
    assert len(shifts) == 8 and SHIFT in shifts.values()
    for a in shifts.values():
        sh = sp.Matrix([a]) * ib / 6
        for i in (0, 1):
            current_pair(sh[:, 8 * i : 8 * i + 8])
    orb = b25.orbifold(m, SHIFT, "Z6-II")
    assert orb.closure_defect() < 1e-10
    # The modular engine LLL-reduces its I basis, independently of zc.
    ib_engine = orb.I.basis * m.coords
    ig_engine = ib_engine * m.form * ib_engine.T
    C = sp.Matrix.vstack(*hs) * m.form * ib_engine.T * ig_engine.inv()
    assert all(t.is_Integer for t in C) and C * ib_engine == sp.Matrix.vstack(*hs)
    spec = fa.spectrum(orb)
    assert fa.supersymmetries(orb, spec) == 1
    assert fa.tachyons(orb) == 0 and b25.anomaly_free(spec)
    gv = fa.gauge_bosons(spec)
    assert {k: sum(v.values()) for k, v in gv.items()} == {0: 100}
    assert b25.family_profile(spec) == Counter({(0, 3, 0, 0, 3): 27})
    print("100 vectors, anomaly free, 27 charges net 3 each", flush=True)
    # Sum all other charges; net indices per CPT-closed sector pair.
    for weak_a2 in (True, False):
        total = Counter()
        for ks in b25.PAIRS:
            ws = Counter()
            for k in ks:
                for (ch, r, _), n in spec[k].items():
                    if r[0] not in (Fraction(1, 2), Fraction(-1, 2)):
                        continue
                    w = tuple(C * sp.Matrix(ch))
                    assert all(t.is_Integer for t in w)
                    if not weak_a2:
                        w = w[:3]
                    ws[w] += n * (1 if r[0] < 0 else -1)
            simple = (
                [(2, -1, 0, 0), (-1, 2, 0, 0), (0, 0, 2, -1), (0, 0, -1, 2)]
                if weak_a2
                else [(2, -1, 0), (-1, 2, 0), (0, 0, 2)]
            )
            for v, n in ws.items():
                for j, root in enumerate(simple):
                    assert ws[tuple(x - v[j] * a for x, a in zip(v, root, strict=True))] == n
            ds = decomposition(ws, weak_a2)
            total.update(ds)
            print("A2x" + ("A2" if weak_a2 else "A1"), "sectors", ks, ds, flush=True)
        net = {k: v for k, v in total.items() if v}
        expect = (
            {
                (0, 1, 0, 1): -9,
                (1, 0, 1, 0): 9,
                (0, 0, 0, 3): 1,
                (0, 0, 3, 0): -1,
                (0, 3, 0, 0): 1,
                (3, 0, 0, 0): -1,
            }
            if weak_a2
            else {
                (0, 1, 0): -9,
                (0, 1, 1): -9,
                (1, 0, 0): 9,
                (1, 0, 1): 9,
                (0, 3, 0): 1,
                (3, 0, 0): -1,
            }
        )
        assert net == expect
        print("net total", net, flush=True)


if __name__ == "__main__":
    main()
