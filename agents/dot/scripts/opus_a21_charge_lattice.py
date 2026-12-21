"""A21: exact massless charge-lattice and minimum hypercharge (Opus cb8c2b4).

Full-level quantization forces Phi = Y+T3+triality/3 into the even
Narain lattice; in the showcase even all net chiral weights generate
the entire projected charge lattice. Affine shortest vectors are
enumerated with exact rational LDL, not an arbitrary charge grid.
"""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from strings4d import front_a3 as fa
from strings4d import front_a9 as a9
from strings4d import front_a16 as a16
from strings4d import front_a18 as a18
from strings4d import front_a21 as a21
from strings4d import z6ii_chirality as zc
from strings4d.leech import _int_row_reduce


def basis(rows):
    den = sp.ilcm(*[sp.Rational(x).q for r in rows for x in r])
    b = hermite_normal_form((sp.Matrix(rows).T * den).applyfunc(int)).T / den
    return b


def rational(a):
    return sp.Matrix(
        [[sp.Rational(str(float(t))).limit_denominator(10000) for t in row] for row in a]
    )


def exact_shell(gram, center, bound):
    """All (center+Z^n) vectors of norm <= bound, via exact LDL."""
    if bound < 0:
        return []
    t, g = zc._reduced(gram)
    assert abs(t.det()) == 1 and g == t * gram * t.T
    c = center * t.inv()
    L, D = g.LDLdecomposition(hermitian=False)
    assert g == L * D * L.T
    n = g.rows
    x = [0] * n
    out = []

    def walk(j, left):
        if j < 0:
            v = sp.Matrix([x]) * t
            nn = (v * gram * v.T)[0]
            assert nn <= bound
            out.append((v, nn))
            return
        offset = c[j] + sum(x[k] * L[k, j] for k in range(j + 1, n))
        cap = left / D[j, j]
        if cap < 0:
            return
        rad = isqrt(int(sp.floor(cap))) + 1
        mid = int(sp.floor(-offset))
        for z in range(mid - rad, mid + rad + 2):
            err = D[j, j] * (z + offset) ** 2
            if err <= left:
                x[j] = z + c[j]
                walk(j - 1, left - err)

    walk(n - 1, bound)
    return out


def affine_min(D, G, cols, max2=8):
    M = sp.Matrix.hstack(*[sp.Matrix.vstack(x, sp.Matrix([[-b]])) for x, b in cols])
    den = sp.ilcm(*[t.q for t in M])
    M = (M * den).applyfunc(int)
    _, u, r = _int_row_reduce(M.tolist())
    K = sp.Matrix(u[r:])
    assert K * M == sp.zeros(K.rows, M.cols)
    _, u, r = _int_row_reduce(K[:, -1].tolist())
    K = sp.Matrix(u) * K
    if not r or abs(K[0, -1]) != 1:
        return None, [], None
    assert r == 1 and K[1:, -1] == sp.zeros(K.rows - 1, 1)
    z = K[0, :-1] / K[0, -1]
    U = K[1:, :-1] * D
    p = z * D
    for a, b in cols:
        assert (z * a)[0] == b and K[1:, :-1] * a == sp.zeros(K.rows - 1, 1)
    gram = U * G * U.T
    center = p * G * U.T * gram.inv()
    const = (p * G * p.T - center * gram * center.T)[0]
    for bound in range(2, max2 + 1, 2):
        sol = exact_shell(gram, center, sp.Rational(bound) - const)
        if not sol:
            continue
        mn = min(nn for _, nn in sol) + const
        xs = [p + (v - center) * U for v, nn in sol if nn + const == mn]
        for x in xs:
            assert (x * G * x.T)[0] == mn
            assert all((x * D.inv() * a)[0] == b for a, b in cols)
        return mn, xs, const
    return None, [], const


def hidden_check(m, fr, J, cv, roots):
    """Hidden center test plus exact hidden-singlet multiplicities."""
    grp = a16.Group.of(m.e, roots)
    factors = []
    for ty, s, pr in grp.factors:
        if any(np.linalg.norm(pr @ v) > 1e-8 for v in [*fr.colour, fr.b]):
            continue
        s = rational(s)
        factors.append((ty, (s.row(0) + 2 * s.row(1)) / 3 if ty == "A2" else s.row(0) / 2))
    assert Counter(ty for ty, _ in factors) == {"A2": 3, "A1": 3}
    phi = rational([a21.charge_vector(fr)])
    matches = []
    from itertools import product

    for cs in product(*(range(3 if ty == "A2" else 2) for ty, _ in factors)):
        v = phi + sum((c * z for c, (_, z) in zip(cs, factors, strict=True)), sp.zeros(1, 24))
        if all(t.is_Integer for t in J * cv * v.T):
            matches.append(cs)
    # Full Weyl denominator, extracting singlet in color and all hidden
    # factors and (optionally) a single weak doublet. Zero Dynkin label
    # alone would incorrectly count zero weights of nonsinglets.
    s = sp.Matrix.vstack(*[rational(s) for ty, s, pr in grp.factors])
    weak = next(i for i in range(s.rows) if abs((s.row(i) * rational([fr.b]).T)[0]) == 2)
    si = (s * s.T).inv()
    d = Counter({(0,) * s.rows: 1})
    for r in rational(roots).tolist():
        r = sp.Matrix([r])
        dp = s * r.T
        coeff = r * s.T * si
        assert all(v.is_Integer for v in coeff)
        if any(v < 0 for v in coeff):
            continue
        dd = Counter(d)
        for a, n in d.items():
            dd[tuple(x - y for x, y in zip(a, dp, strict=True))] -= n
        d = Counter({a: n for a, n in dd.items() if n})
    assert len(d) == 20736
    y = rational([fr.y5])
    gross = Counter()
    for ch, n in fa.weyl_fermions(m.spec).items():
        p = sp.Matrix([ch]) * cv
        w = tuple(s * p.T)
        Y = (p * y.T)[0]
        for j in (0, 1):
            target = [0] * s.rows
            target[weak] = j
            v = tuple(a - b for a, b in zip(target, w, strict=True))
            gross[j, Y] += n * d[v]
    assert all(n >= 0 for n in gross.values())
    net = Counter({(j, Y): n - gross[j, -Y] for (j, Y), n in gross.items() if n > gross[j, -Y]})
    print("center matches", matches, "true singlet net under hidden and color", net, flush=True)
    return matches, net


def audit(m, fr, exact_min=False, reference=False):
    orb = m.orb
    ib = orb.I.basis
    G = ib * (orb.gram_l - orb.gram_r) * ib.T
    h = sp.Matrix([orb.h]) * (orb.gram_l - orb.gram_r) * ib.T
    assert G.det() == 12 and sp.ilcm(*[t.q for t in h]) == 6
    J = basis([*sp.eye(22).tolist(), list(h)])
    assert abs(J.det()) == sp.Rational(1, 6)
    ferm = fa.weyl_fermions(m.spec)
    net = fa.net_chiral(ferm)
    indexes = []
    for name, rows in [
        ("all", [ch for ss in m.spec.values() for (ch, r, p), n in ss.items() if n]),
        ("fermions", list(ferm)),
        ("net", list(net)),
    ]:
        B = basis(list(set(rows)))
        idx = abs(B.det() / J.det()) if B.rows == 22 else None
        if idx is not None:
            assert all(t.is_Integer for t in B * J.inv())
        print(name, len(set(rows)), B.shape, "index", idx, flush=True)
        indexes.append(idx)
    # Exact conversion matrix: check metric, and that reconstructed
    # visible roots produce integral charge pairing with all states.
    cv = rational(m.conv)
    assert cv * cv.T == G.inv()
    a, b, w = rational([*fr.colour, fr.b]).tolist()
    a, b, w = sp.Matrix([a]), sp.Matrix([b]), sp.Matrix([w])
    nQ = Counter()
    for ch, n in net.items():
        p = sp.Matrix([ch]) * cv
        d = (p * w.T)[0]
        t = (p * (a + 2 * b).T)[0] % 3
        assert d.is_Integer and t.is_Integer
        if d == 1 and t:
            nQ[int(t)] += F(n, 3)
    print("Q by triality before any Y", nQ, "net", nQ[1] - nQ[2], flush=True)
    roots = a21.gauge_roots(m)
    print("group", a9.gauge_group(roots), "Cartan", G.rows, flush=True)
    matches, hidden_net = hidden_check(m, fr, J, cv, roots)
    if not exact_min:
        return indexes, nQ
    if reference:
        assert not matches and hidden_net == {
            (0, -sp.Rational(1, 3)): 4,
            (1, sp.Rational(1, 6)): 4,
            (0, 1): 1,
        }
    assert indexes == [1, 1, 1] and nQ == {2: 1}
    phi0 = rational([a21.charge_vector(fr)])
    y5 = rational([fr.y5])
    offset = phi0 - y5
    assert (phi0 * phi0.T)[0] == 2 and (offset * offset.T)[0] == sp.Rational(7, 6)
    phich = phi0 * cv.T * G
    y5ch = y5 * cv.T * G
    assert phich * cv == phi0 and y5ch * cv == y5
    D = J.inv().T
    rr = [sp.Matrix([ch]) for (ch, pl), n in fa.gauge_bosons(m.spec)[0].items() if any(ch)]
    trace = sum((n * sp.Matrix([ch]) for ch, n in ferm.items()), sp.zeros(1, 22))
    cols = [(D * r.T, (r * G.inv() * phich.T)[0]) for r in rr]
    assert len(rr) == 32 and sp.Matrix.hstack(*[x for x, b in cols]).rank() == 12
    assert all(t.is_Integer for x, b in cols for t in [*x, b])
    rg = [G.inv() * r.T for r in rr]
    dots = {ch: [(sp.Matrix([ch]) * v)[0] ** 2 for v in rg] for ch in ferm}
    out = []
    for title, extra in [
        ("all", []),
        ("trace0", [(D * trace.T, 0)]),
        ("fixed Y5", [(D * y5ch.T, sp.Rational(5, 6))]),
        ("fixed Y5 trace0", [(D * trace.T, 0), (D * y5ch.T, sp.Rational(5, 6))]),
    ]:
        mn, xs, const = affine_min(D, G, cols + extra)
        print(title, "constant", const, "min phi2", mn, "count", len(xs), flush=True)
        out.append((mn, len(xs)))
        for x in xs:
            assert all(t.is_Integer for t in J * x.T)
            phi = x * G * cv
            y = phi - offset
            ky = (2 * y * y.T)[0]
            assert ky == 2 * mn - sp.Rational(7, 3)
            yc = y * cv.T
            # Exact anomalies for Y, without presuming the GS conclusion.
            Ycharges = {ch: (sp.Matrix([ch]) * yc.T)[0] for ch in ferm}
            tr = sum(n * Ycharges[ch] for ch, n in ferm.items())
            cubic = sum(n * Ycharges[ch] ** 3 for ch, n in ferm.items())
            mix = [
                sum(n * Ycharges[ch] * dots[ch][j] for ch, n in ferm.items())
                for j in range(len(rr))
            ]
            if tr == 0:
                assert cubic == 0 and not any(mix)
            print(
                "  Y",
                list(y),
                "kY",
                ky,
                "trY",
                tr,
                "trY3",
                cubic,
                "mixed values",
                sorted(set(mix)),
                flush=True,
            )
    if reference:
        assert out == [(4, 3), (4, 1), (4, 1), (6, 1)]
    return indexes, nQ, out


def main():
    e = a16.engine("E8^3/a")
    lift = a16.chiral_lifts(e, 1)[0]
    s = e.spectrum(lift)
    g = a16.Group.of(e, s.roots)
    g = a16.Group(sorted(g.factors, key=lambda f: (a16.block_of(e, f[1]), -len(f[1]))), g.u1)
    fr = a18.su6_frame(g)
    av = np.array([float(t) for t in a21.MODEL_A])
    tau = a21.leptoquark_root(fr)
    assert abs(float(tau @ av) % 1 - 1 / 3) < 1e-8 or abs(float(tau @ av) % 1 - 2 / 3) < 1e-8
    for k in (0, 1, -1):
        print("torsion", k, flush=True)
        m = a21.exact_wilson_model(e, lift, av, 3, torsion=k * tau if k else None)
        assert m.orb.closure_defect() < 1e-10
        _, _, out = audit(m, fr, exact_min=True, reference=k == 0)
        expected = {
            0: [(4, 3), (4, 1), (4, 1), (6, 1)],
            1: [(4, 3), (4, 1), (4, 1), (8, 4)],
            -1: [(4, 3), (4, 2), (4, 1), (4, 1)],
        }
        assert out == expected[k]


if __name__ == "__main__":
    main()
