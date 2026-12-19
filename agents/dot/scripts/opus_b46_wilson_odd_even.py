"""B46: close odd nonseparating Wilson route; an even-shift cyclic witness.

Pin c61a430, PYTHONPATH=<pin>/src:<pin>/tests. Exact lattice/character
arithmetic; modular projections use Opus's numerical engine.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from types import SimpleNamespace

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from strings4d import front_a3 as fa
from strings4d import front_a21 as a21
from strings4d import front_b25 as b25
from strings4d import front_b44 as b44
from strings4d import front_b46 as b46
from strings4d import z6ii_chirality as zc
from strings4d.leech import _int_row_reduce


def fixed(A):
    _, U, r = _int_row_reduce((A - sp.eye(A.rows)).tolist())
    return sp.Matrix(U[r:])


def setup(i):
    m = b44.d4_model_on(i)
    shifts = list(b25.chiral_shifts(m).items())
    o = b25.orbifold(m, shifts[0][1], "Z6-II")
    G = o.gram_l - o.gram_r
    co = m.coords
    M = m.form * co.T * G.inv()
    b1, g1 = zc.invariant_basis(m, 1)
    return m, shifts, o, G, co, M, b1 * M, g1


def scan(i):
    m, shifts, o, G, co, M, ib0, g1 = setup(i)
    ib = o.I.basis
    k = co * sp.diag(m.element**3, sp.eye(6)) * M
    gk = co * sp.diag(m.element**5, m.theta**2) * M
    assert all(x.is_Integer for x in k) and all(x.is_Integer for x in gk)
    Lk = fixed(gk)
    L2 = fixed(o.A**2)
    assert Lk.rows == 8
    for lat in (Lk, L2):
        proj = 2 * lat * G * ib.T * o.I.Ginv
        assert all(x.is_Integer for x in proj)
    # J2=2 I*, not merely an upper bound on its index.
    assert abs(hermite_normal_form((2 * L2 * G * ib.T * o.I.Ginv).applyfunc(int).T).det()) == 1

    # Full order-three phases including right components, also commuting with k.
    T = (o.A - sp.eye(28)).T
    K = (k - sp.eye(28)).T
    ker = b46.nullspace_mod(T.col_join(K).tolist(), 3)
    assert len(ker) == len(b46.nullspace_mod(T.tolist(), 3)) == 8
    full = sp.Matrix(ker)
    zero = sp.Matrix(b46.nullspace_mod((full * G * ib.T).T.tolist(), 3)) * full
    assert zero.rows == 5 and all(x % 3 == 0 for x in zero * G * full.T)
    kb, lk = b46.order3_shift_space(o)
    LL = sp.Matrix(lk) * kb
    assert len(lk) == 7 and len(b46.nullspace_mod((LL * G * ib.T).T.tolist(), 3)) == 4
    # The full extra dimension is radical modulo the class map. Do not
    # assume it splits as a fresh pure-right direction: the glue can identify it.
    den = sp.ilcm(*[x.q for x in o.gram_l])
    _, U, r = _int_row_reduce((o.gram_l * den).T.tolist())
    R = sp.Matrix(U[r:])
    RK = sp.Matrix(b46.nullspace_mod((R * (o.A - sp.eye(28))).T.tolist(), 3)) * R
    assert R.rows == 6 and RK.rows == 1 and (RK * G * RK.T)[0] == -6
    assert len(b46.nullspace_mod(LL.col_join(RK).T.tolist(), 3)) == 1

    B = (
        np.array(list(product(range(3), repeat=8)), dtype=np.int64)
        @ np.array(ker, dtype=np.int64)
        % 3
    )
    G0 = np.array(G.tolist(), dtype=np.int64)
    ib_np = np.array(ib.tolist(), dtype=np.int64)
    lines = b46.lines(o)
    cls = np.array([np.any((B @ G0 @ ib_np.T % 3)[:, ln] != 0, axis=1) for ln in lines]).T
    norms = np.einsum("ij,jk,ik->i", B, G0, B) % 6
    assert Counter(tuple(x) for x in cls[norms == 0]) == {
        (False, False, False): 243,
        (True, True, True): 1944,
    }
    count = Counter()
    for _, a in shifts:
        h = sp.Matrix([a]) * ib0 / 6
        oo = SimpleNamespace(gram_l=o.gram_l, gram_r=o.gram_r, I=o.I, h=list(h))
        rv = b46.root_vectors(m, oo)
        rootvec = []
        rl = []
        for q, x in rv.items():
            rootvec.append(list(x[0]))
            rl.append(
                next(
                    j
                    for j, ln in enumerate(lines)
                    if all(q[z] == 0 for z in range(6) if z not in ln)
                )
            )
        assert sorted(Counter(rl).values()) == [6, 6]
        B1 = B[(norms == 0) & cls.all(1)]
        keep = B1 @ G0 @ np.array(rootvec, dtype=np.int64).T % 3 == 0
        for ln in set(rl):
            assert np.all(keep[:, np.array(rl) == ln].sum(1) == 2)
        ab = next(x for x in range(3) if x not in rl)
        fam = [sp.Matrix([q]) * g1.inv() * ib0 for q in zc.g_sector_charges(m, a)]
        assert len(fam) == 27
        # The odd-index restriction is exact because each pairing is half-integral.
        P = sp.Matrix.vstack(*[-q - 5 * h for q in fam])
        Z = 2 * P * G * Lk.T
        assert all(x.is_Integer for x in Z)
        qold = -sp.Matrix.vstack(*fam) * G * ib.T
        ok = [s for s in range(27) if all(x % 2 == 0 for x in Z.row(s))]
        slices = {tuple(qold[s, c] for c in lines[ab]) for s in ok}
        count[len(ok), len(slices)] += 1
    assert count == {(9, 1): 4, (0, 0): 4}
    print(i, "odd window", count, "full order3 243/1944 incl zero; J2=2I*", flush=True)


def lift_certificate(T, K, G):
    """Standard cyclic lifts of theta,k can be chosen simultaneously."""
    ta = np.array(T.tolist(), dtype=np.int64)
    ka = np.array(K.tolist(), dtype=np.int64)
    gg = np.array(G.tolist(), dtype=np.int64)
    bb = np.triu(gg, 1) + np.diag(np.diag(gg) // 2)

    def upper(z):
        q = (bb + z @ bb @ z.T) % 2
        assert np.array_equal(q, q.T) and not np.any(np.diag(q))
        return np.triu(q, 1)

    ut, uk = upper(ta), upper(ka)

    def evalword(x, word):
        y = np.array(x, dtype=np.int64) % 2
        const = 0
        row = np.zeros(56, dtype=np.int64)
        for w in word:
            off = 0 if w == "t" else 28
            z, u = (ta, ut) if w == "t" else (ka, uk)
            const += y @ u @ y
            row[off : off + 28] += y
            y = y @ z % 2
        return np.r_[row % 2, const % 2]

    eq = []
    for j, e in product(range(6), range(2)):
        if j or e:
            for x in fixed(T**j * K**e).tolist():
                eq.append(evalword(x, "t" * j + "k" * e))
    for x in np.eye(28, dtype=np.int64):
        for word in ("t" * 6, "kk"):
            eq.append(evalword(x, word))
        eq.append((evalword(x, "tk") + evalword(x, "kt")) % 2)
    mm = np.array(eq, dtype=int) % 2
    row = 0
    piv = []
    for c in range(56):
        hit = next((i for i in range(row, len(mm)) if mm[i, c]), None)
        if hit is None:
            continue
        mm[[row, hit]] = mm[[hit, row]]
        for i in range(len(mm)):
            if i != row and mm[i, c]:
                mm[i] ^= mm[row]
        piv.append(c)
        row += 1
    assert len(eq) == 216 and row == 34 and not np.any(mm[row:, -1])
    sol = np.zeros(56, dtype=int)
    for i, c in enumerate(piv):
        sol[c] = mm[i, -1]
    assert np.all((np.array(eq)[:, :56] @ sol - np.array(eq)[:, -1]) % 2 == 0)
    print("compatible standard lifts, 216 binary constraints rank 34")


def even_witness():
    m, shifts, o, G, co, M, ib0, g1 = setup(0)
    ib = o.I.basis
    h = sp.Matrix([o.h])
    lns = b46.lines(o)
    # A=(b3+b5)/2 in zero-based engine coordinates, not zc's basis.
    A = (ib.row(3) + ib.row(5)) / 2
    assert (A * G * A.T)[0] == 2
    p = a21.wilson_basis(G, A, 2)
    pi = p.inv()
    kb = b46.left_lattice(o)
    tau = next(kb.row(i) for i in range(kb.rows) if (A * G * kb.row(i).T)[0] % 1)
    assert tau == sp.eye(28).row(15) and (A * G * tau.T)[0] == -F(1, 2)
    Gnew = p * G * p.T
    T = p * o.A * pi
    K = p * co * sp.diag(m.element**3, sp.eye(6)) * M * pi
    assert all(x.is_Integer for x in T) and all(x.is_Integer for x in K)
    lift_certificate(T, K, Gnew)
    # Affine group relations hold modulo Gamma_A. The nontrivial quantum
    # Z2 phase tau accompanies k, not theta.
    kg = pi * K * p
    assert all(x.is_Integer for x in (tau * (o.A - sp.eye(28))) * pi)
    assert all(x.is_Integer for x in (6 * h) * pi)
    assert all(x.is_Integer for x in (6 * h + tau + tau * kg) * pi)
    rv = b46.root_vectors(m, o)
    rr = next(
        sp.Matrix([q])
        for q, x in rv.items()
        if all(q[z] == 0 for z in range(6) if z not in lns[2]) and (A * G * x[0].T)[0] % 1 == 0
    )
    assert (rr * o.I.Ginv * rr.T)[0] == F(1, 3)
    fam = [sp.Matrix([q]) * g1.inv() * ib0 * G * ib.T for q in zc.g_sector_charges(m, shifts[0][1])]
    yy = sp.zeros(6, 1)
    for ln in (lns[0], lns[2]):
        ws = sorted({tuple(q[z] for z in ln) for q in fam})
        if ln == lns[0]:
            # negative slice (1/3,1/3) gives d^c; the other gives u^c.
            vals = [-F(2, 3) if w == (-F(1, 3), -F(1, 3)) else F(1, 3) for w in ws]
        else:
            vals = []
            for w in ws:
                q = sp.zeros(1, 6)
                for z, x in zip(ln, w, strict=True):
                    q[z] = x
                vals.append(F(1, 3) if (q * o.I.Ginv * rr.T)[0] == 0 else -F(1, 6))
        sol = sp.Matrix(ws).gauss_jordan_solve(sp.Matrix(vals))[0]
        for z, x in zip(ln, sol, strict=True):
            yy[z] = x
    assert (2 * yy.T * sp.Matrix(o.I.G.tolist()) * yy)[0] == 10
    print("hypercharge", tuple(yy), "kY=10")
    engines = []
    for j, e in ((1, 0), (1, 1), (2, 1), (0, 1), (3, 1)):
        rot = co * sp.diag(m.element ** (j + 3 * e), m.theta**j) * M
        rnew = p * rot * pi
        N = next(n for n in range(1, 7) if rnew**n == sp.eye(28))
        pr = sum((rot**z for z in range(N)), sp.zeros(28)) / N
        hs = (j + 3 * e) * h + e * tau * pr
        eng = fa.Orbifold(
            N,
            p * o.gram_l * p.T,
            p * o.gram_r * p.T,
            rnew,
            list(hs * pi),
            [F((j + 3 * e) * v % 1) for v in fa.LEECH_LEFT_ANGLES],
            [F(j * v % 1) for v in fa.Z6II_ANGLES],
            [j * v for v in fa.Z6II_V],
        )
        assert eng.closure_defect() < 1e-10
        print("cyclic", j, e, "det", eng.I.det, flush=True)
        if N == 6:
            engines.append(eng)
        if (j, e) == (1, 0):
            spec = fa.spectrum(eng)
            assert [sum(st.values()) for st in spec.values()] == [308, 180, 54, 248, 54, 180]
            assert fa.supersymmetries(eng, spec) == 1 and fa.tachyons(eng) == 0
            ab = eng.I.basis * p
            cf = ib * G * ab.T * (ab * G * ab.T).inv()
            assert cf * ab == ib
            roots = b46.roots_by_line(b46.frame_roots(spec, cf), lns)
            assert roots == {1: 6, 2: 2, 0: 2, None: 6}
            qcounts = Counter()
            for (q, r, _), n in spec[1].items():
                if r[0] == -F(1, 2):
                    v = cf * sp.Matrix(q)
                    label = F((6 * rr * o.I.Ginv * v)[0])
                    qcounts[label, F((v.T * yy)[0])] += n
            print("theta parent weak/Y", qcounts, flush=True)
            assert qcounts[1, F(1, 6)] == qcounts[-1, F(1, 6)] > 0
        if (j, e) == (2, 1):
            st = eng.sector(1)
            assert sum(st.values()) == 72
            ab = eng.I.basis * p
            cf = ib * G * ab.T * (ab * G * ab.T).inv()
            assert cf * ab == ib
            cnt = Counter()
            ys = Counter()
            for (q, r, _), n in st.items():
                if abs(r[0]) == F(1, 2):
                    v = cf * sp.Matrix(q)
                    assert (v.T * o.I.Ginv * v)[0] == F(1, 3)
                    assert (rr * o.I.Ginv * v)[0] == 0
                    cnt[tuple(F(v[z]) for z in lns[0]), r[0]] += n
                    ys[F((v.T * yy)[0]), r[0]] += n
            assert cnt == {
                (s, r): 9
                for s in ((-F(2, 3), F(1, 3)), (F(1, 3), F(1, 3)))
                for r in (-F(1, 2), F(1, 2))
            }
            assert ys == {(y, r): 9 for y in (-F(2, 3), F(1, 3)) for r in (-F(1, 2), F(1, 2))}
            print("two distinct singlet slices, 3 anti-triplets per helicity and slice", flush=True)
    # The noncyclic seed problem is not the previous P⊕Q case.
    oo, o1, o2 = engines
    for a in (1, 3):
        lat = oo.lats[a]
        den = oo._D[a]
        mu = (den * (lat.reps @ lat.adj)) // lat.det % den
        masks = []
        for jl in (o2.lats[3], o1.I if a == 1 else o1.lats[3]):
            mm = np.array((lat.basis * Gnew * jl.basis.T).tolist(), dtype=np.int64)
            masks.append(np.all((mu @ mm) % den == 0, axis=1))
        pp, qq = (mu[mask] for mask in masks)
        assert np.all((pp @ lat.G @ qq.T) % (den * den) == 0)
        assert (len(pp), len(qq), sum(masks[0] & masks[1])) == {1: (8, 54, 2), 3: (128, 2, 2)}[a]
    print("noncyclic Fourier supports intersect in order two: projection still open")


def main():
    for i in range(12):
        scan(i)
    even_witness()


if __name__ == "__main__":
    main()
