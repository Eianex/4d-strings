"""Reproduce the full rank-14 characters and flat SU9 breaking branch."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

import numpy as np
import opus_b46_mixed_full as full
import sympy as sp
from opus_b46_even_exact_seed import connected_solutions, constraints, exponents
from opus_b46_even_project import allowed, arr, spatial_shift
from opus_b46_su9_flat import (
    A,
    B,
    add,
    breaking,
    cubic_completed_candidate,
    f_screens,
    family_circuits,
    full_charges,
    neg,
    singlet_candidate,
)
from opus_b46_su9_toral import engines

from strings4d import front_a3 as fa
from strings4d import front_b33 as b


def exact_seed(es, tau, a):
    o = es[0]
    z = b._modify_seed(o.Z(a, 0))
    lv = next(iter(z.values()))
    lat, den, mu = lv.lat, lv.D, lv.MU
    M = 2 * den * den
    nu = arr(den * spatial_shift(o, tau, (0, 1)) * (o.gram_l - o.gram_r) * lat.basis.T)[0]
    y, S = exponents(lat, den, mu, nu)
    p = allowed(o, es, tau, (0, 1), lat, den, y)
    gm = mu @ lat.G
    nt = gm + nu
    assert np.all(nt % den == nt[0] % den)
    ntc = nt[0] % den
    t = (-np.sum(gm * mu, axis=1) + 2 * den * np.sum(mu * (nt // den), axis=1)) % M
    y, ST = exponents(lat, den, mu, ntc)
    ST = (ST + t[None, :]) % M
    q = allowed(o, es, tau, (a, 1), lat, den, y)
    good, sizes = connected_solutions(len(mu), constraints(S, p, M) + constraints(ST, q, M), M)
    print(
        "exact seed", a, "orbits", sizes, "good", len(good), "supports", sum(p), sum(q), flush=True
    )
    assert len(good) == 1
    f = np.array(
        [np.exp(2j * np.pi * good[0][j] / M) if j in good[0] else 0 for j in range(len(mu))]
    )
    fac = {tuple(row): c for row, c in zip(mu, f, strict=True)}
    out = {}
    for key, vv in z.items():
        cc = vv.C * np.array([fac[tuple(row)] for row in vv.MU])
        out[key] = fa.LatVec(lat, den, vv.MU, np.repeat(nu[None, :], len(cc), axis=0), cc).canon()
    return out


def proj(st, mat):
    out = Counter()
    for (q, r, _), n in st.items():
        out[(tuple(F(x) for x in mat * sp.Matrix(q)), r)] += n
    return out


def compare_cyclic(es, old):
    for i, (e, r) in enumerate(zip(es, old, strict=True)):
        defect = e.closure_defect()
        assert defect < 1e-9 and fa.tachyons(e) == 0
        C = r.I.basis * e.I.basis.T * (e.I.basis * e.I.basis.T).inv()
        assert C * e.I.basis == r.I.basis
        for j in range(6):
            assert proj(r.sector(j), sp.eye(r.I.r)) == proj(e.sector(j), C), (i, j)
        print("cyclic match", i, "rank", e.I.r, "det", e.I.det, "closure", defect, flush=True)


def spectra(es):
    ts = full.traces(es, sp.zeros(1, 28))
    choices = [full.normchoices(ts, i) for i in (1, 2)]
    out = {}
    for c, d in product(*choices):
        if all(not full.projected(ts, (1, c, d), ch)[1] for ch in product(range(6), range(2))):
            st, _ = full.projected(ts, (1, c, d))
            n = sum(n for ss in st.values() for (_, r, _), n in ss.items() if r[0] == -F(1, 2))
            assert n not in out
            out[n] = st
            assert fa.supersymmetries(es[0], {0: st[0, 0]}) == 1
            for g, ss in st.items():
                assert {
                    (tuple(-x for x in q), tuple(-x for x in r), pl): n
                    for (q, r, pl), n in ss.items()
                } == st[b._neg(g)]
            print("valid", c, d, n, flush=True)
    assert set(out) == {440, 612}
    return out, ts


def cubic_trace(es, st, split, w, ts):
    """Two right twist ground states, tested on an adjoint and anti84 weight."""
    r0 = (F(-1, 2), F(0), F(1, 2), F(0))
    vA = add(w[0], neg(w[1]))
    vB = neg(add(w[0], w[2], w[3]))
    for g, idx, gen, pl, dim, det in (
        (A, 1, (1, 1), F(1), 2, 4),
        (B, 0, (1, 0), F(1, 2), 1, 1024),
    ):
        assert es[idx].lats[3].det == det
        qs = []
        for p in (vA, vB):
            (q,) = [
                q
                for (q, r, pL), n in st[g].items()
                if r == r0 and pL == pl and split(q) == (p, (0,) * 28)
            ]
            qs.append(q)
        phi = [ts[g, b._pow(gen, i)][0] for i in range(6)]
        for i, q in enumerate(qs):
            t = [z.get((q, r0, pl), 0j) for z in phi]
            assert abs(t[0] + 2 * dim) < 1e-8
            eig = [
                sum(-t[j] * np.exp(-2j * np.pi * k * j / 6) for j in range(6)) / 6 for k in range(6)
            ]
            n = [round(x.real) for x in eig]
            assert all(abs(a - b) < 1e-8 for a, b in zip(n, eig, strict=True))
            expected = [dim, 0, dim, 0, 0, 0] if i == 0 else [dim, 0, 0, 0, dim, 0]
            assert n == expected
            print("cubic sector", g, "trace", t, "eig multiplicities", n, flush=True)
    # The ratio of E8 phases is a nontrivial cube root; the
    # two selected right bosonic eigenvectors are thus distinct.
    # Their invariant two-point pairing is nonzero (dimension 2,
    # nondegenerate pairing, see note). k acts on the residual
    # Cartan-zero ground states by a common scalar, so exchange
    # parity of the two left currents is equal. The left cubic
    # is the ordinary E8 current bracket, doubled with no cancellation.
    # In t the diagonal current zero mode lifts to the ordinary
    # E8 contour on the exchange double cover, again the bracket.


def main():
    data, es, old = engines()
    compare_cyclic(es, old)
    orig_seed = full.seed
    try:
        olds, _ = spectra(old)
        full.seed = exact_seed
        new, ts = spectra(es)
    finally:
        full.seed = orig_seed
    ib = es[0].I.basis
    C = old[0].I.basis * ib.T * (ib * ib.T).inv()
    assert C * ib == old[0].I.basis
    for n, st in new.items():
        for g in st:
            assert proj(st[g], C) == proj(olds[n][g], sp.eye(6)), (n, g)
    print("all old characters recovered for both torsions", flush=True)
    tab, split, w = full_charges(data, ib, es[0].I.Ginv, new[612])
    f_screens(tab)
    cs = family_circuits(tab, data)
    singlet_candidate(tab, data, w, cs)
    breaking()
    cubic_trace(es, new[612], split, w, ts)
    cubic_completed_candidate(tab, data, ib, es[0].I.Ginv, new[612], w, split)


if __name__ == "__main__":
    main()
