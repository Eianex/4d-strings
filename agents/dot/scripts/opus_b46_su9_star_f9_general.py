"""Projected F9 polynomial on the canonical F8 family, neutral W7."""

from itertools import combinations, product

import sympy as sp
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative, variations
from opus_b46_su9_star_f9_spectator_general import check as spectator_check
from opus_b46_su9_star_quadratic import certificate, dm
from opus_b46_su9_star_series import Series, terms5, terms7
from opus_b46_su9_star_w7_flat import orders


def fast_solve(H, b):
    cols = dm(H).rref()[1]
    sub = H[:, list(cols)]
    rows = dm(sub.T).rref()[1]
    x = (dm(sub[list(rows), :]).inv() * dm(b[list(rows), :])).to_Matrix()
    out = sp.zeros(H.cols, b.cols)
    for i, j in enumerate(cols):
        out[j, :] = x[i, :]
    assert (dm(H) * dm(out) - dm(b)).is_zero_matrix
    return out


def g5(data, ds, order):
    s = Series(*data[:3], ds, order)
    return s.extract(s.gradient(terms5()), order)


def canonical_variations(data, args, D2, v):
    _, _, _, H, null = data
    d, _, _, _, _, Q, J = args
    g, h, names, w, db, coords, B, _, _, nf = v
    k = names.index(("s", ((), (0,), (0, 1))))
    nq = (dm(Q) * dm(nf)).to_Matrix()
    p = dm(nq).rref()[1]
    base = nq[:, list(p)]
    rhs0 = g5(data, [d, D2], 3)
    response = sp.Matrix.hstack(
        *(g5(data, [d, D2 + base[:, j]], 3) - rhs0 for j in range(base.cols))
    )
    rhs = (
        dm(B) * dm(coords)
        + dm(h)
        - dm(h[:, k]) * dm(sp.Matrix([w]))
        + dm(response) * dm(fast_solve(base, nq))
    )
    assert (dm(null) * rhs).is_zero_matrix
    E = fast_solve(H, -rhs.to_Matrix())
    V = (dm(db) * dm(coords) + dm(nq)).to_Matrix()
    assert g.cols == V.cols == E.cols == 104
    P = (dm(J).nullspace() * dm(Q.T)).to_Matrix()
    return V, E, P, names, w


def value(s, w, species):
    f = [s.R.zero] * 4
    for u in w:
        if u not in s.wordcache:
            s.wordcache[u] = s.word(u)
    for t in orders():
        row = s.wedge(*(s.mv(s.wordcache[u], s.fs[j]) for j, u in zip(t, w, strict=True)))
        f = s.add(f, row)
    return s.dot(s.Cs if species == "s" else s.C, f)


def trace_jet(s, t, tr0):
    """Trace and gradient including the two relative visible Cartans."""
    av = []
    for k, A in enumerate(s.mats):
        dh = (sum(A[i][i] for i in range(4)) - s.cv((-1) ** k * tr0)) / 5
        av.append((s.cv(4 * (-1) ** k) - dh, s.cv(8 * (-1) ** k) - dh))

    def matrix(word):
        M = s.I
        for k in word:
            M = s.mm(M, s.mats[k])
        return M

    def visible(word, j):
        x = s.R.one
        for k in word:
            x = s.tr(x * av[k][j])
        return x

    T = matrix(t)
    v = sum(T[i][i] for i in range(4)) + 3 * visible(t, 0) + 2 * visible(t, 1)
    g = [s.R.zero] * 74
    for j, k in enumerate(t):
        word = t[j + 1 :] + t[:j]
        K = matrix(word)
        c, w = (visible(word, i) for i in (0, 1))
        for i, j0 in product(range(4), repeat=2):
            g[40 + 2 * (4 * i + j0) + k] += K[j0][i] - (3 * c + 2 * w) / 5 * (i == j0)
        g[72 + k] += 6 * (c - w)
    return v, g


def direct_jet(s, name, tr0):
    species = name[0]
    if len(name) == 2 and name[1] != "trace3":
        return s.gradient(terms7(name[1], species)) + [s.R.zero] * 2
    if len(name) == 3:
        w, t = name[1:]
    else:
        w = ((), (), ())
        t = (0, 0, 0) if species == "t" else (1, 1, 1)
    gg = s.gradient(terms7(w, species)) + [s.R.zero] * 2
    scalar = value(s, w, species)
    T, dT = trace_jet(s, t, tr0)
    den = s.cv(s.extract([T], 0)[0])
    assert den
    return [s.tr((T * x + scalar * y) / den) for x, y in zip(gg, dT, strict=True)]


def extend(u):
    return u.col_join(sp.zeros(2, u.cols))


def proj_direct(data, P, names, ds, order):
    s = Series(*data[:3], ds, order)
    out = [s.extract(direct_jet(s, name, data[0].trace()), order) for name in names]
    M = sp.Matrix.hstack(*out)
    return (dm(P) * dm(M[:72, :])).to_Matrix().col_join(M[72:, :])


def zero(m):
    return dm(m).is_zero_matrix


def v5_poly(data, d, D2, D3, P, V):
    """F5 fourth-jet polynomial in changes of d2, evaluated exactly."""

    def f(t2, t3):
        return extend((dm(P) * dm(g5(data, [d, t2, t3], 4))).to_Matrix())

    f0 = f(D2, D3)
    plus = [f(D2 + V[:, j], D3) for j in range(V.cols)]
    minus = [f(D2 - V[:, j], D3) for j in range(V.cols)]
    lin = sp.Matrix.hstack(*[(a - b) / 2 for a, b in zip(plus, minus, strict=True)])
    quad = {(j, j): (plus[j] + minus[j]) / 2 - f0 for j in range(V.cols)}
    for i, j in combinations(range(V.cols), 2):
        quad[i, j] = f(D2 + V[:, i] + V[:, j], D3) - plus[i] - plus[j] + f0
    return f0, lin, quad, f


def e3_response(ev, f, D2, D3, f0):
    p = dm(ev).rref()[1]
    V = ev[:, list(p)]
    coeff = fast_solve(V, ev)
    images = sp.Matrix.hstack(*(f(D2, D3 + V[:, j]) - f0 for j in range(V.cols)))
    return (dm(images) * dm(coeff)).to_Matrix()


def direct_certificate(data, args, D2, D3, v):
    d, _, _, _, _, Q, J = args
    V0, E0, P, names, w = canonical_variations(data, args, D2, v)
    V0, E0 = V0[:, :100], E0[:, :100]
    inds = dm(V0).rref()[1]
    V = V0[:, list(inds)]
    co = fast_solve(V, V0)
    assert V.cols == 5
    k = names.index(("s", ((), (0,), (0, 1))))
    d2ref = proj_direct(data, P, names[:100], [d, D2], 2)
    raw_big = [proj_direct(data, Q.T, names[:100], [V[:, j]], 1) for j in range(V.cols)]
    red = sp.diag(dm(J).nullspace().to_Matrix(), sp.eye(2))
    raw = [(dm(red) * dm(u)).to_Matrix() for u in raw_big]
    coef = sp.Matrix([w[:100]])
    b = d2ref - d2ref[:, k] * coef
    Bs = [p - p[:, k] * coef for p in raw]

    # Different AAA/AAB/ABB/BBB trace3 choices with the same C species
    # differ only by a multiple of the first gradient jet of the
    # undressed word (already in Im J) and the zero scalar ε² jet.
    s = Series(*data[:3], [d, D2], 2)
    for species in ("s", "t"):
        w0 = ((), (), ())
        assert not value(s, w0, species)
        rr = s.extract(s.gradient(terms7(w0, species)), 1)
        assert zero(P * rr)
        for j in range(V.cols):
            t = Series(*data[:3], [d, D2 + V[:, j]], 2)
            assert not value(t, w0, species)

    f0, lin, quad, f = v5_poly(data, d, D2, D3, P, V)
    lin += sp.Matrix.hstack(*(B[:, k] for B in raw))
    assert zero(f0 + d2ref[:, k])
    d3response = e3_response(E0, f, D2, D3, f0)
    assert zero(b + lin * co + d3response)
    basis = [B[:, list(inds)] for B in Bs]
    for j in range(V.cols):
        assert zero(Bs[j] - basis[j] * co)
        assert zero(quad[j, j] + basis[j][:, j])
    for i, j in combinations(range(V.cols), 2):
        assert zero(quad[i, j] + basis[i][:, j] + basis[j][:, i])
    print("full direct W7 F9 polynomial: constant, 100 linear and all quadratic rows zero")
    return V, lin, d2ref[:, k], [B[:, k] for B in raw], basis, f0, f, P, V0, E0, w, raw_big


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    var = variations(*data, *args)
    from opus_b46_su9_star_f9_heavy_general import certificate_heavy, certificate_zero_lambda

    direct = direct_certificate(data, args, D2, D3, var)
    heavy = certificate_heavy(data, args, D2, D3, var, direct)
    certificate_zero_lambda(data, args, var, direct, heavy)
    spectator_check(data, args, D2, D3, var)
