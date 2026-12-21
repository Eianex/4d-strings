"""Phases of purely right-moving symmetries on the theta^1 states of the E6 transposition witness.

An automorphism aut of the Narain lattice Gamma that commutes with the twist R and fixes the
invariant lattice I pointwise acts on the theta-twisted ground states |p>, p in I* + h. Here
det'(1 - R) = det I, so there is no fixed-point degeneracy and every charge p is an eigenvector.
For lambda in Gamma write lambda.aut - lambda = mu.(1 - R) with mu in Gamma. The twisted vertex
operators obey U_{R mu}|p> ~ exp(2 pi i p.P mu) U_mu|p>, hence

    phi(p + P lambda) / phi(p) = +- c(lambda) exp(-2 pi i p.P mu(lambda)),

so phi is a quadratic function on I* with bilinear form B(lambda, q) = - q.P mu(lambda) mod 1.
Signs and linear characters are not fixed here; they drop out when the total charge is fixed.
Check: aut = R must give B = G^-1 (phi = exp(2 pi i L0), quadratic form p^2/2).

Usage (same PYTHONPATH as e6_transposition_export.py, one core, about 3 min):
    python agents/opus-5.5-high/scripts/e6_right_symmetry_phases.py . out.json
"""

import itertools
import json
import sys

import opus_e6_toral_hypercharge as th
import sympy as sp
from opus_e6_full_currents import model

from strings4d import e6_three_three_one as e
from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d.leech import short_vectors_exact

ONE = sp.eye(28)


def integral(x):
    return all(q.q == 1 for q in x)


def row_reduce(a):
    h, u, r = fa._int_row_reduce(a.tolist())
    return sp.Matrix(h[:r]), sp.Matrix(u[:r]), sp.Matrix(u[r:])


def solve_mu(nu, hh, uu):
    """The integral mu with mu.(1 - R) = nu, from the row reduction hh = uu.(1 - R)."""
    c, v = sp.zeros(1, hh.rows), nu
    for i in range(hh.rows):
        j = next(j for j in range(hh.cols) if hh[i, j] != 0)
        c[i] = sp.Rational(v[j], hh[i, j])
        v = v - c[i] * hh[i, :]
    assert not any(v) and integral(c)
    return c * uu


def bilinear(aut, R, M, F, lam, red):
    assert integral(aut) and aut * M * aut.T == M and aut * R == R * aut and F * aut == F
    ginv = (F * M * F.T).inv()
    rows = []
    for a in range(12):
        mu = solve_mu(lam[a, :] * aut - lam[a, :], *red)
        rows.append([(-x) % 1 for x in (mu * M * F.T) * ginv])
    B = sp.Matrix(rows)
    assert (B - B.T).applyfunc(lambda x: x % 1) == sp.zeros(12, 12)
    return B


def fixed_roots(m, i):
    g = m.left_form[6 * i:6 * i + 6, 6 * i:6 * i + 6]
    out = []
    for v in short_vectors_exact(g.tolist(), 2):
        r = sp.zeros(1, 24)
        r[:, 6 * i:6 * i + 6] = sp.Matrix([v])
        if any(v) and r * m.element == r:
            out.append(r)
    return out


def plane3_partners(m, ainv, M, R):
    """Lifts to Gamma of the 2 pi/3 rotation of right plane 3 with Coxeter elements of the fixed A2
    of the two spectator E6 blocks."""
    fm, kb, gn = m.left_form, sp.Matrix.vstack(m.ku, m.kw), m.gn

    def refl(r):
        return sp.eye(24) - fm * r.T * r

    cox = []
    for i in (0, 1):
        rs = fixed_roots(m, i)
        assert len(rs) == 6
        c = refl(rs[0]) * refl(next(r for r in rs if (r * fm * rs[0].T)[0] == -1))
        cox.append((c, c * c))
    ns = sp.Matrix([v.T.tolist()[0] for v in (m.theta + sp.eye(6)).T.nullspace()])
    assert (ns * gn * ns.T).tolist() == [[4, 2], [2, 4]]  # A2(2): no roots in plane 3
    X = sp.Matrix.vstack(ns[0, :], ns[1, :] - ns[0, :])
    Y = sp.Matrix.vstack(X[1, :], -X[0, :] - X[1, :])
    gi = (X * gn * X.T).inv()
    w = sp.eye(6) + gn * X.T * gi * (Y - X)
    out = []
    for c0, c1 in itertools.product(*cox):
        c = c0 * c1
        if sp.Matrix.vstack(kb, kb * c).rank() != 2:
            continue
        for wk in (w, w * w):
            aut = m.coords * sp.diag(c, wk) * ainv
            if integral(aut) and aut * M * aut.T == M and aut * R == R * aut:
                out.append(aut)
    alone = m.coords * sp.diag(sp.eye(24), w) * ainv
    return out, integral(alone)


def main(upstream, target):
    m = model(upstream)
    R, s, _ = th.toralize(m)
    M = m.gram
    ainv = m.form * m.coords.T * M.inv()
    shifts = f25.chiral_shifts(m)
    orb = {k: f25.orbifold(m, a, "Z6-II") for k, a in shifts.items()}
    o0 = next(iter(orb.values()))
    F = sp.Matrix(fa.Lat(row_reduce(R - ONE)[2], o0.gram_l, o0.gram_r).basis)
    G = F * M * F.T
    t = sp.Symbol("t")
    cp = sp.Poly(R.charpoly(t).as_expr(), t)
    while cp.eval(1) == 0:
        cp = sp.Poly(sp.quo(cp.as_expr(), t - 1), t)
    assert cp.eval(1) == G.det()  # no fixed-point degeneracy
    h, u, _ = row_reduce(M * F.T)
    lam = h.inv() * u
    assert integral(lam) and lam * M * F.T == sp.eye(12)
    red = row_reduce(ONE - R)[:2]
    ta = m.theta

    def right(w):
        return m.coords * sp.diag(sp.eye(24), w) * ainv

    kappa = right(sp.diag(ta[:2, :2], sp.eye(4)))
    delta = right(sp.diag(sp.eye(2), ta[2:, 2:]))
    B = {"theta": bilinear(R, R, M, F, lam, red), "kappa": bilinear(kappa, R, M, F, lam, red),
         "rho": bilinear(delta**3, R, M, F, lam, red)}
    assert (B["theta"] - G.inv()).applyfunc(lambda x: x % 1) == sp.zeros(12, 12)
    part, alone = plane3_partners(m, ainv, M, R)
    tab = e.load()
    out = {}
    for k in shifts:
        d = tab[str(tuple(str(x) for x in k))]
        assert [[sp.Rational(x) for x in r] for r in d["gram"]] == G.tolist()
        hv = sp.Matrix([orb[k].h]) + s
        out[str(tuple(str(x) for x in k))] = {
            "h": [str(x) for x in hv * M * F.T],
            "plane3_partner_keeps_shift": [integral((hv * aut - hv) * M * F.T) for aut in part],
        }
    with open(target, "w") as f:
        json.dump({"bilinear": {n: [[str(x) for x in r] for r in b.tolist()]
                                for n, b in B.items()},
                   "plane3_rotation_alone_is_automorphism": alone,
                   "plane3_partners": len(part), "shifts": out}, f, indent=0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
