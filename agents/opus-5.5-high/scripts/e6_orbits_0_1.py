"""Orbits 0 and 1 are the same orbifold theory: explicit conjugation and independent table check.

Result first found by dot (commit ad69abbe, opus_e6_monodromy_equivalence.py). Here it is redone
with the representatives and the toral form of this workspace.
1. Invariants. The fixed and coinvariant lattices of the twist in the Narain lattice Gamma. If they
   differ, the two twists are NOT conjugate in O(Gamma).
2. Conjugation. e6_orbit_toral.toralise replaces each twist by (rest R, shift h), conjugate to it
   in the automorphism group of the lattice CFT. We look for a block isometry T of the ambient
   space, in W(E6)^4 on the left and the identity on the right, with
       Gamma_1 = Gamma_0 T,  T^-1 R_0 T = R_1,  (h_0 T - h_1).x integer for every x fixed by R_1.
   The lifts of R_0 and R_1 are both trivial on the fixed lattice. The last condition then says
   that the two automorphisms differ by a character that is trivial on ker(R_1 - 1), that is, by a
   conjugation with a translation. T does not move the right-movers, so the right twist, the
   supercurrent and the GSO projection are common. Each T is found modulo integers and then
   checked with exact matrices. It is run for the eight chiral shifts of both orbits. The same
   search inside orbit 0, and -1 on Gamma, tell which of its shifts are the same theory.
3. Tables (--tables, 3 more minutes). Independent of 2: complete search for an isometry of the
   charges in R^14 that sends every massless state (gauginos apart) of orbit 0 to one of orbit 1
   with the same sector, H-momentum and heights of the right-moving momentum in A2 and D4. Control:
   with the charges of theta^1 reversed in one of the two tables there must be none.
Limit: equality of the tree-level conformal field theories at these points, as given by the
standard lifts. It does not say how a given vev or hypercharge is transported (use T).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbits_0_1.py [--tables]
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import e6_orbit5_labels as lab
import e6_orbit5_shifts as sh
import e6_orbit_spectra as es
import e6_orbit_toral as et
import networkx as nx
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25


def arr(m):
    assert all(x.is_integer for x in m)
    return np.array(m.tolist(), dtype=np.int64)


def fixed_lattice(gram, action):
    """Basis of the lattice vectors x with x action = x (rows; primitive)."""
    _, u, r = fa._int_row_reduce((action - sp.eye(gram.rows)).tolist())
    return sp.Matrix(u[r:])


def discriminant(gram, basis):
    d = smith_normal_form(basis * gram * basis.T, domain=sp.ZZ)
    return Counter(abs(int(d[i, i])) for i in range(d.rows) if abs(d[i, i]) != 1)


def invariants(m):
    """(rank, discriminant group) of the fixed lattice and of its orthogonal complement."""
    fix = fixed_lattice(m.gram, m.action_in_basis(1))
    _, u, r = fa._int_row_reduce((m.gram * fix.T).tolist())
    co = sp.Matrix(u[r:])
    return [(b.rows, dict(discriminant(m.gram, b))) for b in (fix, co)]


def toral(m):
    """(R, its left ambient action, {shift: h in ambient coordinates}, basis fixed by R)."""
    rest, shift, _ = et.toralise(m)
    z = sp.Matrix.vstack(m.coords[:, :24], m.ku, m.kw)
    y = sp.Matrix.vstack((rest * m.coords)[:, :24], m.ku, m.kw)
    act = z.gauss_jordan_solve(y)[0]
    assert z * act == y
    hs = {a: (sp.Matrix([f25.orbifold(m, a, "Z6-II").h]) + shift) * m.coords
          for a in f25.chiral_shifts(m).values()}
    assert not any(any(h[:, 24:]) for h in hs.values())
    return rest, act, hs, fixed_lattice(m.gram, rest) * m.coords


def conjugations(m0, m1, sign=1):
    """{(shift of orbit 0, shift of orbit 1): T}, every T checked exactly. With sign = -1 the
    map is T times -1 on the whole of Gamma (minus the identity on the right)."""
    assert m0.form == m1.form and m0.theta == m1.theta and m0.gn == m1.gn
    (r0, a0, h0, _), (r1, a1, h1, fix) = toral(m0), toral(m1)
    a0, a1 = arr(a0), arr(a1)
    k0, k1 = (arr(3 * sp.Matrix.vstack(m.ku, m.kw)) for m in (m0, m1))
    w = sh.weyl_e6(arr(m0.form[:6, :6]))
    at = [slice(6 * j, 6 * j + 6) for j in range(4)]

    def block(j):
        return w[((w @ a1[at[j], at[j]] == a0[at[j], at[j]] @ w).all((1, 2)))
                 & (k0[:, at[j]] @ w == k1[:, at[j]]).all((1, 2))]

    w0, w1, w2 = block(0), block(1), w
    w3 = arr(sp.Matrix(a0[at[2], at[3]].tolist()).inv()) @ w2 @ a1[at[2], at[3]]
    print("block maps", len(w0), len(w1), len(w2), flush=True)
    pair, scale = arr(3 * fix * m0.form).T, 18                    # (18 h).(3 x) modulo 54
    big = {a: arr(scale * h)[0] for a, h in h1.items()}
    out = {}
    for a, h in ((a, sign * h) for a, h in h0.items()):
        v = arr(scale * h)[0]
        s0, s1 = (v[at[j]] @ x @ pair[at[j]] % 54 for j, x in ((0, w0), (1, w1)))
        s2 = (v[at[2]] @ w2 @ pair[at[2]] + v[at[3]] @ w3 @ pair[at[3]]) % 54
        where = {tuple(x): i for i, x in enumerate(s2.tolist())}
        for b, u in big.items():
            hit = next(((i, j, where[key]) for i in range(len(w0)) for j in range(len(w1))
                        if (key := tuple(((u @ pair - s0[i] - s1[j]) % 54).tolist())) in where),
                       None)
            if hit is None:
                continue
            t = sp.diag(*(sp.Matrix(x.tolist()) for x in (w0[hit[0]], w1[hit[1]], w2[hit[2]],
                                                          w3[hit[2]])), sp.eye(6))
            g = m0.coords * t * m1.form * m1.coords.T * m1.gram.inv()
            assert t * m1.form * t.T == m0.form and g * m1.coords == m0.coords * t
            assert all(x.is_integer for x in g) and abs(g.det()) == 1 and r0 * g == g * r1
            assert all(x.is_integer for x in (h * t - h1[b]) * m1.form * fix.T)
            out[a, b] = t
    return out


def labelled(i, reverse=False):
    """Points for e6_orbit5_shifts.isometry: charges, scalar products, labels."""
    table, st = lab.states(i)
    inv = sp.Matrix([[sp.Rational(x) for x in r] for r in table["u1_gram"]]).inv()
    a2 = sp.Matrix([[2, 1], [1, 2]]) / 3
    g = sp.diag(*(a2 / k for k in table["levels"]), inv)
    out = defaultdict(Counter)
    for s in st:
        sign = -1 if reverse and s["k"] == 1 else 1
        x = tuple(int(6 * sign * Fr(t)) for t in (*s["dyn"], *s["u"]))
        assert all(6 * Fr(t) == abs(y) * (1 if t > 0 else -1)
                   for t, y in zip((*s["dyn"], *s["u"]), x, strict=True))
        out[x][s["k"], s["r"], s["height"]] += s["n"]
    x = np.array(list(out), dtype=np.int64)
    products = x @ arr(1296 * g) @ x.T
    return x, products, [tuple(sorted(c.items())) for c in out.values()], sum(s["n"] for s in st)


def main(tables=False):
    recs = json.loads(es.DATA.read_text())
    m0, m1 = es.model(recs[0]), es.model(recs[1])
    for i, m in enumerate((m0, m1)):
        (r, d), (rc, dc) = invariants(m)
        print(f"orbit {i}: fixed lattice rank {r}, discriminant {d}; coinvariant rank {rc}, "
              f"discriminant {dc}", flush=True)
    maps = conjugations(m0, m1)
    s0, s1 = (sorted({k[j] for k in maps}) for j in (0, 1))
    print("exact conjugations:", len(maps), "pairs of shifts;", len(s0), "shifts of orbit 0 and",
          len(s1), "of orbit 1 covered; partners per shift",
          sorted(Counter(k[0] for k in maps).values()))
    g = nx.Graph([((0, a), (1, b)) for a, b in maps])
    print("classes of the 16 pairs (orbit, shift):", sorted(map(len, nx.connected_components(g))))
    g.add_edges_from(((0, a), (0, b)) for a, b in conjugations(m0, m0))
    print("  with the block isometries of orbit 0 alone:",
          sorted(map(len, nx.connected_components(g))))
    minus = conjugations(m0, m0, -1)
    g.add_edges_from(((0, a), (0, b)) for a, b in minus)
    print(f"  with -1 on Gamma times those ({len(minus)} pairs):",
          sorted(map(len, nx.connected_components(g))), flush=True)
    if tables:
        a, b, c = labelled(0), labelled(1), labelled(1, reverse=True)
        print("weights", len(a[0]), len(b[0]), "states", a[3], b[3], "| isometry with all labels:",
              sh.isometry(a[:3], b[:3]) is not None, "| control:",
              sh.isometry(a[:3], c[:3]) is not None)


if __name__ == "__main__":
    main("--tables" in sys.argv)
