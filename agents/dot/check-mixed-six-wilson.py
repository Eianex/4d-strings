"""Construct an enhanced section, its 16 glues, and local Cartan sectors."""

from collections import Counter, deque

import numpy as np
from sympy import ZZ, Matrix, Rational, diag, eye, ilcm, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from strings4d.leech import ELEMENT_6A, _int_row_reduce
from strings4d.leech_plane import D4_BASIS
from strings4d.mixed_six_cover import cover_basis, cover_windings, equivariant_winding
from strings4d.mixed_six_cusp import cusp_graph, quotient_rows, root_rows, saturate
from strings4d.mixed_six_cusp_glue import TorsionLabels, integral_split, restriction
from strings4d.mixed_six_deck import deck_pair_support, origin_deck_labels
from strings4d.mixed_six_e8_cartan import (
    common_fixed_projector,
    conserving_triples,
    shifted_norm_ball,
    shifted_norm_shell,
    standard_shift,
)
from strings4d.mixed_six_gauge_lift import RootLiftTest, partition_roots
from strings4d.mixed_six_lift import lift_parity, orthogonal_factors
from strings4d.mixed_six_modules import (
    fixed_lattice,
    kernel_rows,
    poisson_multiplicity,
    projected_residues,
    zero_winding_rows,
)
from strings4d.mixed_six_neutral import GRAM3, SHIFT3, shifted_shell
from strings4d.mixed_six_projected import origin_exponent
from strings4d.mixed_six_wilson import (
    common_fixed_points,
    fusion_label_pairs,
    mod_lattice,
    section_equations,
    winding_right_inverse,
)
from strings4d.mixed_six_z6ii import right_yukawa_triples
from strings4d.z6ii_chirality import _reduced, invariant_basis, model, shift_cosets


def first_cycle(perm, size):
    for i in range(len(perm)):
        orbit, j = [i], perm[i]
        while j != i:
            orbit.append(j)
            j = perm[j]
        if len(orbit) == size:
            return tuple(orbit)
    raise ValueError(size)


def section_change(a, b, c, guide):
    e, r = section_equations(a, b, c)
    assert all(x.is_integer for x in e)
    reduced, basis, rank = _int_row_reduce(e.T.tolist())
    coords = Matrix(reduced[:rank]).T.gauss_jordan_solve(r)[0]
    assert all(x.is_integer for x in coords)
    x = coords.T * Matrix(basis[:rank])
    if rank != len(basis):
        kernel = Matrix(basis[rank:]).lll()
        co = (x - guide.reshape(1, x.cols)) * kernel.T * (kernel * kernel.T).inv()
        x -= co.applyfunc(round) * kernel
    assert e * x.T == r and all(v.is_integer for v in x)
    return x.reshape(*c.shape)


def check_moving_weyl(gram, action, parts):
    unit = eye(action.rows)
    fixed_projector = sum((action**k for k in range(6)), unit * 0)
    moving = tuple(t for part in parts for t in part if not any(Matrix([t]) * fixed_projector))
    subsystems = partition_roots(gram, moving)
    assert sorted(map(len, subsystems)) == [6, 6, 6, 24]
    lengths = []
    for part in subsystems:
        positive = {r for r in part if next(v for v in r if v) > 0}
        simple = sorted(
            r
            for r in positive
            if not any(
                tuple(a - b for a, b in zip(r, t, strict=True)) in positive for t in positive
            )
        )
        basis = Matrix(simple)
        assert len(simple) in (2, 4)
        sub = restriction(basis, action)
        u = eye(basis.rows)
        h = basis * gram * basis.T
        reflections = [u - h.col(i) * u.row(i) for i in range(u.rows)]
        queue = deque([(u, 0)])
        visited = {tuple(u)}
        while queue:
            test, length = queue.popleft()
            if test == sub:
                lengths.append((len(simple), int(length)))
                break
            for refl in reflections:
                nxt = test * refl
                if tuple(nxt) not in visited:
                    visited.add(tuple(nxt))
                    queue.append((nxt, length + 1))
        else:
            raise AssertionError("gauge action not in the Weyl group of moving roots")
    assert sorted(lengths)[:3] == [(2, 2)] * 3 and sorted(lengths)[3][0] == 4
    assert action.cols - len((action - unit).nullspace()) == sum(a for a, _ in lengths)
    return sorted(lengths)


def check_spatial_modules(gram, rot, lattice, section, primitive_gauge):
    overlattice = projected_residues(section, gram, primitive_gauge)
    assert len(overlattice) == 4
    profiles = []
    for k in (1, 2, 3):
        t = rot**k
        f = fixed_lattice(t)
        fixed_gram = f * gram * f.T
        mov = kernel_rows(gram * f.T)
        nd = (eye(mov.rows) - restriction(mov, t)).det()
        qdet = abs(fixed_gram.det())
        qin = projected_residues(f, gram, primitive_gauge)
        zero = zero_winding_rows(f, gram, lattice)
        qzero = projected_residues(zero, gram, primitive_gauge)
        if k == 2:
            assert qzero == overlattice
            # Standard lift powers are checked on their *own* fixed lattice.
            pair = f * gram * rot.T * f.T
            assert pair == pair.T and not any(x % 2 for x in pair.diagonal())
        profiles.append((k, f.rows, qdet, nd, len(qin), len(qzero), poisson_multiplicity(nd, qdet)))
    assert profiles == [
        (1, 16, 16, 144, 1, 1, 3),
        (2, 20, 9, 81, 16, 4, 3),
        (3, 20, 256, 256, 1, 1, 1),
    ]
    print("spatial fixed modules (k, rank, det I, det mov, glue, glue w=0, mult):", profiles)


def check_spatial_cover(gram, rot, lattice, section, quotient, winding_action, wilson):
    n, m, u, shifts = cover_basis(gram, lattice, section)
    assert abs(n.det()) == 4 and all(v.is_integer for v in 2 * n.inv())
    assert all(v.is_integer for v in n * wilson)
    gauge_gram = section * gram * section.T
    assert gauge_gram.det() == 1
    u = equivariant_winding(gram, rot, m, u, shifts)
    cover = Matrix.vstack(m, u, section)
    common = Matrix.vstack(lattice, quotient, n * shifts)
    assert abs(cover.det()) == 1 and abs(common.det()) == 4
    assert all(v.is_integer for v in common * cover.inv())
    assert cover * gram * cover.T == Matrix.diag(
        Matrix.vstack(zeros(6).row_join(eye(6)), eye(6).row_join(zeros(6))),
        gauge_gram,
    )
    theta = restriction(n, winding_action)
    assert u * rot == theta * u and m * rot == theta.T.inv() * m
    assert section * rot == section
    coords = shifts * cover.inv()
    assert coords[:, 6:12] == n.inv()
    assert all(v.is_integer for v in coords[:, :6])
    assert coords[:, 12:] == wilson
    assert all(v.is_integer for v in (shifts * rot - shifts) * cover.inv())
    # A deck translation can stabilize a connected fixed torus only if
    # its coset can be represented by a period in the fixed real plane.
    stabilizers = []
    for k in (1, 2, 3):
        fixed = fixed_lattice(winding_action**k)
        stabilizers.append(abs(cover_windings(fixed * wilson).det()) if fixed.rows else 1)
    assert stabilizers == [1, 4, 1]
    reps = TorsionLabels(eye(6) - n).representatives()
    labels = origin_deck_labels(theta, [t * n.inv() for t in reps])
    assert len(labels) == 4 and len({c[0] for c in labels}) == len({c[2] for c in labels}) == 4
    assert deck_pair_support(theta, labels) == tuple(
        tuple(i == j for j in range(4)) for i in range(4)
    )
    print("origin deck-orbit fusion support is diagonal")
    print("index-four geometric cover; deck stabilizer orders", stabilizers)


def check_reference_rotation(
    factors, action, gram, shifts_and_projections, ref2, to_second, massless_checks
):
    h_ref, v_ref, fd, gauge, pfix, m = shifts_and_projections
    e8 = next(
        hermite_normal_form(Matrix(part).T).T
        for part in factors
        if restriction(Matrix.vstack(*Matrix(part).rowspace()), action) ** 3 != eye(8)
    )
    fd2 = e8 * gram * e8.T
    fg2 = restriction(e8, action)
    p2fix = common_fixed_projector(fg2)
    sy = lambda p: to_second(p, e8, fd2)  # noqa: E731
    w2 = standard_shift(fg2, fd2, root_rows(fd2))
    v2 = w2 + sy(h_ref)
    assert all(t.is_integer for t in 6 * v2)
    first = shifted_norm_shell(fd, v_ref, Rational(2, 3))
    shell2 = [
        shifted_norm_shell(fd2, k * v2, n)
        for k, n in enumerate((Rational(13, 18), Rational(8, 9), Rational(1, 2)), 1)
    ]
    vsq = (v_ref * fd * v_ref.T + v2 * fd2 * v2.T)[0]
    v4 = Matrix([[0, 1, 2, -3]]) / 6
    v4sq = (v4 * v4.T)[0]
    assert (vsq, v4sq, 6 * (vsq - v4sq)) == (Rational(49, 18), Rational(7, 18), 14)
    for p2 in ref2:
        p1 = -(p2 + p2 * m.action()) / 2
        (d1,) = [t for t in first if t * pfix == gauge(p1)]
        legs = [
            [q for q in ss if q * p2fix == pc]
            for ss, pc in zip(shell2, (sy(p1), -sy(p1), zeros(1, 8)), strict=True)
        ]
        ((t1, t2, t3),) = conserving_triples(*legs)
        (other2,) = [q for q in legs[1] if q != t2]
        (other3,) = [q for q in legs[2] if q != t3]
        assert ((other2 - t2) * fd2 * v2.T)[0] % 1 == Rational(1, 2)
        assert ((other3 - t3) * fd2 * v2.T)[0] % 1 == Rational(1, 3)
        pminus = (sy(p2) - sy(p2) * fg2) / 2
        assert pminus * fg2 == -pminus and (pminus * fd2 * pminus.T)[0] == Rational(1, 3)
        for rf in right_yukawa_triples(3):
            turns = []
            for k, dp, ep, hr in zip(
                (1, 2, 3), (d1, -d1, zeros(1, 8)), (t1, t2, t3), rf, strict=True
            ):
                z = (dp * fd * v_ref.T + ep * fd2 * v2.T)[0]
                rh = (Matrix([[*hr[1:]]]) * v4.T)[0] / 6
                turns.append(origin_exponent(k, z, rh, vsq, v4sq))
            assert turns == [0, Rational(1, 2), Rational(1, 2)]
    print("reference conserving Cartan term: phases (+1,-1,-1); Ward polarization gauge norm 1/3")

    fixed, w1, wilson = massless_checks
    check_massless_order_three(m, fixed, (w1, w2), (gauge, sy), (fd, fd2), wilson)


def check_massless_order_three(m, fixed, shift_base, projections, grams, wilson):
    # Representatives of K*/E from the Wilson map (supported on the first E8).
    zero = (0,) * wilson.cols
    classes = {zero}
    for v in wilson.tolist():
        classes |= {tuple((a + b) % 1 for a, b in zip(c, v, strict=True)) for c in classes}
    assert len(classes) == 4 and all((2 * v).is_integer for v in wilson)
    bound = Rational(14, 9)
    ga, gb = grams
    n_chiral = 0
    for shift in shift_cosets(m).values():
        if not any(shift):
            continue
        n_chiral += 1
        h = Matrix([shift]) * fixed / 6
        va, vb = (w + f(h) for w, f in zip(shift_base, projections, strict=True))
        right = shifted_norm_ball(gb, 2 * vb, bound)
        counts = {}
        for tag in classes:
            left = shifted_norm_ball(ga, 2 * va + Matrix([tag]), bound)
            totals = [(qa, a + b) for qa, a in left for _, b in right if a + b <= bound]
            assert all(val == bound for _, val in totals)
            counts[tag] = len(totals)
            if tag == zero:
                # The two trivial compact momenta require a gauge vector
                # dual to project(I_2)=K*, not merely in E.
                assert not any(
                    all(x.is_integer for x in (qa - 2 * va) * ga * wilson.T) for qa, _ in totals
                )
        assert counts[zero] == 27 and sorted(counts.values()) == [18, 18, 18, 27]
    assert n_chiral == 8
    print("order three at gauge enhancement: 81 gauge candidates/coset, none massless")


def main():
    m = model(1728)
    G, g = m.gram, m.action_in_basis()
    graph = cusp_graph(first_cycle(ELEMENT_6A, 2), first_cycle(ELEMENT_6A, 6))
    graph = graph * diag(eye(26), D4_BASIS.inv())
    inverse = m.form * m.coords.T * G.inv()
    plus, minus = graph * inverse, graph * diag(eye(24), -eye(6)) * inverse
    L = saturate(plus)
    a = restriction(L, g)
    W = a.T.inv()
    il = L.T * (L * L.T).inv()
    _, K = integral_split(G, Matrix.vstack(plus, minus))
    t, Kg = _reduced(K * G * K.T)
    K = t * K
    Q = quotient_rows(G, L)
    t, J = _reduced(Q * G * Q.T)
    Q = t * Q
    A = Q * g * G * Q.T * J.inv()
    q0 = Q * G * K.T * Kg.inv() * K
    d = (q0 - Q) * il
    lift = RootLiftTest(a, A, d)
    factors = partition_roots(J, root_rows(J))
    allowed = [tuple(r for r in f if lift.liftable(Matrix([r]))) for f in factors]
    parts = [p for e in allowed for p in partition_roots(J, e)]
    assert sorted(map(len, parts)) == [24, 24, 240]
    B = Matrix.vstack(*[hermite_normal_form(Matrix(s).T).T for s in parts])
    S = B * Q
    b = restriction(B, A)
    c = (S * g - b * S) * il
    X = section_change(a, b, c, B * d)
    qs = S + X * L
    assert qs * g == b * qs
    K, C = integral_split(G, qs)
    kg, cg = K * G * K.T, C * G * C.T
    assert kg.det() == cg.det() == 16
    assert abs(Matrix.vstack(K, C).det()) == 16
    assert tuple(smith_normal_form(cg, domain=ZZ).diagonal())[-4:] == (2, 2, 2, 2)
    assert all(x.is_integer for x in cg.inv() * (restriction(C, g) - eye(12)))

    rot, gauge = orthogonal_factors(G, g, qs)
    unit = eye(g.rows)
    assert rot**6 == gauge**6 == unit
    assert rot**2 != unit != gauge**2 and rot**3 != unit != gauge**3
    assert not any(lift_parity(G, rot, 6)) and not any(lift_parity(G, gauge, 6))
    # Pure gauge is the entire fixed space of the geometric factor.
    assert (rot - unit).rank() == 12 and qs * rot == qs
    lengths = check_moving_weyl(J, A, parts)
    print("commuting order-six lattice factors, both lift parities zero; roots:", lengths)

    Qp = B.inv() * qs
    winding = G * L.T
    Wilson = winding_right_inverse(winding) * G * Qp.T * J.inv()
    assert all(x.is_integer for x in 2 * Wilson)
    assert all(x.is_integer for x in (W - eye(6)) * Wilson)
    assert all(x.is_integer for x in Wilson * J * B.T)
    check_spatial_modules(G, rot, L, Qp, qs)
    check_spatial_cover(G, rot, L, Qp, Q, W, Wilson)
    components = [TorsionLabels(W**k) for k in (1, 2, 3)]
    residues = [
        Counter(mod_lattice(w * Wilson) for w in part.representatives()) for part in components
    ]
    assert [sorted(r.values()) for r in residues] == [[3] * 4, [3], [1] * 4]
    common = common_fixed_points(W)
    assert len(common) == 12
    assert {(l2, l3): l1 for _, (l1, l2, l3) in common} == fusion_label_pairs(W)

    F = next(
        hermite_normal_form(Matrix(p).T).T
        for p in factors
        if restriction(Matrix.vstack(*Matrix(p).rowspace()), A) ** 3 == eye(8)
    )
    fd = F * J * F.T
    fg = restriction(F, A)
    P = (eye(8) + fg + fg**2) / 3
    to_first = J * F.T * fd.inv()
    assert all(x.is_integer for x in Wilson - Wilson * to_first * F)
    w0 = zeros(1, 8)
    for part in parts:
        if len(part) != 24:
            continue
        alpha = next(Matrix([z]) for z in part if not any(Matrix([z]) * (eye(16) + A + A**2)))
        w0 += alpha * to_first / 3
    assert (w0 * fd * w0.T)[0] == Rational(4, 9) and all(t.is_integer for t in 3 * w0)
    lookup3 = {
        mod_lattice(w * Wilson * to_first): components[2].label(w)
        for w in components[2].representatives()
    }
    assert len(lookup3) == 4

    fixed, _ = invariant_basis(m, 1)
    I2, G2 = invariant_basis(m, 2)
    D = G2.inv() * I2
    den = ilcm(*[z.q for z in D[:, 24:]])
    _, u, rk = _int_row_reduce(np.array((den * D[:, 24:]).tolist(), dtype=object))
    p = Matrix(u[rk:]) * D
    t, j = _reduced(p * m.form * p.T)
    p = t * p
    assert 3 * j == Matrix(GRAM3)

    def gauge(row):
        return row * inverse * G * Qp.T * F.T * fd.inv()

    h_ref = Matrix([[0, 1, 0, 0, 0, 0]]) * fixed / 6
    v_ref = w0 + gauge(h_ref)
    assert all(x.is_integer for x in 3 * v_ref)
    wf = fixed_lattice(W**2)
    fc = fixed_lattice(rot**2)
    fw = fc * winding
    rep = fw * wf.T * (wf * wf.T).inv()
    assert rep * wf == fw and all(e.is_integer for e in rep)
    # The primitive fixed windings lift to fixed integral momenta.
    im = winding_right_inverse(rep.applyfunc(int)) * fc
    im -= im * G * Qp.T * J.inv() * (eye(16) - to_first * F) * Qp
    assert all(x.is_integer for x in im)
    assert im * winding == wf and im * rot**2 == im
    sw = shifted_norm_shell(fd, 2 * v_ref, Rational(2, 3))
    rsh = 2 * h_ref * m.form * p.T * j.inv()
    (sign_ref,) = [
        s for s, z in SHIFT3.items() if tuple(Rational(i, 3) for i in z) == mod_lattice(rsh)
    ]
    ref2 = [
        Matrix([row]) * p
        for row, _ in shifted_shell(sign_ref)
        if not any(Matrix([row]) * p * m.form * graph.T)
    ]
    assert len(ref2) == 6
    for p2 in ref2:
        x2 = p2 * inverse
        common2 = gauge(p2)
        (q2,) = [t for t in sw if t * P == common2]
        rest = x2 - x2 * G * Qp.T * J.inv() * Qp
        compact_phase = rest * G * im.T
        gauge_shift = im * G * Qp.T * F.T * fd.inv()
        exponent = compact_phase + (q2 - 2 * v_ref) * fd * gauge_shift.T
        assert all(x.is_integer for x in exponent)

    def second(row, e8, fd2):
        return row * inverse * G * Qp.T * e8.T * fd2.inv()

    check_reference_rotation(
        factors, A, J, (h_ref, v_ref, fd, gauge, P, m), ref2, second, (fixed, w0, Wilson * to_first)
    )
    print("reference g² deck character trivial for all six candidate momenta")
    shifts = shift_cosets(m).values()
    total = 0
    for a0 in shifts:
        if not any(a0):
            continue
        h = Matrix([a0]) * fixed / 6
        v = w0 + gauge(h)
        residue3 = mod_lattice(-3 * v)
        label3 = lookup3[residue3]
        cs = [
            w
            for w, labels in common
            if mod_lattice(w * Wilson * to_first) == residue3 and labels[2] == label3
        ]
        assert len(cs) == 3
        shift = 2 * h * m.form * p.T * j.inv()
        (signs,) = [
            s for s, z in SHIFT3.items() if tuple(Rational(i, 3) for i in z) == mod_lattice(shift)
        ]
        ps = [
            Matrix([row]) * p
            for row, _ in shifted_shell(signs)
            if not any(Matrix([row]) * p * m.form * graph.T)
        ]
        assert len(ps) == 6
        for p2 in ps:
            x2 = p2 * inverse
            x1 = -(x2 + x2 * g) / 2
            assert x1 * G * Qp.T * J.inv() * Qp == x1
            rest = x2 - x2 * G * Qp.T * J.inv() * Qp
            assert any(rest) and rest * il * L == rest and rest * g**2 == rest
            assert not any(rest * winding)
        for w in cs:
            local = v + w * Wilson * to_first
            assert all(z.is_integer for z in 3 * local)
            s1 = shifted_norm_shell(fd, local, Rational(2, 3))
            s2 = shifted_norm_shell(fd, 2 * local, Rational(2, 3))
            assert {tuple(x) for x in s1} == {tuple(-x) for x in s2}
            for p2 in ps:
                p1 = gauge(-(p2 + p2 * m.action()) / 2)
                assert p1 + gauge(p2) == zeros(1, 8)
                assert (p1 * fd * p1.T)[0] == Rational(2, 9)
                assert sum(q * P == p1 for q in s1) == 1
                total += 1
    assert total == 144
    print("Glue is (Z/2)^4; Wilson profiles g, g², g³:", [sorted(r.values()) for r in residues])
    print("All 144 local candidates: one Cartan pair and a simultaneous compact fixed point.")


if __name__ == "__main__":
    main()
