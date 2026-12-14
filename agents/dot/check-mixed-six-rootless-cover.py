"""Wilson-trivial cover in the polarization that keeps the mixed legs massless."""

from itertools import combinations
from math import gcd, lcm, pi, sqrt

from sympy import ZZ, Matrix, Rational, diag, eye, ilcm, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from strings4d.leech import ELEMENT_6A, _int_row_reduce
from strings4d.leech_plane import D4_BASIS
from strings4d.mixed_six_compact import (
    common_point_periods,
    hexagonal_tail_bound,
    primitive_plane,
)
from strings4d.mixed_six_cover import (
    cover_basis,
    cover_windings,
    equivariant_winding,
    winding_obstruction_order,
)
from strings4d.mixed_six_cusp import cusp_graph, quotient_rows, root_rows, saturate
from strings4d.mixed_six_cusp_glue import TorsionLabels, restriction
from strings4d.mixed_six_deck import origin_deck_labels
from strings4d.mixed_six_e8_cartan import (
    common_fixed_projector,
    conserving_triples,
    d4_cartesian_axes,
    shifted_norm_shell,
    standard_shift,
)
from strings4d.mixed_six_gauge_lift import partition_roots
from strings4d.mixed_six_lift import lift_parity, orthogonal_factors
from strings4d.mixed_six_modules import fixed_lattice, kernel_rows, poisson_multiplicity
from strings4d.mixed_six_neutral import GRAM3, SHIFT3, shifted_shell
from strings4d.mixed_six_phase import (
    compatible_standard_lifts,
    reflection_radical_exponent,
    rotated_inverse_triple_exponent,
)
from strings4d.mixed_six_wilson import winding_right_inverse
from strings4d.z6ii_chirality import (
    _reduced,
    admissible_shifts,
    invariant_basis,
    model,
    shift_cosets,
)


def first_cycle(perm, size):
    for i in range(len(perm)):
        orbit, j = [i], perm[i]
        while j != i:
            orbit.append(j)
            j = perm[j]
        if len(orbit) == size:
            return tuple(orbit)
    raise ValueError(size)


ALT_SHIFT = {
    (0, 1, 1, 0, 0, 0): (0, 1, 4, 0, 0, 0),
    (0, 1, 1, 0, 0, 2): (0, 1, 4, 0, 0, 2),
}


def check_shift_conjugacy(m, gram, g, inverse):
    """Certify torus-character conjugacy of the actual base automorphisms."""
    hs, g1 = invariant_basis(m, 1)
    fixed = hs * inverse
    proj = sum((g**k for k in range(6)), zeros(g.rows)) / 6
    section = winding_right_inverse(gram * fixed.T)
    candidates = set(admissible_shifts(m))
    for before, after in ALT_SHIFT.items():
        assert after in candidates
        diff = Matrix([tuple(b - a for a, b in zip(before, after, strict=True))]) / 6
        charge = diff * g1
        assert all(q.is_integer for q in charge)
        integral = charge * section
        assert all(q.is_integer for q in integral)
        delta = diff * fixed
        assert integral * proj == delta and delta * g == delta
        moving = delta - integral
        op = g.inv() - eye(g.rows)
        u = moving * (op + proj).inv()
        assert u * op == moving
        # The character of an integral lattice vector is trivial on Γ.
        assert all(q.is_integer for q in (delta - u * op) * gram)


def check_fixed_fibers(m, gram, g, cover, act, lattice, theta, compact, inverse, qe):
    base_fixed = []
    cover_fixed = []
    dets = []
    for k in (1, 2, 3):
        fixed = fixed_lattice(g**k)
        f0 = fixed_lattice(act**k) * cover
        base_fixed.append(fixed)
        cover_fixed.append(f0)
        fw = fixed_lattice(theta**k)
        if fw.rows:
            win = fixed * gram * lattice.T
            coord = win * fw.T * (fw * fw.T).inv()
            assert coord * fw == win and all(v.is_integer for v in coord)
            lifts = winding_right_inverse(coord.applyfunc(int)) * fixed
            assert lifts * gram * lattice.T == fw and lifts * g**k == lifts
        mov = kernel_rows(gram * fixed.T)
        dm = abs((eye(mov.rows) - restriction(mov, g**k)).det())
        a, b = [abs((f * gram * f.T).det()) for f in (fixed, f0)]
        dets.append((a, b, dm, poisson_multiplicity(dm, a), poisson_multiplicity(dm, b)))
        if k == 2:
            for f in (fixed, f0):
                hh = f * g * gram * f.T
                assert hh == hh.T and not any(v % 2 for v in hh.diagonal())
    assert dets == [(1728, 108, 15552, 3, 12), (729, 729, 6561, 3, 3), (1024, 4, 4096, 2, 32)]

    hs, _ = invariant_basis(m, 1)
    i2, g2 = invariant_basis(m, 2)
    d = g2.inv() * i2
    den = ilcm(*[z.q for z in d[:, 24:]])
    _, t, rank = _int_row_reduce((den * d[:, 24:]).tolist())
    basis = Matrix(t[rank:]) * d
    t, j = _reduced(basis * m.form * basis.T)
    basis = t * basis
    assert 3 * j == Matrix(GRAM3)
    gg = qe * gram * qe.T
    b = restriction(qe, g)
    gauges = []
    primitive = g**2 - g + eye(g.rows)
    assert kernel_rows(primitive).rows == 6
    assert kernel_rows(restriction(qe, g) ** 2 - restriction(qe, g) + eye(qe.rows)).rows == 2
    assert (compact * primitive).rank() == 8  # compact rank 12, primitive rank 4
    for part in partition_roots(gg, root_rows(gg)):
        rows = hermite_normal_form(Matrix(part).T).T
        a = restriction(rows, b)
        j0 = rows * gg * rows.T
        f = common_fixed_projector(a)
        rr = root_rows(j0)
        if a**3 == eye(8):
            orbit = sorted(r for r in rr if not any(Matrix([r]) * f))
            roots = partition_roots(j0, orbit)
            assert sorted(map(len, roots)) == [6, 6]
            for part0 in roots:
                assert all(tuple(Matrix([r]) * a) in set(part0) for r in part0)
            w = sum((Matrix([sorted(part0)[0]]) for part0 in roots), zeros(1, 8)) / 3
        else:
            w = standard_shift(a, j0, rr)
        embed = rows * qe
        proj = gram * embed.T * j0.inv()
        axes = None if a**3 == eye(8) else d4_cartesian_axes(a, j0, rr)
        gauges.append((a, j0, f, proj, w, axes))
    pure = []
    obstructed = []
    alternative_terms = 0
    for a0 in (*shift_cosets(m).values(), *ALT_SHIFT.values()):
        if not any(a0):
            continue
        hb = Matrix([a0]) * hs / 6
        h = hb * inverse
        shift = 2 * hb * m.form * basis.T * j.inv()
        (sign,) = [
            s
            for s, z in SHIFT3.items()
            if tuple(Rational(x, 3) for x in z) == tuple(x % 1 for x in shift)
        ]
        rows = []
        misses = set()
        for v, _ in shifted_shell(sign):
            x = Matrix([v]) * basis * inverse
            if any(x * compact):
                continue
            p1 = -(x + x * g) / 2
            p_minus = (x - x * g) / 2
            assert p_minus * g == -p_minus
            assert (p_minus * gram * p_minus.T)[0] == Rational(1, 3)
            rows.append((p1, x))
            denied = []
            for k, (p, f, f0) in enumerate(
                zip((p1 - h, x - 2 * h, -3 * h), base_fixed, cover_fixed, strict=True), 1
            ):
                assert all(y.is_integer for y in p * gram * f.T)
                if any(not y.is_integer for y in p * gram * f0.T):
                    denied.append(k)
            misses.add(tuple(denied))
        assert len(rows) == 6 and len({tuple(p1) for p1, _ in rows}) == 3
        if misses != {()}:
            assert misses == {(1, 3)}
            obstructed.append(a0)
            continue
        phases = set()
        for p1, x in rows:
            for a, j0, f, proj, w, axes in gauges:
                ve = w + h * proj
                d4 = a**3 != eye(8)
                assert all(z.is_integer for z in (6 if d4 else 3) * ve)
                p, q = p1 * proj, x * proj
                norms = (
                    (Rational(13, 18), Rational(8, 9), Rational(1, 2))
                    if d4
                    else (Rational(2, 3), Rational(2, 3), 0)
                )
                bare = (Rational(1, 9), Rational(4, 9)) if d4 else (Rational(2, 9),) * 2
                assert ((p * j0 * p.T)[0], (q * j0 * q.T)[0]) == bare
                ss = [
                    tuple(z for z in shifted_norm_shell(j0, k * ve, norm) if z * f == qf * f)
                    for k, norm, qf in zip((1, 2, 3), norms, (p, q, zeros(1, 8)), strict=True)
                ]
                assert list(map(len, ss)) == ([1, 2, 2] if d4 else [1, 1, 1])
                (term,) = conserving_triples(*ss)
                if d4:
                    (other,) = [z for z in ss[-1] if z != term[-1]]
                    assert ((other - term[-1]) * j0 * ve.T)[0] % 1 == Rational(1, 3)
                    phases.add((term[-1] * j0 * ve.T)[0] % 1)
                    # W6 gauge excitation: relative conformal weight 1/2.
                    excited = tuple(
                        z for z in shifted_norm_shell(j0, 3 * ve, Rational(3, 2)) if not any(z * f)
                    )
                    ((_, _, target),) = conserving_triples(ss[0], ss[1], excited)
                    for ground, angle in ((term[-1], Rational(1, 2)), (other, Rational(1, 6))):
                        root = target - ground
                        assert all(z.is_integer for z in root)
                        assert (root * j0 * root.T)[0] == 2
                        assert (root * j0 * ground.T)[0] == -Rational(1, 2)
                        assert (root * j0 * ve.T)[0] % 1 == angle
                        coords = root * j0 * axes.T
                        assert coords * axes == root  # belongs to D4
                        if angle == Rational(1, 6):
                            # Real zero or half mode paired with a cycle Fourier mode.
                            assert tuple(coords) in {
                                (-1, 1, 0, 0),
                                (1, 1, 0, 0),
                                (0, 0, -1, -1),
                                (0, 0, -1, 1),
                            }
                    alternative_terms += 1
        assert phases == (
            {Rational(1, 3)} if a0[:2] == (0, 2) and a0[-1] == 0 else {Rational(5, 6)}
        )
        pure.append(a0)
    assert len(pure) == 8 and obstructed == list(ALT_SHIFT)
    assert alternative_terms == 48
    print("48 pure-cover branches: the primitive gauge half-current selects the other g^3 vacuum")
    print("eight chiral cosets admit three pure-cover pairs each; fixed data:", dets)
    print("two cosets use equivalent representatives to remove the pure-cover obstruction")
    return pure


def check_saddle_metric(m, lattice, n, theta, cover_theta, group):
    vr = (lattice * m.coords)[:, 24:]
    metric = (-vr * m.form[24:, 24:] * vr.T).inv()
    pp = primitive_plane(cover_theta) * n
    common = common_point_periods(cover_theta) * n
    assert pp * metric * pp.T == Matrix([[2, 1], [1, 2]])
    assert common * metric * common.T == Matrix([[8, -4], [-4, 8]])
    assert hexagonal_tail_bound(2 * pi * sqrt(3) / 3) < 0.94
    central = [t for t in group.representatives() if not any(group.label(t * (theta - eye(6))))]
    labs = origin_deck_labels(cover_theta, [t * n.inv() for t in central])
    assert len(labs) == 12 and len({(lb, lc) for _, lb, lc in labs}) == 12
    assert [len({label[i] for label in labs}) for i in range(3)] == [12, 3, 4]
    print("pure-cover common-point period norm 8, vs norm 2 when labels are allowed to change")


def check_mixed_deck_class(
    group, theta, cover_theta, pp, n, shifts, dual, qe, cover, gram, g, common
):
    """The rotating four-group has a nonzero compact dual character."""
    unit = eye(theta.rows)
    rows = [
        t
        for t in group.representatives()
        if not any(group.label(2 * t)) and not any(group.label(t * (unit + theta + theta**2)))
    ]
    assert len(rows) == 4
    labels = TorsionLabels(cover_theta**3)
    plane = [pp[0, :], pp[1, :]]
    by_label = {labels.label(t * n.inv() * (unit - cover_theta**3)): t for t in rows}
    assert set(by_label) == {
        labels.label(a * plane[0] + b * plane[1]) for a in range(2) for b in range(2)
    }
    char = []
    moved = []
    gi = qe * gram * qe.T
    ci = cover.inv()
    twice_fixed = eye(g.rows) + g**3
    fixed_image = hermite_normal_form((common * twice_fixed).T)
    for w in [*plane, sum(plane, zeros(1, pp.cols))]:
        t = by_label[labels.label(w)]
        char.append(t * dual * pp.T)
        assert (t * dual * w.T)[0] % 1 == Rational(1, 2)
        assert all(x.is_integer for x in t * dual * (2 * pp).T)
        x = t * shifts * (eye(g.rows) - g**3)
        gauge = x * gram * qe.T * gi.inv() * qe
        space = x - gauge
        assert all(z.is_integer for z in x * ci)
        assert (space * gram * space.T)[0] % 4 == (gauge * gram * gauge.T)[0] % 4 == 2
        assert (x * gram * x.T)[0] % 4 == 0
        # The half-turn character is not represented by a purely moving
        # vector in the same class modulo the common parent sublattice.
        target = t * shifts * twice_fixed
        coeff = fixed_image.gauss_jordan_solve(target.T)[0]
        assert not all(z.is_integer for z in coeff)
        assert (target * gram * target.T)[0] % 16 == 4
        assert not all(z.is_integer for z in space)
        assert not all(z.is_integer for z in gauge)
        moved.append((space, gauge))
    m = Matrix.vstack(*char).applyfunc(lambda x: x % 1)
    assert m == Matrix([[Rational(1, 2), Rational(1, 2)], [0, Rational(1, 2)], [Rational(1, 2), 0]])
    for i, (sp, ga) in enumerate(moved):
        for sp2, ga2 in moved[i + 1 :]:
            assert (sp * gram * sp2.T)[0] % 2 == (ga * gram * ga2.T)[0] % 2 == 1
    print(
        "three rotating deck classes: nontrivial dual signs; compact and gauge commutators cancel"
    )


def check_invariant_b_changes(theta, pp):
    pairs = combinations(range(theta.rows), 2)
    u = eye(theta.rows)
    skew = [u.col(i) * u.row(j) - u.col(j) * u.row(i) for i, j in pairs]
    diff = Matrix.vstack(*[(theta * z * theta.T - z).reshape(1, theta.rows**2) for z in skew])
    kernel = kernel_rows(diff)
    pvals = [int((pp * z * pp.T)[0, 1]) for z in skew]
    assert gcd(*map(int, kernel * Matrix(pvals))) == 3


def check_open_gauge(x, frame, covact, gram, eps, lift, h3):
    """Gauge matrix after extracting the scalar in the compensated torus trace."""
    u = eye(covact.rows)
    momentum = zeros(1, u.rows)
    gauge = u[12:, :]
    turn = covact**3
    xg = Matrix([[0] * 12 + list(x[:, 12:])])
    moves = gauge * (u - turn)
    image = hermite_normal_form(moves.T)
    rows = moves * image * (image.T * image).inv()
    section = winding_right_inverse(rows) * gauge
    fix = fixed_lattice(restriction(gauge, turn)) * gauge
    char = Matrix([[0] * 12 + [Rational(i, 19) for i in range(1, 17)]])

    def phased(v):
        return lift(v) + (char * (v - v * covact).T)[0]

    for lift_b, calibration in [(lift, frame), (phased, frame + (char * xg.T)[0])]:

        def half(v, lift_b=lift_b):
            return sum(lift_b(v * covact**k) for k in range(3)) + (h3 * v.T)[0]

        def radical(y):
            coords = image.gauss_jordan_solve(y.T)[0]
            assert all(p.is_integer for p in coords)
            w = coords.T * section
            assert w * (u - turn) == y
            val = reflection_radical_exponent(w, turn, gram, eps, half, momentum)
            for i in range(fix.rows):
                assert (
                    reflection_radical_exponent(w + fix[i, :], turn, gram, eps, half, momentum)
                    == val
                )
            return val

        assert (2 * calibration - half(xg) - (xg * eps * xg.T)[0] / 2) % 1 == Rational(1, 2)
        assert rotated_inverse_triple_exponent(
            xg, covact, eps, lift_b, calibration, radical
        ) == Rational(1, 2)


def check_trace_calibration(m, gram, g, cover, common, inverse, theta, group, shifts, a0):
    base, upstairs, lift, lift_c, compare = compatible_standard_lifts(gram, g, cover, common)
    u = eye(g.rows)
    covact = restriction(cover, g)
    ci, bi = cover.inv(), common.inv()
    assert all(lift_c(u[i, :]) == 0 for i in range(12))
    assert all(sum(lift(u[i, :] * g**k) for k in range(6)).is_integer for i in range(u.rows))
    assert all(sum(lift_c(u[i, :] * covact**k) for k in range(6)).is_integer for i in range(u.rows))
    for i in range(common.rows):
        v = common[i, :]
        assert (compare(v * bi) / 2 + lift_c(v * ci) - lift(v) - compare(v * g * bi) / 2) % 1 == 0
    turn = g**3
    fix = fixed_lattice(restriction(common, turn)) * common
    upfix = fixed_lattice(covact**3)
    hs, _ = invariant_basis(m, 1)
    h3 = Matrix([a0]) * hs * inverse / 2
    assert all(v.is_integer for v in h3 * gram * cover.T * upfix.T)
    ft = upfix * cover
    fixed_gram = ft * gram * ft.T
    assert abs(fixed_gram.det()) == 4 and g.rows - upfix.rows == 12
    assert all(q.is_integer for q in fixed_gram.inv().diagonal())
    assert all(q.is_integer for q in 2 * fixed_gram.inv())
    assert all(q.is_integer for q in 2 * h3 * ci)

    for i in range(upfix.rows):
        v = upfix[i, :]
        assert sum(lift_c(v * covact**k) for k in range(3)) % 1 == 0

    def trace_phase(p, x):
        assert p * (u - turn) == x
        lift3 = sum(lift(p * g**k) for k in range(3))
        return (
            lift3 + (h3 * gram * p.T)[0] + (x * base * (p * turn).T)[0] / 2 + compare(x * bi) / 2
        ) % 1

    results, with_frame = [], []
    for t in group.representatives():
        if (
            not any(group.label(t))
            or any(group.label(2 * t))
            or any(group.label(t * (eye(6) + theta + theta**2)))
        ):
            continue
        s = t * shifts
        x = s * (u - turn)
        assert all(v.is_integer for v in x * bi)
        fixed_shift = (s + s * turn) / 2
        assert all(v.is_integer for v in 2 * s * ci) and (s * gram * s.T)[0] % 2 == 0
        assert all(v.is_integer for v in 2 * fixed_shift * ci)
        assert ((fixed_shift + h3) * gram * (fixed_shift + h3).T - h3 * gram * h3.T)[0].is_integer
        spin = (x * gram * x.T)[0] / 2
        assert spin % 4 == 2
        with_frame.append((trace_phase(s, x) - spin / 4) % 1)

        def base_half(v):
            return sum(lift(v * g**k) for k in range(3)) + (h3 * gram * v.T)[0]

        center = reflection_radical_exponent(s, turn, gram, base, base_half, zeros(1, u.rows))
        assert (center + compare(x * bi) / 2) % 1 == with_frame[-1]

        check_open_gauge(
            x * ci,
            with_frame[-1],
            covact,
            cover * gram * cover.T,
            upstairs,
            lift_c,
            h3 * gram * cover.T,
        )

        assert (s * gram * x.T)[0].is_integer and not any(x * gram * fix.T)
        for i in range(fix.rows):
            f = fix[i, :]
            assert (trace_phase(s + f, x) - trace_phase(s, x) - (h3 * gram * f.T)[0]) % 1 == 0
        # The base vertex phases on x and -x obey cyclicity of the trace.
        assert (
            trace_phase(s, x)
            - trace_phase(s * turn, -x)
            - sum(lift(x * g**k) for k in range(3))
            - (h3 * gram * x.T)[0]
            - compare(x * bi) / 2
            + compare((-x) * bi) / 2
        ) % 1 == 0
        results.append(trace_phase(s, x))
    assert len(results) == 3
    expected = {
        (0, 1, 0, 0, 0, 0): (17, 15, 14),
        (0, 1, 0, 0, 0, 2): (17, 15, 14),
        (0, 1, 4, 0, 0, 0): (17, 15, 14),
        (0, 1, 4, 0, 0, 2): (17, 15, 14),
        (0, 2, 0, 0, 0, 0): (5, 15, 2),
        (0, 2, 0, 0, 0, 1): (17, 3, 2),
        (0, 2, 2, 0, 0, 0): (5, 15, 2),
        (0, 2, 2, 0, 0, 1): (17, 3, 2),
    }
    assert with_frame == [Rational(c, 24) for c in expected[a0]]
    print(
        "order-six common lift matched; compensated torus trace phases in the chosen bases:",
        results,
    )
    print("relative half-turn anomaly trivial; S-frame and base radical exponents:", with_frame)
    print("calibrated gauge matrices square to -1 and their rotating ordered product is -1")


def main():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    graph = cusp_graph(first_cycle(ELEMENT_6A, 2), first_cycle(ELEMENT_6A, 6))
    graph = graph * diag(eye(26), D4_BASIS.inv())
    inverse = m.form * m.coords.T * gram.inv()
    plus, minus = graph * inverse, graph * diag(eye(24), -eye(6)) * inverse
    lattice = saturate(plus)
    theta = restriction(lattice, g).T.inv()
    spatial = Matrix.vstack(plus, minus)
    compact = gram * spatial.T * (spatial * gram * spatial.T).inv() * spatial
    q = quotient_rows(gram, lattice)
    t, ge = _reduced(q * gram * q.T)
    q = t * q
    qe = q * (eye(g.rows) - compact)
    assert qe * gram * qe.T == ge and ge.det() == 1
    assert (qe * m.coords)[:, 24:] == zeros(16, m.coords.cols - 24)
    assert qe * g == restriction(qe, g) * qe

    n, p, u, shifts = cover_basis(gram, lattice, qe)
    wilson = shifts * gram * qe.T * ge.inv()
    assert abs(n.det()) == 48
    assert tuple(smith_normal_form(n, domain=ZZ).diagonal()) == (1, 1, 2, 2, 2, 6)
    assert all(v.is_integer for v in shifts * gram * u.T)
    orders = [winding_obstruction_order(gram, g**k, p, u, shifts) for k in (1, 2, 3)]
    assert orders == [2, 1, 2]
    assert winding_obstruction_order(gram, g, p, u, 2 * shifts) == 1
    u0 = equivariant_winding(gram, g, p, u, 2 * shifts)
    dual = shifts * gram * u0.T
    assert lcm(*(v.q for v in dual)) == 2

    cover = Matrix.vstack(p, u0, qe)
    assert abs(cover.det()) == 1
    common = Matrix.vstack(lattice, q, n * shifts)
    assert abs(common.det()) == 48 and all(v.is_integer for v in common * cover.inv())
    gc, act = cover * gram * cover.T, restriction(cover, g)
    spatial, gauge = orthogonal_factors(gc, act, eye(g.rows)[12:, :])
    assert not any(lift_parity(gc, spatial, 6)) and not any(lift_parity(gc, gauge, 6))
    cover_theta = restriction(n, theta)
    assert u0 * g == cover_theta * u0

    u_phys = (minus * gram * p.T).inv() * minus
    b_phys = u_phys * gram * u0.T
    assert b_phys == -b_phys.T
    pp = primitive_plane(cover_theta)
    assert (pp * b_phys * pp.T)[0, 1] % 6 == Rational(9, 2)
    first = pp[0, :]
    assert (first * b_phys * (first * cover_theta).T)[0] % 6 == Rational(3, 2)
    # Vertices transform by pullback relative to the coordinate monodromy.
    assert (first * (-b_phys) * (first * cover_theta.inv()).T)[0] % 6 == Rational(3, 2)
    assert u0 - u_phys == -b_phys * p

    check_invariant_b_changes(cover_theta, pp)

    group = TorsionLabels(eye(6) - n)
    fixed_counts, stabilizers, components = [], [], []
    for k in (1, 2, 3):
        fixed = fixed_lattice(theta**k)
        fixed_counts.append(
            sum(not any(group.label(t * (theta**k - eye(6)))) for t in group.representatives())
        )
        stabilizers.append(abs(cover_windings(fixed * wilson).det()) if fixed.rows else 1)
        components.append(len(TorsionLabels(cover_theta**k).representatives()))
    assert fixed_counts == [12, 12, 48]
    assert stabilizers == [1, 4, 3] and components == [12, 3, 16]
    assert [a // b for a, b in zip(fixed_counts, stabilizers, strict=True)] == components
    assert all(v.is_integer for v in fixed_lattice(theta**3) * dual)
    assert any(not v.is_integer for v in fixed_lattice(theta**2) * dual)
    print("index 48; joint obstruction orders", orders, "; residual shift phases are signs")
    print("deck centralizers", fixed_counts, "; component stabilizers", stabilizers)
    print("cover fixed component counts", components)
    b = restriction(qe, g)
    assert all(v.is_integer for v in theta * wilson - wilson * b)
    f = fixed_lattice(b**3)
    move = kernel_rows(ge * f.T)
    em = restriction(move, b**3)
    prod = move * ge * move.T
    assert em == -eye(4)
    minus_map = eye(16) - b**3
    pp = primitive_plane(cover_theta)
    li2, li3 = (TorsionLabels(cover_theta**k) for k in (2, 3))
    generators = [pp[0, :], pp[1, :]]
    assert all(not any(li2.label(z)) for z in generators)
    periods = [zeros(1, pp.cols), *generators, sum(generators, zeros(1, pp.cols))]
    even_labels = {li3.label(z) for z in periods}
    assert len(even_labels) == 4
    assert all(not any(li3.label(2 * z)) for z in generators)
    elems = {}
    act_g = TorsionLabels(b**3)
    for t0 in group.representatives():
        lab = li3.label(t0 * n.inv() * (eye(6) - cover_theta**3))
        ww = t0 * wilson
        xx = ww * minus_map
        assert all(v.is_integer for v in xx)
        cl = act_g.label(xx)
        elems.setdefault(lab, set()).add(cl)
    assert len(act_g.representatives()) == prod.det() == 4
    assert len(elems) == 16 and all(len(each) == 1 for each in elems.values())
    assert len({next(iter(elems[lab])) for lab in even_labels}) == 4
    shortest = {tuple(pp[0, :] * cover_theta**j) for j in range(6)}
    assert len(shortest) == 6
    assert {li3.label(Matrix([z])) for z in shortest} == even_labels - {li3.label(periods[0])}
    print("P/2P changes only the order-two label and maps bijectively to the gauge Weyl classes")
    check_mixed_deck_class(
        group, theta, cover_theta, pp, n, shifts, dual, qe, cover, gram, g, common
    )
    check_shift_conjugacy(m, gram, g, inverse)
    for a0 in check_fixed_fibers(m, gram, g, cover, act, lattice, theta, compact, inverse, qe):
        check_trace_calibration(m, gram, g, cover, common, inverse, theta, group, shifts, a0)
    check_saddle_metric(m, lattice, n, theta, cover_theta, group)


if __name__ == "__main__":
    main()
