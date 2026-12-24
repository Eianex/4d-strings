"""Rigorous local W18 Gram for a complex triple and the sewing node."""

from fractions import Fraction as F

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball
from opus_b46_su9_neutral_g5_cauchy_boundary_ball import _form, profile_phase, profile_weight
from opus_b46_su9_neutral_g5_cauchy_projection import _edge
from opus_b46_su9_neutral_g5_cubic_gram import gram, rat
from opus_b46_su9_neutral_g5_local_rank import profile


def rotate(tagged):
    choices = (
        (1, 0),
        (0, 1),
        (F(3, 5), F(4, 5)),
        (F(3, 5), F(-4, 5)),
        (F(4, 5), F(3, 5)),
        (F(4, 5), F(-3, 5)),
    )
    best = None
    for co, si in choices:
        u = acb(rat(co), rat(si))
        V = tuple(sorted(((u * z, alpha) for z, alpha in tagged), key=lambda p: float(p[0].real)))
        gaps = [b.real - a.real for (a, _), (b, _) in zip(V[:-1], V[1:], strict=True)]
        if all(g > 0 for g in gaps):
            strength = min(map(float, gaps))
            if best is None or strength > best[0]:
                best = (strength, u, V)
    assert best is not None
    return best[1:]


def period(edge, i, alpha, lam, degree, m, rot):
    def f(t, analytic):
        D = _form(edge, t, analytic)
        u = D[0] / rot
        return (
            u**m * (1 - rat(lam) * u) ** (degree - m) * profile_weight(edge, D, i, alpha, analytic)
        )

    step = 16
    tol = arb("1e-36")
    v = sum(
        acb.integral(f, arb(i) / step, arb(i + 1) / step, abs_tol=tol, rel_tol=tol)
        for i in range(step)
    )
    assert v.is_finite()
    return v


def mapped_gram(nodes, alpha, lam):
    """Integral z^m zbar^n prod|z-b|^(-2 alpha) d²z for allowed m,n."""
    D = 3 * alpha - F(3, 2)
    assert D in (0, 1) and lam
    D = int(D)
    B = [b if isinstance(b, acb) else as_ball(b) for b in nodes]
    q = rat(lam)
    units = [1 + q * b for b in B]
    assert all(not x.contains(0) for x in units)
    obj = [(z / u, alpha) for z, u in zip(B, units, strict=True)] + [(acb(1 / q), F(1, 2))]
    rot, order = rotate(obj)
    b, e = zip(*order, strict=True)
    ed = [_edge(b, i) for i in range(3)]
    p = [profile_phase(i, e) for i in range(3)]
    vals = [[period(edge, i, e, lam, D, m, rot) for i, edge in enumerate(ed)] for m in range(D + 1)]
    J = []
    for row in vals:
        up = lo = acb(0)
        jj = []
        for phase, v in reversed(list(zip(p, row, strict=True))):
            mu = 1 / (phase * phase)
            jj.append(-mu * (lo - mu * up).conjugate() / acb(0, 2))
            up -= phase * v
            lo -= v / phase
        assert up.overlaps(lo)
        J.append(jj[::-1])
    const = 1 / abs(q)
    for u in units:
        const *= abs(u) ** (-2 * rat(alpha))
    G = [
        [
            const * sum(v * phase * j for v, phase, j in zip(vals[m], p, J[n], strict=True))
            for n in range(D + 1)
        ]
        for m in range(D + 1)
    ]
    assert all(G[i][i].real > 0 and G[i][i].imag.contains(0) for i in range(D + 1))
    assert all(G[i][j].overlaps(G[j][i].conjugate()) for i in range(D + 1) for j in range(D + 1))
    if D:
        assert (G[0][0] * G[1][1] - G[0][1] * G[1][0]).real > 0
    return G


def check_equivalence(nodes, alpha, lam, other):
    a = mapped_gram(nodes, alpha, lam)
    b = mapped_gram(nodes, alpha, other)
    assert all(u.overlaps(v) for i, row in enumerate(a) for u, v in zip(row, b[i], strict=True))
    return a


def bubbles_at(t, G, H):
    r0, i0 = profile(t, acb(0))
    r1, i1 = profile(t, acb(1))
    sq = acb(0, arb(3).sqrt())
    b0 = r0 + sq * i0
    b1 = (r1 + sq * i1) - b0
    return tuple(
        G[0][0]
        * (b0.conjugate() * (H[1][0] - b * H[0][0]) + b1.conjugate() * (H[1][1] - b * H[0][1]))
        for b in (t, acb(0))
    )


def equilateral_check(t, A, C, X, Y):
    """Independent polar beta reduction via the centred cubic."""
    centre = (1 + t) / 3

    def moment(alpha, k):
        a = F(k + 1, 3)
        b = 1 - alpha
        scale = arb(27) ** rat(alpha - a) / 3
        return (
            scale
            * arb.pi()
            * rat(a).gamma()
            * rat(b).gamma()
            * rat(1 - a - b).gamma()
            / (rat(1 - a).gamma() * rat(1 - b).gamma() * rat(a + b).gamma())
        )

    g = moment(F(1, 2), 0)
    h = moment(F(5, 6), 0)
    ms = moment(F(5, 6), 1)
    assert A[0][0].overlaps(acb(g))
    assert C[0][0].overlaps(acb(h)) and (3 * A[0][0]).overlaps(C[0][0])
    assert C[1][0].overlaps(centre * h)
    assert C[1][1].overlaps(acb(abs(centre) ** 2 * h + ms))
    w = acb(0, arb(3).sqrt())
    scale = g * h / 72
    assert X.overlaps(scale * (1 - w)) and Y.overlaps(scale * (1 + w))
    print("Equilateral local Grams and amplitudes also verified by the beta reduction", flush=True)


def main():
    ctx.dps = 58
    for alpha, D in ((F(1, 2), 0), (F(5, 6), 1)):
        b = (-7, -3, 2)
        U = gram(b, alpha, D)
        V = check_equivalence(b, alpha, F(1, 5), F(-1, 6))
        assert all(acb(U[i][j]).overlaps(V[i][j]) for i in range(D + 1) for j in range(D + 1))
    for k, t in enumerate((acb(rat(F(4, 9)), rat(F(2, 9))), acb(arb(1) / 2, arb(3).sqrt() / 2))):
        B = (0, 1, t)
        A = check_equivalence(B, F(1, 2), F(-1, 4), F(1, 3))
        C = check_equivalence(B, F(5, 6), F(-1, 4), F(1, 3))
        X, Y = bubbles_at(t, A, C)
        print("t", t, "A", A, "C", C, "local X,Y", X, Y, flush=True)
        assert all(not z.real.contains(0) or not z.imag.contains(0) for z in (X, Y))
        if k:
            equilateral_check(t, A, C, X, Y)


if __name__ == "__main__":
    main()
