"""One-entry, certified finite Cauchy pairing on nested complex tubes.

Use local Taylor disks for analytic primitives, and a separate Chebyshev
majorant for the positive-weight Clenshaw--Curtis contour quadratures.
"""

from fractions import Fraction as F

from flint import acb, acb_poly, acb_series, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball, rat


def radius(r):
    s = arb(0, r.upper())
    return acb(s, s)


def cc_rule(n):
    assert n >= 2 and n % 2 == 0
    xx = tuple((arb.pi() * j / n).cos() for j in range(n + 1))
    w = []
    for j in range(n + 1):
        a = (
            1
            - sum(
                2 * (arb.pi() * (2 * k * j) / n).cos() / (4 * k * k - 1) for k in range(1, n // 2)
            )
            - arb((-1) ** j) / (n * n - 1)
        )
        w.append(a * (1 if j in (0, n) else 2) / n)
    assert all(v > 0 for v in w) and (sum(w) - 2).contains(0)
    return xx, tuple(w)


def panel_geometry(b, eps, ref, order, arc_order, K):
    """The cut sectors have explicit log branches in a real projection."""
    eps = rat(eps)
    xx = acb_series([0, 1], prec=K + 4)

    def lines(a, c, pieces, label):
        step = (c - a) / (2 * pieces)
        for k in range(pieces):
            z0 = a + (2 * k + 1) * step
            yield label, acb_series([z0, step], prec=K + 4), (step.abs_lower(), step.abs_upper())

    def arcs(center, t0, t1, label):
        # t0 and t1 are exact multiples of pi.
        step = arb.pi() * rat(t1 - t0) / (2 * arc_order)
        a = arb.pi() * rat(t0)
        for k in range(arc_order):
            th = a + (2 * k + 1) * step
            phase = acb(0, th).exp()
            z = center + eps * phase * (acb(0, step) * xx).exp()
            yield label, z, (eps, abs(step).lower(), abs(step).upper())

    im = acb(0, eps)
    yield from lines(ref, b[-1] + eps, 2 * order, "lead")
    yield from arcs(b[-1], F(0), F(-1, 2), "lower")
    for a, c in zip(b[:0:-1], b[-2::-1], strict=True):
        yield from lines(a - im, c - im, order, "lower")
    yield from arcs(b[0], F(-1, 2), F(-1), "lower")
    yield from arcs(b[0], F(-1), F(-3, 2), "lower")
    for a, c in zip(b[:-1], b[1:], strict=True):
        yield from lines(a + im, c + im, order, "upper")
    yield from arcs(b[-1], F(1, 2), F(0), "upper")


def panel_data(branch, eps, ref, powers, opts):
    """Quadrature values, interval tails and per-panel supremum bounds."""
    m, n, p, q = powers
    K, R, nquad, order, arc_order = opts
    assert ctx.cap >= K + 4
    x, weights = cc_rule(nquad)
    initial = [acb(0), acb(0), acb(0)]
    panels = []
    pi = arb.pi()
    true_area = []
    for label, z, geom in panel_geometry(branch, eps, ref, order, arc_order, K):
        z0 = z[0]
        if len(geom) == 2:
            lower_deriv, upper_deriv = geom
            rad = R * upper_deriv
        else:
            eps, anglo, anguni = geom
            rad = eps * ((anguni * R).exp() - 1)
            upper_deriv = eps * anguni * (anguni * R).exp()
            lower_deriv = eps * anglo * (-anguni * R).exp()
        dz = z.derivative()
        d0 = [((z0 - b).abs_lower() - rad).lower() for b in branch]
        if not all(t > 0 for t in d0):
            raise ValueError(f"{label} panel Taylor disk touches a branch point")
        Q = arb(1)
        for t in d0:
            Q *= t
        Mz = z0.abs_upper() + rad
        logP = acb_series([0], prec=K + 4)
        szero = acb_series([0, *z.coeffs()[1:]], prec=K + 4)
        for b in branch:
            d = z0 - b
            if d.real > 0:
                logd = d.log() - (acb(0, 2 * pi) if label == "upper" else 0)
            elif d.real < 0:
                logd = (-d).log() - acb(0, pi)
            else:
                raise ValueError("ambiguous half-plane for the panel center")
            logP += logd + (1 + szero / d).log()
        wA = (-logP / 2).exp()
        wC = (-5 * logP / 6).exp()
        fa, gc = z**m * wA * dz, z**n * wC * dz
        fp, gq = z**p * wA * dz, z**q * wC * dz
        Mfa = upper_deriv * Mz**m / Q.sqrt()
        Mgc = upper_deriv * Mz**n / Q ** (arb(5) / 6)
        Mfp = upper_deriv * Mz**p / Q.sqrt()
        Mgq = upper_deriv * Mz**q / Q ** (arb(5) / 6)

        def primitive(f, v0, Mf):
            assert f.prec >= K
            # In the Taylor disk, integrate on the segment from -1 to s.
            bound = (v0.abs_upper() + (R + 1) * Mf).upper()
            err = bound / (R ** (K + 1) * (1 - 1 / R))
            coeff = [acb(0)] + [f[j - 1] / j for j in range(1, K + 1)]
            up = acb_poly(coeff)
            coeff[0] = v0 - up(-1) + radius(err)
            up = acb_poly(coeff)
            return up, err, bound

        uh, ue, MU = primitive(fp, initial[0], Mfp)
        vh, ve, MV = primitive(gq, initial[1], Mgq)
        wh, we, MW = primitive(acb_series(uh.coeffs(), prec=K + 4) * gq, initial[2], MU * Mgq)
        initial = [h(1) + radius(e) for h, e in ((uh, ue), (vh, ve), (wh, we))]
        if label == "lead":
            continue

        def at(f):
            assert f.prec >= K + 1
            poly = acb_poly([f[j] for j in range(K + 1)])
            return [poly(t) for t in x]

        def atp(f, e):
            return [f(t) + radius(e) for t in x]

        # Taylor tails for fa/gc and z derivative itself. z is either
        # exact affine or an exponential arc; this crude bound suffices.
        def tail(M):
            return M / (R ** (K + 1) * (1 - 1 / R))

        Z = [i + radius(tail(Mz)) for i in at(z)]
        D = [i + radius(tail(upper_deriv)) for i in at(dz)]
        A = [a + radius(tail(Mfa)) for a in at(fa)]
        C = [c + radius(tail(Mgc)) for c in at(gc)]
        panels.append((z0, rad, Mfa, Mgc, lower_deriv, MU, MV, MW))
        true_area.extend(
            zip(Z, D, A, C, atp(uh, ue), atp(vh, ve), atp(wh, we), weights, strict=True)
        )
    return panels, true_area


def _certify(branch, ea, ec, powers, *, K=44, nquad=24, order=4, arc_order=13):
    """Certified enclosure in the same nested tube convention as table()."""
    assert ctx.cap >= K + 4
    b = sorted(map(as_ball, branch), key=lambda t: float(t.real.mid()))
    assert len(b) == 12 and all(a.real < c.real for a, c in zip(b[:-1], b[1:], strict=True))
    assert 0 < ec < ea and nquad % 2 == 0
    ref = b[-1] + 1
    R = arb(9) / 4
    rho = arb(4)  # foci +-1, ellipse enclosed by |s| <= 2.125.
    A, na = panel_data(b, ea, ref, powers, (K, R, nquad, order, arc_order))
    C, nc = panel_data(b, ec, ref, powers, (K, R, nquad, order, arc_order))
    S = arb(0)
    T = arb(0)
    for za0, ra, fa0, ca0, da0, ua0, va0, wa0 in A:
        T += fa0 * ca0 / da0 * (wa0 + ua0 * va0)
        for zc0, rc, _, gc0, _, _, vc0, _ in C:
            d = (za0 - zc0).abs_lower() - ra - rc
            if not d > 0:
                raise ValueError("panel disks across contours overlap; refine")
            S += fa0 * gc0 * ua0 * vc0 / d
    inner = [(z, g * v.conjugate() * w) for z, _, _, g, _, v, _, w in nc]
    ub = acb(0)
    vb = acb(0)
    for z, dz, f, g, u, v, w0, wt in na:
        j = sum((h / (z - t) for t, h in inner), acb(0))
        ub += f * u.conjugate() * wt * j
        vb += f * g / dz * (w0 - u * v).conjugate() * wt
    value = -ub / 4 + acb(0, arb.pi() / 2) * vb
    # Positive Clenshaw--Curtis weights, polynomial exact to nquad:
    # 8 M rho^-n/(rho-1) per 1D integral; product quadrature costs x4.
    err = ((8 * S + 4 * arb.pi() * T) * rho ** (-nquad) / (rho - 1)).upper()
    return value + radius(err), err, (len(na), len(nc))


def certify(branch, ea, ec, powers, *, K=44, nquad=24, order=4, arc_order=13):
    previous = ctx.cap
    try:
        ctx.cap = K + 4
        return _certify(branch, ea, ec, powers, K=K, nquad=nquad, order=order, arc_order=arc_order)
    finally:
        ctx.cap = previous


if __name__ == "__main__":
    ctx.prec = 176
    branch = [
        (F(2 * j - 11, 20), F(((3 * j + 1) % 7) - 3, 125) if j not in (0, 11) else 0)
        for j in range(12)
    ]
    b, err, nodes = certify(branch, F(11, 20), F(3, 10), (1, 0, 0, 0))
    print("B_1000, complex finite tubes", b, "quadrature tail", err, "nodes", nodes)
    assert not b.contains(0)
    # Independent floating implementation in the same nested tubes.
    from opus_b46_su9_neutral_g5_cauchy_complex import table

    K, *_ = table([complex(*map(float, z)) for z in branch], 0.55, 0.3, 24, 4)
    assert abs(K[1, 0, 0, 0] - complex(float(b.real.mid()), float(b.imag.mid()))) < 1e-5
