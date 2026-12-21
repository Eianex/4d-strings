"""Cellwise Stokes reduction of CCAA, with numerical boundary quadrature."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache

import numpy as np
from flint import acb, arb, ctx, fmpq
from opus_b46_su9_neutral_g5_four_cauchy import a_moments, b_moments, densities
from opus_b46_su9_neutral_g5_four_cauchy_balls import (
    a_periods,
    exterior,
    inflate,
    mul,
    powers_bound,
    series,
)
from opus_b46_su9_neutral_g5_four_cauchy_compact import bounded_a_periods, rf_rd, slit_ok, weights
from opus_b46_su9_neutral_g5_four_cauchy_radial import radial_periods
from scipy.special import elliprd, elliprf, roots_legendre


@cache
def nodes(n):
    x, w = roots_legendre(n)
    return (x + 1) / 2, w / 2


def dot(x, y):
    return float((x.conjugate() * y).real)


def boundary(b, others, radius):
    """CCW line clips and arcs of the Voronoi cell in an origin-centred disk."""
    differences = [c - b for c in others]
    angles = [0, 2 * np.pi]
    for d, e in zip(differences, differences[::-1], strict=True):
        normal = d / abs(d)
        foot = normal * (dot(normal, b) + abs(d) / 2)
        tangent = 1j * normal
        height = dot(normal, foot)
        if abs(height) < radius:
            span = np.sqrt(radius**2 - height**2)
            lo, hi = -span, span
            ratio = dot(e, tangent)
            dist = dot(e, b - foot) + abs(e) ** 2 / 2
            # At exact collinearity the other bisector is redundant here or
            # excludes this whole line. No division by a triple circumcentre.
            if abs(ratio) < 1e-14:
                if dist < 0:
                    lo = hi
            elif ratio > 0:
                hi = min(hi, dist / ratio)
            else:
                lo = max(lo, dist / ratio)
            if hi > lo:
                yield ("line", foot + lo * tangent, (hi - lo) * tangent)
            a = np.angle(normal)
            theta = np.arccos(height / radius)
            angles.extend(((a - theta) % (2 * np.pi), (a + theta) % (2 * np.pi)))
    angles.sort()
    for lo, hi in zip(angles[:-1], angles[1:], strict=True):
        z = radius * np.exp(0.5j * (lo + hi))
        if hi > lo and all(dot(d, z - b) <= abs(d) ** 2 / 2 for d in differences):
            yield ("arc", lo, hi - lo)


def primitive(z, b, others, g, moment, n):
    """Seam-free Stokes integrands for B0 and B1 at z in the cell."""
    u = z - b
    d, e = (c - b for c in others)
    s0 = d * e
    eta = s0 / abs(s0) * u.conjugate() / abs(u)
    v, w = 1 - u / d, 1 - u / e
    l0 = 2 * elliprf(v, w, 1 + 0j)
    l1 = 2 * elliprd(v, w, 1 + 0j) / 3
    x, wx = nodes(n)
    a = x**6
    v0, w0 = 1 - u[:, None] * a / d, 1 - u[:, None] * a / e
    p0 = 6 * v0 ** (-5 / 6) * w0 ** (-5 / 6) * wx
    c = x**3
    v1, w1 = 1 - u[:, None] * c / d, 1 - u[:, None] * c / e
    p1 = 3 * x * 2 * elliprf(v1, w1, 1 + 0j) * v1 ** (-5 / 6) * w1 ** (-5 / 6) * wx
    term0 = np.stack([p0.sum(axis=1), (p0 * (b + u[:, None] * a)).sum(axis=1)])
    term1 = np.stack([p1.sum(axis=1), (p1 * (b + u[:, None] * c)).sum(axis=1)])
    pref = abs(u) ** (1 / 3) / abs(s0) ** (5 / 3) * v ** (-1 / 3) * w ** (-1 / 3)
    return pref * (
        (((moment - b * g) * l0 - g * u * l1) / 2) * term0.conj() - np.pi * eta * term1.conj()
    )


def boundary_moments(t, n, radius=2.5):
    """Return full uncentered B via boundaries plus certified circular tail."""
    b = [0j, 1 + 0j, t]
    g, moment = a_moments(t)
    integral = np.zeros(2, dtype=complex)
    x, w = nodes(n)
    for k, b0 in enumerate(b):
        other = [c for j, c in enumerate(b) if j != k]

        def piece(kind, start, step, b0=b0, other=other):
            if kind == "arc":
                mid = radius * np.exp(1j * (start + step / 2))
                length = radius * abs(step)
            else:
                mid = start + step / 2
                length = abs(step)
            if length > min(abs(mid - c) for c in b):
                return piece(kind, start, step / 2) + piece(kind, start + step / 2, step / 2)
            if kind == "arc":
                z = radius * np.exp(1j * (start + step * x))
                dz = 1j * step * z
            else:
                z = start + step * x
                dz = step
            return (primitive(z, b0, other, g, moment, n) * dz * w).sum(axis=1) / (2j)

        for kind, start, step in boundary(b0, other, radius):
            integral += piece(kind, start, step)
    a = acb(t)
    gg, mm = a_periods(a)
    out = [
        complex(exterior([acb(0), acb(1), a], gg, mm, 1 / arb(radius), arb("0.8"), m))
        for m in (0, 1)
    ]
    return integral + out


def geometry_ball(b, others, radius, *, neighbor=False):
    """Validated branch decisions for nondegenerate real contour geometry."""
    pi = arb.pi()
    whole = 2 * pi
    ends = [arb(0), whole]
    diffs = [c - b for c in others]

    def proj(a, c):
        return (a.conjugate() * c).real

    def minimum(a, c):
        if a < c:
            return a
        if c < a:
            return c
        raise ValueError("unresolved contour branch")

    def wrap(theta):
        if theta < 0:
            theta += whole
        if theta > whole:
            theta -= whole
        if not (theta > 0 and theta < whole):
            raise ValueError("angle straddles the chart seam")
        return theta

    for ordinal, (d, e) in enumerate(zip(diffs, diffs[::-1], strict=True)):
        normal = d / abs(d)
        height = proj(normal, b) + abs(d) / 2
        if abs(height) > radius:
            continue
        if not abs(height) < radius:
            raise ValueError("circle tangent unresolved")
        foot = height * normal
        tangent = acb(0, 1) * normal
        span = (radius**2 - height**2).sqrt()
        lo, hi = -span, span
        q = proj(e, tangent)
        offset = proj(e, b - foot) + abs(e) ** 2 / 2
        has_line = True
        if q.is_zero():
            if offset < 0:
                has_line = False
            elif not offset > 0:
                raise ValueError("coincident bisectors")
        elif q > 0:
            hi = minimum(hi, offset / q)
        elif q < 0:
            lo = -minimum(-lo, -offset / q)
        else:
            raise ValueError("split at collinear chart")
        if has_line and hi > lo:
            piece = ("line", foot + lo * tangent, foot + hi * tangent, (hi - lo) * tangent)
            yield (*piece, ordinal) if neighbor else piece
        elif has_line and not (hi < lo or hi == lo):
            raise ValueError("unresolved line length")
        angle = normal.arg()
        cut = (height / radius).acos()
        ends.extend((wrap(angle - cut), wrap(angle + cut)))
    ends.sort(key=float)
    for lo, hi in zip(ends[:-1], ends[1:], strict=True):
        if not lo < hi:
            raise ValueError("overlapping arc bounds")
        z = radius * acb(0, (lo + hi) / 2).exp()
        diff = [proj(d, z - b) - abs(d) ** 2 / 2 for d in diffs]
        if all(x < 0 for x in diff):
            piece = ("arc", lo, hi, hi - lo)
            yield (*piece, -1) if neighbor else piece
        elif not any(x > 0 for x in diff):
            raise ValueError("arc side unresolved")


@cache
def ball_nodes(n, precision):
    return [arb.legendre_p_root(n, j, weight=True) for j in range(n)]


def certified_gauss(f, bound, n):
    """Composite Gauss rule; bound(c,R) certifies an analytic disk."""

    def panel(c, h, depth):
        size = bound(c, 2 * h)
        if size is not None and size.is_finite():
            out = [acb(0), acb(0)]
            for x, w in ball_nodes(n, ctx.prec):
                for k, v in enumerate(f(c + h * x)):
                    out[k] += h * w * v
            if all(v.is_finite() for v in out):
                return tuple(inflate(v, 8 * h * size / 2 ** (2 * n)) for v in out)
        if depth >= 22:
            raise ArithmeticError("cannot bound Gauss panel")
        left = panel(c - h / 2, h / 2, depth + 1)
        right = panel(c + h / 2, h / 2, depth + 1)
        return tuple(x + y for x, y in zip(left, right, strict=True))

    return panel(arb(1) / 2, arb(1) / 2, 0)


def boundary_ball(
    t,
    radius,
    n,
    radial_order=22,
    *,
    fixed=False,
    jumps=False,
    arc_jumps=False,
    relative=False,
    sector_periods=False,
    carlson_balls=False,
):
    """Certified Stokes using geometric analytic-disk bounds."""
    if relative and not (fixed and jumps and arc_jumps):
        raise ValueError("relative chart requires a fixed contour and both jumps")
    g, moment = bounded_a_periods(t, sector=sector_periods)
    branches = [acb(0), acb(1), t]
    totals = (
        [acb(0), acb(0)]
        if arc_jumps
        else [exterior(branches, g, moment, 1 / radius, arb("0.8"), m) for m in (0, 1)]
    )
    jj = acb(0, 1)
    sixth = arb(1) / 6

    refs = [acb(0), acb(1), t.mid()] if fixed else branches
    drift = abs(t - t.mid()).upper() if fixed else arb(0)
    for k, b in enumerate(branches):
        b0 = refs[k]
        other = [c for j, c in enumerate(branches) if j != k]
        rest = [c for j, c in enumerate(refs) if j != k]
        d, e = (c - b for c in other)
        d0, e0 = (c - b0 for c in rest)
        reach = radius + abs(b0)
        if relative:
            if not drift < min(abs(d0).lower(), abs(e0).lower()) / 4:
                raise ValueError("relative chart anchor separation")
            if not all(
                (2 * abs(b - b0) + abs(dd - dd0)) / abs(dd) < arb(1) / 4
                for dd, dd0 in ((d, d0), (e, e0))
            ):
                raise ValueError("relative radial drift too large")
            kappa = arb(1) / 2  # unused by the jump-only relative majorant
        elif fixed:
            if not drift < min(abs(d0).lower(), abs(e0).lower(), (radius - abs(b0)).lower()) / 2:
                raise ValueError("the reference cell does not isolate a moving branch")
            shift = abs(b - b0)
            kappa = max(
                (
                    arb(1) / 2 + shift / abs(dd) + reach * abs(dd - dd0) / (abs(dd) * abs(dd0))
                ).upper()
                for dd, dd0 in ((d, d0), (e, e0))
            )
        else:
            kappa = arb(1) / 2
        if not kappa < 1:
            raise ValueError("radial path outside the right half-plane chart")
        gap = 1 - kappa
        s0 = d * e
        eta0 = s0 / abs(s0)
        cb, cd, ce = b.conjugate(), d.conjugate(), e.conjugate()
        ids = [j for j in range(3) if j != k]
        outline = []
        for kind, start, end, step, ordinal in geometry_ball(b0, rest, radius, neighbor=True):
            if arc_jumps and kind == "arc":
                parts = 1 + int(float(abs(step).upper()))
                for i in range(parts):
                    outline.append(
                        (
                            kind,
                            start + i * step / parts,
                            start + (i + 1) * step / parts,
                            step / parts,
                            ordinal,
                        )
                    )
            else:
                outline.append((kind, start, end, step, ordinal))
        for kind, start, end, step, ordinal in outline:
            use_jump = (jumps and kind == "line") or (arc_jumps and kind == "arc")
            if use_jump and kind == "line" and k > ids[ordinal]:
                continue

            def args(s, kind=kind, start=start, end=end, step=step):
                if kind == "arc":
                    theta = (1 - s) * start + s * end
                    z = radius * (jj * theta).exp()
                    return z, jj * step * z
                return (1 - s) * start + s * end, step

            if use_jump and kind == "line":
                j = ids[ordinal]
                normal = rest[ordinal] - b0
                normal /= abs(normal)
                pz, _ = args(arb(1) / 2)
                jjumps, der, hmid, kabs = make_jump(
                    pz, branches, k, j, normal, g, moment, radial_order, intersect=carlson_balls
                )
            elif use_jump:
                pz, _ = args(arb(1) / 2)
                normal = (pz - b0).mid()
                normal /= abs(normal)
                if not ((pz - b) / normal).real > radius * abs(step) / 2:
                    raise ValueError("arc cannot be kept on one logarithm chart")
                inner = native(
                    pz, b, d, e, normal, g, moment, radial_order, intersect=carlson_balls
                )
                outer = exterior_native(pz, branches, g, moment)
                jjumps, der, hmid, kabs = match_native(inner, outer)
            else:
                jjumps, der, hmid, kabs = None, None, None, None

            def bounds(
                c,
                R,
                args=args,
                b=b,
                d=d,
                e=e,
                s0=s0,
                kind=kind,
                step=step,
                b0=b0,
                d0=d0,
                e0=e0,
                gap=gap,
                jjumps=jjumps,
                der=der,
                hmid=hmid,
                kabs=kabs,
            ):
                z, dz = args(c)
                mid = z - b
                # For every real contour center the cell conditions hold.
                # This lower bound does not lose the correlated t geometry.
                floor = (
                    min(abs(d0).lower(), abs(e0).lower()) / 2
                    if kind == "line"
                    else radius - abs(b0)
                )
                near = max(floor.lower(), abs(z - b0).lower()) - drift
                growth = (abs(step) * R).exp() if kind == "arc" else arb(1)
                move = abs(dz) * R * growth
                if not move < near / (8 if relative else 4):
                    return None
                # For 0<=x<=1, |1-x*u0/d|/x >= |1-u0/d| and
                # |d-u0|>=|u0| on this cell. Each normalized radial factor
                # therefore changes by <1/4 in relative modulus on the disk.
                lam = arb(1) / 4 if relative else 3 * gap / 4
                cap = abs(mid) + move
                bot = near - move
                qgap = (
                    max((abs(d) * lam).lower(), (near / 4 if relative else near - move).lower())
                    / abs(d)
                    * max((abs(e) * lam).lower(), (near / 4 if relative else near - move).lower())
                    / abs(e)
                )
                weight = (arb(1).union(abs(b) + cap)).upper()
                # Relative modulus loss is <=4/3 for the product of the
                # two square roots in the radial L_j integral. At the real
                # center the Carlson integral with Re(v),Re(w)>=1/2
                # bounds L0 by 2 sqrt(2), L1 by (2/3) 2^(3/2).
                l0 = 2 / lam if relative else arb(8) / (3 * gap.sqrt())
                l1 = l0 / 3 if relative else l0 / (3 * gap)
                h = (abs(moment - b * g) * l0 + abs(g) * cap * l1) / 2
                t0 = 6 * weight / lam ** (10 * sixth)
                t1 = 3 * l0 * weight / (2 * lam ** (10 * sixth))
                if jjumps is not None:
                    jump = max(abs(x).upper() for x in jjumps)
                    change = max(abs(x).upper() for x in der)
                    km = (bot * abs(s0) * qgap) ** (-2 * sixth) / abs(kabs)
                    hm = (cap / abs(s0)).sqrt() * h
                    return abs(dz) * growth / 2 * km * (jump + change * (hm + abs(hmid)))
                return (
                    abs(dz)
                    * growth
                    / 2
                    * cap ** (2 * sixth)
                    / abs(s0) ** (10 * sixth)
                    / qgap ** (2 * sixth)
                    * (h * t0 + arb.pi() * cap / bot * t1)
                )

            def values(
                s, args=args, b=b, d=d, e=e, s0=s0, eta0=eta0, cb=cb, cd=cd, ce=ce, kappa=kappa
            ):
                z, dz = args(s)
                u = z - b
                aa, bb = cell_ratio(u, d, kappa), cell_ratio(u, e, kappa)
                cu = u.conjugate()
                yn, yp = radial_periods(
                    cu, cb, cd, ce, radial_order, slopes=(aa.conjugate(), bb.conjugate())
                )
                v, w = 1 - aa, 1 - bb
                f, rd = rf_rd(v, w)
                ll = (moment - b * g) * f - g * u * rd / 3
                lr = -arb.pi() * eta0 * cu / abs(u)
                pref = (
                    dz
                    / (2 * jj)
                    * abs(u) ** (2 * sixth)
                    / abs(s0) ** (10 * sixth)
                    * v ** (-2 * sixth)
                    * w ** (-2 * sixth)
                )
                return tuple(pref * (ll * y0 + lr * y1) for y0, y1 in zip(yn, yp, strict=True))

            if use_jump:

                def jump_value(
                    s,
                    args=args,
                    b=b,
                    d=d,
                    e=e,
                    normal=normal,
                    jjumps=jjumps,
                    der=der,
                    hmid=hmid,
                    kabs=kabs,
                ):
                    z, dz = args(s)
                    kk, hh, _ = native(z, b, d, e, normal, g, moment, intersect=carlson_balls)
                    return tuple(
                        dz / (2 * jj) * kk / kabs * (x + y * (hh - hmid))
                        for x, y in zip(jjumps, der, strict=True)
                    )

                pair = certified_gauss(jump_value, bounds, n)
            else:
                pair = certified_gauss(values, bounds, n)
            totals = [x + y for x, y in zip(totals, pair, strict=True)]
    return totals


def native(z, b, d, e, normal, g, moment, order=None, *, intersect=False):
    """Common analytic powers on the half-plane normal to a fixed interface."""
    u = z - b
    a, e1 = u / d, u / e
    v, w = 1 - a, 1 - e1
    s0 = d * e
    mid = s0.mid()
    uu = u / normal
    if not (uu.real > 0 and (s0 / mid).real > 0 and slit_ok(v) and slit_ok(w)):
        raise ValueError("interface crosses a logarithm chart")
    lu = normal.log() + uu.log()
    ll = mid.log() + (s0 / mid).log()
    lp = lu + ll + v.log() + w.log()
    k = (-lp / 3).exp()
    root = (lp / 2).exp()
    f, rd = rf_rd(v, w, intersect=intersect)
    h = ((lu - ll) / 2).exp() * ((moment - b * g) * f - g * u * rd / 3)
    if order is None:
        return k, h, root
    t0, t1 = radial_periods(u, b, d, e, order, slopes=(a, e1))
    vv = [x * (lu / 6 - 5 * ll / 6).exp() for x in t0]
    ww = [x * (2 * lu / 3 - 4 * ll / 3).exp() for x in t1]
    psi = [k * (h * x.conjugate() - arb.pi() * y.conjugate()) for x, y in zip(vv, ww, strict=True)]
    return k, h, root, vv, psi


def make_jump(z, branches, i, j, normal, g, moment, order, *, intersect=False):
    b, c = branches[i], branches[j]
    d, e = (x - b for k, x in enumerate(branches) if k != i)
    f, h = (x - c for k, x in enumerate(branches) if k != j)
    return match_native(
        native(z, b, d, e, normal, g, moment, order, intersect=intersect),
        native(z, c, f, h, -normal, g, moment, order, intersect=intersect),
    )


def match_native(inner, outer):
    kb, hb, rb, vb, pb = inner
    kc, _, rc, vc, pc = outer
    initial = [x - y for x, y in zip(pb, pc, strict=True)]
    deriv = [kb * x.conjugate() - kc * rb / rc * y.conjugate() for x, y in zip(vb, vc, strict=True)]
    return initial, deriv, hb, kb


def exterior_native(z, branches, g, moment, n=32):
    """Primitives on the exterior, V,W chosen to vanish at infinity."""
    w = 1 / z
    W = arb("0.8")
    q = abs(w) / W
    if not q < 1:
        raise ValueError("outside the exterior analytic chart")
    low = arb(1)
    derivative = arb(0)
    for b in branches:
        margin = 1 - abs(b) * W
        if not margin > 0:
            raise ValueError("branch outside exterior expansion")
        low *= margin
        derivative += abs(b) / margin
    mh, _, mc = powers_bound(low)
    mu = abs(g) + W * mh * (abs(g) * derivative / 2 + abs(moment))
    small, c0, c = series([-b for b in branches], acb(1), n)
    ell = [2 * x / (2 * j + 1) for j, x in enumerate(small)]
    u = [
        (g * x - moment * y) / (2 * j - 1)
        for j, (x, y) in enumerate(zip(small, [acb(0)] + small[:-1], strict=True))
    ]
    cl = mul(c, ell)

    def evaluate(coeff, sup, pole=None):
        out = acb(0)
        for j in reversed(range(n)):
            out = out * w + (coeff[j] if pole is None else coeff[j] / (j + pole))
        er = sup * q**n / (1 - q) / (1 if pole is None else n + pole)
        return inflate(out, er)

    # The branch choices below are coherent on this one arc midpoint.
    L = acb(0)
    for b in branches:
        v = 1 - b * w
        if not v.real > 0:
            raise ValueError("outside the exterior branch chart")
        L += v.log()
    mid = w.mid()
    logw = mid.log() + (w / mid).log()
    root = ((L - 3 * logw) / 2).exp()
    k = (logw - L / 3).exp()
    h = (-logw / 2).exp() * evaluate(u, mu)
    vv, ww = [], []
    for m in (0, 1):
        p = arb(3) / 2 - m
        vv.append(-(p * logw).exp() * evaluate(c, mc, p))
        ww.append(((2 - m) * logw).exp() * evaluate(cl, 2 * mc * mh, 2 - m))
    psi = [k * (h * x.conjugate() - arb.pi() * y.conjugate()) for x, y in zip(vv, ww, strict=True)]
    return k, h, root, vv, psi


def cell_ratio(u, d, kappa):
    v = u / d
    hi = min(v.real.upper(), kappa)
    lo = v.real.lower()
    return acb(lo.union(hi), v.imag)


def scan():
    """Noncertified interior sampling in the upper half of the reduced chart."""
    out = []
    for theta in np.linspace(0.035, 1.53, 20):
        limit = min(2 * np.cos(theta), 1 / (2 * np.cos(theta)))
        for r in np.linspace(0.15, 0.99, 14) * limit:
            if r < 0.045:
                continue
            t = r * np.exp(1j * theta)
            b = boundary_moments(t, 24)
            i, q = weights(acb(t))
            ratio = (np.array([complex(x) for x in q]) @ b).real / float(i)
            out.append((ratio, t))
    print(
        "minimum",
        min(out, key=lambda a: a[0]),
        "negative",
        sum(x < 0 for x, _ in out),
        "samples",
        len(out),
        flush=True,
    )


def tile_worker(task):
    """Integer rounded-down certificate for one exact rational shape tile."""
    ctx.prec = 96
    ix, iy, segments, span_text = task
    span = fmpq(span_text)
    width = span / segments
    x = fmpq(1, 3) - span + (2 * ix + 1) * width
    y = fmpq(1, 4) - span + (2 * iy + 1) * width

    def floor_scaled(a):
        return int((a.lower() * 10**12).lower().floor().unique_fmpz())

    def prove(x, y, width, depth):
        t = acb(arb(arb(x), arb(width)), arb(arb(y), arb(width)))
        if not (abs(1 - t) < 1 and abs(t) < abs(1 - t) and t.imag > 0):
            raise ValueError("outside the stated reduced chart")
        try:
            ii, q = weights(t)
            b = boundary_ball(t, arb(5) / 2, 9, 16, fixed=True, jumps=True, arc_jumps=True)
            jj = sum(a * c for a, c in zip(q, b, strict=True)).real
            even = 2 * ii / 9 + jj / 6
            if even > 0:
                weight = abs(t * (1 - t)).upper() ** fmpq(-5, 3)
                return (
                    floor_scaled(even),
                    floor_scaled(even.lower() * weight * 4 * arb(width) ** 2),
                    1,
                )
        except (ValueError, ArithmeticError):
            if depth == 2:
                raise
        if depth == 2:
            raise ValueError("shape tile sign unresolved")
        w = width / 2
        a = [prove(x + u, y + v, w, depth + 1) for u in (-w, w) for v in (-w, w)]
        return min(row[0] for row in a), sum(row[1] for row in a), sum(row[2] for row in a)

    return prove(x, y, width, 0)


def cover(workers, size, span):
    grid = [(i, j, size, span) for i in range(size) for j in range(size)]
    if workers == 1:
        rows = list(map(tile_worker, grid))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(tile_worker, grid, chunksize=8))
    print(
        "tiles",
        sum(r[2] for r in rows),
        "density lower",
        arb(min(r[0] for r in rows)) / 10**12,
        "integral lower",
        arb(sum(r[1] for r in rows)) / 10**12,
        flush=True,
    )
    assert min(r[0] for r in rows) > 0 and sum(r[1] for r in rows) > 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--certify", action="store_true")
    parser.add_argument("--certify-box", action="store_true")
    parser.add_argument("--certify-real", action="store_true")
    parser.add_argument("--certify-near", action="store_true")
    parser.add_argument("--scan", action="store_true")
    parser.add_argument("--cover", type=int, metavar="WORKERS")
    parser.add_argument("--certify-jumps", action="store_true")
    parser.add_argument("--cover-span", default="3/250")
    parser.add_argument("--cover-size", type=int, default=32)
    args = parser.parse_args()
    if args.cover:
        cover(args.cover, args.cover_size, args.cover_span)
        return
    if args.certify_jumps:
        ctx.prec = 96
        t = acb(arb(1) / 3, arb(1) / 4)
        moments = boundary_ball(t, arb(5) / 2, 9, 16, fixed=True, jumps=True, arc_jumps=True)
        i, q = weights(t)
        ratio = sum(x * y for x, y in zip(moments, q, strict=True)).real / i
        print("jump J/I endpoints", ratio.lower(), ratio.upper(), flush=True)
        assert arb("0.117") < ratio < arb("0.121")
        return
    if args.scan:
        scan()
        return
    if args.certify or args.certify_box or args.certify_real or args.certify_near:
        ctx.prec = 96
        width = arb("0.0003") if args.certify_box else arb(0)
        if args.certify_real:
            t = acb(arb("0.27"))
        elif args.certify_near:
            t = acb(arb("0.023"), arb("0.013"))
        else:
            t = acb(arb(arb(1) / 3, width), arb(arb(1) / 4, width))
        order = 11 if args.certify else (8 if args.certify_real else 9)
        radial_order = 22 if args.certify else (20 if args.certify_near else 16)
        moments = boundary_ball(t, arb(5) / 2, order, radial_order)
        i, q = weights(t)
        j = sum(x * y for x, y in zip(moments, q, strict=True)).real
        ratio = j / i
        print(moments, "J/I endpoints", ratio.lower(), ratio.upper(), flush=True)
        if args.certify:
            assert arb("0.115") < ratio < arb("0.124")
        else:
            assert ratio > -arb(4) / 3
        return
    for t in (1 / 3 + 1j / 4, 0.5 + 0.3j, 0.32 + 0.77j, 0.27 + 0j, 0.023 + 0.013j):
        u = boundary_moments(t, 30)
        v = boundary_moments(t, 120 if abs(t) < 0.1 else 64)
        brute = b_moments(t, 72)
        brute[1] += ((1 + t) / 3).conjugate() * brute[0]
        i, q = weights(acb(t))
        ratio = (np.array([complex(x) for x in q]) @ v).real / float(i)
        ir, jr = densities(t, 72)
        print(
            t, v, "refine", max(abs(u - v)), "direct", max(abs(v - brute)), "J/I", ratio, flush=True
        )
        if args.check:
            assert max(abs(v - brute)) < 4e-7 * max(1, max(abs(v)))
            assert abs(jr / ir - ratio) < 4e-7


if __name__ == "__main__":
    main()
