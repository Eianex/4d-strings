"""Cellwise Stokes reduction of CCAA, with numerical boundary quadrature."""

import argparse
from functools import cache

import numpy as np
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_four_cauchy import a_moments, b_moments, densities
from opus_b46_su9_neutral_g5_four_cauchy_balls import a_periods, exterior, inflate
from opus_b46_su9_neutral_g5_four_cauchy_compact import bounded_a_periods, rf_rd, weights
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


def geometry_ball(b, others, radius):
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

    for d, e in zip(diffs, diffs[::-1], strict=True):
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
            yield ("line", foot + lo * tangent, foot + hi * tangent, (hi - lo) * tangent)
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
            yield ("arc", lo, hi, hi - lo)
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


def boundary_ball(t, radius, n, radial_order=22):
    """Certified Stokes using geometric analytic-disk bounds."""
    g, moment = bounded_a_periods(t)
    branches = [acb(0), acb(1), t]
    totals = [exterior(branches, g, moment, 1 / radius, arb("0.8"), m) for m in (0, 1)]
    jj = acb(0, 1)
    sixth = arb(1) / 6

    for k, b in enumerate(branches):
        d, e = (c - b for j, c in enumerate(branches) if j != k)
        s0 = d * e
        eta0 = s0 / abs(s0)
        cb, cd, ce = b.conjugate(), d.conjugate(), e.conjugate()
        for kind, start, end, step in geometry_ball(b, (d + b, e + b), radius):
            # The callbacks below run synchronously in this segment.
            def args(s, kind=kind, start=start, end=end, step=step):
                if kind == "arc":
                    theta = (1 - s) * start + s * end
                    z = radius * (jj * theta).exp()
                    return z, jj * step * z
                return (1 - s) * start + s * end, step

            def bounds(c, R, args=args, b=b, d=d, e=e, s0=s0, kind=kind, step=step):
                z, dz = args(c)
                mid = z - b
                # For every real contour center the cell conditions hold.
                # This lower bound does not lose the correlated t geometry.
                floor = (
                    min(abs(d).lower(), abs(e).lower()) / 2 if kind == "line" else radius - abs(b)
                )
                near = max(floor.lower(), abs(mid).lower())
                growth = (abs(step) * R).exp() if kind == "arc" else arb(1)
                move = abs(dz) * R * growth
                if not move < near / 4:
                    return None
                # For 0<=x<=1, |1-x*u0/d|/x >= |1-u0/d| and
                # |d-u0|>=|u0| on this cell. Each normalized radial factor
                # therefore changes by <1/4 in relative modulus on the disk.
                lam = arb(3) / 8
                cap = abs(mid) + move
                bot = near - move
                qgap = (
                    max((abs(d) * lam).lower(), (near - move).lower())
                    / abs(d)
                    * max((abs(e) * lam).lower(), (near - move).lower())
                    / abs(e)
                )
                weight = (arb(1).union(abs(b) + cap)).upper()
                # Relative modulus loss is <=4/3 for the product of the
                # two square roots in the radial L_j integral. At the real
                # center the Carlson integral with Re(v),Re(w)>=1/2
                # bounds L0 by 2 sqrt(2), L1 by (2/3) 2^(3/2).
                root = arb(2).sqrt()
                l0 = 8 * root / 3
                l1 = 16 * root / 9
                h = (abs(moment - b * g) * l0 + abs(g) * cap * l1) / 2
                t0 = 6 * weight / lam ** (10 * sixth)
                t1 = 3 * l0 * weight / (2 * lam ** (10 * sixth))
                return (
                    abs(dz)
                    * growth
                    / 2
                    * cap ** (2 * sixth)
                    / abs(s0) ** (10 * sixth)
                    / qgap ** (2 * sixth)
                    * (h * t0 + arb.pi() * cap / bot * t1)
                )

            def values(s, args=args, b=b, d=d, e=e, s0=s0, eta0=eta0, cb=cb, cd=cd, ce=ce):
                z, dz = args(s)
                u = z - b
                aa, bb = cell_ratio(u, d), cell_ratio(u, e)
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

            pair = certified_gauss(values, bounds, n)
            totals = [x + y for x, y in zip(totals, pair, strict=True)]
    return totals


def cell_ratio(u, d):
    v = u / d
    hi = min(v.real.upper(), arb(1) / 2)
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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--certify", action="store_true")
    parser.add_argument("--certify-box", action="store_true")
    parser.add_argument("--certify-real", action="store_true")
    parser.add_argument("--certify-near", action="store_true")
    parser.add_argument("--scan", action="store_true")
    args = parser.parse_args()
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
