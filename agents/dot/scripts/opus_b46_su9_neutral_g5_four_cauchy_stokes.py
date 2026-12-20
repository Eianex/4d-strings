"""Cellwise Stokes reduction of CCAA, with numerical boundary quadrature."""

import argparse
from functools import cache

import numpy as np
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_four_cauchy import a_moments, b_moments, densities
from opus_b46_su9_neutral_g5_four_cauchy_balls import a_periods, exterior, inflate
from opus_b46_su9_neutral_g5_four_cauchy_compact import bounded_a_periods, weights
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
        if q.is_zero():
            if offset < 0:
                lo = hi
            elif not offset > 0:
                raise ValueError("coincident bisectors")
        elif q > 0:
            hi = minimum(hi, offset / q)
        elif q < 0:
            lo = -minimum(-lo, -offset / q)
        else:
            raise ValueError("split at collinear chart")
        if hi > lo:
            yield ("line", foot + lo * tangent, (hi - lo) * tangent)
        elif not (hi < lo or hi == lo):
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
            yield ("arc", lo, hi - lo)
        elif not any(x > 0 for x in diff):
            raise ValueError("arc side unresolved")


@cache
def ball_nodes(n, precision):
    return [arb.legendre_p_root(n, j, weight=True) for j in range(n)]


def certified_gauss(f, bound, n):
    """Composite Gauss rule; bound returns sup |f| on a disk or None."""

    def panel(c, h, depth):
        z = acb(arb(c, 2 * h), arb(0, 2 * h))
        size = bound(z)
        if size is not None and size.is_finite():
            out = h * sum(w * f(c + h * x) for x, w in ball_nodes(n, ctx.prec))
            if out.is_finite():
                return inflate(out, 8 * h * size / 2 ** (2 * n))
        if depth >= 22:
            raise ArithmeticError("cannot bound Gauss panel")
        return panel(c - h / 2, h / 2, depth + 1) + panel(c + h / 2, h / 2, depth + 1)

    return panel(arb(1) / 2, arb(1) / 2, 0)


def boundary_ball(t, radius, n):
    """Certified Stokes evaluation with an analytic extension of both paths."""
    g, moment = bounded_a_periods(t)
    branches = [acb(0), acb(1), t]
    totals = []
    jj = acb(0, 1)
    sixth = arb(1) / 6

    def minimum(*xs):
        return min(x.lower() for x in xs)

    for m in (0, 1):
        ans = exterior(branches, g, moment, 1 / radius, arb("0.8"), m)
        for k, b in enumerate(branches):
            d, e = (c - b for j, c in enumerate(branches) if j != k)
            s0 = d * e
            eta0 = s0 / abs(s0)
            cb, cd, ce = b.conjugate(), d.conjugate(), e.conjugate()

            # synchronous callbacks, all bound to this exact cell and m
            def values(
                z, cz, dz, only_bound, b=b, d=d, e=e, s0=s0, eta0=eta0, cb=cb, cd=cd, ce=ce, m=m
            ):
                u, cu = z - b, cz - cb
                r = u * cu
                v, w = 1 - u / d, 1 - u / e
                lam = minimum(arb(1), v.real, w.real)
                mu = minimum(arb(1), (1 - cu / cd).real, (1 - cu / ce).real)
                if not (r.real > abs(r.mid()) / 4 and lam > arb(1) / 4 and mu > arb(1) / 4):
                    return None if only_bound else acb("nan")
                if only_bound:
                    n0 = abs(cb) + abs(cu)
                    t0 = 6 * n0**m / mu ** (10 * sixth)
                    t1 = 6 * n0**m / mu ** (13 * sixth)
                    h = abs(moment - b * g) / lam.sqrt() + abs(g) * abs(u) / (
                        3 * lam ** (3 * sixth)
                    )
                    return (
                        abs(dz)
                        / 2
                        * abs(r) ** sixth
                        / abs(s0) ** (10 * sixth)
                        / lam ** (4 * sixth)
                        * (h * t0 + arb.pi() * abs(cu) / r.real.sqrt() * t1)
                    )

                def vals(x, j):
                    s = x ** (6 if j == 0 else 3)
                    a, c = 1 - s * cu / cd, 1 - s * cu / ce
                    return s, a, c

                def bound(x, j):
                    s, a, c = vals(x, j)
                    gap = minimum(arb(1), a.real, c.real)
                    if not gap > arb(1) / 4:
                        return None
                    amp = 6 * abs(cb + s * cu) ** m / gap ** (10 * sixth)
                    return amp if j == 0 else amp * abs(x) / gap.sqrt()

                def value(x, j):
                    s, a, c = vals(x, j)
                    p = 6 * (cb + s * cu) ** m * a ** (-5 * sixth) * c ** (-5 * sixth)
                    return p if j == 0 else p * x * acb.elliptic_rf(a, c, acb(1))

                y0, y1 = (
                    certified_gauss(lambda x, j=j: value(x, j), lambda x, j=j: bound(x, j), n)
                    for j in (0, 1)
                )
                L0 = 2 * acb.elliptic_rf(v, w, acb(1))
                L1 = 2 * acb.elliptic_rd(v, w, acb(1)) / 3
                mix = (
                    (moment - b * g) * L0 - g * u * L1
                ) * y0 / 2 - arb.pi() * eta0 * cu / r.sqrt() * y1
                return (
                    dz
                    / (2 * jj)
                    * r**sixth
                    / abs(s0) ** (10 * sixth)
                    * v ** (-2 * sixth)
                    * w ** (-2 * sixth)
                    * mix
                )

            for kind, start, step in geometry_ball(b, (d + b, e + b), radius):

                def args(s, kind=kind, start=start, step=step):
                    if kind == "arc":
                        theta = start + step * s
                        z = radius * (jj * theta).exp()
                        return z, radius * (-jj * theta).exp(), jj * step * z
                    return start + step * s, start.conjugate() + step.conjugate() * s, step

                # Both callbacks are evaluated synchronously before proceeding.
                ans += certified_gauss(
                    lambda s: values(*args(s), False), lambda s: values(*args(s), True), n
                )
        totals.append(ans)
    return totals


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
    parser.add_argument("--scan", action="store_true")
    args = parser.parse_args()
    if args.scan:
        scan()
        return
    if args.certify:
        ctx.prec = 96
        t = acb(arb(1) / 3, arb(1) / 4)
        moments = boundary_ball(t, arb(5) / 2, 11)
        i, q = weights(t)
        j = sum(x * y for x, y in zip(moments, q, strict=True)).real
        print(moments, "J/I", j / i, flush=True)
        print("endpoints", (j / i).lower(), (j / i).upper(), flush=True)
        assert arb("0.115") < j / i < arb("0.124")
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
