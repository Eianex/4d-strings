"""Rigorous fixed-shape CCAA integration on the ordinary-coordinate plane."""

import argparse
import heapq
from itertools import count

from flint import acb, arb, ctx, fmpq
from opus_b46_su9_neutral_g5_four_cauchy_balls import disk, exterior, inflate


def slit_ok(z):
    """The ball avoids the nonpositive real axis, including its endpoint."""
    return z.real > 0 or z.imag > 0 or z.imag < 0


def rf_rd(v, w, *, intersect=False):
    """Enclose via point values and integral derivative bounds."""
    lam = min(v.real.lower(), w.real.lower(), arb(1))
    sector = arb(1)
    if not lam > 0:
        if not (slit_ok(v) and slit_ok(w)):
            raise ValueError("Carlson factor reaches the principal cut")
        sector = min((z.arg() / 2).cos().lower() for z in (v, w))
        lam = min(abs(v).lower(), abs(w).lower(), arb(1))
        if not (sector > 0 and lam > 0):
            raise ValueError("outside the Carlson sector chart")
    a, b = v.mid(), w.mid()
    rv, rw = abs(v - a).upper(), abs(w - b).upper()

    # For Re(v),Re(w)>0 and s>=0, |s+v| is both >=s+lambda and
    # >=|v|. Extract zero, one half, or one power from the differentiated
    # factor, and zero or one half from the other. The remaining majorant
    # is exactly integrable. This matters when an anchor is distant in
    # imaginary direction but close to a real Voronoi bisector.
    def derivative_bounds(u, z):
        x, y = max(lam, abs(u).lower()), max(lam, abs(z).lower())
        x2, y2 = x.sqrt(), y.sqrt()
        return (
            min(
                (1 / (6 * lam * lam.sqrt())).upper(),
                (1 / (4 * x2 * lam)).upper(),
                (1 / (4 * y2 * lam)).upper(),
                (1 / (2 * x * lam.sqrt())).upper(),
                (1 / (2 * x2 * y2 * lam.sqrt())).upper(),
            ),
            min(
                (3 / (10 * lam**2 * lam.sqrt())).upper(),
                (3 / (8 * x2 * lam**2)).upper(),
                (3 / (8 * y2 * lam**2)).upper(),
                (1 / (2 * x * lam * lam.sqrt())).upper(),
                (1 / (2 * x2 * y2 * lam * lam.sqrt())).upper(),
                (3 / (4 * x * y2 * lam)).upper(),
            ),
        )

    fx, dx = derivative_bounds(v, w)
    fy, dy = derivative_bounds(w, v)
    result = (
        inflate(acb.elliptic_rf(a, b, acb(1)), (rv * fx + rw * fy) / sector ** fmpq(5, 2)),
        inflate(acb.elliptic_rd(a, b, acb(1)), (rv * dx + rw * dy) / sector ** fmpq(7, 2)),
    )
    if not (intersect and v.real > 0 and w.real > 0):
        return result

    def overlap(a, b):
        if not b.is_finite():
            return a
        return acb(a.real.intersection(b.real), a.imag.intersection(b.imag))

    return overlap(result[0], acb.elliptic_rf(v, w, acb(1))), overlap(
        result[1], acb.elliptic_rd(v, w, acb(1))
    )


def kernel(z, branches, g, moment):
    k = min(range(3), key=lambda k: abs(complex(z.mid() - branches[k].mid())))
    b = branches[k]
    d, e = (c - b for j, c in enumerate(branches) if j != k)
    u = z - b
    v, w = 1 - u / d, 1 - u / e
    if not abs(u) > 0:
        raise ValueError("box hits anchor")
    f, rd = rf_rd(v, w)
    p = d * e
    eta = (p / abs(p)) * (u.conjugate() / abs(u))
    return ((moment - b * g) * f - g * u * rd / 3 - 2 * arb.pi() * eta * f.conjugate()) / (
        p * v.sqrt() * w.sqrt()
    )


def bounded_a_periods(t, *, sector=False):
    # Derivative bounds from the defining real angle integrals for K and E.
    def pair(z):
        c = z.mid()
        lm = min(arb(1), (1 - z.real).lower())
        if not lm > 0:
            raise ValueError("outside Legendre chart")
        delta = abs(z - c).upper()
        amp = delta * arb.pi() / (8 * lm.sqrt())
        # With u=cos(theta), sin^2(theta) dtheta has density sqrt(1-u^2)
        # bounded by one. The resulting K derivative bound integrates
        # (lm+(1-lm)u^2)^(-3/2) from zero to one, giving 1/lm.
        dk = min((amp / lm).upper(), (delta / (2 * lm)).upper())
        if sector:
            v = 1 - z
            # The segment from 1 to v, at angular distance arg(v), has
            # modulus >=cos(arg(v)/2) times the radial interpolation.
            cs = (v.arg() / 2).cos().lower()
            lv = min(abs(v).lower(), arb(1))
            if cs > 0 and lv > 0:
                dk = min(dk, (delta / (2 * lv * cs ** fmpq(3, 2))).upper())
                amp = min(amp.upper(), (delta * arb.pi() / (8 * (cs * lv).sqrt())).upper())
        return inflate(c.elliptic_k(), dk), inflate(c.elliptic_e(), amp)

    k, e = pair(t)
    kp, ep = pair(1 - t)
    kc = kp.conjugate()
    return 8 * (k * kc).real, 4 * ((k - e) * kc + ep * k.conjugate())


def weights(t, *, sector_periods=False):
    """Return i and coefficients q for j=Re(sum q[m] B_m), without shape weight."""
    a = arb(1) / 6

    def beta(x, y):
        return (
            arb.pi()
            * x.gamma()
            * y.gamma()
            * (1 - x - y).gamma()
            / ((1 - x).gamma() * (1 - y).gamma() * (x + y).gamma())
        )

    def period(x, y, d, p):
        mid = t.mid()
        lam = min(arb(1), (1 - t.real).lower())
        if not (y > 0 and d > y and lam > 0):
            raise ValueError("outside Euler chart")
        delta = abs(t - mid).upper()
        fp_factor = x * y / d
        f = inflate(mid.hypgeom_2f1(x, y, d), delta * fp_factor / lam ** (x + 1))
        fp = inflate(
            fp_factor * mid.hypgeom_2f1(x + 1, y + 1, d + 1),
            delta * fp_factor * (x + 1) * (y + 1) / (d + 1) / lam ** (x + 2),
        )
        z = t**p
        return z * f, z * ((8 * a + 2 * p - (10 * a + 2 * p) * t) * f - 2 * t * (t - 1) * fp)

    ps = [
        [x * beta(a, a).sqrt() for x in period(5 * a, a, 2 * a, -4 * a)],
        [x * (9 * beta(2 * a, a) / 16).sqrt() for x in period(9 * a, 5 * a, 10 * a, arb(0))],
    ]
    s = t * t
    w = [
        [-(s + s * t) / 4, -(t - 4 * s + s * t) / 4],
        [-(t - 4 * s + s * t) / 4, (2 - 3 * t - 3 * s + 2 * s * t) / 4],
    ]
    r = [-t * (1 + t) / 2, 1 - t + s]
    g, _ = bounded_a_periods(t, sector=sector_periods)

    def pairing(x, y):
        return sum(x[m] * w[m][n] * y[n] for m in range(2) for n in range(2))

    i = g * g * sum(abs(pairing(x, y)) ** 2 for x in ps for y in ps)
    ff = [sum(sum(r[k] * p[k] for k in range(2)) * p[m].conjugate() for p in ps) for m in range(2)]
    q = [2 * g * sum(ff[m] * w[m][n].conjugate() for m in range(2)) for n in range(2)]
    return i, q


def integrate(t, count_limit, target_ratio):
    branches = [acb(0), acb(1), t]
    small = arb(fmpq(13, 100))
    big = arb(fmpq(5, 2))
    g, moment = bounded_a_periods(t)
    i, q = weights(t)
    s = [
        sum(
            disk(
                b,
                [c for j, c in enumerate(branches) if j != k],
                g,
                moment,
                small,
                arb(fmpq(3, 10)),
                m,
            )
            for k, b in enumerate(branches)
        )
        + exterior(branches, g, moment, 1 / big, arb(fmpq(4, 5)), m)
        for m in range(2)
    ]
    collar = sum(x * y for x, y in zip(s, q, strict=True)).real

    def evalbox(x, y, h):
        z = acb(arb(x, h), arb(y, h))
        sz = abs(z)
        ds = [abs(z - b) for b in branches]
        if sz > big or any(d < small for d in ds):
            return arb(0)
        partial = not (sz < big and all(d > small for d in ds))
        P = z * (z - 1) * (z - t)
        if not abs(P) > 0:
            return None
        try:
            val = (
                P
                / abs(P) ** fmpq(5, 3)
                * kernel(z, branches, g, moment)
                * (q[0] + q[1] * z.conjugate())
            ).real
        except ValueError:
            return None
        if not val.is_finite():
            return None
        area = 4 * h * h
        return val * (arb(area / 2, area / 2) if partial else area)

    # Sum certified endpoints, not ball differences, when refining a leaf.
    # Interval compensation below treats them as exact dyadic endpoint values
    # (each .lower/.upper rounded outwards), with Arb tracking arithmetic.
    serial = count()
    heap = []
    lo, hi = collar.lower(), collar.upper()
    visited = 0

    def add(x, y, h):
        nonlocal lo, hi, visited
        visited += 1
        val = evalbox(x, y, h)
        if val is None:
            if h < arb("0.00000001"):
                raise ValueError("cannot separate a compact box; reduce the shape radius")
            children(x, y, h)
        elif not val.is_zero():
            left, right = val.lower(), val.upper()
            lo += left
            hi += right
            heapq.heappush(heap, (-float(right - left), next(serial), x, y, h, left, right))

    def children(x, y, h):
        h /= 2
        for dx in (-h, h):
            for dy in (-h, h):
                add(x + dx, y + dy, h)

    add(arb(0), arb(0), big)
    while heap and visited < count_limit:
        if lo > target_ratio * i:
            break
        _, _, x, y, h, left, right = heapq.heappop(heap)
        lo -= left
        hi -= right
        children(x, y, h)
    j = lo.lower().union(hi.upper())
    return visited, i, j, collar


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--boxes", type=int, default=120000)
    parser.add_argument("--shape-x", default="1/3")
    parser.add_argument("--shape-y", default="1/4")
    parser.add_argument("--shape-radius", default="0")
    parser.add_argument("--target-ratio", default="0")
    args = parser.parse_args()
    ctx.prec = 96
    # Arb parses fractions at the requested precision.
    radius = arb(args.shape_radius)
    t = acb(arb(arb(args.shape_x), radius), arb(arb(args.shape_y), radius))
    n, i, j, collar = integrate(t, args.boxes, arb(args.target_ratio))
    print("boxes", n, "I density", i, "J density", j, "collars J", collar, flush=True)
    for label, value in (("J", j), ("J/I", j / i), ("even", 2 * i / 9 + j / 6)):
        print(label, value.lower(), value.upper(), flush=True)


if __name__ == "__main__":
    main()
