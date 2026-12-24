"""Exploratory CCAA two-period quadrature using Carlson elliptic kernels."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from itertools import combinations, permutations

import numpy as np
from flint import acb, arb, ctx
from scipy.special import elliprd, elliprf, gamma, roots_legendre

PI = np.pi


def ellipse(m, complementary):
    k = elliprf(0j, complementary, 1 + 0j)
    return k, k - m * elliprd(0j, complementary, 1 + 0j) / 3


def one_sided(t):
    # A numerical limit only for comparisons on a real Legendre cut.
    if t.imag == 0 and not 0 < t.real < 1:
        return t + 1e-14j
    return t


def a_moments(t):
    k, e = ellipse(t, 1 - t)
    kp, ep = ellipse(1 - t, t)
    return 8 * (k * kp.conjugate()).real, 4 * ((k - e) * kp.conjugate() + ep * k.conjugate())


def beta(a, b):
    return (
        PI * gamma(a) * gamma(b) * gamma(1 - a - b) / (gamma(1 - a) * gamma(1 - b) * gamma(a + b))
    )


def c_periods(t):
    q = acb(t)

    def period(a, b, d, power):
        f = q.hypgeom_2f1(a, b, d)
        fp = a * b / d * q.hypgeom_2f1(a + 1, b + 1, d + 1)
        coeff = (arb(4) / 3 + 2 * power) - (arb(5) / 3 + 2 * power) * q
        f0 = q**power
        return np.array([complex(f0 * f), complex(f0 * (coeff * f - 2 * q * (q - 1) * fp))])

    # The complex 2F1 branch near the curved edge is evaluated with Arb.
    sixth = arb(1) / 6
    s = period(5 * sixth, sixth, 2 * sixth, -4 * sixth)
    r = period(9 * sixth, 5 * sixth, 10 * sixth, 0)
    return np.array([np.sqrt(beta(1 / 6, 1 / 6)) * s, np.sqrt(9 / 16 * beta(1 / 3, 1 / 6)) * r])


def c_moments(t):
    p = c_periods(t)
    return p.T @ p.conj()


def primitives(z, t):
    """Primitives on the straight segment from 0, with common continued root."""
    w, v = 1 - z, 1 - z / t
    zt = np.sqrt(z * t)
    root = zt * np.sqrt(w) * np.sqrt(v)
    u0 = 2 * z / zt * elliprf(w, v, 1 + 0j)
    u1 = 2 * z * z / (3 * zt) * elliprd(w, v, 1 + 0j)
    return root, u0, u1


def cauchy(z, t, g, m):
    root, u0, u1 = primitives(z, t)
    return (m * u0 / 2 - g * u1 / 2 - PI * u0.conj()) / root


@cache
def nodes(n):
    x, w = roots_legendre(n)
    return (1 + x) / 2, w / 2


def polar_points(points, n, scale=None):
    """Integrate via Voronoi polar cells about point singularities."""
    u, uw = nodes(n)
    for i, o in enumerate(points):
        diffs = np.delete(points - o, i)
        mu = np.min(abs(diffs)) if scale is None else scale
        angles = [0, 2 * PI]
        for d in diffs:
            angles.extend(((np.angle(d) + PI / 2) % (2 * PI), (np.angle(d) - PI / 2) % (2 * PI)))
        for d, e in combinations(diffs, 2):
            h = d / abs(d) ** 2 - e / abs(e) ** 2
            angles.extend(((np.angle(h) + PI / 2) % (2 * PI), (np.angle(h) - PI / 2) % (2 * PI)))
        join = 4 * max(1, np.max(abs(points)))
        for d in diffs:
            if abs(d) < 2 * join:
                eta = np.arccos(abs(d) / (2 * join))
                angles.extend(((np.angle(d) + eta) % (2 * PI), (np.angle(d) - eta) % (2 * PI)))
        angles = sorted(set(angles))
        for low, high in zip(angles, angles[1:], strict=False):
            if high - low < 1e-14:
                continue
            ray = np.exp(1j * (low + u * (high - low)))
            inv = np.maximum(
                0, (2 * np.real(ray[:, None].conj() * diffs) / abs(diffs) ** 2).max(axis=1)
            )
            end = np.minimum(join, 1 / np.maximum(inv, 1e-300))
            norm = (high - low) * uw[:, None] * uw
            cap = np.log1p(end / mu)[:, None]
            q = cap * u**3
            r = mu * np.expm1(q)
            dr = mu * np.exp(q) * cap * 3 * u**2
            yield o + ray[:, None] * r, norm * r * dr
            top = np.maximum(0, 1 - join * inv)[:, None]
            if top.any():
                q = top * u
                r = join / (1 - q)
                dr = join * top / (1 - q) ** 2
                yield o + ray[:, None] * r, norm * r * dr


def b_moments(t, n):
    g, m = a_moments(t)
    o = (1 + t) / 3
    out = np.zeros(2, dtype=complex)
    for z, weight in polar_points(np.array([0, 1, t]), n):
        prod = z * (z - 1) * (z - t)
        v = prod / abs(prod) ** (5 / 3) * cauchy(z, t, g, m)
        # Both subtractions have identically zero circular mean.
        v += g * z**2 / (1 + abs(z) ** 2) ** (5 / 2)
        out[0] += np.sum(weight * v)
        out[1] += np.sum(weight * v * (z - o).conj())
    return out


def densities(t, n):
    g, _ = a_moments(t)
    b = b_moments(t, n)
    D = 1 - t + t * t
    b[1] += (1 + t).conjugate() * b[0] / 3
    w = np.array(
        [
            [-(t * t + t**3) / 4, -(t - 4 * t * t + t**3) / 4],
            [-(t - 4 * t * t + t**3) / 4, (2 - 3 * t - 3 * t * t + 2 * t**3) / 4],
        ]
    )
    p = c_periods(t)
    regular = g * g * np.sum(abs(p @ w @ p.T) ** 2)
    F = (np.array([-t * (1 + t) / 2, D]) @ p.T) @ p.conj()
    J = 2 * g * (F @ w.conj() @ b)
    return np.array([regular.real, J.real]) * abs(t * (1 - t)) ** (-5 / 3)


def samples(n, grid, radius):
    u, w = nodes(n)
    if grid == "polar":
        for lo, hi in ((0, PI / 3), (PI / 3, PI / 2)):
            for v, wv in zip(u, w, strict=True):
                theta = lo + (hi - lo) * v
                R = min(2 * np.cos(theta), 1 / (2 * np.cos(theta)))
                for x, wx in zip(u, w, strict=True):
                    rho = R * x**3
                    if rho >= radius:
                        yield (
                            rho * np.exp(1j * theta),
                            2 * (hi - lo) * wv * wx * rho * 3 * R * x * x,
                        )
    else:
        for v, wv in zip(u, w, strict=True):
            x = v**3 / 2
            ymax = np.sqrt(2 * x - x * x)
            for u0, wu in zip(u, w, strict=True):
                t = x + 1j * ymax * u0 * u0
                if abs(t) >= radius:
                    yield t, 6 * v * v * wv * ymax * u0 * wu


def job(row):
    t, w, m = row
    return w * densities(t, m)


def shape_integral(n, m, grid, workers=1, radius=0):
    jobs = ((t, w, m) for t, w in samples(n, grid, radius))
    if workers == 1:
        return np.sum(list(map(job, jobs)), axis=0)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return np.sum(list(pool.map(job, jobs, chunksize=8)), axis=0)


def direct_cauchy(z, t, n):
    """Independent plane convolution with its extra singular point z."""
    return sum(
        np.sum(weight / (a - z) / abs(a * (a - 1) * (a - t)))
        for a, weight in polar_points(np.array([0, 1, t, z]), n)
    )


def verify():
    from opus_b46_su9_neutral_g5_double_a import gram_and_moment
    from opus_b46_su9_neutral_g5_shape_periods import c_gram

    ctx.dps = 50
    for t, z in [
        (0.45 + 0.2j, 0.7 + 0.4j),
        (0.12 + 0.26j, -0.25 + 0.13j),
        (0.5 + np.sqrt(3) * 0.5j, 0.1 + 0.2j),
        (0.07 + 0.1j, 3 + 1j),
        (0.5 + 0j, -0.2 + 0.07j),
    ]:
        gg, mm = gram_and_moment(acb(t))
        assert np.allclose(a_moments(t), (float(gg), complex(mm)), atol=2e-10, rtol=0)
        assert np.allclose(
            c_moments(t), np.array(c_gram(acb(t)), dtype=complex), atol=2e-9, rtol=5e-14
        )
        value = cauchy(z, t, *a_moments(t))
        # Arb independent special-function and branch-value check.
        z0, t0 = acb(z), acb(t)
        x0, y0 = 1 - z0, 1 - z0 / t0
        base = (z0 * t0).sqrt()
        root = base * x0.sqrt() * y0.sqrt()
        u0 = 2 * z0 / base * acb.elliptic_rf(x0, y0, 1)
        u1 = 2 * z0 * z0 / (3 * base) * acb.elliptic_rd(x0, y0, 1)
        exact = (mm * u0 / 2 - gg * u1 / 2 - acb.pi() * u0.conjugate()) / root
        assert abs(complex(exact) - value) < 2e-10
        other = direct_cauchy(z, t, 80)
        assert abs(value - other) < 2e-7
        B = (0, 1, t)
        for i, j, k in permutations(range(3)):
            scale = B[j] - B[i]
            t1 = one_sided((B[k] - B[i]) / scale)
            z1 = (z - B[i]) / scale
            pred = cauchy(z1, t1, *a_moments(t1)) / (abs(scale) * scale)
            assert abs(value - pred) < 2e-10
        print("F_A direct-plane error", t, abs(value - other), flush=True)

    for t in (0.45 + 0.2j, 0.2 + 0.1j, 0.5 + np.sqrt(3) * 0.5j, 0.5 + 0j):
        values = b_moments(t, 72)
        branches = (0, 1, t)
        for i, j, k in ((1, 0, 2), (2, 0, 1)):
            scale = branches[j] - branches[i]
            t1 = one_sided((branches[k] - branches[i]) / scale)
            expected = b_moments(t1, 72) * scale**2 / abs(scale) ** 4
            expected[1] *= scale.conjugate()
            assert np.max(abs(values - expected)) < 2e-6
        if t.real == 0.5:
            assert abs(values[1]) < 2e-6
            if t.imag:
                assert abs(values[0]) < 2e-6
        print("B covariance", t, values, flush=True)


def main():
    ctx.dps = 35
    parser = argparse.ArgumentParser()
    parser.add_argument("--shape", type=int)
    parser.add_argument("--cell", type=int, default=24)
    parser.add_argument("--grid", choices=("polar", "vertical"), default="polar")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--radius", type=float, default=0)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        verify()
    elif args.shape:
        val = shape_integral(args.shape, args.cell, args.grid, args.workers, args.radius)
        print("Exploratory I,J:", val, "J/I", val[1] / val[0], flush=True)
    else:
        for t in (0.45 + 0.2j, 0.5 + np.sqrt(3) * 0.5j, 0.2 + 0.1j, 0.03 + 0.015j, 0.005 + 0.033j):
            print(t, b_moments(t, args.cell), densities(t, args.cell), flush=True)


if __name__ == "__main__":
    main()
