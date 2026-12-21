"""Numerical exploratory quadrature of the absolutely convergent R474 integral."""

import argparse

import numpy as np
from scipy.stats import qmc


def sample(t, centers, scales):
    size = len(t)
    count = centers.shape[1]
    ix = np.minimum((t[:, 0] * count).astype(int), count - 1)
    rad = (t[:, 1] / (1 - t[:, 1])) ** 3 * scales[np.arange(size), ix]
    angle = 2 * np.pi * t[:, 2]
    w = centers[np.arange(size), ix] + rad * np.exp(1j * angle)
    ds = abs(w[:, None] - centers)
    ds[np.arange(size), ix] = rad
    rho = np.cbrt(ds / scales)
    prob = (rho / (1 + rho) ** 2 / (6 * np.pi * ds**2)).mean(axis=1)
    return w, prob


def block(t):
    # Extended precision reduces cancellation near anchor points.
    t = t.astype(np.longdouble)
    n = len(t)
    centers = np.tile(np.array([0, 1, 0.5], np.clongdouble), (n, 1))
    z, pz = sample(t[:, :3], centers, np.ones((n, 3), np.longdouble))
    target = 1 / z
    centers = np.column_stack([np.zeros(n), np.ones(n), target, np.full(n, 0.5)])
    d0 = np.minimum(1, abs(target))
    d1 = np.minimum(1, abs(target - 1))
    dw = np.minimum(abs(target), abs(target - 1))
    scales = np.column_stack([d0, d1, dw, np.maximum(1, abs(target))])
    u, pu = sample(t[:, 3:6], centers, scales)
    v, pv = sample(t[:, 6:], centers, scales)

    def w(h):
        return abs(h) ** (-5 / 3) * abs(1 - h) ** (-5 / 3) * abs(1 - z * h) ** (-4 / 3)

    with np.errstate(all="ignore"):
        weight = w(u) * w(v) * abs(z) ** (-2 / 3) * abs(1 - z) ** (-4 / 3) / (pz * pu * pv)
        s = 1 - u - v + z * u * v
        replacement = 3 / 4 - (z + 2) * (u + v) / 8
        values = weight * replacement * s.conjugate()
        # Do not silently drop nonfinite values from a reported run.
        if not np.all(np.isfinite(values)):
            raise ArithmeticError("nonfinite integrand sample")
    return values


def run(power, seed):
    sob = qmc.Sobol(9, scramble=True, seed=seed)
    total = np.clongdouble(0)
    sum_sq = np.longdouble(0)
    max_val = 0.0
    batch_power = min(power, 16)
    for _ in range(2 ** (power - batch_power)):
        val = block(sob.random(2**batch_power))
        total += val.sum()
        sum_sq += (abs(val) ** 2).sum()
        max_val = max(max_val, float(abs(val).max()))
    return total / (2**power), float(np.sqrt(sum_sq) / (2**power)), max_val


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=19)
    parser.add_argument("--seeds", type=int, default=4)
    args = parser.parse_args()
    for seed in range(args.seeds):
        value, scale, maximum = run(args.power, seed)
        print(args.power, seed, value, "sample-scale", scale, "maximum", maximum, flush=True)
