"""core-settle: checks of the two-point functions of report core-settle, section 5.

Antiperiodic wave X on a ring of length l: mode sum against (1/2pi) log cot(pi s/2l),
and growth (1/2pi) log l of the fluctuation on a fixed piece. Folded wave: the
correlator of cos(beta X) tends to s^(-2w)/2 in both sectors.
"""

from math import cos, exp, log, pi, sin, tan


def mode_sum(s: float, ell: float, eps: float, nmax: int) -> float:
    """Sum over k = (2n+1) pi / l, both signs, of cos(ks) exp(-eps k)/(2 k l)."""
    return sum(
        cos((2 * n + 1) * pi / ell * s) * exp(-eps * (2 * n + 1) * pi / ell) / ((2 * n + 1) * pi)
        for n in range(nmax)
    )


def spread(ell: float, width: float = 0.2) -> float:
    """<X(f)^2> for a Gaussian f of the given width; modes up to k = 12/width."""
    nmax = int(12 / width * ell / pi / 2) + 2
    return sum(
        exp(-(((2 * n + 1) * pi / ell * width) ** 2)) / ((2 * n + 1) * pi) for n in range(nmax)
    )


def main() -> None:
    worst = 0.0
    for s in (0.1, 0.23, 0.4):
        exact = log(1 / tan(pi * s / 2)) / (2 * pi)
        worst = max(worst, abs(mode_sum(s, 1.0, 1e-4, 60000) - exact))
    print("mode sum minus log cot formula, worst:", worst)
    assert worst < 1e-5

    ells = (10.0, 100.0, 1000.0, 10000.0)
    values = [spread(ell) for ell in ells]
    slopes = [(b - a) / log(10) * 2 * pi for a, b in zip(values, values[1:], strict=False)]
    print("<X(f)^2>:", values, "slope times 2 pi:", slopes)
    assert abs(slopes[-1] - 1) < 1e-3

    s = 1.0
    for w in (0.125, 0.5, 1.5):
        for ell in ells:
            per = 0.5 * (ell / pi * sin(pi * s / ell)) ** (-2 * w)
            t = tan(pi * s / 2 / ell)
            anti = 0.5 * (pi / 2 / ell) ** (2 * w) * (t ** (-2 * w) + t ** (2 * w))
            print("w", w, "l", ell, "periodic", per, "antiperiodic", anti)
        # The antiperiodic sector forgets itself as the square of its mean, l^(-4w).
        rate = 0.5 * (pi / 2 / ells[-1]) ** (4 * w)
        assert abs(per - 0.5) < 1e-3 and abs(anti - 0.5 - rate) < 1e-6


if __name__ == "__main__":
    main()
