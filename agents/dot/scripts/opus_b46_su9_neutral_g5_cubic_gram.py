"""Rigorous scalar Gram on real branch points, including both tails."""

from fractions import Fraction as F

from flint import acb, arb, ctx


def rat(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def piece(branch, i, lam, degree):
    """Primitive interval of x**degree / |prod(x-b)|**lam."""

    N = len(branch)

    def weight(u, analytic):
        if i in (0, N):
            s = 1 if i == N else -1
            near = branch[-1] if i == N else branch[0]
            others = branch[:-1] if i == N else branch[1:]
            k = 1 - u
            x = near * k + s * u
            units = [(s * (near - b)) * k + u for b in others]
            width = 1
        else:
            lo, hi = branch[i - 1 : i + 1]
            x = lo + (hi - lo) * u
            units = [x - z for z in branch[: i - 1]] + [z - x for z in branch[i + 1 :]]
            width = (hi - lo) ** (1 - 2 * rat(lam))
        return x**degree * width * (-rat(lam) * sum(a.log(analytic=analytic) for a in units)).exp()

    powers = (-lam, N * lam - degree - 2) if i in (0, N) else (-lam, -lam)
    assert all(v > -1 and (6 * v).denominator == 1 for v in powers)

    def half(j):
        a, b = powers[j], powers[1 - j]

        def fun(t, analytic):
            h = t**6 / 2
            u = h if j == 0 else 1 - h
            return (
                3
                * arb(2) ** (-rat(a))
                * t ** int(6 * a + 5)
                * (rat(b) * (1 - h).log(analytic=analytic)).exp()
                * weight(u, analytic)
            )

        return acb.integral(fun, 0, 1, abs_tol=arb("1e-28"), rel_tol=arb("1e-28"))

    val = half(0) + half(1)
    assert val.is_finite() and val.imag.contains(0)
    return val.real


def gram(nodes, lam, degree):
    N = len(nodes)
    assert N >= 2 and list(nodes) == sorted(set(nodes))
    assert degree + 1 < N * lam
    branch = list(map(rat, nodes))
    parts = [[piece(branch, i, lam, m) for i in range(N + 1)] for m in range(degree + 1)]
    phases = [(arb.pi() * rat(lam * k)).sin() for k in range(1, N + 1)]
    result = [
        [
            sum(
                phases[j - i - 1] * parts[m][i] * parts[n][j]
                for i in range(N + 1)
                for j in range(i + 1, N + 1)
            )
            for n in range(degree + 1)
        ]
        for m in range(degree + 1)
    ]
    assert all(
        result[i][j].overlaps(result[j][i]) for i in range(degree + 1) for j in range(degree + 1)
    )
    return result


def main():
    ctx.dps = 48
    nodes = (-7, -3, 2)
    A = gram(nodes, F(1, 2), 0)
    C = gram(nodes, F(5, 6), 1)
    assert A[0][0] > 0 and C[0][0] * C[1][1] - C[1][0] ** 2 > 0
    print("G_A", A)
    print("G_C", C)


if __name__ == "__main__":
    main()
