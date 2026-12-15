"""Independent recomputation of R120 (left part), R121, R122.

Written without reading or importing src/strings4d/intrinsic_core.py.
Exact arithmetic (fractions). Agent: opus-5.5-high (verifier).
"""
from fractions import Fraction as F
from functools import reduce
from math import gcd, lcm

SMOOTH = [d for d in range(1, 25) if all(p in (2, 3) for p in
          [q for q in range(2, d + 1) if d % q == 0 and all(q % r for r in range(2, q))])]


def partitions(n, parts):
    """All partitions of n into the given parts, as dict d -> multiplicity."""
    parts = sorted(parts, reverse=True)

    def rec(n, i):
        if n == 0:
            yield {}
            return
        if i == len(parts):
            return
        d = parts[i]
        for m in range(n // d, -1, -1):
            for rest in rec(n - m * d, i + 1):
                out = dict(rest)
                if m:
                    out[d] = m
                yield out
    yield from rec(n, 0)


def cycle_energy(d):
    """Ground energy of d real bosons cyclically permuted, from the eigenvalue
    formula (real boson with twist k/d: -1/24 + (k/d)(1-k/d)/4)."""
    return sum(F(-1, 24) + F(k, d) * (1 - F(k, d)) / 4 for k in range(d))


def energy(shape):
    return sum(m * cycle_energy(d) for d, m in shape.items())


def order(shape):
    return reduce(lcm, shape.keys(), 1)


def name(shape):
    return ".".join(f"{d}^{m}" if m != 1 else f"{d}" for d, m in sorted(shape.items()))


def is_L(shape):
    """Lorentz blocks: m identical blocks, each with exactly one fixed strand.
    So m = m_1 >= 1 and m_1 divides every multiplicity."""
    m1 = shape.get(1, 0)
    return m1 >= 1 and all(m % m1 == 0 for m in shape.values())


def is_P1(shape):
    return energy(shape) == F(-1, order(shape))


def sigma(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def power(shape, k):
    out = {}
    for d, m in shape.items():
        g = gcd(d, k)
        out[d // g] = out.get(d // g, 0) + m * g
    return out


def main():
    # sanity: cycle energy is -1/(24 d)
    for d in range(1, 25):
        assert cycle_energy(d) == F(-1, 24 * d)
    print("parts allowed (2,3-smooth):", SMOOTH)
    allp = list(partitions(24, SMOOTH))
    print("shapes with 2^a3^b order:", len(allp))
    P1 = [s for s in allp if is_P1(s)]
    L = [s for s in allp if is_L(s)]
    LP = [s for s in P1 if is_L(s)]
    print("P1 alone:", len(P1))
    for s in P1:
        print("   ", name(s), "N =", order(s), "D = 2+m1 =", 2 + s.get(1, 0),
              "max cycle = N?", max(s) == order(s))
    print("L alone:", len(L))
    print("L + P1:", len(LP))
    for s in LP:
        N = order(s)
        uniform = set(s) == {d for d in range(1, N + 1) if N % d == 0} and len(set(s.values())) == 1
        print("   ", name(s), "N =", N, "sigma =", sigma(N), "D =", 2 + s[1],
              "rule 2+24/sigma =", 2 + F(24, sigma(N)), "uniform:", uniform)
    six = [s for s in P1 if order(s) % 6 == 0]
    print("P1 and 6|N:", [name(s) for s in six])
    # also: modular-invariance-only condition E in (1/N)Z, with 6|N, to see what P1 buys
    weak = [s for s in allp if order(s) % 6 == 0 and (energy(s) * order(s)).denominator == 1]
    print("6|N and N*E integer (weaker than P1):", len(weak), [name(s) for s in weak][:12])
    g = {1: 2, 2: 2, 3: 2, 6: 2}
    for k in range(1, 7):
        p = power(g, k)
        print(f"   6A^{k} =", name(p), "order", order(p), "E =", energy(p),
              "-1/ord?", energy(p) == F(-1, order(p)), "first mode 1/maxcycle =", F(1, max(p)),
              "D =", 2 + p.get(1, 0))
    smooth = [n for n in range(2, 10**4) if all(p in (2, 3) for p in
              [q for q in range(2, n + 1) if n % q == 0 and all(q % r for r in range(2, q))])]
    print("perfect 2,3-smooth numbers < 10^4:", [n for n in smooth if sigma(n) == 2 * n])
    print("sigma(12),sigma(18),sigma(24) =", sigma(12), sigma(18), sigma(24))
    # generalized (negative multiplicity) shapes quoted in the note
    for s in ({1: 2, 2: -16, 3: 34, 6: -8}, {1: -1, 2: 8, 3: 3}):
        print("   generalized", s, "sum d m =", sum(d * m for d, m in s.items()),
              "E =", energy(s), "order", order(s), "P1:", is_P1(s), "L:", is_L(s))
    # one-parameter family claim: m1=2 blocks, divisors of 6, integer m's, all divisible by 2
    fam = []
    for m6 in range(-40, 41):
        for m3 in range(-60, 61):
            # 2 + 2 m2 + 3 m3 + 6 m6 = 24 -> m2
            r = 22 - 3 * m3 - 6 * m6
            if r % 2:
                continue
            m2 = r // 2
            s = {1: 2, 2: m2, 3: m3, 6: m6}
            if is_P1(s) and is_L(s) and m2 and m3 and m6:
                fam.append((m2, m3, m6))
    print("generalized L+P1, N=6, m1=2 (window):", len(fam), fam[:6])


if __name__ == "__main__":
    main()


def beyond_23():
    """Extension (not claimed in the note): drop the 2,3-only restriction."""
    allp = list(partitions(24, range(1, 25)))
    print("all cycle shapes of S24:", len(allp))
    LP = [s for s in allp if is_L(s) and is_P1(s)]
    print("L + P1, any order:", [(name(s), order(s), 2 + s[1]) for s in LP])
    bad = [s for s in LP if not (set(s) == {d for d in range(1, order(s) + 1) if order(s) % d == 0}
                                  and len(set(s.values())) == 1)]
    print("   non-uniform among them:", bad)
    print("P1 and 6|N, any order:", [name(s) for s in allp if is_P1(s) and order(s) % 6 == 0])
    print("P1 alone, any order:", len([s for s in allp if is_P1(s)]))


if __name__ == "__main__":
    beyond_23()
