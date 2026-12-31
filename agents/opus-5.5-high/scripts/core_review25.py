"""core-review25: small exact checks for line 4 of step 1 (one side, bosons only).

Push: Lam^i = sum_{n>0} (1/n)(a^i_{-n} L_n - L_{-n} a^i_n), zero momentum, N bosons, i = 1, 2.
A state is a dict {sorted tuple of (n, b): Fraction}; [a^b_m, a^c_{-n}] = m delta.
"""
from collections import defaultdict
from fractions import Fraction as F


def osc(m, b, st):
    out = defaultdict(F)
    for key, x in st.items():
        if m < 0:
            out[tuple(sorted(key + ((-m, b),)))] += x
        elif m > 0:
            k = key.count((m, b))
            if k:
                rest = list(key)
                rest.remove((m, b))
                out[tuple(rest)] += x * m * k
    return out


def add(out, st, x=1):
    for key, y in st.items():
        out[key] += x * y


def vir(n, st, bosons, top=9):
    """L_n, n != 0, at zero momentum."""
    out = defaultdict(F)
    for b in bosons:
        for m in range(-top, top + 1):
            r = n - m
            if m and r and abs(r) <= top:
                add(out, osc(m, b, osc(r, b, st)), F(1, 2))
    return out


def push(i, st, bosons, nmax=4):
    out = defaultdict(F)
    for n in range(1, nmax + 1):
        add(out, osc(-n, i, vir(n, st, bosons)), F(1, n))
        add(out, vir(-n, osc(n, i, st), bosons), F(-1, n))
    return out


def element(n, bosons, u=()):
    """<a^1_{-n} u| [Lam^1, Lam^2] |a^2_{-n} u> / (n <u|u>)."""
    ket = {tuple(sorted(u + ((n, 2),))): F(1)}
    com = defaultdict(F)
    add(com, push(1, push(2, ket, bosons), bosons))
    add(com, push(2, push(1, ket, bosons), bosons), -1)
    return com[tuple(sorted(u + ((n, 1),)))]


def tower(h, top):
    """Squared norms of L_{-1}^l |h> / l!, from |L_{-1} x|^2 at weight h + l."""
    out = [F(1)]
    for k in range(top):
        out.append(out[-1] * ((k + 1) * (2 * h + k)) / F((k + 1) ** 2))
    return out


def vertex(h, top):
    """Same norms from oscillators: exp(p sum a_{-m} z^m / m) with p^2 = 2h."""
    out = [F(1)]
    for n in range(1, top + 1):  # n f_n = 2h sum f_{n-m}, from d/dz exp(2h sum z^m / m)
        out.append(2 * h * sum(out) / n)
    return out


def main():
    ns = (1, 2, 3)
    print("1. element at level n; expected (24 - c)/12 (n^2 - 1) - 2(n + e - 1),")
    print("   with a = 1 and e = interior level")
    val = {c: [element(n, range(1, c + 1)) for n in ns] for c in (4, 12, 24)}
    for c, els in val.items():
        assert els == [F(24 - c, 12) * (n * n - 1) - 2 * (n - 1) for n in ns]
        print(f"   c = {c:2d}: n = 1, 2, 3 ->", *els)
    print("2. same, minus the value for c = 24: the content drops out at n = 1")
    for c in (4, 12):
        print(f"   c = {c:2d}:", *(x - y for x, y in zip(val[c], val[24], strict=True)))
    print("3. one interior quantum e = 1, 2 inside the push, c = 24, n = 1, 2: change = -2e")
    for e in (1, 2):
        dif = [element(n, range(1, 25), ((e, 5),)) - val[24][n - 1] for n in (1, 2)]
        assert dif == [-2 * e] * 2
        print(f"   e = {e}:", *dif)
    print("4. mixed channel on the left vacuum: n^2 |level n|^2 / n at n = 50, 200, 800")
    for h in (F(1, 8), F(1, 2), F(7, 8)):
        assert tower(h, 40) == vertex(h, 40)
        f = tower(h, 800)
        print(f"   h = {h}:", *(f"{float(n * f[n]):.3g}" for n in (50, 200, 800)),
              f"(grows as n^{2 * h})")


if __name__ == "__main__":
    main()
