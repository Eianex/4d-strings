"""core-review3: small exact checks for the hostile review of R13180, R13141 and R13187.

1. Norm of J_-1 O in affine SU(2) (exact Gaussian rationals): |J^b_-1 O|^2 = k |O|^2 + |J^b_1 O|^2,
   for O primary neutral, O charged, and O neutral but not primary (O = sum_a J^a_-1 phi^a).
2. One-loop split of the first gluon copy, formulas of hep-ph/0204342 (S1/Z2, five dimensions).
3. Lightest rung and lengths when 'weak at every distance' is used.
4. Pair production of copies on a circle of length L at fixed four-dimensional strength.
5. The floor of a new force, R13187, and what one long charge vector does to it.
Runs in about a second.  Conventions: k is the coefficient in [J_m, J_n] = m k delta.
"""

from fractions import Fraction as F
from math import log, pi, sqrt

EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
IMAG = (F(0), F(1))


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def add(state, key, c):
    old = state.get(key, (F(0), F(0)))
    new = (old[0] + c[0], old[1] + c[1])
    if new == (0, 0):
        state.pop(key, None)
    else:
        state[key] = new


def act(a, n, word, prim, k):
    """J^a_n on (word of (b, -m)) applied to a primary: 's' singlet or an adjoint index 0..2."""
    out = {}
    if not word:
        if n < 0:
            out[((a, n),), prim] = (F(1), F(0))
        elif n == 0 and prim != "s":
            for c in range(3):
                e = EPS.get((a, prim, c), 0)
                if e:
                    add(out, ((), c), cmul(IMAG, (F(e), F(0))))
        return out
    if n < 0:
        out[((a, n), *word), prim] = (F(1), F(0))
        return out
    (b, m), rest = word[0], word[1:]
    if a == b and n + m == 0:
        add(out, (rest, prim), (F(n) * k, F(0)))
    for c in range(3):
        e = EPS.get((a, b, c), 0)
        if e:
            for key, v in act(c, n + m, rest, prim, k).items():
                add(out, key, cmul(cmul(IMAG, (F(e), F(0))), v))
    for (w, p), v in act(a, n, rest, prim, k).items():
        for key, u in act(b, m, w, p, k).items():
            add(out, key, cmul(u, v))
    return out


def apply(a, n, state, k):
    out = {}
    for (w, p), v in state.items():
        for key, u in act(a, n, w, p, k).items():
            add(out, key, cmul(u, v))
    return out


def dot(x, y, k):
    """<x|y>, with (J^a_n)^dagger = J^a_-n."""
    tot = (F(0), F(0))
    for (w, p), v in x.items():
        st = y
        for a, n in w:
            st = apply(a, -n, st, k)
        tot2 = st.get(((), p), (F(0), F(0)))
        t = cmul((v[0], -v[1]), tot2)
        tot = (tot[0] + t[0], tot[1] + t[1])
    assert tot[1] == 0
    return tot[0]


def norms():
    one = (F(1), F(0))
    print("== 1. |J^b_-1 O|^2 against k|O|^2 + |J^b_1 O|^2")
    # With [J^a, J^b] = i eps J^c the level of SU(2) is 2k; an adjoint primary needs level >= 2, k >= 1.  # noqa: E501
    for k in (F(1), F(3, 2), F(2), F(5)):
        cases = {
            "neutral primary": {((), "s"): one},
            "charged primary": {((), 0): one},
            "neutral, not primary": {(((a, -1),), a): one for a in range(3)},
        }
        for name, o in cases.items():
            for b in range(3):
                left = apply(b, -1, o, k)
                n1, n0 = dot(left, left, k), dot(o, o, k)
                up = apply(b, 1, o, k)
                assert n1 == k * n0 + dot(up, up, k)
                assert n0 >= 0 and n1 >= k * n0
            print(f"   k = {k}: {name:21s} |O|^2 = {n0}, |J O|^2 = {n1}, k|O|^2 = {k * n0}")
        zero = apply(1, 0, cases["neutral, not primary"], k)
        assert not zero


def split():
    print(
        "== 2. one loop, first gluon copy, S1/Z2 in five dimensions (2-loop and string effects left out)"  # noqa: E501
    )
    z3 = 1.2020569
    for al, lam, name in (
        (0.09, 20, "TeV copy, cutoff 20/R"),
        (0.04, 48, "1/alpha = 25, cutoff 48/R"),
    ):
        g2 = 4 * pi * al
        bulk = -1.5 * g2 * z3 / (16 * pi**4)
        edge = 11.5 * g2 / (16 * pi**2) * log(lam**2)
        print(
            f"   {name}: bulk {bulk:.4f}, edges {edge:.3f} of m^2; mass up by {sqrt(1 + bulk + edge) - 1:.1%}"  # noqa: E501
        )
    print(
        "   to hide a copy of 30 micrometres above 3 TeV the mass should change by a factor "
        f"{3e12 / (0.19732698 / 30):.0e}"
    )


def rungs():
    print("== 3. weak at every distance: the ladder")
    ms, inv = 6.2e17, 48
    m = ms / (6 * inv)
    print(
        f"   lightest rung {m:.1e} GeV, length {1.97327e-16 / m:.0e} m; "
        f"30 micrometres is {30e-6 / (1.97327e-16 / m):.0e} times longer"
    )
    for r in (30, 1):
        print(f"   radius {r} micrometres: first copy {0.19732698 / r * 1e3:.1f} meV")
    print(
        f"   star limit for two directions, 0.6 eV: radius below {0.19732698 / 0.6:.2f} micrometres"
    )


def pairs():
    print("== 4. pairs of copies with mass below E = 1 on a circle of radius r")
    for r in (10, 100, 1000):
        n = 2 * r
        print(
            f"   r = {r}: {n} copies; rate at fixed g4 ~ {n}; at fixed g5 ~ n g4^4 = {n / (2 * pi * r) ** 2:.1e}"  # noqa: E501
        )


def floor():
    print("== 5. floor of a new force: A vol^2 / (2 * product of 21 squared lengths)")
    a, vol2 = 1 / 25, 1 / 108
    base = a * vol2 / 2 / 2**21
    print(f"   all 21 with |p|^2 <= 2: {base:.1e}")
    for t2 in (8, 1e3, 1e6):
        print(f"   one of them with |t|^2 = {t2:.0e}: {base * 2 / t2:.1e}")
    print(f"   satellite, B - L, g < 1.1e-25: strength below {(1.1e-25) ** 2 / (4 * pi):.1e}")


if __name__ == "__main__":
    norms()
    split()
    rungs()
    pairs()
    floor()
