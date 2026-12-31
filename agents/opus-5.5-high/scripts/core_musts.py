"""Exact checks for reports/core-musts.md (R16570-R16576). A few seconds, no input.

1. The three readings of the vertex graviton + gluon -> gluon on one side at level one.
2. The common strength g^2 k = 4 kappa^2 / alpha' from them.
3. The currents C(+-) of a force on a side of 12: they turn over the spin of a quark.
4. The levels left for colour and weak on the spinless side of 12 + 12.
"""

from fractions import Fraction as F
from functools import reduce

import numpy as np
import sympy as sp

z, k, eps, N0, N1, g, kap = sp.symbols("z k epsilon N0 N1 g kappa", positive=True)
ae, ab, j = sp.symbols("a_e a_ebar j")  # e.alpha_-1, ebar.alpha_-1, J_-1 on |0>

# p_perp = z ebar, so alpha_0 = z ebar / sqrt 2 (alpha' = 1). [J_m, J_-m] = m k / 2.
A0 = z / sp.sqrt(2)


def low(s):
    """L_1 on a level-one state: alpha_0 . alpha_1; ebar.alpha_1 reads e.alpha_-1."""
    return A0 * sp.diff(s, ae)


def j1(s):
    return k / 2 * sp.diff(s, j)


def raise_(c):
    """L_-1 on the vacuum: alpha_0 . alpha_-1."""
    return A0 * ab * c


def short_gluon(s):
    """Order eps of dXbar.e J: zero mode A0 on the right, G = J_-1 L_1 - L_-1 J_1."""
    return sp.expand(N1 * A0 * (j * low(s) - raise_(j1(s))))


def vertices():
    unit = j / sp.sqrt(k / 2)
    pull = N0 * A0**2
    on_h = sp.simplify(short_gluon(ae).coeff(j) * sp.sqrt(k / 2))
    on_g = sp.simplify(short_gluon(unit).coeff(ab))
    print("short graviton on gluon    :", sp.simplify(pull))
    print("short gluon on graviton    :", on_h, "x eps")
    print("short gluon on equal gluon :", on_g, "x eps, right label +1 or -1 not touched")
    sol = sp.solve(sp.Eq(on_h, pull), N1)[0]
    print("same vertex, so N1 =", sp.simplify(sol))
    # light-cone form P^sum / prod beta^h, all incoming, helicities (graviton 2, gluon 1, out 1)
    p = sp.Symbol("p")

    def cubic(b1, p1, b2, p2):
        big = p1 * b2 - p2 * b1
        return sp.simplify(big**2 / (b1**2 * b2) * (b1 + b2))

    print("covariant form, short graviton:", sp.series(cubic(eps, 0, 1, p), eps, 0, 1))
    print("covariant form, short gluon   :", sp.series(cubic(1, p, eps, 0), eps, 0, 2))
    # field theory: graviton 2 kappa z^2, gluon 2 g z T
    n0 = sp.solve(sp.Eq(N0 * A0**2, 2 * kap * z**2), N0)[0]
    gg = sp.solve(sp.Eq(sol.subs(N0, n0) * A0, 2 * g * z), g)[0]
    print("g^2 k =", sp.simplify(gg**2 * k), "(alpha' = 1), kappa^2 = 8 pi G")


def gamma(n):
    """2n hermitian matrices, g^2 = 1."""
    s1, s2, s3, one = (np.array(m, complex) for m in
                       ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]], np.eye(2)))
    out = []
    for i in range(n):
        for s in (s1, s2):
            out.append(reduce(np.kron, [s3] * i + [s] + [one] * (n - 1 - i)))
    return out


def turn_over():
    for n in (1, 3, 4, 8):
        gs = gamma((n + 3) // 2)
        psi = (gs[0] + 1j * gs[1]) / 2
        spin = (psi @ psi.conj().T - psi.conj().T @ psi) / 2
        cs = [psi @ c / np.sqrt(2) for c in gs[2:2 + n]]
        tot = sum(c @ c.conj().T - c.conj().T @ c for c in cs)
        up = (np.eye(len(spin)) + 2 * spin) / 2
        norm = np.trace(up @ sum(c @ c.conj().T for c in cs)).real / np.trace(up).real
        assert np.allclose(tot, n * spin) and np.isclose(norm, n / 2)
        cost = F(n, 16)
        print(f"{n} carriers: sum [C+, C-] = {n} S; |flip|^2 = {n}/2; interior cost {cost}"
              f" against 3/8: {'fits' if cost <= F(3, 8) else 'NO massless quark'}")


def levels():
    room = F(12) - 2 - 1 - F(11, 2)  # X, own spin, 11 free partners of colour and weak
    print("room for the extra currents of colour and weak:", room)
    for a in range(1, 40):
        for b in range(1, 40):
            if F(8 * a, a + 3) + F(3 * b, b + 2) <= room:
                cost = F(4, 3 * (a + 3)) + F(3, 4 * (b + 2))
                print("  levels", a, b, "quark doublet costs", cost, "against 1/2")


def numbers():
    mpl = 1.2209e19
    for inv in (25, 45):
        ms = mpl * (1 / inv / 8) ** 0.5
        print(f"k alpha = 1/{inv}: M_s = {ms:.2e}, first copies {2 * ms:.2e} GeV")


if __name__ == "__main__":
    vertices()
    turn_over()
    levels()
    numbers()
