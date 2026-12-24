"""Proton stability without matter parity in the supersymmetric siblings of S5c.

`limits`   largest product |lambda' lambda''| allowed by the proton lifetime for a superpartner mass
           m_S, and the number of vevs that it needs.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE limits
"""

import sys

import numpy as np

YEAR, HBAR = 3.15576e7, 6.582119569e-25                                     # s, GeV s
MP, MPI, MK = 0.938272, 0.134977, 0.493677                                  # GeV
# (channel, limit in years, meson mass, lattice form factor W0 in GeV^2)
MODES = (("p -> e+ pi0", 2.4e34, MPI, 0.131), ("p -> nu K+", 5.9e33, MK, 0.139))
M_STRING = 5e17                                                             # GeV


def coefficient(tau, mm, w0):
    """Largest coefficient (GeV^-2) of a four-fermion operator:
    1 / tau = m_p / (32 pi) (1 - m^2 / m_p^2)^2 |C W0|^2."""
    width = HBAR / (tau * YEAR)
    return np.sqrt(width * 32 * np.pi / MP) / (1 - (mm / MP) ** 2) / w0


def limits(running=2.5, alpha=1 / 30):
    """[(m_S, bound on lambda' lambda'', orders at v = .1, .2, .3, bound on the coefficient of
    Q Q Q L in units of 1 / M_string)]."""
    c = min(coefficient(*m[1:]) for m in MODES) / running
    out = []
    for e in range(3, 13):
        m = 10.0**e
        two, five = c * m**2, c * m * M_STRING * 4 * np.pi / alpha
        out.append((m, two, *(max(0, int(np.ceil(np.log(two) / np.log(v)))) for v in (.1, .2, .3)),
                    five, *(max(0, int(np.ceil(np.log(five) / np.log(v)))) for v in (.1, .2, .3))))
    return out


def main():
    for m in MODES:
        print(m[0], f"C < {coefficient(*m[1:]):.1e} GeV^-2")
    print("m_S, lambda' lambda'' <, orders at .1 .2 .3, Q Q Q L <, orders at .1 .2 .3")
    for r in limits():
        print(f"{r[0]:.0e} {r[1]:.1e}", *r[2:5], f"{r[5]:.1e}", *r[6:])


if __name__ == "__main__":
    main()
