"""Orders of magnitude for the R6019 vacuum: proton decay and one-loop running (R6022, heuristic).

Proton: u d d and Q L d joined by a scalar of mass m_S give an operator lambda' lambda''/m_S^2.
Gamma = m_p/(32 pi) |A W0 c|^2 with |W0| ~ 0.13 GeV^2 and short/long-distance running A ~ 2.5.
Bound: tau(p -> e+ pi0) > 2.4e34 years (Super-Kamiokande, arXiv:2010.16098).
Running: one loop, SM up to m_S, then the supersymmetric content; k_3 = k_2 and k_Y/k_2 = 5/3, so
the three alpha^-1 (alpha_1 = 5/3 alpha_Y) should meet. No threshold corrections.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_scales.py
"""

import math

import numpy as np

MZ = 91.19
INV = np.array([59.01, 29.59, 1 / .118])                # alpha_1, alpha_2, alpha_3 at M_Z
SM = np.array([41 / 10, -19 / 6, -7.])
# contributions of chiral superfields to (b1, b2, b3)
GAUGE = np.array([0., -6, -9])
UNIT = {"family": np.array([2., 2, 2]), "5 + 5bar": np.array([1., 1, 1]),
        "doublet pair": np.array([.6, 1, 0]), "octet": np.array([0., 0, 3]),
        "weak triplet": np.array([0., 2, 0]), "charge-one pair": np.array([1.2, 0, 0])}
R6019 = {"family": 3, "5 + 5bar": 3, "doublet pair": 1, "octet": 2, "weak triplet": 2,
         "charge-one pair": 2}
MSSM = {"family": 3, "doublet pair": 1}


def b(content):
    return GAUGE + sum(n * UNIT[k] for k, n in content.items())


def proton_scale(coupling=1.):
    """Smallest m_S in GeV for a product lambda' lambda'' = coupling."""
    width = 6.582e-25 / (2.4e34 * 3.156e7)
    c = math.sqrt(width * 32 * math.pi / .938) / (.13 * 2.5)
    return math.sqrt(coupling / c)


def meeting(content, m_s):
    """(M where alpha_1 = alpha_2, alpha^-1 there, alpha_3^-1 minus it); None if they never meet."""
    x = INV - SM / (2 * math.pi) * math.log(m_s / MZ)
    d = b(content)
    if (x[0] - x[1]) * (d[0] - d[1]) <= 0:
        return None
    t = 2 * math.pi * (x[0] - x[1]) / (d[0] - d[1])
    y = x - d / (2 * math.pi) * t
    return m_s * math.exp(t), y[0], y[2] - y[0]


def breaking_scale(content=None):
    """(m_S, M_s, alpha^-1 at M_s) with alpha_2 = alpha_3 at the string scale. M_s = 5.27e17 g_s GeV
    (hep-th/9205070), g_s^2 = 4 pi k alpha_2, k = 2. SM below m_S, ``content`` above."""
    d, m_string = b(content or R6019), 4e17
    for _ in range(50):
        gap = INV - SM / (2 * math.pi) * math.log(m_string / MZ)
        t = 2 * math.pi * (gap[1] - gap[2]) / ((d - SM)[1] - (d - SM)[2])     # ln(M_s / m_S)
        x = gap - (d - SM) / (2 * math.pi) * t
        m_string = 5.27e17 * math.sqrt(8 * math.pi / x[1])
    return m_string * math.exp(-t), m_string, x


def light_adjoints(copies=2, fermions_only=False):
    """Masses of ``copies`` weak triplets and colour octets, above the bare SM, that make the three
    couplings meet at the string scale with k_Y / k_2 = 5/3; and the k_Y the SM alone would need."""
    m_string = 4e17
    for _ in range(50):
        x = INV - SM / (2 * math.pi) * math.log(m_string / MZ)
        m_string = 5.27e17 * math.sqrt(8 * math.pi / x[0])
    unit = (4 / 3, 2.) if fermions_only else (2., 3.)
    masses = [m_string * math.exp(-2 * math.pi * (x[i + 1] - x[0]) / (copies * unit[i]))
              for i in (0, 1)]
    return m_string, masses, 2 * 5 / 3 * x[0] / x[1]


def condensate(inverse, beta, m_string=4.4e17, m_planck=2.4e18):
    """(scale where a hidden group confines, gravitino mass ~ Lambda^3 / M_P^2), one loop, GeV."""
    scale = m_string * math.exp(-2 * math.pi * inverse / beta)
    return scale, scale**3 / m_planck**2


def main():
    for name, inverse, beta in (("third SU(3) without matter", 42.5, 9), ("tree value", 29.1, 9),
                                ("with the 15 family triplets", 42.5, 1.5)):
        print(f"condensate, {name}: Lambda, m_3/2 =", *(f"{x:.0e}" for x in
                                                       condensate(inverse, beta)))
    for name, c in (("couplings 1", 1.), ("tau x bottom, ~1e-2 x 1e-2", 1e-4),
                    ("electron x down, ~3e-6 x 1e-5", 3e-11)):
        print(f"proton: {name}: m_S > {proton_scale(c):.1e} GeV")
    print(f"proton: m_S = 1 TeV needs lambda' lambda'' < {1e6 / proton_scale() ** 2:.0e}")
    partial = {"family": 3, "5 + 5bar": 3, "doublet pair": 1}
    for name, content in (("MSSM", MSSM), ("R6019, all light", R6019),
                          ("R6019 without octets, triplets, charge-one pairs", partial)):
        print(name, "b =", np.round(b(content), 2))
        for m_s in (1e3, 1e7, 1e11):
            r = meeting(content, m_s)
            print(f"   m_S = {m_s:.0e}:", "alpha_1 and alpha_2 do not meet" if r is None else
                  f"M = {r[0]:.1e} GeV, alpha^-1 = {r[1]:.1f}, alpha_3^-1 off by {r[2]:+.1f}")


if __name__ == "__main__":
    main()
