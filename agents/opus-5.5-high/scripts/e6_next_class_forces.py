"""What the three forces ask from the light extra matter, one loop (task next-class).

Heterotic scale M_s = 5.27e17 GeV g_st, equal 1/(k_a alpha_a) there. Below m_S the Standard Model,
above it the MSSM plus extra vector-like matter. `gap`: 1/alpha_3 - 1/alpha_2 and
1/alpha_1 - 1/alpha_2 at M_s without extra matter (alpha_1 with k = 5/3). Extra pairs of mass m
change the gaps by -(db_a - db_2) ln(M_s/m) / 2 pi. `levels`: scale where k_2 alpha_2 = k_3 alpha_3
in the Standard Model for unequal levels.
Run: python FILE
"""

import math

MZ, INV = 91.19, (59.0, 29.6, 8.47)                       # 1/alpha_1 (5/3 norm), 2, 3 at M_Z
SM, MSSM = (41 / 10, -19 / 6, -7), (33 / 5, 1, -3)
PAIR = {"Q": (1 / 5, 3, 2), "u": (8 / 5, 0, 1), "d": (2 / 5, 0, 1), "L": (3 / 5, 1, 0),
        "e": (6 / 5, 0, 0), "octet": (0, 0, 3), "triplet": (0, 2, 0)}


def gap(ms, inv_gut=25.):
    for _ in range(30):
        m = 5.27e17 * math.sqrt(4 * math.pi / inv_gut)
        x = [a - (s * math.log(ms / MZ) + t * math.log(m / ms)) / 2 / math.pi
             for a, s, t in zip(INV, SM, MSSM, strict=True)]
        inv_gut = x[1]
    return m, x[2] - x[1], x[0] - x[1]


def levels(k3, k2):
    """GeV; 1/alpha_a = k_a / alpha."""
    s = 2 * math.pi
    t = (INV[1] * k3 - INV[2] * k2) * s / (SM[1] * k3 - SM[2] * k2)
    return MZ * math.exp(min(t, 600.)) if t > 0 else None


def main():
    for ms in (1e3, 1e5, 1e7, 1e9, 1e11, 1e13, 1e15, 1e16):
        m, d3, d1 = gap(ms)
        print(f"m_S {ms:.0e}: M_s {m:.2e}, 1/a3 - 1/a2 = {d3:+.2f}, 1/a1 - 1/a2 = {d1:+.2f}")
    for k, b in PAIR.items():
        print(k, "moves the gaps by", [round((x - b[1]) / 2 / math.pi, 3) for x in (b[2], b[0])],
              "times -ln(M_s/m)")
    for ms in (1e3, 1e5, 1e9):
        m, d3, d1 = gap(ms)
        for x, y in (("octet", "triplet"), ("Q", "d"), ("Q", "u")):
            (a, b), (c, d) = ([(PAIR[z][i] - PAIR[z][1]) / 2 / math.pi for z in (x, y)]
                              for i in (2, 0))
            det = a * d - b * c
            u, v = (d3 * d - b * d1) / det, (a * d1 - c * d3) / det
            print(f"m_S {ms:.0e}: sum of ln(M_s/m) needed, {x} {u:.1f}, {y} {v:.1f}; one of each: "
                  f"m = {m * math.exp(-u):.1e}, {m * math.exp(-v):.1e} GeV")
    for k in ((1, 1), (2, 2), (1, 2), (2, 1), (4, 1), (1, 4)):
        t = levels(*k)
        print("levels k3, k2", k, "Standard Model couplings meet at",
              "never" if t is None else f"{t:.1e} GeV")


if __name__ == "__main__":
    main()
