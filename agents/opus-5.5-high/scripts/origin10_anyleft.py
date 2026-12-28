# ruff: noqa: E501, E731, E741
r"""D = 8, order 3, ANY left side (lattice or not): only SU(3)^9 and SU(9)^2 x U(1)^2 have no tachyon and violate C (task origin-10).

Replace the three right blocks by A2 at level 1: the string becomes a holomorphic theory M of central charge 24 (bosonic) with K = A2,1^3 among its currents.
1. dim V_1 = d > 24 (K is not abelian), so V_1 is semisimple of central charge 24 and every factor g_k has h/k = (d - 24)/24 (Schellekens 1993, Dong-Mason 2004: literature).
2. A2 at level 1 lies in one factor of level 1 with Dynkin index 1.  A current that is charged under exactly one of the three A2 is a tachyon.
3. Level 1 factors without such a current: A2 (one), A5 (two), E6 (two), A8 (three), and E6, E7, E8 with three, which contain a current charged under all three: then
   the right fermion is free, p pairs with -p and C is not violated.  B_n: the short root e_i.  D_n, n > 3: e_i + e_j.  F4, G2: short roots.  C_n: no A2 of index 1 (long roots orthogonal).
4. So the three A2 fill A8, or three A2, or a mixture of A2, A5, E6 with equal h: only h = 3 (three A2; d = 96) or h = 9 (A8; d = 240).
This program solves the count for the rest: factors g_k with h/k fixed, dimensions and central charges adding up.
Run: python FILE
"""
from fractions import Fraction as Fr


def algebras(top=30):
    out = {}
    for n in range(1, top):
        out[f"A{n}"] = (n * (n + 2), n + 1)
        if n >= 2:
            out[f"C{n}"] = (n * (2 * n + 1), n + 1)
        if n >= 3:
            out[f"B{n}"] = (n * (2 * n + 1), 2 * n - 1)
        if n >= 4:
            out[f"D{n}"] = (n * (2 * n - 1), 2 * n - 2)
    return out | {"E6": (78, 12), "E7": (133, 18), "E8": (248, 30), "F4": (52, 9), "G2": (14, 4)}


def rest(h, d):
    """All multisets of factors g_k, k = (dual Coxeter)/h, with total dimension d."""
    f = sorted((dim, name, cox // h) for name, (dim, cox) in algebras().items() if cox % h == 0 and dim <= d)
    sol = []

    def go(i, left, acc):
        if not left:
            sol.append(acc)
            return
        for j in range(i, len(f)):
            if f[j][0] <= left:
                go(j, left - f[j][0], [*acc, f"{f[j][1]},{f[j][2]}"])

    go(0, d, [])
    return sol


def central(names):
    a = algebras()
    return sum((Fr(int(n.split(",")[1]) * a[n.split(",")[0]][0], int(n.split(",")[1]) + a[n.split(",")[0]][1]) for n in names), Fr(0))


if __name__ == "__main__":
    for h, fixed, d in ((3, ["A2,1"] * 3, 96), (9, ["A8,1"], 240)):
        used = sum(algebras()[x.split(",")[0]][0] for x in fixed)
        print("h/k =", h, "fixed", fixed, "rest of dimension", d - used)
        for s in rest(h, d - used):
            print("   ", s, "central charge", central(fixed + s))
