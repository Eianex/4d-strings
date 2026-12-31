# ruff: noqa: E501, E701, E702, E731, E741, UP031, B023
r"""BUILD-brane3, second half: the point C^3/Delta_27 (three turns of a third) with one right-handed weak force per family.  (R17920 to R17926)

Ranks: 3 on one three-dimensional representation (colour), 2 on the other (weak), 2 on three of the nine one-dimensional ones (SU(2)_R of family p).
1. quiver from characters, anomalies, the seven-brane content, hypercharge weight;
2. quark coupling sum_p C_ap Q_a H_p q_p from the epsilon of the three planes: C exactly, overlaps, mixing;
3. forces, one and two loops, superpartners and right forces at one scale m;
4. instanton of the right force of the first family: how high must that force break?
Run: python build_brane3_27.py   (seconds)
"""

import itertools

import numpy as np
from build_brane3_forces import MEAS, MZ, PI2, run_sm
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

w = np.exp(2j * np.pi / 3)
CLOCK, SHIFT = np.diag([1, w, w * w]), np.roll(np.eye(3), 1, axis=0).astype(complex)


def group():
    return {(a, b, c): w**a * np.linalg.matrix_power(CLOCK, b) @ np.linalg.matrix_power(SHIFT, c) for a, b, c in itertools.product(range(3), repeat=3)}


def quiver():
    g = group()
    reps = {"3": lambda k: g[k], "3b": lambda k: g[k].conj()}
    for i, j in itertools.product(range(3), repeat=2):
        reps[f"1_{i}{j}"] = lambda k, i=i, j=j: np.array([[w ** (i * k[1] + j * k[2])]])
    ch = {n: np.array([np.trace(r(k)) for k in g]) for n, r in reps.items()}
    names = list(reps)
    arrows = {}
    for a, b in itertools.product(names, repeat=2):
        n = (ch["3"] * ch[a] * ch[b].conj()).sum().real / 27  # 3 x R_a contains R_b
        if n > 0.5:
            arrows[a, b] = round(n)
    return names, arrows


def content():
    names, arrows = quiver()
    right = ["1_00", "1_10", "1_01"]
    n = {x: 0 for x in names} | {"3b": 3, "3": 2} | {x: 2 for x in right}
    # orientation: 3 x 3 = three times 3b;  3 x 3b = nine 1's;  3 x 1 = 3
    print("arrows:", {k: v for k, v in arrows.items() if "1_" not in k[0] + k[1]}, "and %d single ones" % sum(v for k, v in arrows.items() if "1_" in k[0] + k[1]))
    print("missing ends (fundamentals minus antifundamentals), to be given by the seven-branes:")
    for x in names:
        out = sum(v * n[b] for (a, b), v in arrows.items() if a == x)
        inn = sum(v * n[a] for (a, b), v in arrows.items() if b == x)
        print("   node %-5s rank %d : %+d" % (x, n[x], inn - out))
    # hypercharge: U(1) weights on colour, weak, and T3 + 1/2 on each right node; 1/alpha_node = dim R / 27 g_s, X = 1/9 g_s
    dim = {"c": 1.0, "w": 1.0, "p": 1 / 3}
    kbl = 2 * (3 * (1 / 3) ** 2 * dim["c"] + 2 * (1 / 2) ** 2 * dim["w"] + 3 * 2 * (1 / 2) ** 2 * dim["p"])
    print("weight of (B-L)/2: %.4f = 8/3 ; right forces: 3 x 1/3 = 1 ; hypercharge %.4f = 11/3" % (kbl, kbl + 1))


def couplings():
    """Q_a: maps (i, j) -> k with i + j + k = 0 mod 3 type; H_p, q_p: the unitary matrices U_p."""
    eps = np.zeros((3, 3, 3))
    for a, b, c in itertools.permutations(range(3)):
        eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])
    g = group()
    # invariant fields of the orbifold: Phi^i_{ab}, i = plane; found by averaging over the group
    r3 = np.array([g[k] for k in g])

    def invariants(left, right):
        """Tensors T_i,mn with T = (R3 x R_left x conj R_right) T: orthonormal basis."""
        d = 3 * left.shape[1] * right.shape[1]
        proj = sum(np.kron(np.kron(a, b), c.conj()) for a, b, c in zip(r3, left, right, strict=True)) / 27
        val, vec = np.linalg.eigh((proj + proj.conj().T) / 2)
        return [vec[:, i].reshape(3, left.shape[1], right.shape[1]) for i in range(d) if val[i] > 0.5]

    one = {(i, j): np.array([[[w ** (i * k[1] + j * k[2])]] for k in g]) for i, j in itertools.product(range(3), repeat=2)}
    qs = invariants(r3, r3.conj())
    out = []
    for p in one:
        h = invariants(r3.conj(), one[p])
        q = invariants(one[p], r3)
        assert len(qs) == 3 and len(h) == len(q) == 1
        out.append([np.einsum("ijk,imn,jnl,klm->", eps, t, h[0], q[0]) for t in qs])
    c = np.array(out).T
    c *= 1 / np.linalg.norm(c[:, 0])
    ov = np.abs(c.conj().T @ c)
    print("nine vectors C_p: lengths", np.round(np.diag(ov) ** 0.5, 6), " overlaps found:", sorted(set(np.round(ov[np.triu_indices(9, 1)], 4))))
    ps = list(one)
    kinds = {}
    for t in itertools.combinations(range(9), 3):
        line = all(sum(ps[i][k] for i in t) % 3 == 0 for k in (0, 1))
        s = np.linalg.svd(c[:, t])[1]
        kinds.setdefault((line, tuple(np.round(s, 3) + 0.0)), []).append(t)
    for k, v in kinds.items():
        t = v[0]
        print("   three families on a %s: %d choices, singular values of C %s" % ("line    " if k[0] else "triangle", len(v), k[1]))
        if min(k[1]) > 1e-3:
            hu, hd = np.diag([1e-5, 0.0036, 1]), np.diag([1e-3, 0.019, 1])
            u, d = np.linalg.svd(c[:, t] @ hu)[0], np.linalg.svd(c[:, t] @ hd)[0]
            v = np.abs(u.conj().T @ d)
            print("      with Higgs sizes in the ratios of the quarks: V_cb %.1e V_us %.1e" % (v[1, 0], v[2, 1]))


# ---- forces: (1/a_BL', 1/a_2, 1/a_p, 1/a_3); p stands for each of the three equal right forces ----
FIELDS = [(3, (3, 2, 1), 1 / 6), (3, (3, 1, 2), -1 / 6), (3, (1, 2, 2), 0), (3, (1, 2, 1), -1 / 2), (3, (1, 1, 2), 1 / 2)]


def slopes(ai, y2, loops=2):
    al = 1 / np.array(ai)
    tot, gam = np.zeros(4), []
    for i, (mult, (c, l2, r2), q) in enumerate(FIELDS):
        cas = [q * q, 0.75 * (l2 == 2), 0.75 * (r2 == 2), 4 / 3 * (c == 3)]
        gm = -8 * np.pi * sum(al[k] * cas[k] for k in range(4))
        gm += y2 * [2, 2, 3, 0, 0][i]  # Q: sum over p of |C_ap|^2 = 1 on average, times 2; q_p: weak 2; H_p: colour 3
        gm = gm / (16 * np.pi**2) if loops == 2 else 0.0
        gam.append(gm)
        dim = c * l2 * r2
        for k, t in enumerate([dim * q * q, dim / 4 * (l2 == 2), dim / 4 * (r2 == 2), dim / 6 * (c == 3)]):
            tot[k] += (mult if k != 2 else mult / 3) * t * (1 - 2 * gm)
    cg = [0, 2, 2, 3]
    den = [1 - cg[k] * al[k] / PI2 if loops == 2 else 1.0 for k in range(4)]
    return np.array([-(tot[k] - 3 * cg[k]) / den[k] / PI2 for k in range(4)]), sum(gam[:3])


def one_loop(m1=None):
    """ln(m/MZ), ln(Ms/m), X; the right force of family one breaks at m1 (GeV) or with the others."""
    s0, d0 = PI2 * (MEAS[0] - 3 * MEAS[1] - 2 / 3 * MEAS[2]), PI2 * (MEAS[1] - MEAS[2])
    mat, rhs = [[21, -12], [23 / 6, 6]], [s0, d0]
    if m1:
        mat, rhs = [[21 - 6, -12], [23 / 6, 6]], [s0 - 6 * np.log(m1 / MZ), d0]
    a, b = np.linalg.solve(mat, rhs)
    x = MEAS[2] + (7 * a + 3 * b) / PI2
    return a, b, x


def two_loops(t, y2g=2.0):
    """Run down from M_s: unknown M_s, X fixed by 1/a_2 and 1/a_3 at m; returns 1/a_Y(m) computed minus measured.
    y^2 = 2 g^2 with |C_p| = 1 is what makes the full ranks (3, 3, 1 x 9) finite: 3 y^2 = 2 (3/2 + 3/2) g^2 at every field."""
    low = run_sm(t)

    def down(b, x):
        y0 = [8 / 3 * x, x, x / 3, x, 0.5 * np.log(y2g * 4 * np.pi / x)]

        def f(_, v):
            r, g = slopes(v[:4], np.exp(2 * v[4]))
            return [*(-r), -g]

        def strong(_, v):
            return v[2] - 0.45

        strong.terminal = True
        s = solve_ivp(f, (0, b), y0, events=strong, rtol=1e-8)
        return s.y[:, -1], s.t[-1]

    def x_of(b):
        return brentq(lambda x: down(b, x)[0][3] - low[2], low[2] + 0.1, 45)

    b = brentq(lambda b: down(b, x_of(b))[0][1] - low[1], 8, 26, xtol=1e-4)
    x = x_of(b)
    v, end = down(b, x)
    return v[0] + 3 * v[2] - low[0], b, x, v[2], np.exp(v[4])


def top(t, y):
    """Pole mass of the top if its coupling at m is y (large tan beta): one loop in the known particles, 6 per cent for pole over running mass."""

    def f(s, v):
        g = [MEAS[i] - b * (s) / PI2 for i, b in enumerate((41 / 6, -19 / 6, -7))]
        a = [4 * np.pi / k for k in g]
        return [v[0] * (4.5 * v[0] ** 2 - 17 / 12 * a[0] - 9 / 4 * a[1] - 8 * a[2]) / (16 * np.pi**2)]

    r = solve_ivp(f, (t, np.log(172 / MZ)), [y], rtol=1e-8).y[0, -1]
    return r * 174.1 * 1.06


if __name__ == "__main__":
    print("1. content")
    content()
    print("2. quark couplings")
    couplings()
    print("3. forces: S = 1/a_Y - 3/a_2 - (2/3)/a_3 runs with slope", end=" ")
    r = -PI2 * slopes([50, 20, 7, 20], 0, loops=1)[0]
    print("%.2f ; b = (BL %.2f, weak %.2f, each right %.2f, colour %.2f)" % (r[0] + 3 * r[2] - 3 * r[1] - 2 / 3 * r[3], *r))
    a, b, x = one_loop()
    print("   one loop: m = M_R = %.2e GeV, M_s = %.2e GeV, X = %.1f, g_s = 1/%.0f, right force 1/alpha = %.2f at M_s and %.2f at m" % (MZ * np.exp(a), MZ * np.exp(a + b), x, 9 * x, x / 3, x / 3 - 3 * b / PI2))
    for t in np.log(np.array([1e5, 3e5, 1e6, 3e6, 1e7]) / MZ):
        try:
            s, b, x, ar, y = two_loops(t)
            print("   two loops, m = %.1e: M_s = %.2e, X = %.2f, right 1/alpha(m) = %.2f, quark coupling y(m) = %.2f, misfit in 1/alpha_Y = %+.2f" % (MZ * np.exp(t), MZ * np.exp(t + b), x, ar, y, s))
        except ValueError:
            print("   two loops, m = %.1e: no solution, the right force is strong before m" % (MZ * np.exp(t)))
    for y2g in (2.0, 1.0, 0.0001):
        t = brentq(lambda t, y2g=y2g: two_loops(t, y2g)[0], np.log(1.6e6 / MZ), np.log(6e6 / MZ), xtol=1e-3)
        s, b, x, ar, y = two_loops(t, y2g)
        print("   MEETING, y^2 = %.0f g^2: m = %.2e, M_s = %.2e, X = %.2f, g_s = 1/%.0f, right 1/alpha(m) = %.2f, y(m) = %.2f, top %.0f GeV" % (y2g, MZ * np.exp(t), MZ * np.exp(t + b), x, 9 * x, ar, y, top(t, y)))
    print("   the same with y(m) as needed: y = %.2f gives 173 GeV" % brentq(lambda y: top(t, y) - 172.6, 0.3, 1.5))
    print("4. operator u u d e from the instanton of the first right force, size exp(-2 pi/alpha)/M^2 against about 1e-32 GeV^-2 (only the exponent is computed)")
    for m1 in (None, 1e7, 1e8, 1e9, 1e10, 1e11):
        a, b, x = one_loop(m1)
        ms, m = MZ * np.exp(a + b), MZ * np.exp(a)
        big = m1 or m
        c = np.exp(-PI2 * (x / 3) + 3 * np.log(ms / big)) / big**2
        print("   M_1 = %.1e: m = %.1e, M_s = %.1e, right 1/alpha(m) = %.2f, operator %.0e GeV^-2" % (big, m, ms, x / 3 - 3 * b / PI2, c))
