# ruff: noqa: E501, E701, E702, E731, E741, UP031, B023
r"""BUILD-brane27: C^3/Delta(27) with the right-handed force of k families already broken at the string  (R17904 to R17909, R17950 to R17959)

1. one loop, by hand: S slope -12 + 6k; window of (m, M_R) with the right force still finite at M_R
2. two loops for the couplings and the three quark vectors C_p (all overlaps 1/2, y^2 = 2 g^2 at M_s): scales and top mass, light Higgs = H of family three
3. what the measured Higgs mass asks of tan beta at each m
4. proton: instanton of a right force of one family
5. kaons: exchange of the Higgs of family one, with the right-handed mixings that the point itself gives
Run: python build_brane27_k.py   (seconds)
"""

import numpy as np
from build_brane3_forces import MEAS, MZ, PI2, run_sm
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

W3 = np.exp(2j * np.pi / 3)
# three unit vectors with |overlap| 1/2 and singular values 1.393, 0.909, 0.484 (a triangle of the nine)
E1, E2 = np.array([0, 1, -1]) / np.sqrt(2), np.array([-1, 0, 1]) / np.sqrt(2)
TRI = [E1.astype(complex), E2.astype(complex), np.array([0, 1, -W3]) / np.sqrt(2)]


def one_loop(k, mr=None):
    """a = ln(m/MZ), c = ln(M_R/m), d = ln(M_s/M_R); mr None = one scale."""
    s0, d0 = PI2 * (MEAS[0] - 3 * MEAS[1] - 2 / 3 * MEAS[2]), PI2 * (MEAS[1] - MEAS[2])
    sl = -12 + 6 * k
    if mr is None:
        a, d = np.linalg.solve([[21, sl], [23 / 6, 6]], [s0, d0]) if k != 2 else (s0 / 21, (d0 - 23 / 6 * s0 / 21) / 6)
        c = 0.0
    else:
        r = np.log(mr / MZ)  # a + c = r
        a, d = np.linalg.solve([[21 - 6, sl], [23 / 6 - 6, 6]], [s0 - 6 * r, d0 - 6 * r])
        c = r - a
    x = MEAS[2] + (7 * a + 3 * (c + d)) / PI2
    return a, c, d, x, x / 3 - 3 * d / PI2


def matter(n):
    """n families with a whole right force. (multiplicity, colour, weak, right doublet?, charge, tag)"""
    f = [(3, 3, 2, 0, 1 / 6, "Q"), (3, 1, 2, 0, -1 / 2, "L")]
    for p in range(3):
        if p >= 3 - n:
            f += [(1, 3, 1, 1, -1 / 6, ("q", p)), (1, 1, 2, 1, 0, ("H", p)), (1, 1, 1, 1, 1 / 2, "R")]
        else:
            f += [(1, 3, 1, 0, -2 / 3, ("u", p)), (1, 3, 1, 0, 1 / 3, ("d", p)), (1, 1, 2, 0, 1 / 2, ("Hu", p)), (1, 1, 2, 0, -1 / 2, ("Hd", p)), (1, 1, 1, 0, 1, "e")]
    return f


def rhs(n, v):
    """d/dln mu of (1/a_1', 1/a_2, 1/a_R, 1/a_3) and of the vectors u_p, d_p (complex 3 x 3 each)."""
    ai, y = v[:4], (v[4:22] + 1j * v[22:40]).reshape(2, 3, 3)
    al = 1 / ai
    n2 = (np.abs(y) ** 2).sum(-1)  # (u or d, p)
    gq = sum(np.outer(y[s, p], y[s, p].conj()) for s in (0, 1) for p in range(3))
    tot, gam = np.zeros(4), {}
    for mult, c, l2, r2, q, tag in matter(n):
        dim = c * l2 * (1 + r2)
        g = -8 * np.pi * (al[0] * q * q + 0.75 * al[1] * (l2 == 2) + 0.75 * al[2] * r2 + 4 / 3 * al[3] * (c == 3))
        if tag == "Q":
            gam["gQ"] = g
            g += np.trace(gq).real / 3
        elif isinstance(tag, tuple):
            s = 1 if tag[0] in ("d", "Hd") else 0
            g += (2 if tag[0] in ("q", "u", "d") else 3) * n2[s, tag[1]]
            gam[tag] = g
        g /= 16 * np.pi**2
        tot += mult * np.array([dim * q * q, dim / 4 * (l2 == 2), dim / 4 * r2, dim / 6 * (c == 3)]) * (1 - 2 * g)
    cas = np.array([0, 2, 2, 3])
    if n:  # each of the n right forces separately
        tot[2] /= n
    out = -(tot - 3 * cas) / (1 - cas * al / PI2) / PI2
    if not n:
        out[2] = 0
    dy = np.zeros_like(y)
    for s in (0, 1):
        for p in range(3):
            whole = p >= 3 - n
            gr = gam["q", p] + gam["H", p] if whole else gam["ud"[s], p] + gam[("Hu", "Hd")[s], p]
            dy[s, p] = (gq @ y[s, p] + (gam["gQ"] + gr) * y[s, p]) / (16 * np.pi**2)
    dy = dy.ravel()
    return np.concatenate([out, dy.real, dy.imag])


def down(k, x, lms, lmr, lm, y2=2.0):
    n = 3 - k
    y = np.sqrt(y2 * 4 * np.pi / x) * np.array([TRI, TRI]).ravel()
    v = np.concatenate([[8 / 3 * x + k * x / 3, x, x / 3, x], y.real, y.imag])
    strong = lambda _, v: v[2] - 0.35
    strong.terminal = True
    s = solve_ivp(lambda _, v: rhs(n, v), (lms, lmr), v, events=strong, rtol=1e-7)
    if s.t[-1] > lmr + 1e-9:
        return None
    v = s.y[:, -1].copy()
    ar = v[2]
    v[0] += n * v[2]
    if lm < lmr - 1e-9:
        v = solve_ivp(lambda _, v: rhs(0, v), (lmr, lm), v, rtol=1e-7).y[:, -1]
    return v, ar


def fit(k, ratio=None, m=None, y2=2.0):
    """Either M_R / m given (then m comes out) or m given (then M_R comes out)."""
    if ratio is not None:
        a, _, d, x, _ = one_loop(k)
        z0 = [x, a + d, a]
    else:
        lm = np.log(m / MZ)
        r = brentq(lambda r: one_loop(k, MZ * np.exp(r))[0] - lm, 1, 30)
        a, c, d, x, _ = one_loop(k, MZ * np.exp(r))
        z0 = [x, a + c + d, r + 0.3]

    def res(z):
        lm_, lmr = (z[2], z[2] + np.log(ratio)) if ratio is not None else (np.log(m / MZ), z[2])
        r = down(k, z[0], z[1], lmr, lm_, y2) if 10 < z[0] < 40 and lm_ <= lmr <= z[1] else None
        if r is None:
            return [50, 50, 50]
        low = run_sm(lm_)
        return [r[0][0] - low[0], r[0][1] - low[1], r[0][3] - low[2]]

    for shift in (0, 0.5, 1, 1.5, 2, 3, 4):  # start with the right force safely finite
        z = fsolve(res, [z0[0], z0[1], z0[2] + (0 if ratio is not None else shift)], full_output=True, xtol=1e-8)[0]
        if max(np.abs(res(z))) < 1e-3:
            break
    else:
        return None
    lm_, lmr = (z[2], z[2] + np.log(ratio)) if ratio is not None else (np.log(m / MZ), z[2])
    v, ar = down(k, z[0], z[1], lmr, lm_, y2)
    y = (v[4:22] + 1j * v[22:40]).reshape(2, 3, 3)
    return dict(m=MZ * np.exp(lm_), MR=MZ * np.exp(lmr), Ms=MZ * np.exp(z[1]), X=z[0], aR=ar, y=y, yt=np.linalg.norm(y[0, 2]))


# ---- known particles, two loops, start of 1307.3536 at 173.34 GeV ----
MT = 173.34


def sm(v):
    lam, y, g3, g2, g1 = v
    k = 1 / (16 * np.pi**2)
    bl = 24 * lam**2 - 6 * y**4 + 3 / 8 * (2 * g2**4 + (g2**2 + g1**2) ** 2) + lam * (12 * y**2 - 9 * g2**2 - 3 * g1**2)
    bl += k * (-312 * lam**3 - 144 * lam**2 * y**2 - 3 * lam * y**4 + 30 * y**6 + 80 * lam * g3**2 * y**2 - 32 * g3**2 * y**4)
    by = 4.5 * y**2 - 8 * g3**2 - 9 / 4 * g2**2 - 17 / 12 * g1**2 + k * (-12 * y**4 + 6 * lam**2 - 12 * lam * y**2 + 36 * g3**2 * y**2 - 108 * g3**4)
    b3 = -7 * g3**3 + k * g3**3 * (-26 * g3**2 + 4.5 * g2**2 + 11 / 6 * g1**2 - 2 * y**2)
    b2 = -19 / 6 * g2**3 + k * g2**3 * (12 * g3**2 + 35 / 6 * g2**2 + 1.5 * g1**2 - 1.5 * y**2)
    b1 = 41 / 6 * g1**3 + k * g1**3 * (44 / 3 * g3**2 + 4.5 * g2**2 + 199 / 18 * g1**2 - 17 / 6 * y**2)
    return k * np.array([bl, y * by, b3, b2, b1])


START = [0.12604, 0.93690, 1.1666, 0.64779, 0.35830]


def up(m, y=START[1]):
    return solve_ivp(lambda _, v: sm(v), (0, np.log(m / MT)), [START[0], y, *START[2:]], rtol=1e-8).y[:, -1]


def top(m, ym):
    v = up(m)
    y = solve_ivp(lambda _, w: sm(w), (np.log(m / MT), 0), [0.1, ym, *v[2:]], rtol=1e-8).y[1, -1]
    return MT + (y - START[1]) / 0.00556


if __name__ == "__main__":
    print("overlaps of the three vectors:", np.round(np.abs([TRI[0].conj() @ TRI[1], TRI[0].conj() @ TRI[2], TRI[1].conj() @ TRI[2]]), 3))
    print("1. one loop, one scale")
    for k in range(3):
        a, c, d, x, ar = one_loop(k)
        print("   k = %d: m = %.2g, M_s = %.2g, X = %.1f, right 1/alpha at M_R = %.2f" % (k, MZ * np.exp(a), MZ * np.exp(a + d), x, ar))
    print("   k = 1, M_R apart from m:")
    for mr in (1e5, 1.3e5, 2e5, 5e5, 1e6, 2e6):
        a, c, d, x, ar = one_loop(1, mr)
        print("      M_R = %.1e: m = %.2g, M_s = %.2g, right 1/alpha = %.2f" % (mr, MZ * np.exp(a), MZ * np.exp(a + c + d), ar))
    print("2. two loops: scales and top, light Higgs = the one of family three, large tan beta")
    rows = [(0, dict(ratio=1.0)), (0, dict(m=1e5)), (0, dict(m=1e4)), (0, dict(m=2e3)), (1, dict(m=1e4)), (1, dict(m=5e3)), (1, dict(m=3e3)), (1, dict(m=2e3)), (1, dict(m=1e3))]
    for k, kw in rows:
        r = fit(k, **kw)
        if r is None:
            print("   k = %d %s: no solution with a finite right force" % (k, kw)); continue
        need = up(r["m"])[1]
        print("   k = %d: m = %.2g, M_R = %.2g, M_s = %.2g, X = %.1f, right 1/alpha(M_R) = %.2f, y_top(m) = %.2f -> top %.0f GeV; needed %.2f, share %.2f" % (k, r["m"], r["MR"], r["Ms"], r["X"], r["aR"], r["yt"], top(r["m"], r["yt"]), need, need / r["yt"]))
    print("3. Higgs mass: lambda(m) from the measured mass against (g2^2 + gY^2)/8 cos^2(2 beta), no superpartner corrections")
    for m in (2e3, 5e3, 1e4, 2e4, 1e5, 2.5e6):
        v = up(m)
        c2 = v[0] / ((v[3] ** 2 + v[4] ** 2) / 8)
        tb = "tan beta %.1f" % np.tan(0.5 * np.arccos(-np.sqrt(c2))) if 0 <= c2 <= 1 else "tree value too small, superpartners must add %.0f per cent" % (100 * (c2 - 1))
        print("   m = %.1e: lambda %.4f, cos^2(2 beta) = %.2f, %s" % (m, v[0], c2, tb))
    for m in (1e4, 2.5e6):
        v = up(m)
        lam = solve_ivp(lambda _, w: sm(w), (np.log(m / MT), 0), [(v[3] ** 2 + v[4] ** 2) / 8, *v[1:]], rtol=1e-8).y[0, -1]
        print("   large tan beta at m = %.1e: Higgs %.0f GeV (measured top; tree value at m)" % (m, 125.15 + (lam - START[0]) / 0.00206))
    print("4. proton: GeV^-2; bound from 2.4e34 years = %.0e" % (np.sqrt(6.58e-25 / (2.4e34 * 3.156e7) * 32 * np.pi / 0.938) / 0.3))
    r = fit(0, ratio=1.0)
    size = np.exp(-PI2 * r["aR"]) / r["MR"] ** 2
    print("   k = 0, family one: exp(-2 pi/alpha)/M_R^2 = %.0e, times a prefactor between 1e-4 and 1: %.0e to %.0e" % (size, 1e-4 * size, size))
    GF, loop = 1.166e-5, 4 / (16 * np.pi**2)
    close = (GF * loop * 1.0 * 0.06 * 0.22 * 0.22 * 5) * (GF * loop * 1.0 * 0.106 * 0.22 * 5)
    for m in (1e3, 2e3):
        r = fit(1, m=m)
        if r is None:
            continue
        s1, s2 = np.exp(-PI2 * r["X"] / 3) / r["Ms"] ** 2, np.exp(-PI2 * r["aR"]) / r["MR"] ** 2
        print("   k = 1, m = %.0e: family one %.0e ; family two (c c s mu) %.0e, closed with two weak loops of about %.0e: %.0e" % (m, s1, s2, close, s2 * close))
    for r in (fit(0, ratio=1.0), fit(1, m=2e3)):
        print("   m = %.1e: largest mass of two Higgses from an instanton of a small node at the point, M_s exp(-2 pi X/3) = %.0e GeV; 100 GeV needs an action of %.0f" % (r["m"], r["Ms"] * np.exp(-PI2 * r["X"] / 3), np.log(r["Ms"] / 100)))
    print("5. kaons, right-handed mixings from the point itself; bounds of 0707.0636 on C4: real 3.6e-15, imaginary 1.8e-17 GeV^-2")
    for k, kw in ((0, dict(ratio=1.0)), (0, dict(m=1e5)), (1, dict(m=2e3)), (1, dict(m=1e3))):
        r = fit(k, **kw)
        if r is None:
            continue
        yd = r["y"][1].T  # rows Q_a, columns d_p
        n = np.linalg.norm(yd, axis=0)
        M = yd / n @ np.diag([1e-3 / 0.5, 0.019 / 0.8, 1.0])
        ul, s, vh = np.linalg.svd(M)
        L, R = ul[:, ::-1], vh.conj().T[:, ::-1]  # d, s, b
        c4 = 0
        for p in (0, 1):  # exchange of the two heavy Higgses
            a = (L.conj().T @ yd[:, p])[:, None] * R[p, :][None, :]
            c4 += a[1, 0] * a[0, 1].conj()
        cb = sum(((L.conj().T @ yd[:, p])[2] * R[p, 0]) * ((L.conj().T @ yd[:, p])[0] * R[p, 2]).conj() for p in (0, 1))
        v2 = r["MR"] ** 2 / (4 * np.pi / r["aR"] / 2)  # v_R^2 from M_W' = g v / sqrt 2
        th = abs(R[0, 0].conj() * R[0, 1])
        print("   k = %d, m = %.1e: d/s %.3f s/b %.3f; |C4| = %.1e / m_H^2 = %.1e; m_H above %.1e (real), %.1e (imaginary, phase one); right mixing d-s %.3f" % (k, r["m"], s[2] / s[1], s[1] / s[0], abs(c4), abs(c4) / r["m"] ** 2, np.sqrt(abs(c4) / 3.6e-15), np.sqrt(abs(c4) / 1.8e-17), th))
        print("      B_d: |C4| = %.1e against 2.1e-13; right photon-like boson: C1 = %.1e (mixing of the point), %.1e (mixing 0.22) against 9.6e-13 real, 4.4e-15 imaginary" % (abs(cb) / r["m"] ** 2, th**2 / 2 / v2, 0.22**2 / 2 / v2))
