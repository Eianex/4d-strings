# ruff: noqa: E501, E741
r"""The relation between mu, the Yukawa couplings, the forces and the proton when the values that are on have independent charges  (task mass-relation)

lambda: linear function of the charges with lambda(p_i) = ln|v_i| for the values that are on (exists if their charges are independent).  Every term of W without cancellation has size exp(-lambda(charge of its fields)).
Index sums over ALL fields (one component): S3 = 2Q + u + d,  S2 = 3Q + L + Hu + Hd,  SY = Q/3 + 8u/3 + 2d/3 + L + 2e + Hu + Hd  (family sums, plus c, w, y times every extra pair);  equal levels: S3 = S2 = SY / k.
With U = Q + u + 3 Hu, D = Q + d + 3 Hd, E = L + e + 3 Hd, h = Hu + Hd:
   F1   3Q + L = U + D - 4 h - sum (w - c) pair                                                       (product of three QQQL)
   F2   3 (k - 1) h = (k - 5/3) U + (k + 1/3) D - 2 E - sum (w + y - (1 + k) c) pair                      (mu)
   F3   S3 = A / 12  and D = 0 (sum X_i p_i = - A / 12):  - lambda(S3) = sum X_i ln|v_i|                     (the only one that uses D = 0)
Running from m_S to the string scale M, exact in the anomalous dimensions of the matter fields (hep-th/9707133): with G_a = 2 pi / alpha_a + C_a ln alpha_a and the PHYSICAL mu and Yukawa couplings at m_S,
   the wave functions of the light fields enter G in the same index sums, so they drop out of F1-F3, and so do the masses of the extra pairs.
Units: v = (6.12e17 GeV) v^, mu in g 6.12e17 GeV, Yukawa in g, QQQL and uude in g / 6.12e17 GeV; M = 5.27e17 g GeV.
Below m_S: two loops for the gauge couplings, one for the Yukawas; start at M_Z from arXiv:2009.04851 (tables 2, 3, 5).  Gauginos at m_f, higgsinos at mu (or m_S).
Run: python FILE OUT.json
"""
import json
import sys

import numpy as np

MZ, M0, VF = 91.1876, 6.12e17, 246 / 2**.5
G0 = np.array([.357254, .65100, 1.2104])                                 # g', g, g_s at M_Z, full Standard Model
MASS = {"u": np.array([1.23e-3, .620, 168.26]), "d": np.array([2.67e-3, 53.16e-3, 2.839]), "e": np.array([.48307e-3, .101766, 1.72856])}
CKM = {"us": .225, "cb": .0418, "ub": .0037}
C = np.array([0., 2, 3])                                                 # Casimir of the adjoint: Y, weak, colour
BM = np.array([11., 1, -3])                                              # MSSM, hypercharge with Y^2
KS = {"1.3": 1.3, "7/5 (M39, M40)": 7 / 5, "67/45 (M41, M42)": 67 / 45, "1.55": 1.55, "5/3 (M33, M43)": 5 / 3, "2": 2., "3 (M30)": 3.}
CASES = [("gauginos 3 TeV", ms, 3e3) for ms in (1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12)] + [("all at m_S", ms, ms) for ms in (3e3, 1e5, 1e7, 1e9, 1e11)]


def beta(t, y, mf, mh):
    """y = g', g, g_s, then ln of the 9 Yukawa couplings (diagonal)."""
    Q = np.exp(t)
    g2, yy = y[:3]**2, np.exp(2 * y[3:]).reshape(3, 3)
    G, H = Q > mf, Q > mh
    b = np.array([41 / 6, -19 / 6, -7.]) + G * np.array([0, 4 / 3, 2.]) + H * np.array([2 / 3, 2 / 3, 0.])
    B = np.array([[199 / 18, 9 / 2, 44 / 3], [3 / 2, 35 / 6, 12], [11 / 6, 9 / 2, -26.]]) + G * np.diag([0, 64 / 3, 48.]) + H * np.array([[.5, 1.5, 0], [.5, 49 / 6, 0], [0, 0, 0.]])
    a = np.array([[17 / 6, 5 / 6, 5 / 2], [3 / 2, 3 / 2, 1 / 2], [2, 2, 0.]])
    k = 16 * np.pi**2
    dg = y[:3]**3 / k * (b + (B @ g2 - a @ yy.sum(1)) / k)
    T = 3 * yy[0].sum() + 3 * yy[1].sum() + yy[2].sum() + (G and H) * (3 * g2[1] + g2[0]) / 2
    dy = np.array([T - 17 / 12 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2] + 1.5 * (yy[0] - yy[1]),
                   T - 5 / 12 * g2[0] - 9 / 4 * g2[1] - 8 * g2[2] + 1.5 * (yy[1] - yy[0]),
                   T - 15 / 4 * g2[0] - 9 / 4 * g2[1] + 1.5 * yy[2]]) / k
    return np.r_[dg, dy.ravel()]


def low(ms, mf, mh, da3=0., dm=(0, 0, 0)):
    """1/alpha (Y, 2, 3) and ln Yukawa (3 x 3) of the Standard Model at m_S.  da3: shift of alpha_3(M_Z).  dm: shift of ln det of u, d, e."""
    a3 = G0[2]**2 / 4 / np.pi + da3
    y = np.r_[G0[:2], (4 * np.pi * a3)**.5, np.log(np.array([MASS[k] for k in "ude"]) / VF).ravel()]
    cut = sorted({np.log(MZ), np.log(ms), *(np.log(np.clip(m, MZ, ms)) for m in (mf, mh))})
    for t0, t1 in zip(cut[:-1], cut[1:], strict=True):
        n = max(4, int((t1 - t0) / .25))
        s = (t1 - t0) / n
        for i in range(n):
            t = t0 + i * s
            f = lambda u, z, mid=(t0 + t1) / 2: beta(mid, z, mf, mh)         # noqa: E731  (the content is constant inside a piece)
            k1 = f(t, y)
            k2 = f(t, y + s / 2 * k1)
            k3 = f(t, y + s / 2 * k2)
            y = y + s / 6 * (k1 + 2 * k2 + 2 * k3 + f(t, y + s * k3))
    Y = y[3:].reshape(3, 3) + np.array(dm)[:, None] / 3
    return 4 * np.pi / y[:3]**2, Y


def high(ms, mf, mh, x, tb, **k):
    """What F1-F3 need: G_a at m_S, ln det of the three supersymmetric Yukawa matrices over g^3, ln(M / m_S), ln alpha of the string, ln g."""
    ia, Y = low(ms, mf, mh, **k)
    g = (4 * np.pi / x)**.5
    s, c = tb / (1 + tb * tb)**.5, 1 / (1 + tb * tb)**.5
    det = Y.sum(1) - 3 * np.log([s, c, c]) - 3 * np.log(g)
    return {"G": 2 * np.pi * ia - C * np.log(ia), "ia": ia, "Y": Y - np.log([s, c, c])[:, None], "det": det, "t": np.log(5.27e17 * g / ms), "la": -np.log(x), "lg": np.log(g), "x": x, "ms": ms, "g": g}


def pairs(H, w, thr):
    """sum over the extra pairs of (w . index) ln(M / mass), from the forces, with the light wave functions left out.  w: weights of (Y, 2, 3).  thr: string threshold in 1/alpha_a.  Levels enter through w . k = kx."""
    w = np.asarray(w, float)
    return w @ H["G"] - (w @ C) * H["la"] - (w @ BM) * H["t"] - 2 * np.pi * (w @ np.asarray(thr))


def lnmu(H, k, thr=(0, 0, 0)):
    """F2: ln(g M0 / mu)."""
    u, d, e = H["det"]
    return (-(k - 5 / 3) * u - (k + 1 / 3) * d + 2 * e - pairs(H, (1, 1, -(1 + k)), thr)) / (3 * (k - 1))


def lnqqql(H, h, thr=(0, 0, 0)):
    """F1: ln of the product of three QQQL that use every family once, in units (g / M0)^3.  h = ln(g M0 / mu)."""
    u, d, _ = H["det"]
    return u + d + 4 * h + pairs(H, (0, 1, -1), thr)


def entropy(H, h, thr=(0, 0, 0)):
    """F3: sum X_i ln(1 / v^_i)."""
    u, d, _ = H["det"]
    return -u - d - 3 * h + pairs(H, (0, 0, 1), thr) - 2 * np.pi * H["x"]


def ratio(H, h, thr=(0, 0, 0)):
    """F2 written for k_Y: 1 + k_Y = T_em / T_3, each T = 2 pi x level + entropy, from measured numbers and mu alone (electric charge: weights (1, 1, 0))."""
    u, d, e = H["det"]
    return (-8 / 3 * u - 2 / 3 * d - 2 * e - 6 * h + pairs(H, (1, 1, 0), thr)) / (-u - d - 3 * h + pairs(H, (0, 0, 1), thr)) - 1


def at(mu, ms, mf, x=20., tb=2., **kw):
    """(H, ln(g M0 / mu)) with the higgsinos at mu."""
    H = high(ms, mf, min(mu, ms), x, tb, **kw)
    return H, np.log(H["g"] * M0 / mu)


def solve(k, ms, mf, x=20., tb=2., thr=(0, 0, 0), lo=94., **kw):
    """Every mu between lo and m_S with the right k_Y: list, and the k_Y at both ends.  (mu > m_S leaves no light Higgs; mu < lo is excluded.)"""
    g = np.geomspace(lo, ms, 25)
    v = np.array([ratio(*at(m, ms, mf, x, tb, **kw), thr) for m in g]) - k
    r = [float(np.exp(np.interp(0, sorted((v[i], v[i + 1])), [np.log(g[i + j]) for j in np.argsort((v[i], v[i + 1]))]))) for i in range(24) if v[i] * v[i + 1] <= 0]
    return r, (float(v[0] + k), float(v[-1] + k))


def spread(mu, ms, mf, n=400, coef=1., extra=None, seed=0):
    """2.5, 16, 50, 84, 97.5 % of k_Y at given mu.  Always: alpha_3, quark masses, x of the string 10 to 30, tan beta 1 to 10, threshold 0.15 in every 1/alpha.
    coef: largest factor of every diagonal term of the mass matrices and of mu (flat in the logarithm);  extra: [((y, w, c), number of pairs)], the same factor each."""
    r, out, s = np.random.default_rng(seed), [], np.log(coef)
    for _ in range(n):
        H, h = at(mu, ms, mf, r.uniform(10, 30), 10**r.uniform(0, 1), da3=r.normal() * 1e-3, dm=(r.normal() * .19, r.normal() * .11, 0))
        thr = r.normal(size=3) * .15
        H["det"] = H["det"] - r.uniform(-s, s, (3, 3)).sum(1)
        for v, m in extra or ():
            thr = thr - r.uniform(-s, s, m).sum() * np.array(v) / 2 / np.pi     # ln(M / mass) of the pairs is the load of the charges minus ln(coefficient)
        out.append(ratio(H, h + r.uniform(-s, s), thr))
    return [round(float(z), 3) for z in np.percentile(out, (2.5, 16, 50, 84, 97.5))]


def proton(H, h, mf, thr=(0, 0, 0)):
    """ln of the coefficients of Q1 Q1 Q2 L and of u1 u3 d2 e3 in units g / M0, family averages in L, and their bounds.  Bounds (heuristic): dimension six |C| < 6e-32 GeV^-2;
    wino loop alpha_2 / 2 pi x m_f / m_S^2 for QQQL;  higgsino loop y_t y_tau / 16 pi^2 x mu / m_S^2 x V_td for uude (mu at least m_f: gaugino loops with alpha_1 / 2 pi otherwise)."""
    L = lnqqql(H, h, thr) / 3 + np.log(CKM["us"] * CKM["cb"])                   # Q1 against the third family: V_us V_cb
    Y = H["Y"] - H["lg"]
    both = Y[0, 0] + (np.log(CKM["cb"]) + Y[0, 2]) + (np.log(CKM["us"]) + Y[1, 1]) + Y[2, 2] + 2 * h     # T4: QQQL x uude = Yu Yu Yd Ye / mu^2
    a, ms, mu = 1 / H["ia"], H["ms"], H["g"] * M0 * np.exp(-h)
    lim = 6e-32 * M0 / H["g"]
    bl = lim / (a[1] / 2 / np.pi * mf / ms**2)
    br = lim / max(np.exp(H["Y"][0, 2] + H["Y"][2, 2]) / 16 / np.pi**2 * mu / ms**2 * .0087, a[0] / 2 / np.pi * mf / ms**2 * .0087)
    return {"QQQL": L, "uude": both - L, "bound QQQL": np.log(bl), "bound uude": np.log(br), "both": both}


if __name__ == "__main__":
    f = lambda v: float(f"{v:.2g}")                                              # noqa: E731
    out = {"check of the running, Standard Model": {}, "k_Y at mu": {}, "mu (GeV) at k_Y": {}, "band of k_Y": {}, "proton, log10": {}, "gaugino mass": {}, "extra pairs of M43": {}, "M42 as built": {}}
    for q in (1e5, 1e8, 1e12):
        ia, Y = low(q, 1e19, 1e19)
        out["check of the running, Standard Model"][f"{q:.0e}"] = {"g', g, g_s": [round(float(z), 4) for z in (4 * np.pi / ia)**.5], "masses": [[f(z) for z in r] for r in np.exp(Y) * VF]}
    print(json.dumps(out["check of the running, Standard Model"]))
    for nm, ms, mf in CASES:
        key = f"{nm}, m_S = {ms:.0e}"
        MU = [94., *(m for m in (1e3, 1e4, 1e6, 1e8, 1e10) if m < ms), ms]
        out["k_Y at mu"][key] = {f"{m:.0e}": round(float(ratio(*at(m, ms, mf))), 3) for m in MU}
        out["mu (GeV) at k_Y"][key] = {a: [f(z) for z in solve(k, ms, mf)[0]] for a, k in KS.items()}
        out["band of k_Y"][key] = {f"{m:.0e}": {"exact coefficients": spread(m, ms, mf), "factor 3 in the light terms": spread(m, ms, mf, coef=3.)} for m in (94., ms)}
        print(key, out["k_Y at mu"][key], out["mu (GeV) at k_Y"][key], out["band of k_Y"][key], sep="\n   ", flush=True)
        r = {}
        for mu in [m for m in (94., 1e4, 1e6, 1e8, 1e10, 1e12) if m <= ms]:
            H, h = at(mu, ms, mf)
            r[f"{mu:.0e}"] = {a: round(float(v) / np.log(10), 1) for a, v in proton(H, h, mf).items()} | {"a d pair can make QQQL only below (GeV)": f(H["g"] * M0 * np.exp(-proton(H, h, mf)["QQQL"])), "T_3": round(float(entropy(H, h) + 2 * np.pi * H["x"]), 1)} | {"entropy": round(float(entropy(H, h)), 1), "2 pi x": round(2 * np.pi * H["x"], 1)}
            print("     ", f"{mu:.0e}", r[f"{mu:.0e}"])
        out["proton, log10"][key] = r
    for mf in (1e3, 3e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9):                        # which gaugino mass goes with which k_Y
        out["gaugino mass"][f"{mf:.0e}"] = r = {f"m_S = {ms:.0e}": [round(float(ratio(*at(m, ms, mf))), 3) for m in (94., ms)] for ms in (1e7, 1e9, 1e11) if mf <= ms}
        print("m_f", f"{mf:.0e}", "k_Y at mu = 94 GeV, m_S:", r)
    # M43: 1 Q, 1 u, 2 d, 2 H, 1 e, 30 pairs of charge 1/2, 6 triplets of Y = 1/6, 6 doublets of Y = 0 (guarded-build.md)
    ex = [((1 / 3, 3, 2), 1), ((8 / 3, 0, 1), 1), ((2 / 3, 0, 1), 2), ((1, 1, 0), 2), ((2, 0, 0), 1), ((.5, 0, 0), 30), ((1 / 6, 0, 1), 6), ((0, .5, 0), 6)]
    for m in (1e3, 1e10):
        out["extra pairs of M43"][f"m_S = 1e10, mu = {m:.0e}"] = r = {"factor 3 in every term": spread(m, 1e10, 3e3, coef=3., extra=ex), "factor 10": spread(m, 1e10, 3e3, coef=10., extra=ex)}
        print(m, r)
    for mu in (1e13, 1e14):                                                    # low-ky-2.md: mu of M42 before any cancellation
        H = high(1e9, 3e3, 1e9, 20., 2.)
        h = np.log(H["g"] * M0 / mu)
        T3 = entropy(H, h) + 2 * np.pi * H["x"]
        out["M42 as built"][f"{mu:.0e}"] = r = {"k_Y asked": round(float(ratio(H, h)), 3), "log10 of the neutral product that would repair it": round(float((ratio(H, h) - 67 / 45) * T3 / np.log(10)), 1)}
        print(mu, r)
    json.dump(out, open(sys.argv[1], "w"), indent=0)
