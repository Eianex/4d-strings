# ruff: noqa: E501
"""551D40AD725A, best degree-7 point: forces, proton and neutrinos by a second code (task 551d-second, second part).

Own term lists (rules G, S, H, P, N of b565_second_terms, hidden-group invariance of s551d_second.Full), own running of the couplings, own code of the proton
rates from the formulas stated in the header of the first code's a2cubed_28_qqql.py, own neutrino matrices. Imports nothing of the first code.
  terms  CERT DIR            QQD, ueD, QLd', ud'd, N N, L H_u N to total degree 8; QQQL, uude to 10; dimension-4 operators (expected none)
  forces DIR                 the running alone: checks of the code, their stored chosen masses, windows
  count  CERT DIR DRAWS      per draw and for both laws: pair masses, forces, proton, neutrinos, all items
Memory: stops itself above 190 MB of private bytes (b565_second_terms.guard).
"""

import gzip
import itertools
import json
import sys
from collections import Counter
from math import log, pi
from pathlib import Path

import mpmath as mp
import numpy as np
import s551d_second as s

bt, be = s.bt, s.be
say = bt.say
MS, GST, VH = s.MS, s.GST, 174.0


def legs_of(c, x):
    g = lambda t, w, p=None: [(k, c.comp(k, *w)) for k in c.by[t] if p is None or x[k] == p]  # noqa: E731
    n_odd = [(k, c.top[k]) for k in c.by["1"] if x[k] == 1]
    return {"A": (g("Q", (0, 1, 1), 0), g("Q", (1, -1, -1), 0), g("db", (-1, 0, 0), 0)), "Ap": (g("u", (0, -1, 0)), g("e", (0, 0, 0)), g("db", (0, 1, 0), 0)),
            "B": (g("Q", (0, 1, 1), 0), g("L", (0, 0, -1), 0), g("d", (0, -1, 0), 0)), "Bp": (g("u", (1, 0, 0)), g("d", (-1, 1, 0), 1), g("d", (0, -1, 0), 0)),
            "F": (g("Q", (0, 1, 1), 0), g("Q", (1, -1, -1), 0), g("Q", (-1, 0, 1), 0), g("L", (0, 0, -1), 0)), "R": (g("u", (1, 0, 0)), g("u", (-1, 1, 0)), g("d", (0, -1, 0), 1), g("e", (0, 0, 0))),
            "MN": (n_odd, n_odd), "yn": (g("L", (0, 0, -1), 0), g("H", (0, 0, 1), 1), n_odd)}


SYM = {"A": True, "F": True, "MN": True}
TOTAL = {"A": 8, "Ap": 8, "B": 8, "Bp": 8, "F": 10, "R": 10, "MN": 8, "yn": 8}
# dimension-4 operators on any components: legs of odd total parity, which the vevs (all even) cannot repair
DIM4 = {"u d d": (("u", (1, 0, 0)), ("d", (-1, 1, 0)), ("d", (0, -1, 0))), "Q d L": (("Q", (0, 1, 1)), ("d", (0, -1, 0)), ("L", (0, 0, -1))), "L L e": (("L", (0, 0, 1)), ("L", (0, 0, -1)), ("e", (0, 0, 0))), "H L": (("H", (0, 0, 1)), ("L", (0, 0, -1)))}


def terms(cert_path, out):
    c, cert, f62, x, _ = bt.setup(cert_path)
    j, f = bt.Join(c, f62), np.array(f62)
    say("levels ready")
    full = s.Full(c, range(len(c.q)))
    lg = legs_of(c, x)
    res, rows = {}, []
    for name, legs in lg.items():
        cnt, drop = Counter(), Counter()
        for e, z in enumerate(itertools.product(*legs)):
            if SYM.get(name) and z[0][0] > z[1][0]:
                continue
            assert sum(x[k] for k, _ in z) % 2 == 0
            st = [i for _, i in z]
            extra = int(sum(int(c.hq[i]) for i in st)) & bt.MASK
            for k in range(0 if len(z) >= 3 else 1, TOTAL[name] - len(z) + 1):
                p = j.solve(extra, k)
                if not len(p):
                    continue
                ok, flag, _ = c.rules(np.c_[np.tile(st, (len(p), 1)), f[p]])
                for row, fl in zip(np.sort(p[ok], axis=1).tolist(), flag[ok].tolist(), strict=True):
                    keep = full.inside([*st, *f[row].tolist()])
                    rows.append((name, e, k, bool(fl), bool(keep), row))
                    d = len(z) + k
                    cnt[d] += 1
                    drop[d] += int(fl and keep)
                    cnt[f"kept {d}"] += int(keep)
            bt.guard()
        res[name] = {"shape": [len(a) for a in legs], "terms by total degree (all; kept = inside a true invariant)": {str(k): v for k, v in sorted(cnt.items(), key=lambda t: str(t[0]))},
                     "flagged by rule I but inside a true invariant, by total degree": {str(k): v for k, v in sorted(drop.items()) if v}}
        say(name, json.dumps(res[name]))
    # dimension 4: every entry of odd parity, hash hits (rule G alone) with 0 to 4 vevs
    d4 = {}
    for name, op in DIM4.items():
        ll = [[(k, c.comp(k, *w)) for k in c.by[r]] for r, w in op]
        hits = odd = 0
        for z in itertools.product(*ll):
            if sum(x[k] for k, _ in z) % 2 == 0:
                continue
            odd += 1
            extra = int(sum(int(c.hq[i]) for _, i in z)) & bt.MASK
            hits += sum(len(j.solve(extra, k)) for k in range(0, 5))
        d4[name] = {"entries of odd parity": odd, "terms with 0 to 4 even vevs allowed by charge conservation": hits}
    res["dimension 4"] = d4
    say(json.dumps(d4))
    with gzip.open(Path(out) / "check_terms.json.gz", "wt", encoding="utf8") as h:
        json.dump({"legs": {n: [[[list(k), int(i), int(x[k])] for k, i in a] for a in legs] for n, legs in lg.items()}, "rows": rows}, h, separators=(",", ":"))
    (Path(out) / "check_term_counts.json").write_text(json.dumps(res, indent=1))


# ---------------------------------------------------------------- running of the couplings
B_SM, B_MSSM = np.array([41 / 10, -19 / 6, -7.0]), np.array([33 / 5, 1.0, -3.0])
BB_SM = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
BB_MSSM = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])
CT_SM, CT_MSSM = np.array([17 / 10, 3 / 2, 2.0]), np.array([26 / 5, 6.0, 4.0])
YG_SM, YG_MSSM = np.array([17 / 20, 9 / 4, 8.0]), np.array([13 / 15, 3.0, 16 / 3])
FMS = 10 ** np.arange(3.4, 12.01, 0.4)
XS = np.arange(5.6, 14.001, 0.05)
MZ = 91.19
KLEV = np.array([10 / 3, 2.0, 2.0])                                      # levels of (Y, weak, colour)
# (index colour x dim weak, index weak x dim colour, dim x Y^2) per chiral multiplet, and chiral multiplets in a pair
TYPES = {"Q": ((0.5 * 2, 0.5 * 3, 6 / 36), 2), "d": ((0.5, 0, 3 * 4 / 36), 2), "e": ((0, 0, 1.0), 2), "L": ((0, 0.5, 2 * 9 / 36), 2), "octet": ((3.0, 0, 0), 1), "W3": ((0, 2.0, 0), 1), "u": ((0.5, 0, 3 * 16 / 36), 2)}


def end_of(x):
    return log(5.27e17) + 0.5 * np.log(4 * pi / np.asarray(x, float))


def rge(y, b, bb, ct, yg, y6):
    """d/dt of (1/alpha_1, 1/alpha_2, 1/alpha_3, y_t), alpha_1 in the SU(5) normalisation; two loops for the gauge couplings, one for y_t."""
    a = 1 / y[..., :3]
    yt2 = y[..., 3] ** 2
    d = np.empty_like(y)
    d[..., :3] = -b / 2 / pi - (a @ bb.T) / 8 / pi**2 + ct * yt2[..., None] / 32 / pi**3
    d[..., 3] = y[..., 3] / 16 / pi**2 * (y6 * yt2 - (4 * pi * a) @ yg)
    return d


def run_to(y, t0, t1, coef, steps=400):
    h = (t1 - t0) / steps
    for _ in range(steps):
        k1 = rge(y, *coef)
        k2 = rge(y + h[..., None] / 2 * k1, *coef)
        k3 = rge(y + h[..., None] / 2 * k2, *coef)
        k4 = rge(y + h[..., None] * k3, *coef)
        y = y + h[..., None] / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y


def base_grid(loops=2, tanb=10.0):
    """1/alpha_(Y, 2, 3) at M_s(x) with the MSSM above m_S and nothing else, on the grid (x, m_S), minus k x."""
    a_em, s2, a3 = 1 / 127.95, 0.2312, 0.118
    y0 = np.array([3 / 5 * (1 - s2) / a_em, s2 / a_em, 1 / a3, 0.98])
    two = 1.0 if loops == 2 else 0.0
    out = np.zeros((len(XS), len(FMS), 3))
    for jm, ms in enumerate(FMS):
        y = run_to(y0[None].copy(), np.array([log(MZ)]), np.array([log(ms)]), (B_SM, two * BB_SM, two * CT_SM, YG_SM, 4.5))
        y[:, 1] -= two * 2 / 12 / pi                                       # MS-bar to DR-bar
        y[:, 2] -= two * 3 / 12 / pi
        y[:, 3] *= np.sqrt(1 + tanb**-2)
        yy = np.repeat(y, len(XS), 0)
        yy = run_to(yy, np.full(len(XS), log(ms)), end_of(XS), (B_MSSM, two * BB_MSSM, two * CT_MSSM, YG_MSSM, 6.0))
        out[:, jm, 0] = 5 / 3 * yy[:, 0] - KLEV[0] * XS
        out[:, jm, 1] = yy[:, 1] - KLEV[1] * XS
        out[:, jm, 2] = yy[:, 2] - KLEV[2] * XS
    return out


def shift(t, lnm, lnms=None):
    """Change of 1/alpha_(Y, 2, 3) at M_s by pairs of type t with ln masses lnm (array): shape (x, m_S, 3). lnms: grid of ln m_S (default FMS)."""
    idx, num = TYPES[t]
    b = num * np.array([idx[2], idx[1], idx[0]])
    lnms = np.log(FMS) if lnms is None else lnms
    e = end_of(XS)
    lnm = np.atleast_1d(lnm)
    fer = np.maximum(e[:, None] - lnm[None], 0).sum(1)                    # (x)
    sca = np.maximum(e[:, None, None] - np.maximum(lnm[None, None], lnms[None, :, None]), 0).sum(2)   # (x, m_S)
    return -(2 / 3 * fer[:, None, None] + 1 / 3 * sca[..., None]) * b / 2 / pi


def total(f0, pairs):
    f = f0.copy()
    for t, m in pairs.items():
        f = f + shift(t, np.log(np.maximum(np.asarray(m, float), 1.0)))
    return f


def miss_grid(f0, pairs):
    """pairs: {type: masses in GeV}. max over the three couplings of |F|, on the grid (x, m_S)."""
    return np.abs(total(f0, pairs)).max(2)


def best(g):
    i, j = np.unravel_index(np.argmin(g), g.shape)
    return float(g[i, j]), float(XS[i]), float(FMS[j])


S8 = S3 = None
GRID2 = np.log(10 ** np.arange(3, 11.01, 0.25))


def chosen_two(f0, pairs):
    """Octet and W3 free on 1e3 to 1e11 GeV (steps of a quarter decade): least miss and where."""
    global S8, S3
    if S8 is None:
        S8 = np.array([shift("octet", [g]) for g in GRID2])
        S3 = np.array([shift("W3", [g]) for g in GRID2])
    f = total(f0, {t: m for t, m in pairs.items() if t not in ("octet", "W3")})
    out = (9e9,)
    for a in range(len(GRID2)):
        g = np.abs(f[None] + S8[a][None] + S3).max(3)                    # (W3, x, m_S)
        k = np.unravel_index(np.argmin(g), g.shape)
        if g[k] < out[0]:
            out = (float(g[k]), float(GRID2[a] / log(10)), float(GRID2[k[0]] / log(10)), float(XS[k[1]]), float(FMS[k[2]]))
    return out


def window(f0, pairs, key, idx, x_free, jm):
    """Interval of log10 of one mass (pairs[key][idx]) in which the miss stays <= 0.5, at fixed m_S; x fixed at its best value or free."""
    ix = int(np.argmin(miss_grid(f0, pairs)[:, jm]))
    good = []
    for lm in np.arange(3, 18.001, 0.02):
        q = {t: np.array(m, float).copy() for t, m in pairs.items()}
        q[key][idx] = 10**lm
        g = miss_grid(f0, q)[:, jm]
        if (g.min() if x_free else g[ix]) <= 0.5:
            good.append(lm)
    return [round(min(good), 2), round(max(good), 2)] if good else None


def forces(out):
    f2, f1 = base_grid(2), base_grid(1)
    res = {"miss of the MSSM alone, two loops (least, x, m_S)": best(np.abs(f2).max(2)), "the same at one loop": best(np.abs(f1).max(2)),
           "1/alpha_(Y, 2, 3) - k x at x = 12, m_S = 1e3.4 GeV": f2[int(round((12 - 5.6) / 0.05)), 0].tolist()}
    # their first draw: computed masses (log10 GeV, from chosen_551d_count_best.json) and their three chosen masses
    comp = {"Q": [16.76], "d": [11.3, 13.6, 14.05, 15.35, 16.35, 16.74, 17.36, 17.43], "e": [17.46, 17.57], "L": [11.98, 13.38, 15.67, 16.5, 17.48], "W3": [15.88], "octet": [15.62]}
    pairs = {t: 10 ** np.array(v) for t, v in comp.items()}
    res["their first draw, masses as computed (least miss, x, m_S): theirs 1.54"] = best(miss_grid(f2, pairs))
    res["the same at one loop"] = best(miss_grid(f1, pairs))
    res["their first draw, octet and W3 free (miss, log10 octet, log10 W3, x, m_S)"] = chosen_two(f2, pairs)
    ch = {t: v.copy() for t, v in pairs.items()}
    ch["Q"], ch["W3"], ch["octet"] = np.array([10**11.4]), np.array([10**13.14]), np.array([10**12.65])
    g = miss_grid(f2, ch)
    jm = int(np.argmin(np.abs(np.log10(FMS) - np.log10(251188643150.95718))))
    ix = int(np.argmin(np.abs(XS - 11.2)))
    res["their three chosen masses (Q 11.4, W3 13.14, octet 12.65), at their x = 11.2 and m_S = 2.5e11: theirs 0.444"] = float(g[ix, jm])
    res["the three couplings there, 1/alpha_(Y, 2, 3) - k x"] = total(f2, ch)[ix, jm].tolist()
    res["the same, x free at that m_S (miss, x)"] = [float(g[:, jm].min()), float(XS[int(np.argmin(g[:, jm]))])]
    res["the same, x and m_S free"] = best(g)
    res["the same at one loop, x free at that m_S"] = float(miss_grid(f1, ch)[:, jm].min())
    win = {}
    for key in ("Q", "W3", "octet"):
        win[key] = {"x fixed": window(f2, ch, key, 0, False, jm), "x free": window(f2, ch, key, 0, True, jm)}
    good = [float(np.log10(FMS[k])) for k in range(len(FMS)) if g[:, k].min() <= 0.5]
    win["m_S (log10 GeV), x free"] = [min(good), max(good)] if good else None
    gx = [float(XS[i]) for i in range(len(XS)) if g[i, jm] <= 0.5]
    win["x = 1/alpha_st"] = [min(gx), max(gx)] if gx else None
    res["windows (log10 GeV) in which the miss stays <= 0.5, the other chosen numbers fixed"] = win
    # the two-number variant: octet and W3 at the best of the grid, windows of each
    two = chosen_two(f2, pairs)
    c2 = {t: v.copy() for t, v in pairs.items()}
    c2["octet"], c2["W3"] = np.array([10 ** two[1]]), np.array([10 ** two[2]])
    j2 = int(np.argmin(np.abs(FMS - two[4])))
    res["windows with only octet and W3 chosen (their two-number reading), at the m_S of the best fit"] = {k: {"x fixed": window(f2, c2, k, 0, False, j2), "x free": window(f2, c2, k, 0, True, j2)} for k in ("octet", "W3")}
    gg = miss_grid(f2, c2)
    good = [float(np.log10(FMS[k])) for k in range(len(FMS)) if gg[:, k].min() <= 0.5]
    res["the same: m_S (log10 GeV) with x free"] = [min(good), max(good)] if good else None
    # sensitivity to string thresholds: Delta_a k_a / 4 pi of the two other contents put in (their order is colour, weak, Y)
    for name, dl in (("content 28", (-7.20075477, -7.66285289, -6.89057614)), ("content B8CDD4279DA2", (-7.79886, -7.59485, -7.98617))):
        sh = np.array([dl[2] * 10 / 3, dl[1] * 2, dl[0] * 2]) / 4 / pi
        res[f"with the string thresholds of {name}: as computed; three chosen, x free at that m_S; octet and W3 chosen, x free"] = [
            best(np.abs(total(f2, pairs) - sh).max(2))[0], float(np.abs(total(f2, ch) - sh).max(2)[:, jm].min()), float(np.abs(total(f2, c2) - sh).max(2)[:, j2].min())]
    (Path(out) / "check_forces.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


# ---------------------------------------------------------------- proton
YEAR, HBAR, MP, MPI, MK = 3.15576e7, 6.582119569e-25, 0.938272, 0.134977, 0.495
LIMIT = {"nu K+": (5.9e33, MK), "e+ pi0": (2.4e34, MPI), "mu+ pi0": (1.6e34, MPI), "mu+ K0": (3.6e33, MK)}
W0 = {"ud s": (0.1006, -0.109), "us d": (0.0284, -0.0398), "ds u": (-0.0717, -0.0443), "us u": (0.0430, 0.0854), "ud u": (0.151 / 2**0.5, -0.159 / 2**0.5)}
CKM = np.array([[0.974, 0.225, 0.0037 * np.exp(-1.2j)], [-0.225, 0.973, 0.042], [0.0086 * np.exp(-0.4j), -0.041, 0.999]], complex)
INV_MZ = np.array([59.0, 29.6, 8.45])
CAS = {"Q": (1 / 30, 1.5, 8 / 3), "u": (8 / 15, 0, 8 / 3), "d": (2 / 15, 0, 8 / 3), "e": (6 / 5, 0, 0), "L": (0.3, 1.5, 0)}
EPS = np.array([[0, 1.0], [-1.0, 0]])
PAULI = np.array([[[0, 0.5], [0.5, 0]], [[0, -0.5j], [0.5j, 0]], [[0.5, 0], [0, -0.5]]])
TT = np.einsum("aij,akl->ijkl", PAULI, PAULI)


def inv_alpha(mu):
    return INV_MZ - B_SM * log(mu / MZ) / 2 / pi


def grow(names, mu):
    """Growth of a coefficient of W from the string scale down to mu: exp of the integral of sum C_a alpha_a / 2 pi, 1/alpha linear in ln mu up to 20 at the string scale."""
    lo, hi = inv_alpha(mu), np.full(3, 20.0)
    c = sum(np.array(CAS[n]) for n in names)
    mean = np.log(hi / lo) / (hi - lo)                                   # mean of alpha over the interval
    return float(np.exp((c * mean).sum() / 2 / pi * max(log(MS / mu), 0)))


def four_fermi(mu, same):
    a, b = 1 / inv_alpha(mu), 1 / inv_alpha(MZ)
    p = np.array([1 / 10, 15 / 2, 2] if same else [11 / 20, 9 / 4, 2]) / B_SM
    return float(np.prod((b / a) ** -p) * (0.30 / 0.225) ** (6 / 25) * (0.225 / 0.118) ** (6 / 23))


def rate(amp, ch):
    return MP / 32 / pi * (1 - (LIMIT[ch][1] / MP) ** 2) ** 2 * float((np.abs(amp) ** 2).sum())


def proton(z, ms=1e10):
    """(log10 worst rate over limit, dimension 5 with wino dressing and direct operators; the same for dimension 6; dimension 6 by triplet)."""
    qu, ur, dr, le, er = z["qu"], z["ur"], z["dr"], z["le"], z["er"]
    q = np.stack([qu, qu @ CKM])                                         # isospin, family, mass state
    mass0 = z["S"] * MS
    gr = np.array([grow("dd", max(m, ms)) for m in mass0])
    mass = mass0 * gr
    prop = mass0 * gr**2 / (mass**2 + ms**2)
    cl = (-GST**2 * np.einsum("ijs,kls,s->ijkl", z["A"], z["B"], prop) / 2 + GST**2 * z["F"] / 2 / MS) * grow("QQQL", ms)
    # antisymmetric in the three (family, isospin) pairs of the quarks
    t0 = np.einsum("ijkl,rs,tu->irjsktlu", cl, EPS, EPS)
    t = 0
    for perm in itertools.permutations(range(3)):
        sign = np.linalg.det(np.eye(3)[list(perm)])
        t = t + sign * t0.transpose(*[2 * a + b for a in perm for b in (0, 1)], 6, 7)
    t = t / 6
    k = 3 * (np.einsum("irjskalb,atbu->irjsktlu", t, TT) + np.einsum("iajbktlu,arbs->irjsktlu", t, TT))
    k = k / inv_alpha(ms)[1] / 2 / pi * (0.5 / ms) * four_fermi(ms, True)
    k = np.einsum("irjsktlu,rix,sjy,tkz->xrysztlu", k, q, q, q)
    a5 = {c: np.zeros(3, complex) for c in LIMIT}
    a5["nu K+"] = 2 * (k[0, 0, 0, 1, 1, 1][:, 0] * W0["ud s"][0] + k[0, 0, 1, 1, 0, 1][:, 0] * W0["us d"][0] + k[0, 1, 1, 1, 0, 0][:, 0] * W0["ds u"][0])
    c1, c2 = k[0, 0, 0, 1, 0, 0][:, 1] @ le, k[0, 0, 1, 1, 0, 0][:, 1] @ le
    a5["e+ pi0"][0], a5["mu+ pi0"][1], a5["mu+ K0"][1] = 2 * c1[0] * W0["ud u"][0], 2 * c1[1] * W0["ud u"][0], 2 * c2[1] * W0["us u"][0]
    a6 = {c: np.zeros((2, 3), complex) for c in LIMIT}
    lim = lambda n: HBAR / (LIMIT[n][0] * YEAR)  # noqa: E731
    per = []
    for h, m in enumerate(mass):
        mu = max(m, ms)
        p = GST**2 * gr[h] / (m**2 + ms**2) * four_fermi(mu, False)
        a = np.einsum("ij,ix,rjy->xry", z["A"][:, :, h], qu, q)[:, 1]
        e = np.einsum("ue,ux,ey->xy", z["Ap"][:, :, h], ur, er).conj()
        c = p * grow("QQue", mu)
        one = {n: np.zeros((2, 3), complex) for n in LIMIT}
        one["e+ pi0"][1, 0] += c * a[0, 0] * e[0, 0] * W0["ud u"][1]
        one["mu+ pi0"][1, 1] += c * a[0, 0] * e[0, 1] * W0["ud u"][1]
        one["mu+ K0"][1, 1] += c * a[0, 1] * e[0, 1] * W0["us u"][1]
        b = np.einsum("ql,rqx->rxl", z["B"][:, :, h], q)
        r = np.einsum("ud,ux,dy->xy", z["Bp"][:, :, h], ur, dr).conj()
        c = p * grow("QLud", mu)
        one["nu K+"][0] -= c * (r[0, 0] * b[1, 1] * W0["ud s"][1] + r[0, 1] * b[1, 0] * W0["us d"][1])
        tt = b[0, 0] @ le
        one["e+ pi0"][0, 0] += c * r[0, 0] * tt[0] * W0["ud u"][1]
        one["mu+ pi0"][0, 1] += c * r[0, 0] * tt[1] * W0["ud u"][1]
        one["mu+ K0"][0, 1] += c * r[0, 1] * tt[1] * W0["us u"][1]
        per.append(max(rate(one[n], n) / lim(n) for n in LIMIT))
        for n in LIMIT:
            a6[n] += one[n]
    p5 = max(rate(a5[n], n) / lim(n) for n in LIMIT)
    p6 = max(rate(a6[n], n) / lim(n) for n in LIMIT)
    return float(np.log10(max(p5, 1e-300))), float(np.log10(max(p6, 1e-300))), [float(np.log10(max(t, 1e-300))) for t in per]


# ---------------------------------------------------------------- everything per draw
TAGS = ("consistent", "with the terms of total degree 8", "consistent, selection of the first code (rule I)")


def mpm(a):
    return np.array([[complex(a[i, j]) for j in range(a.cols)] for i in range(a.rows)])


def svd_mp(a):
    """(U, s, V^H) of a complex matrix in 40 digits, as numpy arrays."""
    m = a if isinstance(a, mp.matrix) else be.to_mp(np.asarray(a, dtype=object))
    u, sv, v = mp.svd_c(m)
    return mpm(u), np.array([float(t) for t in sv]), mpm(v)


def count(cert_path, out, draws=200, nu_only=0):
    mp.mp.dps = 40
    draws, nu_only = int(draws), int(nu_only)
    c, cert, f62, legs, rows, shape, par, st_of, keep, flagged, deg, exact = s.load_tensors(cert_path, out)
    with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
        tt = json.load(h)
    l2, r2 = tt["legs"], tt["rows"]
    sh2 = {t: tuple(len(a) for a in l2[t]) for t in l2}
    f = np.array(f62)
    name = next(iter(cert["points"]))
    v = be.load_points(cert)[name]
    vd = np.array([complex(t) for t in v])
    least = max(1e-12, 10 * float(cert["points"][name]["V at storing"]) ** 0.5)
    vals = []
    for _n, _e, _k, _fl, row in rows:
        t = mp.mpc(1)
        for a in row:
            t *= v[a]
        vals.append(t)
    tab = s.exact_table()
    st2 = [[l2[n][a][i][1] for a, i in enumerate(np.unravel_index(e, sh2[n]))] for n, e, _k, _fl, _kp, _row in r2]
    deg2 = np.array([len(sh2[r[0]]) + r[2] for r in r2])
    keep2, flag2 = np.array([r[4] for r in r2]), np.array([r[3] for r in r2])
    val2 = np.array([np.prod(vd[r[5]]) if r[5] else 1.0 for r in r2])
    ex2 = np.array([tab.get(tuple(sorted([*st2[a], *f[r2[a][5]].tolist()])), np.nan) if deg2[a] <= 4 else np.nan for a in range(len(r2))])
    nm2 = np.array([r[0] for r in r2])
    ent2 = [np.unravel_index(r[1], sh2[r[0]]) for r in r2]
    dropped = flag2 & keep2
    info = {"terms": len(r2), "dropped by rule I though inside a true invariant, by tensor: number to total degree 7, largest product of vevs at the point": {
        t: [int((dropped & (nm2 == t) & (deg2 <= 7)).sum()), float(np.abs(val2[dropped & (nm2 == t) & (deg2 <= 7)]).max(initial=0))] for t in sh2},
        "the same to total degree 8 (10 for F and R)": {t: [int((dropped & (nm2 == t)).sum()), float(np.abs(val2[dropped & (nm2 == t)]).max(initial=0))] for t in sh2},
        "terms of total degree 3 and 4 inside an invariant: number, and with a stored non-zero exact number": {t: [int(((nm2 == t) & (deg2 <= 4) & keep2).sum()), int(((nm2 == t) & (deg2 <= 4) & (np.abs(np.nan_to_num(ex2)) > 1e-9)).sum())] for t in sh2},
        "largest product of vevs at the point, by tensor and total degree": {
            t: {str(d): float(np.abs(val2[(nm2 == t) & (deg2 == d) & keep2]).max(initial=0)) for d in sorted(set(deg2[nm2 == t].tolist()))} for t in sh2}}
    say(json.dumps(info))
    cub = [int(np.unravel_index(e, shape["yu"])[2]) for a, (n, e, k, _fl, _row) in enumerate(rows) if n == "yu" and k == 0 and abs(np.nan_to_num(exact[a])) > 1e-9]
    f0 = base_grid(2)
    # eaten N: odd hidden root generators on the vevs
    ops, _ = s.hidden_ops(c)
    pos = {t: k for k, t in enumerate(f62)}
    npos = {i: k for k, (_, i, _) in enumerate(l2["MN"][0])}
    gold = []
    for pair in ops.values():
        for lk in pair.values():
            g = np.zeros(len(npos), complex)
            for a, b, zz in lk:
                if a in npos and b in pos:
                    g[npos[a]] += zz * vd[pos[b]]
            if np.abs(g).max() > 1e-12:
                gold.append(g)
    gold = np.array(gold)
    rk = int(np.linalg.matrix_rank(gold, 1e-9))
    pn = np.linalg.svd(gold.conj())[2][rk:].conj().T                     # N with g^dagger n = 0
    say("N states", len(npos), "odd root vectors on the vevs", len(gold), "rank", rk)
    # the same in 40 digits (551d-levers): eaten directions and N mass terms from the multiprecision vevs, complement taken in multiprecision.
    # With the double-precision copies one protected state got a false mass of about 1e-25.
    gold_mp = []
    for pair in ops.values():
        for lk in pair.values():
            g = [mp.mpc(0)] * len(npos)
            for a, b, zz in lk:
                if a in npos and b in pos:
                    g[npos[a]] += mp.mpf(float(zz)) * v[pos[b]]
            if max(abs(t) for t in g) > mp.mpf(10) ** -12:
                gold_mp.append(g)
    pn_mp = mp.eye(len(npos))
    if gold_mp:
        pn_mp = mp.svd_c(mp.matrix(gold_mp).apply(mp.conj), full_matrices=True)[2][rk:, :].transpose_conj()
    mn_idx = [a for a in range(len(r2)) if nm2[a] == "MN"]
    mn_val = {}
    for a in mn_idx:
        t = mp.mpc(1)
        for i in r2[a][5]:
            t *= v[i]
        mn_val[a] = t

    def mn_exact(co, tot, sel):
        m = mp.zeros(len(npos), len(npos))
        for a in mn_idx:
            if deg2[a] > tot or not sel[a]:
                continue
            if deg2[a] <= 4:
                if not abs(np.nan_to_num(ex2[a])) > 1e-9:
                    continue
                cc = mp.mpf(float(ex2[a]))
            else:
                cc = mp.mpc(co[a].real, co[a].imag)
            m[int(ent2[a][0]), int(ent2[a][1])] += cc * mn_val[a]
        return pn_mp.T * (m + m.T) * pn_mp
    res = {"info": info, "eaten N": {"N": len(npos), "vectors": len(gold), "rank": rk}, "laws": {}}

    def tensors2(co, tot, sel):
        ten = {t: np.zeros(sh2[t], complex) for t in sh2}
        for a in range(len(r2)):
            if deg2[a] > tot or not sel[a]:
                continue
            if deg2[a] <= 4:
                if not abs(np.nan_to_num(ex2[a])) > 1e-9:
                    continue
                cc = ex2[a]
            else:
                cc = co[a]
            ten[nm2[a]][ent2[a]] += cc * val2[a]
        return ten

    for law in ("A: moduli uniform in 0.5 to 1.5", "B: moduli log-uniform in 1/3 to 3"):
        per = []
        for dr in range(draws):
            rng = np.random.default_rng(7740 + dr)
            u1, phase = rng.uniform(0, 1, len(rows)), rng.uniform(0, 2 * np.pi, len(rows))
            u2, ph2 = rng.uniform(0, 1, len(r2)), rng.uniform(0, 2 * np.pi, len(r2))
            mod = 0.5 + u1 if law.startswith("A") else 3.0 ** (2 * u1 - 1)
            co2 = (0.5 + u2 if law.startswith("A") else 3.0 ** (2 * u2 - 1)) * np.exp(1j * ph2)
            ten = {t: np.full(shape[t], mp.mpc(0), dtype=object) for t in shape}
            for a, (tn, e, _k, _fl, _row) in enumerate(rows):
                if deg[a] > 7 or not keep[a]:
                    continue
                if deg[a] <= 4:
                    if not abs(np.nan_to_num(exact[a])) > 1e-9:
                        continue
                    co = mp.mpf(float(exact[a]))
                else:
                    co = mp.mpc(mod[a] * np.cos(phase[a]), mod[a] * np.sin(phase[a]))
                ten[tn][np.unravel_index(e, shape[tn])] += co * vals[a]
            o = s.numbers(ten, par, cub[0], least)
            vec = o.pop("_vec")
            o.pop("Higgs block moduli", None)
            pairs = {t: np.array(o[t]) * MS for t in ("Q", "d", "e", "L", "W3", "octet")}
            g = miss_grid(f0, pairs)
            two = (9.0, 0, 0, 0, 1.0) if nu_only else chosen_two(f0, pairs)
            ld, le_, ll = mpm(vec["d"][1]), mpm(vec["e"][1]), mpm(vec["L"][1])
            hu = np.array([complex(t) for t in vec["hu"][1]])
            rr, cc = vec["even d"]
            ua, st, vbh = svd_mp(ten["Md"][np.ix_(rr, cc)])
            order = np.argsort(st)
            ua, st, vbh = ua[:, order], st[order], vbh[order]
            rot = {}
            for nm in ("yu", "yd", "ye"):
                a_, sv_, b_ = svd_mp(vec[nm])
                od = np.argsort(sv_)
                rot[nm] = (a_[:, od].conj(), b_[od].conj().T)
            for tot, tag, sel in ((7, TAGS[0], keep2), (8, TAGS[1], keep2), (7, TAGS[2], ~flag2)):
                t2 = tensors2(co2, tot, sel)
                a_t = t2["A"] + t2["A"].transpose(1, 0, 2) * (1 - np.eye(3))[:, :, None]
                f_t = t2["F"] + t2["F"].transpose(1, 0, 2, 3) * (1 - np.eye(3))[:, :, None, None]
                z = {"A": np.einsum("abd,ds->abs", a_t, ua.conj()), "Ap": np.einsum("ued,eb,ds->ubs", t2["Ap"], le_, ua.conj()), "B": np.einsum("qld,la,sd->qas", t2["B"], ll, vbh.conj()),
                     "Bp": np.einsum("ucd,ca,sd->uas", t2["Bp"], ld, vbh.conj()), "F": np.einsum("abcl,lm->abcm", f_t, ll), "R": np.einsum("uvde,da,eb->uvab", t2["R"], ld, le_), "S": np.maximum(st, 1e-15),
                     "qu": rot["yu"][0], "ur": rot["yu"][1], "dr": rot["yd"][1], "le": rot["ye"][0], "er": rot["ye"][1]}
                p5, p6, each = (0.0, 0.0, [0.0] * len(st)) if nu_only else proton(z)
                exact_svd = dr < 3 or bool(nu_only)
                if exact_svd and tag == TAGS[0]:
                    mn = mn_exact(co2, tot, sel)
                    yn = np.einsum("abc,ai,b->ic", t2["yn"], ll, hu) @ mpm(pn_mp)
                else:
                    mn = pn.T @ (t2["MN"] + t2["MN"].T) @ pn
                    yn = np.einsum("abc,ai,b->ic", t2["yn"], ll, hu) @ pn
                qn, sn, bnh = svd_mp(mn) if exact_svd else np.linalg.svd(mn)
                zero = sn < (1e-25 if exact_svd else 1e-13)
                kn = yn @ bnh.conj().T
                ksv = np.linalg.svd(kn[:, zero], compute_uv=False) if zero.any() else np.zeros(1)
                dirac = float(ksv[0] * VH * 1e9)
                see = kn[:, ~zero] @ np.diag(1 / sn[~zero]) @ (yn @ qn.conj())[:, ~zero].T
                nu = sorted((np.linalg.svd(see, compute_uv=False) * VH**2 / MS * 1e9).tolist())[-3:]
                o[tag] = {"p5": p5, "p6": p6, "p6 by triplet (light to heavy)": each, "QQQL direct": float(np.abs(z["F"]).max()), "uude direct": float(np.abs(z["R"]).max()),
                          "largest |A|, |Ap|, |B|, |Bp| on the light states by triplet": [np.abs(z[k_]).reshape(-1, len(st)).max(0).tolist() for k_ in ("A", "Ap", "B", "Bp")],
                          "N without mass": int(zero.sum()), "lightest massive N GeV": float(sn[~zero].min(initial=1) * MS), "least singular values of the N masses (GeV)": (np.sort(sn)[:6] * MS).tolist(), "exact": exact_svd,
                          "Dirac eV": dirac, "Dirac eV, all": (ksv * VH * 1e9).tolist(), "nu eV": nu, "singular values of L H_u N on the massless N": ksv.tolist(), "largest |L H_u N| entry before projection": float(np.abs(t2["yn"]).max())}
            o["forces"] = {"as computed": best(g), "octet and W3 free": two, "even triplets GeV": (st * MS).tolist()}
            cn = o["consistent"]
            need = 10 + cn["p5"] / 2
            ms = min(max(need, 9.0), 12.0)
            nuv = max(cn["nu eV"][-1] if cn["nu eV"] else 0, cn["Dirac eV"])
            up, dn = o["yu"], o["yd"]
            o["items"] = {"3": bool(np.log10(o["mu GeV"]) <= ms), "4-5": bool(two[0] <= 0.5), "6": bool(need <= ms), "7": bool(cn["p6"] <= 0), "8": bool(o["checks"]["8 pairs"]), "9": bool(o["checks"]["9 top"]),
                          "10": bool(o["checks"]["10 up"]), "11": bool(1e-3 <= dn[2] / up[2] <= 0.6), "12": bool(o["checks"]["12 tau/bottom"]), "13": bool(0.03 <= nuv <= 0.5)}
            o["need"] = need
            per.append(o)
            bt.guard()
        if nu_only:
            res["laws"][law] = [{tag: {k: p[tag][k] for k in ("N without mass", "least singular values of the N masses (GeV)", "Dirac eV, all", "nu eV")} for tag in TAGS} for p in per]
            say(law, "done")
            continue
        res["laws"][law] = {"summary": summarise(per), "first draws": per[:3]}
        say(law, json.dumps(res["laws"][law]["summary"]))
    (Path(out) / ("check_nu.json" if nu_only else "check_count.json")).write_text(json.dumps(res, default=float))


def summarise(per):
    qs = lambda zz: [float(f"{t:.3g}") for t in np.nanquantile(np.array(zz, float), [0.05, 0.5, 0.95])]  # noqa: E731
    it = np.array([[p["items"][k] for k in p["items"]] for p in per])
    out = {"draws": len(per), "pass by item": dict(zip(per[0]["items"], it.mean(0).round(3).tolist(), strict=True)), "items 3 to 13 passed together: histogram (0 to 10)": np.bincount(it.sum(1), minlength=11).tolist(),
           "nine or more of the ten": float((it.sum(1) >= 9).mean()), "all but neutrinos": float(it[:, :9].all(1).mean()),
           "forces as computed": qs([p["forces"]["as computed"][0] for p in per]), "forces, octet and W3 free": qs([p["forces"]["octet and W3 free"][0] for p in per]),
           "log10 m_S of the best fit as computed": qs([np.log10(p["forces"]["as computed"][2]) for p in per]), "log10 chosen octet, W3 GeV": [qs([p["forces"]["octet and W3 free"][k] for p in per]) for k in (1, 2)],
           "log10 m_S with octet and W3 free": qs([np.log10(p["forces"]["octet and W3 free"][4]) for p in per]),
           "log10 m_S needed by dimension 5 (wino and direct only)": qs([p["need"] for p in per]), "lightest even triplet GeV": qs([min(p["forces"]["even triplets GeV"]) for p in per])}
    for tag in TAGS:
        g = lambda k, tag=tag: [p[tag][k] for p in per]  # noqa: E731
        out[tag] = {"log10 rate over limit, dimension 5 at m_S = 1e10": qs(g("p5")), "log10 rate over limit, dimension 6": qs(g("p6")), "dimension 6 passes": float(np.mean([t <= 0 for t in g("p6")])),
                    "dimension 6, by triplet (median)": np.median(np.array(g("p6 by triplet (light to heavy)")), 0).round(2).tolist(), "QQQL direct": qs(g("QQQL direct")), "uude direct": qs(g("uude direct")),
                    "N without mass (min, max)": [int(min(g("N without mass"))), int(max(g("N without mass")))], "N without mass in the exact draws": [p[tag]["N without mass"] for p in per if p[tag]["exact"]],
                    "least singular values of the N masses, first exact draw (GeV)": per[0][tag]["least singular values of the N masses (GeV)"],
                    "lightest massive N GeV": qs(g("lightest massive N GeV")), "Dirac eV": qs(g("Dirac eV")), "seesaw nu3 eV": qs([p[tag]["nu eV"][-1] if p[tag]["nu eV"] else 0 for p in per]),
                    "singular values of L H_u N on the massless N, first draw": per[0][tag]["singular values of L H_u N on the massless N"], "largest |L H_u N| entry before projection": qs(g("largest |L H_u N| entry before projection")),
                    "largest couplings to the light states by triplet (median): A, Ap, B, Bp": np.median(np.array(g("largest |A|, |Ap|, |B|, |Bp| on the light states by triplet")), 0).tolist()}
    return out


if __name__ == "__main__":
    {"terms": terms, "forces": forces, "count": count}[sys.argv[1]](*sys.argv[2:])
