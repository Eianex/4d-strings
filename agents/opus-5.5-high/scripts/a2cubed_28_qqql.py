# ruff: noqa: E501
"""Proton lifetime of content 28 from exchange of the even colour triplets (a2cubed-28-qqql).

W = D M d + A QQD/2 + Ap u e D + B Q L d + Bp u d' d + F QQQL/2 + R u u d' e, all in the basis of light mass eigenstates.
Each heavy triplet s of mass S gives: dimension 5, coefficient -A_s B_s S / (S^2 + m_S^2) (scalar or fermion exchange;
1/S when S >> m_S), dressed at one loop with wino and higgsino (gluino and bino cancel for degenerate squarks: Fierz);
dimension 6, scalar exchange A_s Ap_s* / (S^2 + m_S^2) and B_s Bp_s* / (S^2 + m_S^2).
Loop function, running, L6 checked against Hisano et al. arXiv:1304.3651; hadrons Yoo et al. arXiv:2111.01608;
limits arXiv:1408.1195, 2010.16098, 2208.13188; Hyper-K arXiv:1805.04163. Two-component fermions, Weyl spinor
products symmetric. GeV everywhere.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE A.pkl [B.pkl ...]    (files of a2cubed_28_qqql_terms.py)
"""

import json
import pickle
import sys
from dataclasses import dataclass
from itertools import permutations
from pathlib import Path

import numpy as np

YEAR, HBAR, MP, MPI, MK, MZ = 3.15576e7, 6.582119569e-25, 0.938272, 0.134977, 0.495, 91.19
# channel: (limit in years, Hyper-K reach in years or None, meson mass)
LIMIT = {"nu K+": (5.9e33, 3.2e34, MK), "e+ pi0": (2.4e34, 7.8e34, MPI), "mu+ pi0": (1.6e34, None, MPI), "mu+ K0": (3.6e33, None, MK)}
# lattice W0 at Q^2 = 0, continuum, 2 GeV: (same chirality, opposite chirality); pi0 = pi+ / sqrt2
W0 = {"ud s": (0.1006, -0.109), "us d": (0.0284, -0.0398), "ds u": (-0.0717, -0.0443), "us u": (0.0430, 0.0854), "ud u": (0.151 / 2**.5, -0.159 / 2**.5)}
CKM = np.array([[0.974, 0.225, 0.0037], [-0.225, 0.973, 0.042], [0.0086, -0.041, 0.999]], complex)
CKM[0, 2] *= np.exp(-1.2j)
CKM[2, 0] *= np.exp(-0.4j)
# running Yukawas of the Standard Model near 1e10 GeV, order of magnitude
SEEN = {"yu": (3.5e-6, 1.7e-3, 0.5), "yd": (7e-6, 1.4e-4, 7e-3), "ye": (2.9e-6, 6e-4, 1.0e-2)}
TOP = 1  # position of the H_u of the cubic top among the five of its class (checked: up Yukawa 2^(-1/3) in every draw)
EPS = np.array([[0, 1], [-1, 0]])
TT = np.einsum("aij,akl->ijkl", *2 * [np.array([[[0, .5], [.5, 0]], [[0, -.5j], [.5j, 0]], [[.5, 0], [0, -.5]]])])
SM_INV, SM_B = np.array([59.0, 29.6, 8.45]), np.array([41 / 10, -19 / 6, -7])
CASIMIR = {"Q": (1 / 30, 1.5, 8 / 3), "u": (8 / 15, 0, 8 / 3), "d": (2 / 15, 0, 8 / 3), "e": (6 / 5, 0, 0), "L": (.3, 1.5, 0)}


@dataclass
class Setup:
    flavour: str = "model"            # "model": Yukawa matrices of the draw; "seen": measured masses and CKM
    wino: float = 1.0                 # M_2 / m_S
    mu: float = 1.0                   # mu / m_S
    tanb: float = 0.7
    g_st: float = 1.12
    m_unit: float = 1.12 * 1.217e18   # 1 / sqrt(alpha')
    top_alpha: float = 20.0           # common 1/alpha at the string scale
    hadron: float = 1.0
    b_term: float = 0.0               # off-diagonal scalar mass of a triplet, in units of S m_S
    parts: tuple = ("wino", "higgsino", "six")
    direct: bool = True


def loop(m, ms):
    if m < 1e-12 * ms:
        return 0.0
    r = (m / ms) ** 2
    return 0.5 / ms if abs(r - 1) < 1e-4 else m / ms**2 * (1 / (1 - r) + r * np.log(r) / (1 - r) ** 2)


def sm_alpha(mu):
    return 1 / (SM_INV - SM_B * np.log(mu / MZ) / 2 / np.pi)


def field(names, mu, s):
    """Product of sqrt(Z): growth of a coefficient of W between the string scale and mu (gauge part)."""
    lo = 1 / sm_alpha(mu)
    t = np.linspace(0, 1, 41)[:, None]
    g2 = 4 * np.pi / (lo + (np.full(3, s.top_alpha) - lo) * t)
    rate = g2 @ sum(np.array(CASIMIR[n]) for n in names) / 16 / np.pi**2
    return float(np.exp(rate.mean() * max(np.log(s.m_unit / mu), 0)))


def four_fermi(mu, same):
    """Growth of a four-fermion coefficient from mu to 2 GeV, one loop."""
    a, b = sm_alpha(mu), sm_alpha(MZ)
    p = np.array([1 / 10, 15 / 2, 2] if same else [11 / 20, 9 / 4, 2]) / SM_B
    long = (0.30 / 0.225) ** (6 / 25) * (0.225 / 0.118) ** (6 / 23)
    return float(np.prod((b / a) ** -p) * long)


def anti(t):
    """Antisymmetric part in the first three double indices (i r)(j s)(k t); l-indices at the end."""
    n = t.ndim - 6
    out = 0
    for p in permutations(range(3)):
        sign = np.linalg.det(np.eye(3)[list(p)])
        out = out + sign * t.transpose(*[2 * a + b for a in p for b in (0, 1)], *range(6, 6 + n))
    return out / 6


def left_tensor(c):
    """c[i, j, k, l] of W = c eps_rs eps_tu Q^r_i Q^s_j Q^t_k L^u_l -> T[i r j s k t l u]."""
    return anti(np.einsum("ijkl,rs,tu->irjsktlu", c, EPS, EPS))


def wino(c):
    """Four-fermion tensor K[i r j s k t l u] of eps (Q Q)(Q L) in units of alpha_2 F / 2 pi."""
    t = left_tensor(c)
    return 3 * (np.einsum("irjskalb,atbu->irjsktlu", t, TT) + np.einsum("iajbktlu,arbs->irjsktlu", t, TT))


def width(tau):
    return HBAR / (tau * YEAR)


def draw(rng, ten, v):
    out = {}
    for k, z in ten.items():
        a = np.zeros(z["shape"], complex)
        for i, r in z["terms"].items():
            for t, size in r:
                c = np.exp(2j * np.pi * rng.random()) * (size or rng.uniform(.5, 1.5))
                a[i] += c * np.prod(v[t])
            if k in ("A", "F"):
                a[i[1], i[0], *i[2:]] = a[i]
        out[k] = a
    return out


def null(m, n, c=None):
    """n light combinations of the columns of m. If more than n are massless: the n that couple most in c (last axis)."""
    _, s, w = np.linalg.svd(m)
    z = w[int((s > 1e-15).sum()):].conj()
    if len(z) <= n:
        return w[-n:].conj()
    return np.linalg.svd(c.reshape(-1, c.shape[-1]) @ z.T)[2][:n].conj() @ z


def higgs(m, top):
    """Light H_u and H_d. If several H_u are massless the one of the cubic top is taken, by hand."""
    u, s, w = np.linalg.svd(m)
    one = (s > 1e-15).sum() >= len(s) - 1
    return u[:, -1].conj() if one else np.eye(len(s), dtype=complex)[top], w[-1].conj()


def light(x):
    """Couplings to light families, masses S of the even triplets, unitary matrices of the Yukawas."""
    dl = null(x["mo"], 3, x["Bp"].transpose(0, 2, 1))
    el, ll = null(x["mE"], 3, x["Ap"].transpose(0, 2, 1)), null(x["mL"], 3, x["B"].transpose(0, 2, 1))
    hu, hd = higgs(x["mH"], TOP)
    yu = np.einsum("quh,h->qu", x["yu"], hu)
    yd = np.einsum("qdh,ad,h->qa", x["yd"], dl, hd)
    ye = np.einsum("leh,al,be,h->ab", x["ye"], ll, el, hd)
    rot, y = {}, {}
    for k, m in (("u", yu), ("d", yd), ("e", ye)):
        a, sv, b = np.linalg.svd(m)
        rot[k], y[k] = (a[:, ::-1].conj(), b[::-1].conj().T), sv[::-1]
    a, s, b = np.linalg.svd(x["M"])
    return {"A": np.einsum("ijd,ds->ijs", x["A"], a.conj()), "Ap": np.einsum("ued,be,ds->ubs", x["Ap"], el, a.conj()),
            "B": np.einsum("qld,al,sd->qas", x["B"], ll, b.conj()), "Bp": np.einsum("ucd,ac,sd->uas", x["Bp"], dl, b.conj()),
            "F": np.einsum("ijkl,al->ijka", x["F"], ll), "R": np.einsum("uvde,ad,be->uvab", x["R"], dl, el), "S": s, "rot": rot, "y": y}


def rates(z, ms, s):
    """{channel: width in GeV} and the amplitudes by part."""
    g, rot = s.g_st, z["rot"]
    if s.flavour == "model":
        qd, ye = rot["d"][0], [g * z["y"][k] for k in "ude"]
    else:
        sb, cb = np.sin(np.arctan(s.tanb)), np.cos(np.arctan(s.tanb))
        qd, ye = rot["u"][0] @ CKM, [np.array(SEEN[k]) / n for k, n in (("yu", sb), ("yd", cb), ("ye", cb))]
    qu, ur, dr, le, er = rot["u"][0], rot["u"][1], rot["d"][1], rot["e"][0], rot["e"][1]
    q = np.stack([qu, qd])                                          # isospin, family, mass state
    mass0 = z["S"] * s.m_unit
    grow = np.array([field("dd", max(m, ms), s) for m in mass0])    # pole mass of a triplet
    mass = mass0 * grow
    # dimension 5
    prop = mass0 * grow**2 / (mass**2 + ms**2)                      # 1 / mass0 if heavy; couplings carry sqrt(grow)
    cl = -g**2 * np.einsum("ijs,kls,s->ijkl", z["A"], z["B"], prop) / 2
    cr = -g**2 * np.einsum("ias,jbs,s->iajb", z["Ap"], z["Bp"], prop)    # (u_i e_a)(u_j d_b)
    if s.direct:
        cl, cr = cl + g**2 * z["F"] / 2 / s.m_unit, cr + g**2 * z["R"].transpose(0, 3, 1, 2) / s.m_unit
    cl, cr = cl * field("QQQL", ms, s), cr * field("uude", ms, s)
    amp = {k: np.zeros((2, 3), complex) for k in LIMIT}             # lepton chirality L/R x lepton family
    same, opp = four_fermi(ms, True), four_fermi(ms, False)
    if "wino" in s.parts:
        k = wino(cl) * sm_alpha(ms)[1] / 2 / np.pi * loop(s.wino * ms, ms) * same
        k = np.einsum("irjsktlu,rix,sjy,tkz->xrysztlu", k, q, q, q)  # mass states
        u, d, e = (0, 0), (0, 1), k
        nu = 2 * (e[(*u, *d, 1, 1)][:, 0] * W0["ud s"][0] + e[(*u, 1, 1, *d)][:, 0] * W0["us d"][0] + e[(*d, 1, 1, *u)][:, 0] * W0["ds u"][0])
        amp["nu K+"][0] += nu
        ch = np.einsum("l...,lm->m...", e[(*u, *d, *u)][:, 1], le), np.einsum("l...,lm->m...", e[(*u, 1, 1, *u)][:, 1], le)
        for c, f, w in (("e+ pi0", 0, 0), ("mu+ pi0", 1, 0)):
            amp[c][0, f] += 2 * ch[w][f] * W0["ud u"][0]
        amp["mu+ K0"][0, 1] += 2 * ch[1][1] * W0["us u"][0]
    if "higgsino" in s.parts:
        f = loop(s.mu * ms, ms) / 16 / np.pi**2 * opp
        t = left_tensor(cl)
        # Yukawa matrices with mass-state index on the singlet: Q_i u_a, Q_i d_a, L_l e_a
        yu, yd = qu.conj() * ye[0], (qd.conj() * ye[1])
        yl = le.conj() * ye[2]
        # Q Q scalars -> u^c d^c, left over Q L fermions (x r l u) : (u_a d_b)_R (Q_x L_l)
        k = 3 * 2 * f * np.einsum("irjsktlu,rs,ia,jb->abktlu", t, EPS, yu.conj(), yd.conj())
        k = np.einsum("abktlu,tkz->abztlu", k, q)
        amp["nu K+"][0] += k[0, 0, 1, 1, :, 0] * W0["ud s"][1] + k[0, 1, 0, 1, :, 0] * W0["us d"][1]
        a, b = k[0, 0, 0, 0, :, 1] @ le, k[0, 1, 0, 0, :, 1] @ le
        amp["e+ pi0"][0, 0] += a[0] * W0["ud u"][1]
        amp["mu+ pi0"][0, 1] += a[1] * W0["ud u"][1]
        amp["mu+ K0"][0, 1] += b[1] * W0["us u"][1]
        # Q L scalars -> u^c e^c, left over (Q Q)_L (u e)_R
        k = 3 * f * np.einsum("irjsktlu,tu,ka,lb->irjsab", t, EPS, yu.conj(), yl.conj())
        k = np.einsum("irjsab,rix,sjy->xrysab", k, q, q)
        a, b = 2 * k[0, 0, 0, 1, 0], 2 * k[0, 0, 1, 1, 0]
        amp["e+ pi0"][1, 0] += a[0] * W0["ud u"][1]
        amp["mu+ pi0"][1, 1] += a[1] * W0["ud u"][1]
        amp["mu+ K0"][1, 1] += b[1] * W0["us u"][1]
        # u u d e : (u_i e_a)(u_j d_b), eps over u_i u_j d_b
        c = np.einsum("iajb,ix,ay,jz,bw->xyzw", cr, ur, er, ur, dr)
        c = (c - c.transpose(2, 1, 0, 3)) / 2                        # antisymmetric in the two u
        # scalars u d -> (Q Q)_L, fermions (u e)_R: pairs (u_i d_b) and (u_j d_b), equal after antisymmetry
        lu, ld = np.stack([yu.T @ qu, yu.T @ qd]).conj(), np.stack([yd.T @ qu, yd.T @ qd]).conj()
        k = 2 * f * np.einsum("xyzw,rzp,swq,rs->xyprqs", c, lu, ld, EPS).conj()   # (u_x e_y)_R (Q_p^r Q_q^s)_L
        a = k[0, :, 0, 0, 0, 1] - k[0, :, 0, 1, 0, 0]
        b = k[0, :, 0, 0, 1, 1] - k[0, :, 1, 1, 0, 0]
        amp["e+ pi0"][1, 0] += a[0] * W0["ud u"][1]
        amp["mu+ pi0"][1, 1] += a[1] * W0["ud u"][1]
        amp["mu+ K0"][1, 1] += b[1] * W0["us u"][1]
        # scalars u e -> (Q L)_L, fermions (u d)_R
        ll = yl.T.conj()                                             # e state -> L interaction family
        k = 2 * f * np.einsum("xyzw,rxp,yl,rs->zwprls", c, lu, ll, EPS).conj()    # (u_z d_w)_R (Q_p^r L_l^s)_L
        amp["nu K+"][0] += k[0, 0, 1, 1, :, 0] * W0["ud s"][1] + k[0, 1, 0, 1, :, 0] * W0["us d"][1]
        a, b = k[0, 0, 0, 0, :, 1] @ le, k[0, 1, 0, 0, :, 1] @ le
        amp["e+ pi0"][0, 0] += a[0] * W0["ud u"][1]
        amp["mu+ pi0"][0, 1] += a[1] * W0["ud u"][1]
        amp["mu+ K0"][0, 1] += b[1] * W0["us u"][1]
    if "six" in s.parts:
        for h, m in enumerate(mass):
            mu = max(m, ms)
            p = g**2 * grow[h] / (m**2 + ms**2) * four_fermi(mu, False)
            a = np.einsum("ij,ix,rjy->xry", z["A"][:, :, h], qu, q)  # (u_x Q_y^r)
            a = a[:, 1]                                               # (u_x d_y)
            e = np.einsum("ue,ux,ey->xy", z["Ap"][:, :, h], ur, er).conj()
            c = p * field("QQue", mu, s)
            amp["e+ pi0"][1, 0] += c * a[0, 0] * e[0, 0] * W0["ud u"][1]
            amp["mu+ pi0"][1, 1] += c * a[0, 0] * e[0, 1] * W0["ud u"][1]
            amp["mu+ K0"][1, 1] += c * a[0, 1] * e[0, 1] * W0["us u"][1]
            b = np.einsum("ql,rqx->rxl", z["B"][:, :, h], q)          # u_x e_l (r = 0), -d_x nu_l (r = 1)
            r = np.einsum("ud,ux,dy->xy", z["Bp"][:, :, h], ur, dr).conj()
            c = p * field("QLud", mu, s)
            amp["nu K+"][0] -= c * (r[0, 0] * b[1, 1] * W0["ud s"][1] + r[0, 1] * b[1, 0] * W0["us d"][1])
            t = b[0, 0] @ le
            amp["e+ pi0"][0, 0] += c * r[0, 0] * t[0] * W0["ud u"][1]
            amp["mu+ pi0"][0, 1] += c * r[0, 0] * t[1] * W0["ud u"][1]
            amp["mu+ K0"][0, 1] += c * r[0, 1] * t[1] * W0["us u"][1]
            if s.b_term:
                bm = s.b_term * m * ms
                q6 = -g**2 * grow[h] * bm / ((m**2 + ms**2) ** 2 - bm**2) * four_fermi(mu, True) * field("QQQL", mu, s)
                amp["nu K+"][0] -= q6 * (a[0, 0] * b[1, 1] * W0["ud s"][0] + a[0, 1] * b[1, 0] * W0["us d"][0])
                amp["e+ pi0"][0, 0] += q6 * a[0, 0] * t[0] * W0["ud u"][0]
                amp["mu+ pi0"][0, 1] += q6 * a[0, 0] * t[1] * W0["ud u"][0]
                amp["mu+ K0"][0, 1] += q6 * a[0, 1] * t[1] * W0["us u"][0]
    return {k: MP / 32 / np.pi * (1 - (LIMIT[k][2] / MP) ** 2) ** 2 * float((abs(a) ** 2).sum()) * s.hadron**2 for k, a in amp.items()}


GRID = 10 ** np.arange(3, 16.01, 0.25)


def least(z, s, hyper=False):
    """Least m_S above which every channel lives longer than its limit, and the channel that decides."""
    worst, who = [], []
    for m in GRID:
        r = {k: w / width(LIMIT[k][1] if hyper and LIMIT[k][1] else LIMIT[k][0]) for k, w in rates(z, m, s).items()}
        who.append(max(r, key=r.get))
        worst.append(max(r.values()))
    bad = np.flatnonzero(np.array(worst) > 1)
    if not len(bad):
        return GRID[0], "none"
    i = bad[-1]
    if i == len(GRID) - 1:
        return GRID[-1], who[i]
    a, b = np.log(worst[i]), np.log(max(worst[i + 1], 1e-300))
    return float(GRID[i] * (GRID[i + 1] / GRID[i]) ** (a / (a - b))), who[i]


def summary(x):
    x = np.log10(np.array(x))
    return [round(float(y), 2) for y in np.quantile(x, [.1, .16, .5, .84, .9])]


CASES = {
    "dimension 5, model flavour": Setup(parts=("wino", "higgsino")),
    "dimension 5, measured flavour": Setup("seen", parts=("wino", "higgsino")),
    "wino only, model": Setup(parts=("wino",)),
    "wino only, measured": Setup("seen", parts=("wino",)),
    "higgsino only, model": Setup(parts=("higgsino",)),
    "higgsino only, measured": Setup("seen", parts=("higgsino",)),
    "dimension 6 scalars, model": Setup(parts=("six",)),
    "dimension 6 scalars, measured": Setup("seen", parts=("six",)),
    "dimension 6 scalars with b = m_S, measured": Setup("seen", parts=("six",), b_term=1.0),
    "both, model": Setup(),
    "both, measured": Setup("seen"),
    "dimension 5, measured, M_2 = 0.1 m_S": Setup("seen", parts=("wino", "higgsino"), wino=0.1),
    "dimension 5, measured, M_2 and mu = 0.01 m_S": Setup("seen", parts=("wino", "higgsino"), wino=0.01, mu=0.01),
    "dimension 5, measured, hadrons -25 %": Setup("seen", parts=("wino", "higgsino"), hadron=0.75),
    "dimension 5, measured, hadrons +25 %": Setup("seen", parts=("wino", "higgsino"), hadron=1.25),
    "dimension 5, measured, unit 5e17 GeV": Setup("seen", parts=("wino", "higgsino"), m_unit=5e17),
    "dimension 5, measured, tan beta = 0.4": Setup("seen", parts=("wino", "higgsino"), tanb=0.4),
    "dimension 5, measured, tan beta = 1.1": Setup("seen", parts=("wino", "higgsino"), tanb=1.1),
}


def main(*paths):
    out = {}
    for path in paths:
        with open(path, "rb") as fh:
            d = pickle.load(fh)
        rng, zs = np.random.default_rng(7031), []
        for v in d["vevs"]:
            zs.append(light(draw(rng, d["tensors"], v)))
        r = out[d["name"]] = {"draws": len(zs), "log10 triplet masses / unit, median": np.log10(np.median([z["S"] for z in zs], 0)).round(2).tolist()}
        print(d["name"], r)
        for k, s in CASES.items():
            x = [least(z, s) for z in zs]
            who = {c: sum(y[1] == c for y in x) for c in (*LIMIT, "none")}
            r[k] = {"log10 least m_S: 10, 16, 50, 84, 90 %": summary([y[0] for y in x]), "decided by": who,
                    "share <= 1e10, 4e10, 2e11": [round(float(np.mean([y[0] <= b for y in x])), 3) for b in (1e10, 4e10, 2e11)]}
            print(f"  {k:45s}", *r[k].values(), flush=True)
        r["Hyper-K, dimension 5, measured"] = summary([least(z, CASES["dimension 5, measured flavour"], True)[0] for z in zs])
        print("   Hyper-K", r["Hyper-K, dimension 5, measured"])
    p = Path(__file__).resolve().parents[1] / "data" / "a2cubed_28_qqql.json"
    out = (json.loads(p.read_text()) if p.exists() else {}) | out
    p.write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
