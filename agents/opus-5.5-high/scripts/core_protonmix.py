# ruff: noqa: B023, E501, E731, E741
r"""core-protonmix: how much of the proton floor of M1 (551D40AD725A) comes from superpartners that mix families?  (report core-protonmix.md, R13880 to R13899)

tensors TAG     : the couplings u u d e and Q Q Q L of the light families at a stored point (P1, P2, P1+0.05, P2+0.2,56=0.01), eight draws, in the basis where up quarks, d_R and electrons are mass states of that point -> WORK/tensor.TAG.pkl;  control: floor of core_proton.py
scan TAGS       : least m_S against the mixing d;  u u d e alone, Q Q Q L alone, both;  mode that rules
variants        : the same with one hypothesis changed: masses of gauginos and higgsinos, tan(beta), Yukawas of the point instead of the measured ones, exact loop with a mass matrix
mixing          : which pairs of families can mix by charges, with how many values (any length, integer program), their classes; right-handed rotations of the point; the part that running alone makes
ceiling         : largest m_S of the Higgs against tan(beta), stop mixing, top mass, a theory error of 1 GeV and the gaugino mass
classes         : one scalar mass per twisted class and running, turned to the mass states: size of d by kind and floor
Loop, operators, matching, running: Nagata and Shirai, arXiv:1312.7854, appendices (their formulas, term by term).  Hadron matrix elements: arXiv:2111.01608, table of W_0, continuum, 2 GeV.  Limits: 2010.16098 (e pi0, mu pi0), 1408.1195 (nu K+), 2208.13188 (mu K0), 1305.4391 (nu pi+).
d: every superpartner of family i turns into a quark or lepton of family j with amplitude P_ij = d x phase, P_ii = 1, the same d for Q u d L e;  for a small off-diagonal mass squared, P_ij = -(1/2) m2_ij / m_S^2 (light gaugino).
Folders as in core_m1sheet.py and core_dpair.py; needs their lists: core_m1sheet.py list 9, longer P1 QdeL, longer P2 QdeL, extra 3, rows (couplings 7, masses 11), small rows, zeros; core_dpair.py lists.
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<folder> PYTHONPATH=../../../src:. python core_protonmix.py <command>
"""
import itertools
import json
import sys
import warnings
from collections import Counter

import core_dpair as D
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

c, S = D.c, D.S
OUT = c.HERE / "core_protonmix.json"
TAGS = ("P1", "P2", "P1+0.05", "P2+0.2,56=0.01")
E = np.einsum
HB, MP, YEAR = 6.582119569e-25, .938272, 3.15576e7
# proton matrix elements W_0 in GeV^2 (continuum, Q^2 = 0) with statistical, excited-state and continuum errors
W0 = {"pi+ LL": (.151, .014, .008, .026), "pi+ RL": (-.159, .015, .020, .025), "K0 LL": (.0430, .0038, .0012, .0019), "K0 RL": (.0854, .0057, .0055, .0090), "us d LL": (.0284, .0030, .0017, .0012), "us d RL": (-.0398, .0031, .0020, .0052),
      "ud s LL": (.1006, .0080, .0060, .0046), "ud s RL": (-.109, .010, .008, .014), "ds u LL": (-.0717, .0054, .0041, .0035), "ds u RL": (-.0443, .0035, .0026, .0027)}
W = {k: v[0] for k, v in W0.items()}
LIFE = {"e pi0": (2.4e34, .134977), "mu pi0": (1.6e34, .134977), "nu K+": (5.9e33, .493677), "mu K0": (3.6e33, .497611), "nu pi+": (3.9e32, .139570)}
MAXA = {k: (HB / (t * YEAR) * 32 * np.pi / MP)**.5 / (1 - (m / MP)**2) for k, (t, m) in LIFE.items()}     # largest amplitude, GeV^-2 x GeV^2
VCKM = lambda s12=.2250, s23=.0418, s13=.00369, dl=1.144: np.array([[(1 - s12**2)**.5, s12, s13 * np.exp(-1j * dl)], [-s12 - s23 * s13 * np.exp(1j * dl), (1 - s12**2)**.5, s23], [s12 * s23 - s13 * np.exp(1j * dl), -s23, 1.]])


def store(**new):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    for k, v in new.items():
        d[k] = d.get(k, {}) | v if isinstance(v, dict) else v
    OUT.write_text(json.dumps(d, indent=0) + "\n")


# ---------------------------------------------------------------- the string side
def tensors(tag, seeds=8):
    import m1_m4_physics as ph
    D.base()
    new = tag not in D.SHEET
    if new:
        D.ready(tag)
        z = c.STORE[tag]
    else:
        S.join(tag)
        z = c.STORE[tag] = D.SHEET[tag]
    A = c.At(tag)
    p = S.pro()
    names, y = z["names"], np.array(z["log values"], float)
    s, d = p.String("M1", names), dict(c.get("M1.0.rows.pkl"))
    assert not new or names[-1] == D.NEW
    for f in ("M1.small.rows.pkl", "M1.104.rows.pkl")[:1 + new]:
        for k, q in c.get(f).items():
            o = d.get(k, {})
            d[k] = {g: sorted({*o.get(g, []), *q.get(g, [])}) for g in {*o, *q}}
    x = np.exp(y[:, 0] + 1j * y[:, 1]) * [s.p.ex.s[j] for j in s.p.t.on]
    dead = {k for k, v in json.loads((c.WORK / "M1.0.zeros.json").read_text()).items() if v == "zero"}
    out = []
    for seed in p.SEEDS[:int(seeds)]:
        q = ph.Physics(None, None, None, seed, True, s.p)
        g = lambda t: sum(p.matrices(s, d, q, x, t, dead, 99).values())
        A.draw(seed)
        l, T = A.l, s.T
        assert all(T[k] == list(c.T[k]) for k in "QudeLH")
        U = lambda M: (lambda u, w, v: (u[:, ::-1], w[::-1], v[::-1].conj().T))(*np.linalg.svd(M))      # lightest first
        yu = l["Q"].T @ E("quh,h->qu", A.C["yu"], A.hu)
        yd = l["Q"].T @ E("qdl,l->qd", A.C["yd"], A.hd) @ l["d"]
        ye = l["L"].T @ E("lek,k->le", A.C["ye"], A.hd) @ l["e"]
        (uq, su, ur), (dq, sd, dr), (lq, se, er) = map(U, (yu, yd, ye))
        R = {"Q": l["Q"] @ uq.conj(), "u": ur, "d": l["d"] @ dr, "e": l["e"] @ er, "L": l["L"] @ lq.conj()}
        inv = np.linalg.pinv(g("d"), rcond=1e-14).T
        t = {k: g(k) for k in ("ued", "udd", "QQd", "QLd", "uude", "QQQL")}
        sym = abs(t["QQd"] - t["QQd"].transpose(1, 0, 2)).max() / abs(t["QQd"]).max()
        ue, ud = E("abh,ai,bj->ijh", t["ued"], R["u"], R["e"]), E("abh,ai,bj->ijh", t["udd"], R["u"], R["d"])
        qq, ql = E("abh,ai,bj->ijh", (t["QQd"] + t["QQd"].transpose(1, 0, 2)) / 2, R["Q"], R["Q"]), E("abh,ai,bj->ijh", t["QLd"], R["Q"], R["L"])
        CR, CL = -E("ijh,hg,klg->ijkl", ue, inv, ud), -E("ijh,hg,klg->ijkl", qq, inv, ql)
        # direct terms: u u d e is antisymmetric in the two u; Q Q Q L of three different Q gets phases that add to zero (the symmetric part does not exist)
        CR = CR + E("abcd,ai,dj,bk,cl->ijkl", t["uude"], R["u"], R["e"], R["u"], R["d"]) / 2
        q4 = np.zeros_like(t["QQQL"])
        for i, j, k in itertools.product(range(q4.shape[0]), repeat=3):
            if len({i, j, k}) == 2:
                q4[i, j, k] = t["QQQL"][i, j, k] if i == j else 0
            elif len({i, j, k}) == 3:
                q4[i, j, k] = t["QQQL"][i, j, k] * np.exp(2j * np.pi / 3 * sorted((i, j, k)).index(k))
        CL = CL + E("abcd,ai,bj,ck,dl->ijkl", q4, R["Q"], R["Q"], R["Q"], R["L"], optimize=True)
        old = max(abs(CR - CR.transpose(2, 1, 0, 3)).max() / 2, abs(CL).max())
        # part of the off-diagonal masses that running from the string to 1e16 GeV makes with couplings to heavy d pairs, for equal masses at the string
        full = lambda M, r, i: (lambda X: X.conj().T @ X)((np.moveaxis(M, i, -1) @ R[r]).reshape(-1, 3))
        run = {"u": 4 * full(t["udd"], "u", 0) / 2 + 2 * full(t["ued"], "u", 0), "e": 6 * full(t["ued"], "e", 1), "d": 4 * full(t["udd"], "d", 1), "Q": 4 * full(t["QQd"], "Q", 0) + 2 * full(t["QLd"], "Q", 0), "L": 6 * full(t["QLd"], "L", 1)}
        out.append({"CR": CR, "CL": CL, "yu": su, "yd": sd, "ye": se, "V": uq.T @ dq.conj(), "R": R, "old k": float(old), "run": run})
        a = abs(CR - CR.transpose(2, 1, 0, 3))
        print(tag, seed, f"k {old:.3g} floor of core_proton.py {p.floors(old):.2g} GeV | QQd not symmetric {sym:.0e} | u u d e by pair of up quarks (1 lightest): 12 {a[0, :, 1].max():.2g}, 13 {a[0, :, 2].max():.2g}, 23 {a[1, :, 2].max():.2g} | Q Q Q L largest {abs(CL).max():.2g}, with only two lightest Q {abs(CL[:2, :2, :2]).max():.2g}",
              "| u_R:", [" ".join(f"{c.m.c.name[j]}:{abs(v)**2:.3f}" for j, v in zip(T["u"], ur[:, i], strict=True) if abs(v)**2 > .001) for i in range(3)], flush=True)
    c.keep(f"tensor.{tag}.pkl", {"draws": out, "names": {k: [c.m.c.name[j] for j in s.T[k]] for k in "QudeL"}})


# ---------------------------------------------------------------- the loop
def runs(ms):
    """couplings g1 g2 g3 y_t at m_S and the factors of the running of the two dimension-five couplings (u u d e; Q Q Q L) from the string down to m_S, without Yukawas"""
    from e6_high_scale import standard
    s = runs.s = runs.__dict__.get("s") or standard()
    g, a0, top = s(np.log(ms))[:4], 1 / 23., 5.5e17                   # 1/alpha of the string and string scale of core_dpair.txt
    al = 1 / np.linspace(4 * np.pi / g[:3]**2, [1 / a0] * 3, 41)
    I = al.mean(0) * np.log(top / ms) / 4 / np.pi
    return g, (np.exp(12 / 5 * I[0] + 8 * I[2]), np.exp(2 / 5 * I[0] + 6 * I[1] + 8 * I[2])), s


def loopF(M, a, b):
    f = lambda x: 1 + (x / M**2 - 1) / 2 - (x / M**2 - 1)**2 / 6 if abs(x / M**2 - 1) < 1e-3 else x / (x - M**2) * np.log(x / M**2)
    if abs(a / b - 1) < 1e-7:
        a = b * (1 + 1e-6)
    return M / (a - b) * (f(a) - f(b))


class Loop:
    def __init__(s, ms, mg=3e3, mu=3e3, tanb=1., own=None, V=None):
        s.ms, s.mg, s.mu = ms, mg, mu
        s.g, s.R5, s.sm = runs(ms)
        s.al = s.g[:3]**2 / 4 / np.pi
        sb, cb = np.sin(np.arctan(tanb)), np.cos(np.arctan(tanb))
        y = {k: np.array(v) for k, v in YUK(ms, s.g[3]).items()} if own is None else own
        s.fu, s.fd, s.fe = np.diag(y["u"] / sb), np.diag(y["d"] / cb), np.diag(y["e"] / cb)
        s.V = VCKM() if V is None else V

    def pair(s, M, f1, f2, mix):
        """[i', i, j', j]: sum over the two scalars in the loop"""
        if "P" in mix:
            return loopF(M, s.ms**2, s.ms**2) * E("ab,cd->abcd", mix["P"][f1], mix["P"][f2])
        (a, R), (b, Q) = mix["m2"][f1], mix["m2"][f2]                  # eigenvalues in m_S^2 and R with R m2 R+ = diagonal
        F = np.array([[loopF(M, x * s.ms**2, y * s.ms**2) for y in b] for x in a])
        return E("IJ,Ia,Ib,Jc,Jd->abcd", F, R.conj(), R, Q.conj(), Q)

    def four(s, CR, CL, mix):
        """four-fermion coefficients at m_S, 1312.7854 appendix C.1"""
        X, N = CR.conj() * s.R5[0], CL * s.R5[1]
        a1, a2, a3 = s.al / 4 / np.pi
        fu, fd, L = s.fu.astype(complex), s.V.conj() @ s.fd, 1 / 16 / np.pi**2
        h = lambda f1, f2: s.pair(s.mu, f1, f2, mix)
        G = lambda f1, f2: s.pair(s.mg, f1, f2, mix)
        N1 = 2 * N - E("kabl->abkl", N) - E("kbal->abkl", N)
        C1 = L * E("abkl,aibj->ijkl", N1, E("axby,xi,yj->aibj", h("Q", "Q"), fu.conj(), fd.conj()))
        C1 = C1 + L * E("abij,akbl->ijkl", X - E("ibaj->abij", X), E("axby,xk,yl->akbl", h("u", "e"), fu, s.fe))
        C2 = L * E("ijab,akbl->ijkl", N - E("ajib->ijab", N), E("axby,xk,yl->akbl", h("Q", "L"), fu.conj(), s.fe))
        # external Q_i Q_j of the second line: scalars u'_i, d'_j turn into Q through the Yukawas, u_k and e_l stay
        C2 = C2 + L * E("klab,aibj->ijkl", X - E("alkb->klab", X), E("axby,ix,jy->aibj", h("u", "d"), fu, fd))
        gQQ, gQL, gud, guu, gde, gue = G("Q", "Q"), G("Q", "L"), G("u", "d"), G("u", "u"), G("d", "e"), G("u", "e")
        A = N - E("kbal->abkl", N)
        C3 = (-4 / 3 * a3 + 6 / 5 * a1 / 36) * E("abkl,aibj->ijkl", A, gQQ)
        C3 = C3 + a2 * E("abkl,aibj->ijkl", E("akbl->abkl", N) - N + .5 * (E("kbal->abkl", N) - N), gQQ)
        C3 = C3 + a2 * E("ijab,akbl->ijkl", E("iajb->ijab", N) - N + .5 * (E("ajib->ijab", N) - N), gQL) - 6 / 5 * a1 / 12 * E("ijab,akbl->ijkl", N - E("ajib->ijab", N), gQL)
        ud = X - E("klab->alkb", X)                                   # C(a l k b) - C(k l a b)
        uu = X - E("clab->alcb", X)
        C4 = -4 / 3 * a3 * (E("alkb,aibj->ijkl", ud, gud) - E("alcj,aick->ijkl", uu, guu))
        Yu, Yd, Ye = 2 / 3, -1 / 3, -1.
        C4 = C4 - 6 / 5 * a1 * (-Yu * Yd * E("alkb,aibj->ijkl", ud, gud) + Yu**2 * E("alcj,aick->ijkl", uu, guu)
                                + Yd * Ye * E("ickb,bjcl->ijkl", X - E("kcib->ickb", X), gde) + Yu * Ye * E("bcij,bkcl->ijkl", X - E("icbj->bcij", X), gue))
        return C1, C2, C3, C4

    def low(s, C):
        """down to m_Z (one loop, with the mixing of the third) and to 2 GeV"""
        C1, C2, C3, C4 = C
        t = np.linspace(np.log(s.ms), np.log(91.19), 41)
        for a, b in itertools.pairwise(t):
            z = s.sm((a + b) / 2)[:3]**2 / 16 / np.pi**2 * (b - a)
            C1, C2 = C1 * np.exp(-11 / 10 * z[0] - 4.5 * z[1] - 4 * z[2]), C2 * np.exp(-23 / 10 * z[0] - 4.5 * z[1] - 4 * z[2])
            C3 = C3 * np.exp(-.2 * z[0] - 3 * z[1] - 4 * z[2]) - 4 * z[1] * (E("jikl->ijkl", C3) + E("kjil->ijkl", C3) + E("ikjl->ijkl", C3))
            C4 = C4 * np.exp(-6 / 5 * z[0] - 4 * z[2]) - 4 * z[0] * E("kjil->ijkl", C4)
        return [1.255 * x for x in (C1, C2, C3, C4)]

    def modes(s, CR, CL, mix):
        """amplitude of every mode over the largest one allowed"""
        k = 1 / c.MS
        C1, C2, C3, C4 = s.low(s.four(CR * k, CL * k, mix))
        V, r2 = s.V, 2**.5
        o = {}
        for l, n in ((0, "e pi0"), (1, "mu pi0")):
            AL = C1[0, 0, 0, l] * W["pi+ RL"] - V[:, 0] @ C3[0, :, 0, l] * W["pi+ LL"]
            AR = V[:, 0] @ (C2[0, :, 0, l] + C2[:, 0, 0, l]) * W["pi+ RL"] + C4[0, 0, 0, l] * W["pi+ LL"]
            o[n] = np.hypot(abs(AL), abs(AR)) / r2
        AL = C1[0, 1, 0, 1] * W["K0 RL"] - V[:, 1] @ C3[0, :, 0, 1] * W["K0 LL"]
        AR = V[:, 1] @ (C2[0, :, 0, 1] + C2[:, 0, 0, 1]) * W["K0 RL"] + C4[0, 1, 0, 1] * W["K0 LL"]
        o["mu K0"] = np.hypot(abs(AL), abs(AR))
        o["nu pi+"] = np.linalg.norm(-V[:, 0] @ C1[0, 0] * W["pi+ RL"] + E("j,k,jkl->l", V[:, 0], V[:, 0], C3[:, 0]) * W["pi+ LL"])
        B = E("j,k,jkl->l", V[:, 0], V[:, 1], C3[:, :, 0] - C3[:, :, 0].transpose(1, 0, 2))
        o["nu K+"] = np.linalg.norm(-V[:, 0] @ C1[0, 1] * W["us d RL"] - V[:, 1] @ C1[0, 0] * W["ud s RL"] + B * W["ds u LL"]
                                    + E("j,k,kjl->l", V[:, 0], V[:, 1], C3[:, 0]) * W["us d LL"] + E("j,k,jkl->l", V[:, 0], V[:, 1], C3[:, 0]) * W["ud s LL"])
        return {n: float(v / MAXA[n]) for n, v in o.items()}


def YUK(ms, yt):
    """Yukawas y = m / 174.1 GeV: masses at m_Z of arXiv:0712.1419, one-loop running to m_S"""
    from e6_high_scale import L
    t = np.linspace(np.log(91.19), np.log(ms), 200)
    g1, g2, g3, y = np.array([runs.s(x)[:4]**2 for x in t]).T
    I = lambda f: float(np.exp(L * np.trapezoid(f, t))) / 174.1
    up, dn, le = I(3 * y - 17 / 20 * g1 - 9 / 4 * g2 - 8 * g3), I(3 * y - g1 / 4 - 9 / 4 * g2 - 8 * g3), I(3 * y - 9 / 4 * g1 - 9 / 4 * g2)
    return {"u": np.array([.00127 * up, .619 * up, yt]), "d": np.array([.0029 * dn, .055 * dn, 2.89 * I(1.5 * y - g1 / 4 - 9 / 4 * g2 - 8 * g3)]), "e": np.array([.000486570, .102718, 1.74624]) * le}


def phases(d, rng):
    P = {}
    for f in ("Q", "u", "d", "L", "e"):
        M = np.eye(3, dtype=complex)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            M[i, j] = d * np.exp(2j * np.pi * rng.random())
            M[j, i] = M[i, j].conj()
        P[f] = M
    return {"P": P}


def least(r, which, mix, **kw):
    """least m_S and the mode that sets it"""
    CR, CL = r["CR"] * (which != "QQQL"), r["CL"] * (which != "uude")
    top = lambda ms: (lambda o: max(o.items(), key=lambda q: q[1]))(Loop(ms, **{k: (ms if isinstance(v, str) else v) for k, v in kw.items()}).modes(CR, CL, mix))
    x = 1e8
    for _ in range(12):
        n, a = top(x)
        y = max(x * a**(.5 if kw.get("mg") != "m_S" and kw.get("mu") != "m_S" else .8), 1e4)
        if abs(y / x - 1) < 3e-3:
            break
        x = y
    return y, n


GRID = (1., .5, .3, .2, .1, .05, .03, .01, .003, .001, 3e-4, 1e-4, 0.)


def sweep(tag, grid=GRID, tries=6, **kw):
    r, out = c.get(f"tensor.{tag}.pkl")["draws"], {}
    for d in grid:
        z = {w: [least(q, w, phases(d, np.random.default_rng([i, j, 7])), **kw) for i, q in enumerate(r) for j in range(tries if d else 1)] for w in ("both", "uude", "QQQL")}
        out[f"{d:g}"] = {w: {"floor, GeV: 5, 50, 95 per cent": [float(f"{x:.2g}") for x in np.percentile([a for a, _ in v], (5, 50, 95))], "modes": dict(Counter(n for _, n in v))} for w, v in z.items()}
        print(f"{tag:16} d {d:<7g}", " | ".join(f"{w} {o['floor, GeV: 5, 50, 95 per cent']} {o['modes']}" for w, o in out[f"{d:g}"].items()), flush=True)
    return out


def scan(*tags):
    for t in tags or TAGS:
        store(scan={t: sweep(t)})


def variants(*tags):
    base = dict(grid=(1., .1, .01, 0.), tries=2)
    for t in tags or TAGS[2:]:
        for n, kw in {"as the yardstick": {}, "higgsino at m_S": {"mu": "m_S"}, "gauginos and higgsinos 1e5": {"mg": 1e5, "mu": 1e5}, "1e6": {"mg": 1e6, "mu": 1e6}, "1e8": {"mg": 1e8, "mu": 1e8}, "all at m_S": {"mg": "m_S", "mu": "m_S"}, "tan beta 3": {"tanb": 3.}}.items():
            print("--", n)
            store(variants={f"{t}, {n}": sweep(t, **base, **kw)})


def own(*tags):
    """the Yukawas and the quark mixing of the point itself in place of the measured ones"""
    for t in tags or TAGS[2:]:
        r, out = c.get(f"tensor.{t}.pkl")["draws"], {}
        for d in (1., .1, 0.):
            z = [least(q, "both", phases(d, np.random.default_rng([i, 0, 7])), own={"u": q["yu"], "d": q["yd"], "e": q["ye"]}, V=q["V"]) for i, q in enumerate(r)]
            out[f"{d:g}"] = [float(f"{a:.2g}") for a, _ in z]
            print(t, "own Yukawas, d", d, out[f"{d:g}"], Counter(n for _, n in z))
        store(own={t: out})


def exact(*tags):
    """loop with true mass matrices m2 = m_S^2 (1 + s h), h hermitian with entries of modulus 1 off the diagonal and between -1/3 and 1/3 on it, against the one-number rule"""
    for t in tags or TAGS[2:]:
        r, out = c.get(f"tensor.{t}.pkl")["draws"], {}
        for s in (.3, .1, .03, .01):
            z = []
            for i, q in enumerate(r):
                for j in range(3):
                    rng, m2 = np.random.default_rng([i, j, 9]), {}
                    for f in "QudLe":
                        h = s * phases(1., rng)["P"][f]
                        h[np.diag_indices(3)] = 1 + s / 3 * rng.uniform(-1, 1, 3)
                        w, v = np.linalg.eigh(h)
                        m2[f] = w, v.conj().T
                        assert w.min() > 0
                    z.append(least(q, "both", {"m2": m2}))
            out[f"{s:g}"] = [float(f"{x:.2g}") for x in np.percentile([a for a, _ in z], (5, 50, 95))]
            print(t, "off-diagonal mass squared / m_S^2 =", s, "| floor 5, 50, 95 per cent", out[f"{s:g}"], dict(Counter(n for _, n in z)), flush=True)
        store(exact={t: out})


# ---------------------------------------------------------------- what the string says
def mixing(tag="P1+0.05"):
    """pairs of families: difference of charges as a product of values and conjugate values (the kinetic function K takes both), least number"""
    from scipy.optimize import LinearConstraint, milp
    D.base()
    z = (c.STORE if tag in c.STORE else D.SHEET)[tag]
    t, names = c.get(f"tensor.{tag}.pkl"), [n for n in z["names"] if n not in S.SMALL]
    size = dict(zip(z["names"], np.exp(np.array(z["log values"], float)[:, 0]), strict=True))
    X, mods = np.array([c.m.x[D.J[n]] for n in names], float), np.array(c.m.mods, float)
    n, k = len(names), len(mods)
    A = np.vstack([X, -X, mods]).T
    sector = lambda f: "A^{} B^{}".format(*(lambda a, b: min((a, b), (-a % 6, -b % 3)))(*(int(v) for v in c.m.x[D.J[f]][22:24])))

    def least_(a, b, cost):
        r = milp(np.r_[cost, cost, np.zeros(k)], constraints=LinearConstraint(A, *[(c.m.x[D.J[a]] - c.m.x[D.J[b]]).astype(float)] * 2), integrality=np.ones(2 * n + k), bounds=__import__("scipy.optimize", fromlist=["Bounds"]).Bounds(np.r_[np.zeros(2 * n), np.full(k, -400)], np.r_[np.full(2 * n, 12), np.full(k, 400)]), options={"time_limit": 20})
        if r.x is None:
            return None
        q = np.rint(r.x[:2 * n]).astype(int)
        w = [names[i % n] + ("*" if i >= n else "") for i in range(2 * n) for _ in range(q[i])]
        return w, r.status
    out = {}
    for f in "QudLe":
        lead = [max(range(len(t["names"][f])), key=lambda j: np.mean([abs(d["R"][f][j, i])**2 for d in t["draws"]])) for i in range(3)]
        print(f, "light states, lightest first, main fields:", [" ".join(f"{t['names'][f][j]} {w:.2f}" for j, w in sorted(enumerate(np.mean([abs(d["R"][f][:, i])**2 for d in t["draws"]], 0)), key=lambda q: -q[1])[:3] if w > .02) for i in range(3)])
        most = sorted({j for i in range(3) for j in range(len(t["names"][f])) if np.mean([abs(d["R"][f][j, i])**2 for d in t["draws"]]) > .02})
        for a, b in itertools.combinations([t["names"][f][j] for j in most], 2):
            u, v = least_(a, b, np.ones(n)), least_(a, b, np.array([max(-np.log(2.5 * size[q]), .02) for q in names]))
            if u is None:
                out[f"{f} {a} {b}"] = [sector(a), sector(b), None]
                print("  ", f, a, b, sector(a), sector(b), "never, or not found in the time")
                continue
            val = lambda w: float(np.prod([2.5 * size[q.strip("*")] for q in w]))
            out[f"{f} {a} {b}"] = [sector(a), sector(b), len(u[0]), " ".join(u[0]), float(f"{val(u[0]):.1g}"), " ".join(v[0]), float(f"{val(v[0]):.1g}")]
            print("  ", f, a, b, *out[f"{f} {a} {b}"], "" if u[1] == v[1] == 0 else "(clock)", sep=" | ", flush=True)
        r = np.array([abs(d["run"][f]) for d in t["draws"]]) * 3 / 16 / np.pi**2 * np.log(5.5e17 / 1.2e16)
        out[f"{f}, running, 12 13 23, median and largest"] = [[float(f"{h(r[:, i, j]):.1g}") for h in (np.median, np.max)] for i, j in ((0, 1), (0, 2), (1, 2))]
        print("     off-diagonal mass squared / m_S^2 from running to the pair, 12 13 23 (median, largest)", out[f"{f}, running, 12 13 23, median and largest"])
        out[f"{f}, main fields"] = [t["names"][f][j] for j in lead]
    store(mixing={tag: out})


def classes(tag="P1+0.05", tries=6):
    """scalars with one mass per twisted class, m2 = m_S^2 (1 + s u), u drawn in (-1, 1) for each class, diagonal in the fields, times the running from the string to 1.2e16 GeV (leading logarithm, exponentiated so that no mass squared turns negative); the turn to the mass states of quarks makes the mixing"""
    D.base()
    t = c.get(f"tensor.{tag}.pkl")
    out = {}
    for s in (.5, .2, .05, 0.):
        z, mix13 = [], {f: [] for f in "QudLe"}
        for i, q in enumerate(t["draws"]):
            for j in range(int(tries)):
                rng, m2 = np.random.default_rng([i, j, 11]), {}
                u = {}
                for f in "QudLe":
                    v = np.array([u.setdefault(tuple(int(x) for x in c.m.x[D.J[n]][22:24]), rng.uniform(-1, 1)) for n in t["names"][f]])
                    R = q["R"][f]
                    k = expm(-3 / 32 / np.pi**2 * np.log(5.5e17 / 1.2e16) * q["run"][f])
                    h = k @ R.conj().T @ np.diag(1 + s * v) @ R @ k
                    w, e = np.linalg.eigh(h)
                    m2[f] = w, e.conj().T
                    assert w.min() > 0
                    i2 = np.linalg.inv(h)
                    mix13[f].append([abs(i2[a, b]) / (i2[a, a] * i2[b, b]).real**.5 for a, b in ((0, 1), (0, 2), (1, 2))])
                z.append(least(q, "both", {"m2": m2}))
        out[f"{s:g}"] = {"floor": [float(f"{x:.2g}") for x in np.percentile([a for a, _ in z], (5, 50, 95))], "d of each kind, 12 13 23, median and largest": {f: [[float(f"{x:.1g}") for x in g(m, 0)] for g in (np.median, np.max)] for f, m in mix13.items()}}
        print(tag, "spread between classes", s, out[f"{s:g}"], dict(Counter(n for _, n in z)), flush=True)
    store(classes={tag: out})


# ---------------------------------------------------------------- the ceiling
def ceiling():
    import core_m1scale as M
    from high_scale_higgs import boundary
    f = lambda x: "none" if x is None else f"{10**x:.1e}"

    def top(mf, tanb=1., X=0., mt=172.60, a3=.1180, mh=125.13):
        def g(x):
            from e6_high_scale import standard
            z = standard(mt, mh, a3)(x * np.log(10))
            return M.gap(10**x, mf or 10**x, mh, tanb, mt, a3) - (boundary(z, tanb, X) - boundary(z, tanb, 0.))
        lo, hi = np.log10(mf or 1e4) + .1, 17.
        xs = np.linspace(lo, hi, 28)
        v = []
        for x in xs:
            v.append(g(x))
            if v[-1] < 0:
                break
        return None if v[0] < 0 else hi if v[-1] > 0 else brentq(g, xs[len(v) - 2], xs[len(v) - 1], xtol=1e-3)
    out = {}
    for mf in (3e3, None):
        w = "gauginos at " + ("m_S" if mf is None else "3 TeV")
        r = {"central": top(mf), "tan beta 1.5": top(mf, 1.5), "tan beta 2": top(mf, 2.), "tan beta 3": top(mf, 3.), "stop mixing 1": top(mf, 1., 1.), "stop mixing 6, tan beta 1": top(mf, 1., 6.), "top +0.27": top(mf, mt=172.87), "top +0.54": top(mf, mt=173.14), "top -0.27": top(mf, mt=172.33), "top +1 GeV": top(mf, mt=173.6),
             "alpha_3 -0.0009": top(mf, a3=.1171), "alpha_3 +0.0009": top(mf, a3=.1189), "Higgs +1 GeV (theory)": top(mf, mh=126.13), "Higgs -1 GeV (theory)": top(mf, mh=124.13)}
        out[w] = {k: v if v is None else round(float(v), 2) for k, v in r.items()}
        print(w, {k: f(v) for k, v in r.items()}, flush=True)
    store(**{"ceiling, log10 m_S": out})


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
