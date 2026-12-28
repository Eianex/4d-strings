# ruff: noqa: E501, E741
r"""One-loop masses of all massless scalars of a string of nosusy_z3_model  (task nosusy-z3).

Both sides are free bosons and every vertex is a pure exponential, so the torus two-point function is a lattice sum:
    F(z) = tau_2^-1 |eta|^-4 eta^-22 conj(eta^-10) |theta1'/theta1(z)|^4 (1/6) sum over (a, b) of phase x sum_lambda (-1)^F (1/3) sum_w e(z q.lambda_L) conj e(z w.lambda_R) ...
m^2 = pole + smooth in units g_a^2 M_s^2/(48 pi^2), g_a^2 = g^2/2 (as e6_z6i_twopoint):
    smooth = -(3/(4 pi^4)) int_F d^2tau/tau_2^2 Re tau_2 int d^2z F(z),    pole = +sum_i r_i q.D_i,   D_i = (3/pi) int_F d^2tau/tau_2^2 <(-1)^F lambda_L lambda_i>
(sign: with supersymmetry it is q.Tr q, the usual Fayet-Iliopoulos term).
Run: python FILE check | python FILE TORUS NAME   (models of `MODELS`, or E and the number of a string in data/nosusy_z3_models.json)
"""
import json
import pickle
import sys
import time
from pathlib import Path

import e6_vacuum_energy as ve
import e6_z6i_masses as ms
import e6_z6i_twopoint as tp
import numpy as np
from nosusy_z3_model import AL, AR, WL, WR, Model, fix, lift

PI = np.pi
FAC = -3 / (4 * PI**4)
TMP = Path("/tmp/nosusy-z3")
z8 = [0.] * 8
U = [1 / 3, 1 / 3, -2 / 3, *[0.] * 5]
D16 = [1., *[0.] * 7, 1., *[0.] * 7, *[0.] * 9]
MODELS = {"1": [*U, *[0.] * 17], "2": [1 / 3, 1 / 3, *[0.] * 6, 2 / 3, *[0.] * 7, *[0.] * 9], "3": [*U, *U[:3], *U[:3], 0, 0, *[0.] * 9]}


def th(half, sign, u, tau, sh, ph):
    return tp.th1x(half, sign, u, tau, sh, ph)


def e8(src, tau, sh, ph):
    """Theta of E8 + sh with phases e(x.ph) and sources src (..., 8)."""
    out = 0
    for half in (0, .5):
        for sign in (1, -1):
            out = out + np.prod([th(half, sign, src[..., j], tau, sh[j], ph[j]) for j in range(8)], axis=0) / 2
    return out


def plane(b, w, src, tau, sh, ph):
    """Three classes of a plane: sum over x in lattice + c w + sh of q^(x^2/2) e(x.src + x.ph)."""
    dual = np.linalg.pinv(b).T                                         # dual.b = 1
    cen = -(src.imag @ dual.T) / tau.imag                              # integer coordinates of the peak
    m = np.arange(-5, 6)
    n1, n2 = (x.ravel() for x in np.meshgrid(m, m, indexing="ij"))
    s, s3 = src @ b.T, []
    g = b @ b.T
    for c in range(3):
        off = dual @ (c * w + sh)
        n0 = np.round(cen - off)
        x1, x2 = n0[..., :1] + n1 + off[0], n0[..., 1:] + n2 + off[1]
        lam_ph = b @ ph
        # the part of c w + sh lies in the plane, so coordinates are enough
        s3.append(np.exp(1j * PI * tau * (g[0, 0] * x1 * x1 + g[1, 1] * x2 * x2 + 2 * g[0, 1] * x1 * x2)
                         + 2j * PI * (x1 * (s[..., :1] + lam_ph[0]) + x2 * (s[..., 1:] + lam_ph[1]))).sum(-1))
    return s3


def lam(M, src_l, src_r, tau):
    """sum over the kept states of (-1)^F q^.. qbar^.. e(lambda_L.src_l) conj e(lambda_R.src_r), without the eta functions.  src_l (..., 25), src_r (..., 3, 13): mean over the 3."""
    out = 0
    n = len(M.sec)
    memo = {}

    def left(i, sh, ph):
        k = i, tuple(np.round(sh, 6)), tuple(np.round(ph, 6))
        if k not in memo:
            memo[k] = (e8 if i < 2 else lambda *x: plane(AL, WL, *x))(src_l[..., 8 * i:8 * i + 8] if i < 2 else src_l[..., 3 * i + 10:3 * i + 13], tau, sh, ph)
        return memo[k]
    for a in M.sec:
        for b in M.sec:
            sa, sb = np.array(a) @ M.V, np.array(b) @ M.V
            ra, rb, pa, pb = np.array(a) @ M.r, np.array(b) @ M.r, np.array(a) @ M.s, np.array(b) @ M.s
            phase = np.exp(-1j * PI * (np.array(b) @ M.g @ np.array(a)))
            f = 0
            for half, sign, w in ((0, 1, .5), (0, -1, -.5), (.5, 1, -.5), (.5, -1, -.5)):
                f = f + w * np.prod([th(half, sign, src_r[..., j], tau, ra[j], rb[j]) for j in range(4)], axis=0)
            R = [plane(AR, WR, src_r[..., 4 + 3 * i:7 + 3 * i], tau, pa[3 * i:3 * i + 3], pb[3 * i:3 * i + 3]) for i in range(3)]
            L = [left(i + 2, sa[16 + 3 * i:19 + 3 * i], sb[16 + 3 * i:19 + 3 * i]) for i in range(3)]
            t = 0
            for cl, cr in M.glue:
                t = t + L[0][cl[0]] * L[1][cl[1]] * L[2][cl[2]] * np.conj(f * R[0][cr[0]] * R[1][cr[1]] * R[2][cr[2]]).mean(-1)
            out = out + phase * t * left(0, sa[:8], sb[:8]) * left(1, sa[8:16], sb[8:16])
    return out / n


def etas(tau):
    e = complex(np.asarray(ve.eta(tau)).ravel()[0])
    return 1 / (e**24 * np.conj(e)**12 * tau.imag)


def theta1(z, tau):
    x = tp.th1x(.5, -1, z, tau, 0, 0)
    n = np.arange(-9, 9) + .5
    d = ((-1.)**(n - .5) * n * np.exp(1j * PI * tau * n * n)).sum() * 2j * PI
    return x / d


def func(M, q, w):
    def f(z, tau):
        z = np.asarray(z, complex)
        zz = z[:, None, None]
        return lam(M, zz * q, zz[..., None] * w, tau) * etas(tau) / np.abs(theta1(z, tau))[:, None]**4
    return f


def current(M, q, i, tau, h=2e-3):
    """<(lambda_L.q) lambda_i>, i = internal fermion plane."""
    o = np.zeros((1, 13))
    o[0, 1 + i] = h
    v = [lam(M, s * h * q, np.broadcast_to(t * o, (len(q), 1, 13)), tau) for s, t in ((1, 1), (1, -1))]
    return ((v[0] - v[1]) * etas(tau)).real * tau.imag / (2 * h * h * (2 * PI)**2)


def fields(M):
    """One scalar per multiplet of the gauge group, one per right word class: [(sector, q, R, multiplicity of that (q))]."""
    st = M.massless()
    a, q, R = st["sc"]
    roots = st["roots"]
    rng = np.random.default_rng(8).normal(size=25)
    pos = roots[roots @ rng > 0]
    out = {}
    for x, y, r in zip(a, q, R, strict=True):
        if r[1:4].sum() < 0 or (len(pos) and (pos @ y < -1e-6).any()):
            continue
        k = tuple(x), tuple(np.round(y, 5) + 0.)
        out.setdefault(k, []).append((r, y))
    dims = []
    for (x, _), r in out.items():
        dims.append((x, r[0][1], r[0][0], len(r), weights(r[0][1], roots)))
    return dims, st


def weights(y, roots):
    """Number of weights of the Weyl orbit (all the scalars have q^2 = 2 at level 1: the orbit is the whole multiplet)."""
    if not len(roots):
        return 1
    seen, new = {tuple(np.round(roots @ y).astype(int))}, [y]          # a weight is known by its integer products with the roots
    while new:
        x = new.pop()
        p = roots @ x
        for j in np.flatnonzero(p > .5):
            z = x - np.round(p[j]) * roots[j]
            k = tuple(np.round(roots @ z).astype(int))
            if k not in seen:
                seen.add(k)
                new.append(z)
    return len(seen)


def run(M, name, verbose=True):
    fl, st = fields(M)
    q = np.array([x[1] for x in fl])
    w = np.array([lift(x[2]) for x in fl])
    if verbose:
        print(name, "roots", len(st["roots"]), "scalars", len(st["sc"][0]), "fermions", len(st["fe"][0]), "N_b - N_f", st["n"], "multiplets", [(x[0], x[4], x[3]) for x in fl], flush=True)
    kept = TMP / f"G_{name}.pkl"
    done = pickle.loads(kept.read_bytes()) if kept.exists() else {}
    f = func(M, q, w)
    for i, (x, y, _) in enumerate(ms.nodes()):
        if i in done:
            continue
        t, chk, tau = time.time(), [], complex(x, y)
        g = ms.zint(lambda z, tau=tau: f(z, tau), tau, check=chk)
        c = np.array([current(M, q, k, tau) for k in range(3)])
        vac = (lam(M, np.zeros((1, 25)), np.zeros((1, 1, 13)), tau) * etas(tau))[0].real * tau.imag
        done[i] = g, c, vac
        kept.write_bytes(pickle.dumps(done))
        if verbose:
            print(i, round(x, 3), round(y, 3), g.real.round(1).tolist()[:8], "Z", round(vac, 3), "|z|^-2 / |z|^-4", abs(chk[0][1]).max().round(4), abs(chk[0][0]).max().round(1), round(time.time() - t), "s", flush=True)
    nd = ms.nodes()
    v, c = np.array([done[i][0] for i in range(len(nd))]), np.array([done[i][1] for i in range(len(nd))])
    tot = ms.integrate(v, nd)[0] * FAC
    err = ms.spread(v, nd) * abs(FAC)
    D = np.array([ms.integrate(c[:, k], nd)[0] for k in range(3)]) * 3 / PI
    rows = []
    fe = st["fe"]
    sg = fe[2][:, 1:4] @ np.ones(3) / 3
    sa = st["sc"][2][:, 1:4] @ np.ones(3) / 3
    T = sa @ st["sc"][1] - sg @ fe[1]
    for k, x in enumerate(fl):
        rows.append({"sector": [int(s) for s in x[0]], "dim": x[4], "copies": x[3], "q": q[k].round(6).tolist(), "smooth": float(tot[k]), "error": float(err[k]),
                     "pole": float(x[2][1:4] @ D[:, k]), "pole from massless states": float(q[k] @ T)})
    return rows


if __name__ == "__main__":
    if sys.argv[1] == "check":
        M = Model("E", MODELS["1"], fix(MODELS["1"], D16))
        fl, _ = fields(M)
        f = func(M, np.array([x[1] for x in fl]), np.array([lift(x[2]) for x in fl]))
        z, t = np.array([.21 + .17j]), .13 + 1.07j
        v = [f(z, t), f(z + 1, t), f(z + t, t), f(-z, t), f(z, t + 1), f(-z / t, -1 / t) / abs(t)**4]
        for x in v:
            print(np.round(x[0], 5)[:6])
    else:
        tor, name = sys.argv[1:3]
        susy = len(sys.argv) > 3
        if tor == "E" and name not in MODELS:                          # number of a string in the data file
            m = next(x for x in json.loads((Path(__file__).parents[1] / "data/nosusy_z3_models.json").read_text()) if x["i"] == int(name))
            v, d = m["v"], m["delta"]
        else:
            v = MODELS[name]
            d = fix(v, D16)
        rows = run(Model(tor, v, d, susy), f"{tor}{name}{'s' if susy else ''}")
        (TMP / f"m_{tor}{name}{'s' if susy else ''}.json").write_text(json.dumps(rows))
        for r in rows:
            print(r["sector"], "dim", r["dim"], "x", r["copies"], "smooth", round(r["smooth"], 2), "+-", round(r["error"], 2), "pole", round(r["pole"], 2), round(r["pole from massless states"], 2), "total", round(r["smooth"] + r["pole"], 2))
