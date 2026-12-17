"""Moduli-dependent string thresholds (DKL) at the su(6)_1 k_Y = 5/3 point (astra-line23, R690-).

Author: opus-5.5-high (2026-12-17). Note: notes/astra-line23.md. Only the primes 2 and 3.

The point: Z6-II, Gamma_L = D4 + E7 + E8 (core-trinification), g0 = su(6)_1 + su(3)_1^3 + su(2)_1
+ su(2)_3 + u(1)^6, colour and su(2)_L inside su(6)_1 (core-32 SU(5)-like embedding), the exact
three-family hypercharge of core-30/34 (k_Y = 5/3). astra-line22 (R684) found that the one-loop
couplings need string thresholds (Delta_2 - Delta_Y, Delta_3 - Delta_2)/4pi = (3.24, 1.73).

(1) N = 2 coefficients (Dixon-Kaplunovsky-Louis, Nucl. Phys. B355 (1991) 649): the Z6-II twist
    v = (1/6, 1/3, -1/2) has two N = 2 subgroups, G3 = <g^2> (order 3, fixes the B2 plane,
    weight |G3|/|G| = 1/2) and G2 = <g^3> (order 2, fixes the B3 plane, weight 1/3). For a gauge
    generator Q (eigenvalues = charges) the N = 2 beta coefficient of the theory T^6/G_i is
        b^{G3} = -2 T(sigma^2 = 1) + T(sigma^2 = w) + T(sigma^2 = w^2) + 2 Tr_{T_2} Q^2,
        b^{G2} = -2 T(sigma^3 = 1) + 2 T(sigma^3 = -1) + Tr_{T_3} Q^2,
    T(.) = trace of ad(Q)^2 on the sigma-eigenspaces of the left current algebra (vector and
    untwisted hypermultiplets), T_k the theta^k ground states (twisted hypers): exactly the
    formula of core_twentysix.n2_betas (R522), here for any Cartan generator Q at this point,
    not only for coroots at the Gepner point. Q is built from a dual vector c of the frozen data
    (Q(state) = q . c) as H = cart @ (binv @ c), binv the weight basis of
    core_thirty.build_trinification_data (the rebuilt spectrum reproduces the frozen q12
    exactly: checked).
    Generators: colour (half coroot of su(6) simple root 0), weak (half coroot of root 3), the
    unit-normalised hypercharge Y / sqrt(k_Y), and half a coroot of each g0 factor.
(2) the thresholds Delta_a = -(1/2) b_a^{G3} L(T3, U3) - (1/3) b_a^{G2} L(T2, rho), L(T, U) =
    log(Im T |eta(T)|^4 Im U |eta(U)|^4), in alpha_a^-1 += Delta_a / 4pi (unit-normalised Y);
    the requirements with and without spacetime SUSY; universal shifts; and the su(6)-breaking
    scale that the data ask for (one loop).

    python scripts/astra_line23.py           # ~12 min (spectrum ~7 min); writes the JSON
    python scripts/astra_line23.py --fast    # reuse the stored N = 2 traces, redo (2) only
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as F
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np  # noqa: E402

from strings4d import gauge_running as gr  # noqa: E402

OUT = ROOT / "tests" / "data" / "astra_line23.json"
KY = F(5, 3)
WEIGHT = {"G3": F(1, 2), "G2": F(1, 3)}   # |G_i| / |G|
RHO = complex(-0.5, math.sqrt(3) / 2)


# ------------------------------------------------------------------ data-side generators (fast)

def _kform():
    import sympy as sp

    from strings4d import core_thirtytwo as c32
    raw = c32.tri_raw()
    k = sp.Matrix([[sp.Rational(x) for x in r] for r in raw["kform"]])
    return raw, k, k.inv()


def half_coroot(r, kinv) -> list:
    """dual vector c with q . c = (Dynkin label of q along the root r) / 2."""
    import sympy as sp
    rv = sp.Matrix([sp.Rational(x) for x in r])
    n2 = 2 * (rv.T * kinv * rv)[0, 0]
    return [F(str(x)) for x in (2 * kinv * rv / n2)]


@cache
def hypercharge() -> list:
    """the exact three-family k_Y = 5/3 hypercharge of the point (dual vector, q . c = Y)."""
    from strings4d import core_thirty as c30
    from strings4d import core_thirtytwo as c32
    pt = c32.su6_point(True)
    x = c30.floor(pt, 3)["x"]
    return c32.full_y(c32.tri_raw(), c32.SU6_COLOUR, c32.SU6_WEAK, x)


def generators() -> dict:
    """{name: dual vector} of the gauge generators whose N = 2 coefficients we compute; Y is
    unit-normalised (divided by sqrt(k_Y) only through the trace, see n2_coefficients)."""
    from strings4d import core_thirtytwo as c32
    raw, _, kinv = _kform()
    (fc, ic), (fw, iw) = c32.SU6_COLOUR, c32.SU6_WEAK
    out = {"colour": half_coroot(raw["roots"][fc][ic], kinv),
           "weak": half_coroot(raw["roots"][fw][iw], kinv),
           "Y": hypercharge()}
    for f in range(len(raw["roots"])):
        out[f"factor{f}"] = half_coroot(raw["roots"][f][0], kinv)
    return out


def y_projection() -> dict:
    """k_Y and the part of it carried by each g0 factor: the K-norm of the projection of the
    hypercharge dual vector on the span of that factor's coroots (exact rationals)."""
    import sympy as sp
    raw, k, kinv = _kform()
    y = sp.Matrix([sp.Rational(str(v)) for v in hypercharge()])
    out = {"k_Y": str((y.T * k * y)[0, 0]), "factors": [str(f[0]) for f in raw["factors"]],
           "k_par": []}
    for roots in raw["roots"]:
        d = sp.Matrix.hstack(*[2 * kinv * sp.Matrix([sp.Rational(t) for t in r]) for r in roots])
        coef = (d.T * k * d).inv() * (d.T * k * y)
        p = d * coef
        out["k_par"].append(str((p.T * k * p)[0, 0]))
    return out


def su6_matter_trace() -> str:
    """Tr Q^2 of an su(6) half-coroot over the 403 frozen chiral states: b_6 (N = 1) of the
    massless chiral content is -3 * 6 + this (vector-like massless pairs are not in the data)."""
    from strings4d import core_thirtytwo as c32
    raw = c32.tri_raw()
    return str(sum((F(lb[0][0], 2) ** 2 for lb in raw["labels"]), F(0)))


# ------------------------------------------------------------------ (1) N = 2 traces (slow)

def _rat(x: float, den: int = 144) -> F:
    f = F(x).limit_denominator(den)
    assert abs(float(f) - x) < 1e-6, x
    return f


def n2_coefficients() -> dict:
    """Build the point (core_trinification), rebuild its spectrum to get the weight basis, and
    compute the sigma-eigenspace traces and twisted-ground traces of every generator."""
    from strings4d import core_thirty as c30
    from strings4d import core_trinification as tri
    from strings4d import core_twentysix as c26

    t0 = time.time()
    tri.levels()
    sp_ = tri.spectrum()
    m = sp_["m"]
    raw = json.loads(c30.TRI_DATA.read_text())
    w = np.array([mu for s in sp_["cw"] for mu in sp_["cw"][s]], dtype=complex)
    binv = np.linalg.inv(w[raw["basis_rows"]])
    q12 = np.rint(12 * (w @ binv).real).astype(int)
    from collections import Counter
    same = Counter(map(tuple, q12.tolist())) == Counter(tuple(r) for r in raw["q12"])
    assert same, "rebuilt spectrum does not reproduce the frozen weights"
    ca = m.ct.current_algebra(tri.K)
    cart = m.ct.gauge_algebra(tri.K)["cartan"]
    ads = np.array(m.ct.fixed_subalgebra(tri.K)["ads"])
    sig = ca["sigma"]
    ev, vec = np.linalg.eig(sig)
    vinv = np.linalg.inv(vec)
    tw = {k: m.twisted_ground(k, c26.BALANCED) for k in (2, 3)}
    w3 = np.exp(2j * np.pi / 3)
    out = {"frozen_spectrum_reproduced": bool(same), "dim_currents": int(sig.shape[0]),
           "twisted_dims": {str(k): int(tw[k].dim) for k in (2, 3)}, "generators": {}}
    for name, c in generators().items():
        h = cart @ (binv @ np.array([float(t) for t in c]))
        sigma_err = float(np.abs(sig @ h - h).max())
        adh = np.tensordot(h, ads, axes=(0, 0))
        diag = np.einsum("ij,jk,ki->i", vinv, adh @ adh, vec).real
        scale = 1 / float(KY) if name == "Y" else 1.0

        def tr(pred, diag=diag, scale=scale):
            return _rat(scale * float(np.sum(diag[[pred(z) for z in ev]])))
        t = {"s2_1": tr(lambda z: abs(z ** 2 - 1) < 1e-6),
             "s2_w": tr(lambda z: abs(z ** 2 - w3) < 1e-6),
             "s2_w2": tr(lambda z: abs(z ** 2 - w3.conjugate()) < 1e-6),
             "s3_p": tr(lambda z: abs(z ** 3 - 1) < 1e-6),
             "s3_m": tr(lambda z: abs(z ** 3 + 1) < 1e-6)}
        zt = {k: tw[k].zero_mode(h) for k in (2, 3)}
        tt = {k: _rat(scale * float(np.trace(zt[k] @ zt[k]).real)) for k in (2, 3)}
        total = _rat(scale * float(np.trace(adh @ adh).real))
        g3u = -2 * t["s2_1"] + t["s2_w"] + t["s2_w2"]
        g2u = -2 * t["s3_p"] + 2 * t["s3_m"]
        out["generators"][name] = {
            "sigma_err": sigma_err, "traces": {k: str(v) for k, v in t.items()},
            "twisted": {str(k): str(v) for k, v in tt.items()}, "total_adjoint": str(total),
            "G3": {"untwisted": str(g3u), "twisted": str(2 * tt[2]), "b": str(g3u + 2 * tt[2])},
            "G2": {"untwisted": str(g2u), "twisted": str(tt[3]), "b": str(g2u + tt[3])}}
        print(name, out["generators"][name]["G3"]["b"], out["generators"][name]["G2"]["b"],
              f"{time.time() - t0:.0f}s", flush=True)
    return out


# ------------------------------------------------------------------ (2) thresholds and running

def eta(tau: complex, nmax: int = 200) -> complex:
    q = np.exp(2j * np.pi * tau)
    n = np.arange(1, nmax + 1)
    return complex(np.exp(2j * np.pi * tau / 24) * np.prod(1 - q ** n))


def big_l(t: complex, u: complex = RHO) -> float:
    """L(T, U) = log(Im T |eta(T)|^4 Im U |eta(U)|^4) (< 0; -L >= 2.067, at T = U = rho)."""
    return float(np.log(t.imag * abs(eta(t)) ** 4) + np.log(u.imag * abs(eta(u)) ** 4))


def deltas(b: dict, t3: complex, t2: complex, u3: complex = RHO) -> dict:
    """{generator: Delta_a} (DKL, universal constants and Green-Schwarz part dropped)."""
    l3, l2 = big_l(t3, u3), big_l(t2, RHO)
    return {a: -float(WEIGHT["G3"] * F(v["G3"])) * l3 - float(WEIGHT["G2"] * F(v["G2"])) * l2
            for a, v in b.items()}


def needed(susy: bool, m_susy: float = 1.0e3, k_y: float = float(KY)) -> dict:
    """(x, y) = ((Delta_2 - Delta_Y)/4pi, (Delta_3 - Delta_2)/4pi) at M_string = g 5.27e17 GeV
    that fit sin^2 theta_W, alpha_s and alpha_em(M_Z) at one loop (convention of
    gauge_running.ky_needed: Delta_Y = 0, unit-normalised Y). SUSY: MSSM above m_susy, SM below,
    DR-bar conversion; non-SUSY: SM with one Higgs doublet up to M_string."""
    e, s = gr.ALPHA_EM_INV_MZ, gr.SIN2_MZ
    a_mz = np.array([0.6 * (1 - s) * e, s * e, 1 / gr.ALPHA_S_MZ])
    b_mssm = gr.susy_betas(gr.MSSM)[0]
    au = 23.0
    for _ in range(300):
        ms = math.sqrt(4 * math.pi / au) * gr.KAPLUNOVSKY
        if susy:
            rest = (b_mssm / (2 * math.pi) * math.log(ms / m_susy)
                    + gr.SM_B / (2 * math.pi) * math.log(m_susy / gr.M_Z)
                    + np.array(gr.CASIMIR_G) / (12 * math.pi))
        else:
            rest = gr.SM_B / (2 * math.pi) * math.log(ms / gr.M_Z)
        new = (a_mz[0] - rest[0]) / (0.6 * k_y)
        if abs(new - au) < 1e-13:
            break
        au = 0.5 * au + 0.5 * new
    x = a_mz[1] - rest[1] - au
    y = a_mz[2] - rest[2] - au - x
    return {"x": float(x), "y": float(y), "alpha_str_inv": float(au), "m_string": float(ms)}


def unify_at(v: float, susy: bool, m_susy: float = 1.0e3, k_y: float = float(KY)) -> dict:
    """One loop with alpha_Y^-1 = k_Y alpha_u^-1, alpha_2^-1 = alpha_3^-1 = alpha_u^-1 at the
    scale v (su(6) -> SM breaking: Y, colour and su(2)_L inside su(6)), alpha_u from alpha_em."""
    b_mssm = gr.susy_betas(gr.MSSM)[0]
    if susy:
        rest = (b_mssm / (2 * math.pi) * math.log(v / m_susy)
                + gr.SM_B / (2 * math.pi) * math.log(m_susy / gr.M_Z)
                + np.array(gr.CASIMIR_G) / (12 * math.pi))
    else:
        rest = gr.SM_B / (2 * math.pi) * math.log(v / gr.M_Z)
    au = (gr.ALPHA_EM_INV_MZ - 5 / 3 * rest[0] - rest[1]) / (k_y + 1)
    a = np.array([0.6 * k_y, 1.0, 1.0]) * au + rest
    _, s2, als = gr.observables(a)
    return {"v": v, "alpha_u_inv": float(au), "sin2": float(s2),
            "alpha_s": float(als) if a[2] > 0 else float("nan")}


def best_v(susy: bool) -> dict:
    """the scale v where unify_at hits the measured sin^2 theta_W (bisection in log v)."""
    lo, hi = 1e8, 1e19
    goal = gr.SIN2_MZ

    def f(vv: float) -> float:
        return unify_at(vv, susy)["sin2"] - goal
    assert f(lo) * f(hi) < 0
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if f(mid) * f(lo) > 0:
            lo = mid
        else:
            hi = mid
    return unify_at(lo, susy)


def v_window(susy: bool, tol: float, n: int = 801) -> list:
    """[v_min, v_max] (log grid 1e12..1e18 GeV) where unify_at gives sin^2 theta_W and alpha_s
    both within a relative `tol` of the measured values; [] if nowhere."""
    ok = [v for v in np.geomspace(1e12, 1e18, n)
          if abs(unify_at(float(v), susy)["sin2"] / gr.SIN2_MZ - 1) < tol
          and abs(unify_at(float(v), susy)["alpha_s"] / gr.ALPHA_S_MZ - 1) < tol]
    return [float(min(ok)), float(max(ok))] if ok else []


def above_v(v: float, alpha_inv_v: float, b6: float) -> dict:
    """su(6) running from v to M_string = g 5.27e17 GeV (one loop, self-consistent)."""
    ms = 4e17
    a = alpha_inv_v
    for _ in range(200):
        a = alpha_inv_v - b6 / (2 * math.pi) * math.log(ms / v)
        if a <= 0:
            return {"alpha_str_inv": a, "m_string": float("nan")}
        new = math.sqrt(4 * math.pi / a) * gr.KAPLUNOVSKY
        if abs(new - ms) < 1e-9 * ms:
            break
        ms = new
    return {"alpha_str_inv": float(a), "m_string": float(ms), "ratio": float(v / ms)}


def analysis(n2: dict) -> dict:
    b = {a: {"G3": g["G3"]["b"], "G2": g["G2"]["b"]} for a, g in n2["generators"].items()}
    sm = ("Y", "weak", "colour")
    pts = {"rho": RHO, "i": 1j, "2i": 2j, "5i": 5j, "20i": 20j}
    grid = []
    for n3, t3 in pts.items():
        for n2_, t2 in pts.items():
            d = deltas({a: b[a] for a in sm}, t3, t2)
            grid.append({"T3": n3, "T2": n2_, "Delta": d["Y"],
                         "x": (d["weak"] - d["Y"]) / (4 * math.pi),
                         "y": (d["colour"] - d["weak"]) / (4 * math.pi)})
    max_nonuniv = max(max(abs(r["x"]), abs(r["y"])) for r in grid)
    need_s = needed(True)
    need_n = needed(False)
    univ = [{"u_over_4pi": u / (4 * math.pi),
             **{k: float(v) for k, v in gr.ky_prediction(float(KY), 1.0e3,
                                                          delta=(u, u, u)).items()}}
            for u in (0.0, -100.0, -500.0, 100.0)]
    vs = [unify_at(v, True) for v in (1e16, 1.5e16, 2e16, 3e16)]
    bs, bn = best_v(True), best_v(False)
    b6 = -18 + float(F(su6_matter_trace()))
    return {"b_n2": b, "grid": grid, "max_nonuniversal": max_nonuniv,
            "needed_susy": need_s, "needed_nosusy": need_n,
            "needed_susy_ky_needed": list(gr.ky_needed(float(KY), 1.0e3)),
            "universal_shift": univ, "su6_breaking_susy": vs, "best_v_susy": bs,
            "best_v_nosusy": bn, "v_window_susy_10pc": v_window(True, 0.10),
            "v_window_susy_3pc": v_window(True, 0.03),
            "v_window_nosusy_10pc": v_window(False, 0.10),
            "su6_matter_trace": su6_matter_trace(), "b6_net": b6,
            "above_v": above_v(bs["v"], bs["alpha_u_inv"], b6),
            "y_projection": y_projection()}


def main() -> None:
    fast = "--fast" in sys.argv
    if fast:
        n2 = json.loads(OUT.read_text())["n2"]
    else:
        n2 = n2_coefficients()
    res = {"n2": n2, "analysis": analysis(n2)}
    OUT.write_text(json.dumps(res, indent=1, default=float) + "\n")
    a = res["analysis"]
    print("max non-universal threshold over the grid:", a["max_nonuniversal"])
    print("needed SUSY:", a["needed_susy"], "non-SUSY:", a["needed_nosusy"])
    print("best su(6) breaking scale SUSY:", a["best_v_susy"], "non-SUSY:", a["best_v_nosusy"])
    print("above v:", a["above_v"], "b6 net", a["b6_net"])
    print("Y projection:", a["y_projection"])


if __name__ == "__main__":
    main()
