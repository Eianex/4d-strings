"""Front A-26: do the half-charged states of the level-one k_Y = 11/3 and 14/3 readings hide
behind a confining hidden SU(2)?

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-26.md (R2160-...). Issue #605.

front-a-24 (R2102) found that every level-one reading with |phi_Y|^2 not even has massless
colourless states with Q = +-1/2, all doublets of a hidden SU(2). Three questions:

1. *The lock* (R2160-R2161). Is "fractional charge <=> charged under a hidden centre" exact? We
   look for a central coweight z of the hidden non-abelian factors with phi_Y - z in the gauge
   lattice (u in K and u.V integral). Then Q + t/3 = z.p (mod 1) for *every* state of the string,
   massive ones included: the level-one analogue of the Standard Model's colour-triality lock
   Q + t/3 in Z. ``centre_class`` does the search (every fundamental coweight of every hidden A_n,
   i.e. every central element, in every combination).
2. *The running* (R2162-R2164). The hidden SU(2) at level one starts with g_h = g_string. With n
   light doublets: b = 6 - n/2 (superpartners, N = 1) or b = 22/3 - n/3 (Weyl fermions only).
   ``lambda_h`` gives the one-loop confinement scale; ``susy_su2_phase`` the exact (Seiberg) phase
   of SUSY SU(2) with n doublets.
3. *The chain* (R2165-R2167): breaking (front-a-20 filter), whether the vevs leave the hidden SU(2)
   unbroken, how many hidden doublets they make heavy at cubic order, the coupling window
   (core_sixtyfour.ky_interval) and the Yukawas (R1907).
"""

from __future__ import annotations

import itertools
import math

import numpy as np

# ================================================================ R2160: the hidden-centre lock


def central_coweights(typ: str, simp: np.ndarray) -> list[np.ndarray]:
    """Fundamental coweights of a simply-laced A_n factor (roots of norm 2, so coweights =
    weights): omega_m = row m of Cartan^-1 times the simple roots. exp(2 pi i omega_m . H) is
    the central element of order (n+1)/gcd(m, n+1). D and E factors: none needed here."""
    if not typ.startswith("A"):
        return []
    g = simp @ simp.T
    return list(np.linalg.inv(g) @ simp)


def in_gauge_lattice(kb: np.ndarray, v: np.ndarray, u: np.ndarray) -> bool:
    """u in K (rows kb) and u.V integral: then u.p is an integer for every state of every
    sector (p in K* + kV)."""
    c = np.linalg.lstsq(kb.T, u, rcond=None)[0]
    in_k = bool(np.allclose(c, np.rint(c), atol=1e-8) and np.allclose(np.rint(c) @ kb, u))
    return in_k and abs(u @ v - round(u @ v)) < 1e-8


def centre_class(phi: np.ndarray, kb: np.ndarray, v: np.ndarray, factors: list,
                 hidden: list[int]) -> list[list[tuple]]:
    """Every combination z = sum of one fundamental coweight (or none) per hidden factor with
    phi - z in the gauge lattice: [[(factor index, type, coweight index), ...], ...]. [[]] means
    phi itself is in the lattice (all charges integral); [] means no hidden centre explains the
    fractional charges."""
    cw = {i: central_coweights(factors[i][0], factors[i][1]) for i in hidden}
    out = []
    for ch in itertools.product(*[[None, *range(len(cw[i]))] for i in hidden]):
        z = np.zeros_like(phi)
        lab = []
        for i, j in zip(hidden, ch, strict=True):
            if j is not None:
                z = z + cw[i][j]
                lab.append((i, factors[i][0], j))
        if in_gauge_lattice(kb, v, phi - z):
            out.append(lab)
    return out


def coweight_sum(factors: list, cls: list[tuple]) -> np.ndarray:
    return sum(central_coweights(factors[i][0], factors[i][1])[j] for i, _t, j in cls)


def e8a_lock(ci: int = 1, wi: int = 2) -> list[dict]:
    """The R2160 check on the E8^3(a) product reading (ci, wi): for every three-family
    hypercharge of front_a24.level_one_witnesses, k_Y, the hidden centre class, and the doublet
    content of the massless net witnesses (shift frame, no exact engine)."""
    from strings4d import front_a16 as F
    from strings4d import front_a17 as G
    from strings4d import front_a21 as W
    from strings4d import front_a24 as A
    e = G.make_engine("E8^3/a")
    s = e.spectrum(F.chiral_lifts(e, 1)[0])
    grp = F.Group.of(e, s.roots)
    kb = W.left_lattice(e)
    hidden = [n for n in range(len(grp.factors)) if n not in (ci, wi)]
    out = []
    for r in A.level_one_witnesses("E8^3/a", ci, wi):
        cls = centre_class(r["phi"], kb, s.v, grp.factors, hidden)
        viol = 0
        if len(cls) == 1:
            z = coweight_sum(grp.factors, cls[0]) if cls[0] else np.zeros_like(r["phi"])
            for cnt in s.net.values():
                for lab in cnt:
                    p = np.array(lab, float) / F.SCALE
                    viol += abs((r["phi"] - z) @ p - round((r["phi"] - z) @ p)) > 1e-8
        out.append({"kY": r["kY"], "class": cls, "violations": viol,
                    "n_frac": sum(r["fractional"].values()),
                    "hidden_types": [grp.factors[i][0] for i in hidden]})
    return out


# ================================================================ R2162-R2164: the running

M_KAPLUNOVSKY = 5.27e17          # GeV; M_string = 5.27e17 g_string (core_sixtyfour.KAPLUNOVSKY)


def su2_b(n_doublets: int, susy: bool = True) -> float:
    """One-loop coefficient b (d alpha^-1 / d ln mu = b / 2 pi) of SU(2) with n doublets:
    3 C2 - sum T = 6 - n/2 with superpartners (n chiral doublets); 11/3 C2 - (2/3) sum T =
    22/3 - n/3 with n Weyl doublets only (scalars and gauginos heavy)."""
    return 6 - n_doublets / 2 if susy else 22 / 3 - n_doublets / 3


def m_string(alpha_inv: float) -> float:
    return M_KAPLUNOVSKY * math.sqrt(4 * math.pi / alpha_inv)


def lambda_h(n_light: int, alpha_inv: float = 24.0, susy: bool = True,
             m_heavy: float | None = None, n_total: int | None = None) -> float | None:
    """One-loop confinement scale (GeV) of a level-one hidden SU(2): alpha_h^-1(M_s) =
    alpha_inv; n_light doublets run down to Lambda; the other n_total - n_light are heavy at
    m_heavy (default: at M_s). None if b <= 0 below the heavy threshold (no confinement at one
    loop). Lambda = M exp(-2 pi alpha^-1(M) / b)."""
    ms = m_string(alpha_inv)
    a_inv = alpha_inv
    m = ms
    if m_heavy is not None and n_total is not None and m_heavy < ms:
        a_inv = alpha_inv + su2_b(n_total, susy) / (2 * math.pi) * math.log(ms / m_heavy)
        m = m_heavy
    b = su2_b(n_light, susy)
    if b <= 0 or a_inv <= 0:
        return None
    return m * math.exp(-2 * math.pi * a_inv / b)


def susy_su2_phase(n_doublets: int) -> str:
    """Exact infrared phase of N = 1 SU(2) with n doublets (N_f = n/2 flavours; Seiberg 1994-95,
    Intriligator-Seiberg hep-th/9509066): N_f = 0 confining (gaugino condensate); 1 runaway
    without masses (ADS); 2 quantum-deformed moduli space, confining; 3 s-confining;
    4, 5 non-abelian Coulomb (conformal window 3 < N_f < 6, no confinement); >= 6 IR free."""
    if n_doublets % 2:
        return "inconsistent (Witten anomaly)"
    nf = n_doublets // 2
    if nf == 0:
        return "confining"
    if nf == 1:
        return "runaway (confining with masses)"
    if nf in (2, 3):
        return "confining"
    if nf in (4, 5):
        return "conformal window"
    return "IR free"


def lambda_table(alpha_inv: float = 24.0, ns=(0, 2, 4, 6, 8, 10, 12, 14)) -> dict:
    """{(n, susy): Lambda_h in GeV or None}."""
    return {(n, s): lambda_h(n, alpha_inv, s) for n in ns for s in (True, False)}


# ================================================================ R2165-R2167: the chain


def hidden_sum_t(md) -> list[tuple[str, float]]:
    """[(type, sum of Dynkin indices T over every massless chiral superfield)] per simple factor
    (T(fund SU(2)) = 1/2: sum over weights of (x.a)^2 / 4 for a root a of norm 2). For an SU(2),
    the number of doublets is 2 sum T."""
    out = []
    for typ, simp, _pr in md.grp.factors:
        a = simp[0]
        out.append((typ, float(sum((x @ a) ** 2 for _k, _q, x in md.fields) / 4)))
    return out


def doublet_mass_rank(md, factor: int, support: list[int], seed: int = 1) -> tuple[int, int]:
    """(number of doublet weight states of the hidden SU(2) `factor`, generic rank of their
    cubic mass matrix M_pr = sum_s c_s [W contains phi_s D_p D_r], s in the vev support, random
    couplings). Massive doublets = rank / 2."""
    from strings4d import front_a18 as G
    br = md.grp.factors[factor][1][0]
    idx = [n for n, (_k, _q, x) in enumerate(md.fields) if abs(abs(x @ br) - 1) < 1e-9]
    rng = np.random.default_rng(seed)
    m = np.zeros((len(idx), len(idx)))
    for a, p in enumerate(idx):
        for c in range(a, len(idx)):
            r = idx[c]
            for s in support:
                if G.cubic_allowed(md.fields[p], md.fields[r], md.fields[s]):
                    w = rng.normal()
                    m[a, c] += w
                    if a != c:
                        m[c, a] += w
    return len(idx), int(np.linalg.matrix_rank(m)) if len(idx) else 0


def unbroken_hidden_roots(md, support: list[int], factor: int) -> tuple[int, int]:
    """(roots of the factor, roots orthogonal to every vev weight)."""
    pr = md.grp.factors[factor][2]
    rts = [r for r in md.s.roots if np.linalg.norm(pr @ r - r) < 1e-9]
    unb = [r for r in rts if all(abs(md.fields[s][2] @ r) < 1e-9 for s in support)]
    return len(rts), len(unb)


def phi_of(md, rd, y: np.ndarray) -> np.ndarray:
    """phi_Y = Y + b/2 + omega, the colour coweight oriented by the quark doublet (Y = 1/6)."""
    from strings4d import front_a20 as H
    a1, a2 = rd.colour
    m = H.sm_multiplets(md, rd, y)
    q = md.fields[m["Q"][0][1][0]][2]
    tq = round(float(q @ (a1 + 2 * a2))) % 3
    om = (a1 + 2 * a2) / 3 if tq == 1 else (a2 + 2 * a1) / 3
    return y + rd.b / 2 + om


def free_fractional(md, rd, y: np.ndarray, phi: np.ndarray, support: list[int]) -> int:
    """Colourless chiral superfields with fractional Q that are singlets of every hidden root
    left unbroken by the vevs (nothing can confine them)."""
    from strings4d import front_a14 as a14
    cpr = a14._span_projector(np.array(rd.colour))
    hid = [i for i in range(len(md.grp.factors)) if i not in rd.visible]
    unb = [r for i in hid for r in md.s.roots
           if np.linalg.norm(md.grp.factors[i][2] @ r - r) < 1e-9
           and all(abs(md.fields[s][2] @ r) < 1e-9 for s in support)]
    n = 0
    for _k, _q, x in md.fields:
        if np.linalg.norm(cpr @ x) > 1e-9:
            continue
        q = float(x @ rd.b) / 2 + float(x @ y)
        if abs(q - round(q)) < 1e-6:
            continue
        if all(abs(x @ r) < 1e-9 for r in unb):
            n += 1
    return n


def d10_chain(md=None) -> list[dict]:
    """For every three-family hypercharge of the D10E7^2(a) reading of front-a-20 that passes
    the breaking filter (D + cubic F, Y = 0 on the vevs): k_Y, fractional colourless states,
    the hidden centre class, which hidden factors the vevs break, the cubic masses of the doublets
    of the class factor and the free (unconfinable) fractional states."""
    from strings4d import front_a20 as H
    from strings4d import front_a21 as W
    if md is None:
        md = H.model("D10E7^2/a")
    fac = md.grp.factors
    rd = H.reading(md, fac[3][1][0], fac[3][1][1], fac[4][1][0])
    kb = W.left_lattice(md.e)
    hidden = [i for i in range(len(fac)) if i not in rd.visible]
    out = []
    for h in H.hypercharges(md, rd):
        if not h["families"]:
            continue
        r = H.breaking_filter(md, rd, f_flat=True, yfam=(h["y0"], h["N"]))
        if not (r.feasible and H.families_ok(md, rd, r.y)):
            continue
        y = r.y
        phi = phi_of(md, rd, y)
        cls = centre_class(phi, kb, md.s.v, fac, hidden)
        row = {"kY": round(float(2 * y @ y) * 6) / 6, "frac": H.colourless_fractional(md, rd, y),
               "class": cls, "support": len(r.support),
               "unbroken": {i: unbroken_hidden_roots(md, r.support, i) for i in hidden},
               "free_frac": free_fractional(md, rd, y, phi, r.support), "masses": {}}
        if len(cls) == 1:
            for i, _t, _j in cls[0]:
                row["masses"][i] = doublet_mass_rank(md, i, r.support)
        out.append(row)
    return out


__all__ = ["central_coweights", "centre_class", "coweight_sum", "d10_chain",
           "doublet_mass_rank", "e8a_lock", "free_fractional", "hidden_sum_t",
           "in_gauge_lattice", "lambda_h", "lambda_table", "m_string", "phi_of", "su2_b",
           "susy_su2_phase", "unbroken_hidden_roots"]
