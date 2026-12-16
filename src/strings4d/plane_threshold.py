"""R352-: the rigid string threshold of one N = 2 plane (plane 2 = <g^3>, plane 3 = <g^2>) at
any point of the N(E6^4) scan, for any gauge factors and hypercharge.

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line16.md.

Generalises strings4d.r235_constant (plane 3 of P2, R255-R256) to the order-2 element g^3. In
the shift picture (left shift, right Z6-II twist; the left oscillators are untwisted) the N = 2
sectors of <g^k> (k = 3: Z2, plane 2; k = 2: Z3, plane 3) are

    B_a^{(1, g^k)}(tau) = c_k eta^-24 sum_{p in Lambda_k} e(W_k.p) (Q_a^2 - 1/(8 pi tau2))
                          q^{p_L^2/2} qbar^{|p_R|^2/2},
    B_a^{(g^k, 1)}(tau) = kappa_k eta^-24 sum_{p in Lambda_k* - W_k} (...),

with Lambda_k = Gamma^{g^k} (22 left directions glued to the two momenta of the fixed plane),
W_k = k h, c_k the right-moving massless sum with phase e^{-2 pi i k r.v} (c_2 = -3), and
kappa_k fixed by the Poisson summation (|kappa_k| = |c_k| / sqrt(det Lambda_k)); its phase is
fixed here by matching the massless constant of the twisted sector to the sector-by-sector b'
of strings4d.string_thresholds.plane_betas (one constant for all factors: asserted). The other
sectors are T transforms, so the plane threshold unfolds to

    Delta_a = (1/6) int_F d^2tau/tau2 [B^{(1,g^k)} + sum_{j=0}^{N-1} B^{(g^k,1)}(tau + j)]
              x (2 for k = 2: the g^2 and g^4 sectors are conjugate),  N = 6/k,

in the DKL regularisation (b'_a subtracted inside the integral). In the convention of
Kaplunovsky (M_string = 0.527 g_string 10^18 GeV), where a geometric plane gives
Delta_a = b'_a X with X = -log(|eta(T)|^4 Im T |eta(U)|^4 Im U), the plane contributes
Delta_a^K = Delta_a + b'_a C0, C0 = log(8 pi e^{1-gamma} / (3 sqrt 3)) = 1.9991
(Dixon-Kaplunovsky-Louis, Nucl. Phys. B355 (1991) 649, eq. for int_F (Gamma_2 - 1)).
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F

import numpy as np
import sympy as sp

from strings4d.r235_constant import BLOCKS, FundamentalDomain, _ints, _p24, coset_series

C0 = float(np.log(8 * np.pi * np.exp(1 - np.euler_gamma) / (3 * np.sqrt(3))))


def plane_lattice(m, a, k: int) -> dict:
    """Lambda_k = Gamma^{g^k}, its block sublattices and the cosets of Lambda_k / M
    (untwisted) and (Lambda_k* - W_k) / M (twisted), as in r235_constant.plane3_lattice."""
    from strings4d.leech import _int_row_reduce
    from strings4d.z6ii_chirality import invariant_basis

    form = m.form
    bk, gk = invariant_basis(m, k)
    b1, _ = invariant_basis(m, 1)
    comp = []
    for blk in BLOCKS:
        out = [c for c in range(30) if c not in blk]
        _, u, r = _int_row_reduce(_ints(bk[:, out]))
        comp.append(sp.Matrix(u[r:]) * bk)
    proj = []
    for blk, kk in zip(BLOCKS, comp, strict=True):
        kb = kk[:, list(blk)]
        proj.append((list(blk), kb, (kb * kb.T).inv()))

    def reduce(v):
        parts = []
        for blk, kb, inv in proj:
            vb = sp.Matrix([[v[c] for c in blk]])
            sol = vb * kb.T * inv
            assert (sol * kb - vb).is_zero_matrix
            parts.append(tuple(x - sp.floor(x) for x in sol))
        return tuple(parts)

    def rep(parts):
        v = sp.zeros(1, 30)
        for p, kk in zip(parts, comp, strict=True):
            v += sp.Matrix([list(p)]) * kk
        return v

    def orbit(gens, start):
        seen = {reduce(start)}
        front = list(seen)
        while front:
            nxt = []
            for cl in front:
                v = rep(cl)
                for g in gens:
                    w = reduce(v + g)
                    if w not in seen:
                        seen.add(w)
                        nxt.append(w)
            front = nxt
        return sorted(seen)

    h = sp.Matrix([list(a)]) * b1 / 6
    w = k * h
    dual = gk.inv() * bk
    return {"form": np.array(form.tolist(), dtype=float), "det": int(gk.det()), "k": k,
            "comp": [np.array(kk.tolist(), dtype=float) for kk in comp],
            "untwisted": orbit([bk[i, :] for i in range(bk.rows)], sp.zeros(1, 30)),
            "twisted": orbit([dual[i, :] for i in range(dual.rows)], -w),
            "W": np.array([float(x) for x in w])}


def right_constant(k: int) -> complex:
    """c_k = sum over right-moving massless states of 2 (-1)^{2 lambda} (1/12 - lambda^2)
    e^{-2 pi i k r.v}."""
    from strings4d.string_thresholds import _sign, _weight
    from strings4d.z6ii_anomaly import r_states_untwisted
    from strings4d.z6ii_chirality import TWIST_V
    v = [F(int(t.p), int(t.q)) for t in TWIST_V]
    ns = [tuple(F(s) if j == i else F(0) for j in range(4)) for i in range(4) for s in (1, -1)]
    return sum(2 * _sign(r) * _weight(r)
               * np.exp(-2j * k * np.pi * float(sum(s * x for s, x in zip(r, v, strict=True))))
               for r in r_states_untwisted() + ns)


def raw_terms(series_rows, nosc: int, nforms: int) -> dict:
    """{(n, m): [sum ph, sum ph l l^T]} of eta^-24 x (left series) x (right counts)."""
    p24 = _p24(nosc)
    out: dict = defaultdict(lambda: [0j, np.zeros((nforms, nforms), complex)])
    for left, right in series_rows:
        for kl, u in left.items():
            for o in range(nosc + 1):
                for kr, b in right.items():
                    e = out[(kl - 1 + o, kr)]
                    e[0] += p24[o] * u[0] * b
                    e[1] += p24[o] * u[2] * b
    return dict(out)


def plane_threshold(m, a, k: int, forms: np.ndarray, norms, bprime, lmax: float = 3.0,
                    lat: dict | None = None) -> dict:
    """Rigid plane-k threshold of the charges l_i.p (rows of forms, 30-dim coordinates) with
    Q_i^2 = (l_i.p)^2 / norms[i]; bprime[i] = the b' of plane k for that charge (from
    plane_betas, used to fix the phase of kappa_k and checked). Returns the DKL value Delta_i
    (b' subtracted), the Kaplunovsky-convention value Delta_i + b'_i C0, and checks."""
    if lat is None:
        lat = plane_lattice(m, a, k)
    nf = len(forms)
    forms3 = np.zeros((3, 30))
    out_d = {}
    # coset_series handles three forms at a time
    chunks = [list(range(i, min(i + 3, nf))) for i in range(0, nf, 3)]
    tu: dict = {}
    tt: dict = {}
    for ch in chunks:
        forms3[:] = 0
        forms3[:len(ch)] = forms[ch]
        ser = coset_series(lat, forms3, lmax, lmax)
        ru = raw_terms(ser["untwisted"], int(lmax) + 1, 3)
        rt = raw_terms(ser["twisted"], int(lmax) + 1, 3)
        for t, r in ((tu, ru), (tt, rt)):
            for key, e in r.items():
                cur = t.setdefault(key, [e[0], np.zeros(nf, complex)])
                cur[0] = e[0]
                for jj, i in enumerate(ch):
                    cur[1][i] = e[1][jj, jj]
    ck = right_constant(k)
    nn = 6 // k
    mult = 2 if k == 2 else 1
    z = (F(0), F(0))
    nrm = np.asarray(norms, dtype=float)
    u0 = (ck * tu[z][1] / nrm).real
    # massless sum rule: b' = mult/6 (U + nn T), T = kappa * raw twisted constant
    raw_t0 = tt[z][1] / nrm
    want_t = (6 * np.asarray(bprime, dtype=float) / mult - u0) / nn
    ok = np.abs(raw_t0) > 1e-9
    kap = want_t[ok] / raw_t0[ok]
    kappa = complex(np.mean(kap))
    assert np.allclose(kap, kappa, atol=1e-7), kap
    assert abs(abs(kappa) - abs(ck) / np.sqrt(lat["det"])) < 1e-7, (kappa, ck, lat["det"])
    # unfold: twisted terms with n - m integral survive the sum over T^j, times nn
    tts = {key: [nn * kappa * v[0], nn * kappa * v[1]] for key, v in tt.items()
           if (key[0] - key[1]).denominator == 1}
    tus = {key: [ck * v[0], ck * v[1]] for key, v in tu.items()}
    assert all((key[0] - key[1]).denominator == 1 for key in tus)
    fd = FundamentalDomain()
    delta = np.zeros(nf)
    for t in (tus, tts):
        for (n, mm), e in t.items():
            if not (n == mm == 0):
                delta += mult * (e[1] / nrm * fd(n, mm, 1)).real / 6
            delta += mult * (-e[0] / (8 * np.pi) * fd(n, mm, 2)).real / 6
    out_d = {"delta_dkl": delta, "delta_kap": delta + np.asarray(bprime, float) * C0,
             "kappa": kappa, "c": ck, "det": lat["det"],
             "massless_untwisted": u0, "n_untwisted": len(lat["untwisted"]),
             "n_twisted": len(lat["twisted"])}
    return out_d
