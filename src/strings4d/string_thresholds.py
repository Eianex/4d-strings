"""One-loop string threshold coefficients of the P2 vacuum from the model's own partition function.

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line12.md (R230-).

The N(E6^4) element-IV model is, in the shift picture (strings4d.niemeier_e6_shift), the
asymmetric orbifold "left shift V, right Z6-II twist v = (1/6, 1/3, -1/2)". Following
Kaplunovsky (hep-th/9205070) and Dixon-Kaplunovsky-Louis (Nucl. Phys. B355 (1991) 649), the
one-loop coefficient of a gauge factor a splits over the 36 orbifold sectors (h, g) = (g^x, g^y):

    b_a = (1/6) sum_{(x, y) != (0, 0)} b_a^{(x, y)},
    b_a^{(x, y)} = 2 sum_{massless states} (-1)^{2 lambda} (1/12 - lambda^2) Tr g^y Q_a^2

(lambda the helicity; the (0, 0) sector is N = 4 and gives 0). For a chiral multiplet in R this
weight gives T(R), for an N = 1 vector multiplet -3 C(G). Only the sectors where h and g leave a
common right-moving plane fixed (N = 2 sectors) can depend on the compactification lattice:

* plane 2 (rotated by 1/3): fixed by g^3, sectors (x, y) in {0, 3}^2;
* plane 3 (rotated by -1/2): fixed by g^2, g^4, sectors (x, y) in {0, 2, 4}^2;
* plane 1 is fixed by no element: no N = 2 sector.

b'_i = (1/6) sum over the N = 2 sectors of plane i is the coefficient of the lattice-dependent
threshold (DKL: Delta_a = -sum_i b'^i_a log(|eta(T_i)|^4 Im T_i) + ... in a geometric orbifold).
It equals (|G_i| / |G|) times the one-loop coefficient of the N = 2 theory obtained by orbifolding
by G_i = <g^3> or <g^2> alone.

How each sector is computed (all exact up to float rounding, asserted):
* N = 1 sectors (gcd(x, y, 6) = 1): strings4d.z6ii_anomaly.sector_traces (modular transform of
  Z(0, 1)), in the shift picture;
* untwisted (0, y): directly, roots of L times the right-moving massless states, with the phase
  exp(2 pi i y (V.alpha - r.v)) of strings4d.z6ii_spectrum.untwisted_counts (checked against
  sector_traces at y = 1);
* twisted N = 2 sectors (x, y) with x in {2, 4} or 3 and y in <g^x>: g^x acts as 1 on massless
  states of its own twisted sector (strings4d.z6ii_anomaly, module doc), so the trace is the
  unprojected count D_k * (lattice states) of strings4d.niemeier_e6_shift.twisted_momenta_shift
  times the right-moving massless states of the sector.
Sector g^-x and g^x are CPT conjugate (same b). The sum rule b_a = (1/6) sum is checked against
the b_a of the full massless spectrum (SU(3): 16).

Charges: for a simple factor, Q_a = alpha.p / 2 for a root alpha (T(fund SU(N)) = 1/2); for the
hypercharge Q_1^2 = (y.p)^2 / k_Y with k_Y = 2 y.y = 5/3 (GUT normalisation).
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction

import numpy as np
import sympy as sp

F = Fraction
KY = F(5, 3)
Z6II_V = (F(1, 6), F(1, 3), F(-1, 2))
N2_PLANE2 = ((0, 3), (3, 0), (3, 3))
N2_PLANE3 = tuple((x, y) for x in (0, 2, 4) for y in (0, 2, 4) if (x, y) != (0, 0))


def _q2_factory(facs, y, ky=KY):
    from strings4d.three_family_point import LF, SCALE
    lf = LF.astype(float)
    al = np.array([f.pos[0].astype(float) / SCALE for f in facs])  # one root of each factor
    yv = np.array([float(t) for t in y])
    # y = 0 is allowed (no hypercharge yet, R248): the U(1)_Y column is then 0
    assert not yv.any() or abs(2 * yv @ lf @ yv - float(ky)) < 1e-9

    def q2(p: np.ndarray) -> np.ndarray:
        return np.concatenate([(al @ lf @ p) ** 2 / 4, [(p @ lf @ yv) ** 2 / float(ky)]])
    return q2


def _sign(r) -> int:
    return -1 if F(r[0]).denominator == 2 else 1


def _weight(r) -> float:
    return float(F(1, 12) - F(r[0]) ** 2)


def sector_betas(m, a, facs, y) -> dict[tuple[int, int], np.ndarray]:
    """{(x, y): b^{(x, y)}} for all 35 sectors (x, y) != (0, 0) (labels mod 6), as arrays over
    the factors `facs` followed by U(1)_Y."""
    from strings4d.niemeier_e6_shift import (
        left_factor_shift,
        nsv_shift,
        twisted_momenta_shift,
        untwisted_roots,
    )
    from strings4d.z6ii_anomaly import r_states_untwisted, sector_traces
    from strings4d.z6ii_chirality import TWIST_V, invariant_basis

    q2 = _q2_factory(facs, y)
    b1, g1 = invariant_basis(m, 1)
    wm = np.array((g1.inv() * b1[:, :24]).tolist(), dtype=float)

    def b_of(tr) -> np.ndarray:
        tot = np.zeros(len(facs) + 1, dtype=complex)
        for (q, r), val in tr.items():
            p = np.array([float(t) for t in q]) @ wm
            tot += 2 * _sign(r) * val * _weight(r) * q2(p)
        assert np.abs(tot.imag).max() < 1e-7, tot
        return tot.real

    out: dict = {}
    rights: dict = {}
    for x, ys in ((-1, range(6)), (-2, (1, 3, 5)), (-3, (1, 2, 4, 5)), (0, (1,))):
        tr = sector_traces(m, a, x, list(ys), left=left_factor_shift)
        for yy in ys:
            out[x % 6, yy] = b_of(tr[yy])
            if x:
                out[-x % 6, -yy % 6] = out[x % 6, yy]          # CPT conjugate sector
        rights[-x] = {r for _, r in set().union(*tr.values())}
    check = out[0, 1]
    # untwisted sector, y = 1..5
    h = sp.Matrix([a]) * b1 / 6
    v = [F(int(t.p), int(t.q)) for t in TWIST_V]
    ns = [tuple(F(s) if j == i else F(0) for j in range(4)) for i in range(4) for s in (1, -1)]
    states = r_states_untwisted() + ns
    roots = untwisted_roots(m)
    for yy in range(1, 6):
        tot = np.zeros(len(facs) + 1, dtype=complex)
        for al, _ in roots:
            phi = (h * m.form * sp.Matrix([list(al) + [0] * 6]).T)[0]
            phi = F(int(phi.p), int(phi.q))
            q = q2(np.array([float(t) for t in al]))
            for r in states:
                rv = sum(s * w for s, w in zip(r, v, strict=True))
                tot += 2 * _sign(r) * _weight(r) * np.exp(2j * np.pi * yy * float(phi - rv)) * q
        assert np.abs(tot.imag).max() < 1e-7
        out[0, yy] = tot.real
    assert np.allclose(out[0, 1], check), (out[0, 1], check)
    # twisted N = 2 sectors: unprojected counts (g^k acts as 1 on its own massless states)
    for k in (2, 3):
        dk = nsv_shift(m, k)
        dims: dict = defaultdict(int)
        for q, nn in twisted_momenta_shift(m, a, k):
            dims[q] += dk * (1 if nn else 22)
        b = b_of({(q, r): n for q, n in dims.items() for r in rights[k]})
        for x in (k, -k % 6):
            for yy in range(0, 6, k):
                out[x, yy] = b
    assert len(out) == 35
    return out


def plane_betas(m, a, facs, y) -> dict[str, np.ndarray]:
    """b' of plane 2 and plane 3 only (same numbers as plane_coefficients(sector_betas(...))):
    the eleven N = 2 sectors, without the N = 1 sectors (x = +-1), about 4x faster. The
    untwisted sectors (0, 2), (0, 3), (0, 4) are summed root by root; the twisted ones use the
    unprojected g^2 / g^3 counts with the right-movers of the g^-2 / g^-3 traces."""
    from strings4d.niemeier_e6_shift import (
        left_factor_shift,
        nsv_shift,
        twisted_momenta_shift,
        untwisted_roots,
    )
    from strings4d.z6ii_anomaly import r_states_untwisted, sector_traces
    from strings4d.z6ii_chirality import TWIST_V, invariant_basis

    q2 = _q2_factory(facs, y)
    b1, g1 = invariant_basis(m, 1)
    wm = np.array((g1.inv() * b1[:, :24]).tolist(), dtype=float)
    out: dict = {}
    h = sp.Matrix([a]) * b1 / 6
    v = [F(int(t.p), int(t.q)) for t in TWIST_V]
    ns = [tuple(F(s) if j == i else F(0) for j in range(4)) for i in range(4) for s in (1, -1)]
    states = r_states_untwisted() + ns
    roots = np.array([list(al) for al, _ in untwisted_roots(m)], dtype=float)
    hf = np.array((h * m.form).tolist(), dtype=float)[0]
    phis = np.concatenate([roots, np.zeros((len(roots), 6))], axis=1) @ hf
    qs = np.array([q2(al) for al in roots])
    rv = [(float(sum(s * w for s, w in zip(r, v, strict=True))), 2 * _sign(r) * _weight(r))
          for r in states]
    for yy in (2, 3, 4):
        ph = sum(c * np.exp(2j * np.pi * yy * (phis - x)) for x, c in rv)
        tot = ph @ qs
        assert np.abs(tot.imag).max() < 1e-7
        out[0, yy] = tot.real
    for k, ys in ((2, (1, 3, 5)), (3, (1, 2, 4, 5))):
        tr = sector_traces(m, a, -k, list(ys), left=left_factor_shift)
        rights = {r for _, r in set().union(*tr.values())}
        dk = nsv_shift(m, k)
        dims: dict = defaultdict(int)
        for q, nn in twisted_momenta_shift(m, a, k):
            dims[q] += dk * (1 if nn else 22)
        tot = np.zeros(len(facs) + 1)
        for q, n in dims.items():
            p = np.array([float(t) for t in q]) @ wm
            for r in rights:
                tot += 2 * _sign(r) * n * _weight(r) * q2(p)
        for x in (k, -k % 6):
            for yy in range(0, 6, k):
                out[x, yy] = tot
    return {"plane2": sum(out[k] for k in N2_PLANE2) / 6,
            "plane3": sum(out[k] for k in N2_PLANE3) / 6}


def plane_coefficients(sb: dict) -> dict[str, np.ndarray]:
    """b' of plane 2 and plane 3, the full b_a and the part of b_a from the N = 1 sectors."""
    total = sum(sb.values()) / 6
    p2 = sum(sb[k] for k in N2_PLANE2) / 6
    p3 = sum(sb[k] for k in N2_PLANE3) / 6
    return {"plane2": p2, "plane3": p3, "total": total, "n1": total - p2 - p3}


def n2_gauge_components(m, shift, k: int, facs, y) -> list[dict]:
    """Simple factors of the gauge algebra of the N = 2 orbifold by <g^k> (k = 3: plane 2,
    k = 2: plane 3): untwisted roots alpha of L with k V.alpha integral (no twisted-sector gauge
    bosons: the twisted right-movers have no r0 = +-1 state). For each: dimension, rank, which
    N = 1 factors (indices into facs) it contains, and 2 |Y_parallel|^2 (the part of k_Y = 5/3
    carried by that factor)."""
    from strings4d.niemeier_e6_shift import untwisted_roots
    from strings4d.three_family_point import LF, SCALE
    lf = LF.astype(float)
    sl = np.array([float(t) for t in shift[:24]])
    yv = np.array([float(t) for t in y])
    roots = [np.array([float(t) for t in r]) for r, _ in untwisted_roots(m)]
    rs = [r for r in roots if abs(k * (r @ lf @ sl) - round(k * (r @ lf @ sl))) < 1e-9]
    comps: list = []
    for v in rs:
        hit = [c for c in comps if any(abs(v @ lf @ u) > 1e-9 for u in c)]
        comps = [c for c in comps if all(c is not h for h in hit)]
        comps.append([v] + [u for h in hit for u in h])
    out = []
    for c in comps:
        arr = np.array(c)
        rank = int(np.linalg.matrix_rank(arr))
        gram = arr @ lf @ arr.T
        coef = np.linalg.lstsq(gram, arr @ lf @ yv, rcond=None)[0]
        ypar = coef @ arr
        out.append({"dim": len(c) + rank, "rank": rank,
                    "contains": [i for i, f in enumerate(facs)
                                 if any(np.allclose(f.pos[0] / SCALE, u) for u in c)],
                    "y2": round(float(2 * ypar @ lf @ ypar), 9)})
    return out


def neutral_untwisted_moduli(v=Z6II_V) -> int:
    """Number of gauge-neutral untwisted marginal operators J^I dbar X_R^j: in the shift picture
    the 22 Cartan currents J^I are invariant, so dbar X_R^j must be, i.e. a right-moving plane
    with v_j = 0 mod 1. (In a geometric orbifold the T moduli are dX_L dbar X_R of a plane rotated
    oppositely on both sides; here the left side is a shift.) Charged marginal operators
    exp(i alpha.X_L) dbar X_R carry a root alpha != 0: they are charged matter, not moduli."""
    return 22 * 2 * sum(1 for x in v if x % 1 == 0)


def dkl_delta(bp2, bp3, x2: float, x3: float) -> np.ndarray:
    """Delta_a = b'^2_a X_2 + b'^3_a X_3 (alpha_a^-1 += Delta_a / 4 pi), X_i the value of
    -log(|eta(T_i)|^4 Im T_i |eta(U_i)|^4 Im U_i) in a geometric orbifold (>= 2.07, at the
    Z3-symmetric point; ~ (pi/3) Im T for a large plane)."""
    return np.asarray(bp2) * x2 + np.asarray(bp3) * x3


def eta_x(t: complex, terms: int = 60) -> float:
    """-log(|eta(t)|^4 Im t)."""
    q = np.exp(2j * np.pi * t)
    eta = np.exp(2j * np.pi * t / 24) * np.prod([1 - q ** n for n in range(1, terms)])
    return float(-np.log(abs(eta) ** 4 * t.imag))



def copy1_insertion_series(v1, al_a, al_b, k: int, nmax: float = 8.0) -> dict:
    """{(c, x, y): {p^2: coefficient}} of the copy-1 E6 coset theta functions with the harmonic
    insertion ((al_a.p)^2 - (al_b.p)^2)/4, in the N = 2 sectors of <g^k>: p in E6 + c omega_1 +
    x k V_1, phase exp(2 pi i y k V_1.p), p^2 <= nmax (E6 Cartan form, root coordinates).
    Every N = 2 threshold difference B_a - B_b between two factors of copy 1 is a sum of these
    times functions of the other copies and of the right-moving plane (common to a and b): if
    all vanish, B_a = B_b for every tau."""
    from strings4d.leech import short_vectors
    from strings4d.niemeier_e6 import E6_CARTAN, OMEGA1
    c6 = np.array(E6_CARTAN.tolist(), dtype=float)
    w1 = np.array(OMEGA1.tolist(), dtype=float)[0]
    v1 = np.asarray(v1, dtype=float)
    gq = [[F(int(x)) for x in row] for row in E6_CARTAN.tolist()]
    n = 6 // k
    out = {}
    for c in range(3):
        for x in range(n):
            cen = c * w1 + x * k * v1
            vs = [np.array(v, dtype=float) + cen
                  for v in short_vectors(gq, nmax, center=list(-cen))]
            vs = [v for v in vs if v @ c6 @ v <= nmax + 1e-9]
            for yy in range(n):
                acc: dict = defaultdict(complex)
                for v in vs:
                    ins = ((al_a @ c6 @ v) ** 2 - (al_b @ c6 @ v) ** 2) / 4
                    ph = np.exp(2j * np.pi * yy * k * (v1 @ c6 @ v))
                    acc[round(float(v @ c6 @ v), 6)] += ph * ins
                out[c, x, yy] = {m: z for m, z in acc.items() if abs(z) > 1e-9}
    return out
