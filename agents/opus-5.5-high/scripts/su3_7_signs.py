# ruff: noqa: E501
"""The two projection signs of the SU(3)^7 model derived from Z(1, g) (task su3-7-vacuum, step 1).

su3_7_check.py fixed by anomaly cancellation (i) whether the 27 g-fixed states of the g^2 sector survive and (ii) which of
(3,3,3)_X, (3b,3b,3b)_X survives in the g^3 sector.  Here both come from modular covariance only:
Z(1, g) = L(tau) conj R(tau); S T^k S takes it to the g^k sector with g^-1 inserted.  L = theta of the invariant lattice I
(rank 14, det 768) with phase e(p.h), over eta(tau)^8 eta(2 tau)^8; its image is a finite Gauss sum over I*/K.  R = ratio of
theta1 functions, exactly covariant.  With a 120 degree turn r of the first right plane added to g the same formula gives
the R charge of the g^3 states.  Fermion traces are given without the fermion sign.  No engine, no stored spectrum.
Run: python FILE       (writes data/su3_7_signs.json)
"""

import cmath
import itertools
import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import numpy as np
import su3_7_check as sc
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

PI = np.pi


def e(x):
    return cmath.exp(2j * PI * float(x))


def frac(m, den):
    r = np.round(np.asarray(m, float) * den)
    assert np.abs(r / den - m).max() < 1e-8
    return sp.Matrix(r.astype(int).tolist()) / den


def lattice():
    """Basis rows of I in coordinates (a, b, d) and metric diag(E6, 2 E6, 2 A2)."""
    g = sp.zeros(14, 14)
    g[:6, :6], g[6:12, 6:12], g[12:, 12:] = sp.Matrix(sc.E6.tolist()), 2 * sp.Matrix(sc.E6.tolist()), 2 * sp.Matrix(sc.A2.tolist())
    b = sp.eye(14)
    # E6* + E6* of the same class: replace one basis vector of the first E6 by the glue vector (coefficient +-1/3 of it)
    r = sc.G6 - np.round(sc.G6)  # reduced mod roots
    glue = frac(np.concatenate([r, r, [0, 0]])[None], 3)
    i = next(i for i in range(6) if abs(glue[0, i]) == sp.Rational(1, 3))
    b[i, :] = glue
    gram = b * g * b.T
    assert all(x.is_integer for x in gram) and gram.det() == 768 and all(gram[i, i] % 2 == 0 for i in range(14))
    return b, g


def cosets(b, k):
    """Representatives of the lattice of rows b modulo the sublattice of rows k (integer coordinates k = m b)."""
    m = k * b.inv()
    assert all(x.is_integer for x in m)
    from sympy.matrices.normalforms import hermite_normal_form
    h = np.array(hermite_normal_form(sp.Matrix([[int(x) for x in r] for r in m.tolist()]).T).T.tolist(), int)  # same row span, triangular
    d = [abs(int(h[i, i])) for i in range(len(h))]
    assert int(np.prod(d)) == abs(int(m.det())), "not triangular"
    bb = np.array(b.tolist(), float)
    return np.array(list(itertools.product(*[range(x) for x in d])), float) @ bb


def theta1(z, t):
    return -1j * sum((-1) ** n * mp.exp(1j * mp.pi * ((n + 0.5) ** 2 * t + (2 * n + 1) * z)) for n in range(-25, 25))


def right(t, y, phi):
    """Right-moving light-cone trace with twists phi and helicity fugacity y (one GSO choice)."""
    a, b, c = phi
    num = [(y + a + b + c) / 2, (y + a - b - c) / 2, (y - a + b - c) / 2, (y - a - b + c) / 2]
    return complex(mp.fprod(theta1(x, t) for x in num) / (theta1(y, t) * mp.fprod(theta1(x, t) for x in phi)))


def right_lead(k, v, sign, v0=None):
    """Massless right-moving states of the sector with twist (k tau + sign) v: [(helicity, coefficient)], from conj R."""
    t = 6j
    zero = np.prod([2 * np.sin(PI * x) for x in v0 or v])  # Z(1, g) has no right momenta: the zero-mode factors of theta1(phi) are taken out
    ys = np.linspace(0, 2, 16, endpoint=False) + 0.013
    # multiply by the vector denominator: conj R = sum_h c_h e(h y), h in half integers (transverse oscillators cost q)
    vals = np.array([right(t, y, [(k * t + sign) * x for x in v]) for y in ys]).conj()
    # theta1(y) in the denominator gives 1 / (2 sin pi y) (free transverse motion), so remove it
    vals = vals * 2 * np.sin(PI * ys) * zero
    out = {}
    for h in np.arange(-2, 2.5, 0.5):
        c = (vals * np.exp(-2j * PI * h * ys)).mean()
        if abs(c) > 1e-6:
            out[float(h)] = c
    return out


def eta8(t):
    """eta(t)^8 by its product."""
    q = cmath.exp(2j * PI * t)
    r = cmath.exp(2j * PI * t / 3)
    for n in range(1, 400):
        r *= (1 - q**n) ** 8
    return r


def left_const(k):
    """lim of i^2 (weights of the two S steps) x prefactors of 1/(eta^8 eta(2t)^8) under S T^k S, leading term q^(-1 or -1/2)."""
    t = 0.13 + 1.1j
    s = -1 / t + k           # argument after T^k S
    u = -1 / s               # argument of the first function
    val = 1 / (eta8(u) * eta8(2 * u))
    # theta: (-i s)^7 (-i t)^7 / sqrt(768) x (Gauss sum) ; y: each S gives a factor s, t (see the report)
    w = (-1j * s) ** 7 * (-1j * t) ** 7 * val * s * t
    lead = 1 / (eta8(t) * eta8((t + 1) / 2) if k % 2 else eta8(t) * eta8(2 * t))
    r = w / lead
    phase = e(-1 / 6) if k % 2 else 1  # leading coefficient of 1 / eta((t + 1)/2)^8
    # must be a constant
    t2 = -0.21 + 0.9j
    s2 = -1 / t2 + k
    u2 = -1 / s2
    r2 = (-1j * s2) ** 7 * (-1j * t2) ** 7 / (eta8(u2) * eta8(2 * u2)) * s2 * t2 * (eta8(t2) * eta8((t2 + 1) / 2) if k % 2 else eta8(t2) * eta8(2 * t2))
    assert abs(r / r2 - 1) < 1e-9, (r, r2)
    return r * phase


def gauss(b, g, h, k, qs):
    """|I*/I|^(-1) x sum over A in (I* - h)/K of e(k A^2 / 2 + q.A), normalised to one copy of I*/I."""
    gram = b * g * b.T
    dual = gram.inv() * b                      # rows: dual basis
    ph = b * g * h.T
    # K = {l in I: k l.h integer}
    if all((k * x).is_integer for x in ph):
        kk = b
    else:
        rows, piv = [], next(i for i in range(14) if not (k * ph[i]).is_integer)
        for i in range(14):
            c = next(c for c in range(3) if (k * (ph[i] - c * ph[piv])).is_integer) if i != piv else None
            rows.append(3 * b.row(piv) if i == piv else b.row(i) - c * b.row(piv))
        kk = sp.Matrix.vstack(*rows)
    a = cosets(dual, kk) - np.array(h.tolist(), float)
    gg = np.array(g.tolist(), float)
    n2 = np.einsum("ij,jk,ik->i", a, gg, a)
    dets = 768 * abs(int((kk * b.inv()).det()))
    assert len(a) == dets
    # theta_K: each coset gives 1/sqrt(det K) sum over K*; first S gives 1/sqrt(768)
    detk = float((kk * g * kk.T).det())
    return [np.exp(2j * PI * (k * n2 / 2 + a @ gg @ q)).sum() / (768**0.5 * detk**0.5) for q in qs]


def main():
    b, g = lattice()
    print("invariant lattice I: rank 14, det 768, elementary divisors", [abs(x) for x in smith_normal_form(b * g * b.T, domain=sp.ZZ).diagonal()])
    h = frac(np.concatenate([sc.W4 / 3, sc.W4 / 3, [0, 0]])[None], 9)
    v = (1 / 6, 1 / 6, -1 / 3)
    res = {}
    # untwisted: conj R(phi = v), left phase e(p.h)
    r0 = right_lead(0, v, 1)
    res["untwisted, right phases by helicity"] = {h: [round(abs(c), 6), round(cmath.phase(c) / 2 / PI, 6)] for h, c in r0.items()}
    print("untwisted right traces", res["untwisted, right phases by helicity"])
    roots = [x for x in sc.ball(sc.E6, np.zeros(6), 2) if x.any()]
    pick = {}
    for x in roots:
        p = Fr(float(x @ sc.E6 @ sc.W4) / 3).limit_denominator(9) % 1
        if p in pick:
            continue
        same = [y for y in roots if Fr(float(y @ sc.E6 @ sc.W4) / 3).limit_denominator(9) % 1 == p]
        pick[p] = (x, "adjoints" if p == 0 else sc.show(next(iter(sc.reps(Counter(sc.lab(np.zeros(6), y, np.zeros(2)) for y in same))))))
    # g^3 sector: q = (0, s/2, 0); g^2 sector: fixed states (a, b, b, d, -d) of norm 2
    z6, z2 = np.zeros(6), np.zeros(2)
    qs, names = [], []
    for p, (x, lb) in sorted(pick.items()):
        qs.append(np.concatenate([z6, x / 2, z2]))
        names.append((f"s.h = {p}", lb))
    qs.append(np.concatenate([z6, z6, np.array([1, 0]) / 2]))
    names.append(("root of Z", "8 of Z"))
    c3 = left_const(3)
    gs = gauss(b, g, h, 3, qs)
    out = []
    for j in range(3):
        w = (1 / 6 + 4 * j / 3, 1 / 6, -1 / 3)
        rr = right_lead(3, w, -1)
        for nm, x in zip(names, gs, strict=True):
            out.append({"turn r^j": j, "state": nm, "left": x * c3, "right": rr, "trace of g^-1 r^-j by helicity": {h: complex(np.round((-1) ** int(2 * h) * x * c3 * c, 6)) for h, c in rr.items()}})
    for r in out:
        print("g^3 sector", r["turn r^j"], r["state"], {k: f"{abs(c):.4f} e({cmath.phase(c) / 2 / PI:+.4f})" for k, c in r["trace of g^-1 r^-j by helicity"].items()})
    res["g3"] = [[r["turn r^j"], r["state"], {k: [round(abs(c), 6), round(cmath.phase(c) / 2 / PI, 6)] for k, c in r["trace of g^-1 r^-j by helicity"].items()}] for r in out]
    # g^2 sector: q = 2h-shifted, p = (a, b, d), a^2 + 2 b^2 + 2 d^2 = 2
    sh = 2 * sc.W4 / 3
    e6 = [x for c in range(3) for x in sc.ball(sc.E6, c * sc.G6 + sh, 2.0)]
    lo = [x for x in e6 if abs(float(x @ sc.E6 @ x) - 2 / 3) < 1e-6]
    cl = lambda x: next(c for c in range(3) if np.abs((x - sh - c * sc.G6) - np.round(x - sh - c * sc.G6)).max() < 1e-6)  # noqa: E731
    fixed = [np.concatenate([a, bb, z2]) for a in lo for bb in lo if (cl(a) + 2 * cl(bb)) % 3 == 0]
    lb = [sc.lab(x[:6], 2 * x[6:12], z2) for x in fixed]
    c2 = left_const(2)
    best = {}
    for s in (1, -1):  # the momentum in the image is q = +-(p) : test which sign lies in K* - shifted coset
        gs = gauss(b, g, h, 2, [s * x for x in fixed])
        best[s] = gs
    rr = right_lead(2, v, -1)
    print("g^2 sector: fixed states", len(fixed), "labels, e.g.", lb[:3], "right", rr)
    for s, gs in best.items():
        tr = {hh: sorted({(round(abs(x * c2 * c), 5), round(cmath.phase((-1) ** int(2 * hh) * x * c2 * c) / 2 / PI, 5) % 1 if abs(x) > 1e-9 else 0) for x in gs}) for hh, c in rr.items()}
        print("   momentum sign", s, "traces of g^-1:", tr)
        res[f"g2 fixed states, momentum sign {s}"] = {str(k): v for k, v in tr.items()}
    Path(__file__).parent.parent.joinpath("data/su3_7_signs.json").write_text(json.dumps({"what": "traces of g^-1 (and of a 120 degree turn r of the first right plane) on massless states, [modulus, phase / 2 pi], from Z(1, g) by modular covariance", **res}, indent=0))


if __name__ == "__main__":
    main()
