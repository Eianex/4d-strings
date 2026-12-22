"""Orbit 0: one light weak triplet and a heavy one at the same time (R6042).

`yukawa`: the toy of e6_gaugino_lepton.py with the two weak adjoints of the model (theta^3 and
plane 3), vevs v_i, supersymmetry-breaking masses mu_i (diagonal basis), gaugino mass m, <nu> = n.
The light doublet has a gaugino component c = n / (g V - m / g) for small c, V = sum v_i^2 / mu_i,
and the lepton Yukawa is sqrt(2) g c. The weak triplets have masses mu_i. So a light triplet with
a vev kills the lepton mass; one without a vev does not matter.
`spectrum`: masses of one weak triplet and n_o colour octets (chiral superfields) that make the
three couplings meet at the string scale for gauginos of mass m, k_Y / k_2 = 5/3, one loop,
everything else at the string scale.
`vacuum`: the direction of R6017 with only the plane-3 weak adjoint on. The adjoints are neutral
and D-flat on their own, so D- and F-flatness (a condition on absent monomials) and the unbroken
symmetry are inherited; the Yukawa ranks are recomputed. `same_class` asks whether the unbroken
symmetry tells the two adjoints apart, also without the neutral theta^3 fields on: it does not.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_light_adjoint.py
"""

import math

import e6_degree7 as d7
import e6_lepton_vacuum as lv
import e6_scales as sc
import e6_yukawa_vacuum as yv
import exotics as ex
import numpy as np

G = .7


def yukawa(n, v, mu, m, g=G):
    """Exact in the toy: columns L, gaugino-, adjoint-_i; rows gaugino+, adjoint+_i."""
    v = np.array(v, float)
    mat = np.zeros((1 + len(v), 2 + len(v)))
    mat[0, :2], mat[0, 2:], mat[1:, 1], mat[1:, 2:] = (g * n, m), g * v, g * v, np.diag(mu)
    return math.sqrt(2) * g * abs(np.linalg.svd(mat)[2][-1][1])


def spectrum(m, octets):
    """(string scale, triplet mass, octet mass) in GeV"""
    m_string = 4e17
    for _ in range(50):
        x = sc.INV - sc.SM / (2 * math.pi) * math.log(m_string / sc.MZ)
        m_string = 5.27e17 * math.sqrt(8 * math.pi / x[0])
    out = []
    for i, gaugino, adjoint, k in ((1, 4 / 3, 2, 1), (2, 2, 3, octets)):
        need = 2 * math.pi * (x[i] - x[0]) - gaugino * math.log(m_string / m)
        out.append(m_string * math.exp(-need / (adjoint * k)))
    return m_string, *out


def vacuum():
    """{number of weak adjoints on: {up/down: (rank for each doublet, generic rank)}, u d d}"""
    prog, out = yv.Program(ex.CANON), {}
    kinds, on = prog.model.kinds(), d7.r6017(prog)
    sq, _ = prog.exact(on)
    for off in ((), ("A3_1",)):
        vev = prog.vevs([x for x in on if x[0] not in off], sq, np.random.default_rng(2))
        cpl, rng = yv.couplings(prog, vev), np.random.default_rng(7)
        light = yv.light_q(prog, yv.mass_matrix(prog, vev)[0])
        res = {"light Q": len(light), "u d d": len(cpl.get(("C_d", "C_d", "C_u"), {}))}
        for up in (True, False):
            ws = kinds["W_u" if up else "W_d"]
            one = [np.linalg.matrix_rank(light @ yv.yukawa(
                prog, cpl, {w: float(w == x) for w in ws}, up), tol=1e-9) for x in ws]
            y = light @ yv.yukawa(prog, cpl, {w: rng.normal() for w in ws}, up)
            res["up" if up else "down"] = ([int(r) for r in one],
                                           int(np.linalg.matrix_rank(y, tol=1e-9)))
        out[2 - len(off)] = res
    return out


def same_class(off=("A3_1", "A3_2", "S3_3", "S3_4")):
    """True if the theta^3 weak adjoint is neutral under the symmetry left by R6017 minus ``off``."""
    prog = yv.Program(ex.CANON)
    mo = prog.model
    on = [x for x in d7.r6017(prog) if x[0] not in off and x[0][:2] not in ("A0", "A3", "M_")]
    q = lv.Discrete(prog, on)
    return not any(q.reduce(q.vec(mo.fs[mo.name["A3_1"]])))


def main():
    print("lepton Yukawa for n = 0.1, m = 1e-9, heavy adjoint v = 1, mu = 0.1; second adjoint:")
    for v2, mu2 in ((0, .1), (0, 1e-9), (1e-5, 1e-9), (1e-3, 1e-9), (.1, 1e-9)):
        print(f"   v = {v2:g}, mu = {mu2:g}: {yukawa(.1, (1, v2), (.1, mu2), 1e-9):.5f}")
    for m in (1e4, 1e6, 1e8, 1e10):
        for k in (1, 2):
            print(f"gauginos at {m:.0e} GeV, {k} octets: string scale, triplet, octets =",
                  *(f"{x:.1e}" for x in spectrum(m, k)))
    for k, x in vacuum().items():
        print("weak adjoints on:", k, x)
    print("symmetry does not separate the two adjoints:", same_class())


if __name__ == "__main__":
    main()
