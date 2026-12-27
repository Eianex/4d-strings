"""Orbit 0: a vacuum whose twist parity separates the two weak adjoints, and what it buys (R6043).

`search`: the integer program of e6_gaugino_lepton.NoR (D-flat, quark Yukawas compatible with the
unbroken symmetry, no u d d, W charged) with one more forbidden "term": the charge vector of the
theta^3 adjoint (only twist 3) must not be an integer combination of the vevs. Then that adjoint is
odd under a Z2 and the plane-3 adjoint is even: no mixing and no tadpole.
`analyse`: that direction with every neutral field on. No neutral field has the class of W, so there
is no F-term at any order (tree level). Masses and Yukawa ranks to degree 6, random coefficients.
The Z2 is no help for the mass itself: tr A^2 is even. If gauginos get a mass F_X from a
neutral X, the Kahler term X^+ tr A^2 is allowed and gives the triplet fermion a mass of the same
order. `natural` finds the scale where one-loop unification wants triplet mass = r * gaugino mass.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_adjoint_parity.py
"""

import math

import e6_gaugino_lepton as gl
import e6_lepton_vacuum as lv
import e6_light_adjoint as la
import e6_proton_lepton_lock as pl
import e6_yukawa_vacuum as yv
import numpy as np

A3 = [0] * 15 + [3]
CORE = [("X2_1", 2), ("X2_2", 1), ("X2_4", 0), ("X2_5", 2), ("X2_6", 0), ("X2_7", 1)]
REST = [(x, None) for x in ("M_0", "M_1", "A0_1", "A0_2", "A3_2")]


class Parity(gl.NoR):
    def __init__(self):
        super().__init__(free=False)

    def total(self, t):
        return pl.W - np.array(A3, float) if t == "A3" else super().total(t)

    def allowed(self, on):
        q = pl.lv.Discrete(self.prog, [self.lab[i] for i in on])
        return ([] if any(q.reduce(A3)) else ["A3"]) + super().allowed(on)


def symmetry(prog):
    """(orders, class of W, class of the theta^3 adjoint, neutral fields in the class of W)"""
    q = lv.Discrete(prog, CORE)
    return q.order, q.w, q.reduce(A3), [x[:2] for x in q.neutral() if x[2] == q.w]


def analyse(prog):
    kinds, on = prog.model.kinds(), CORE + REST
    sq, free = prog.exact(on)
    vev = prog.vevs(on, sq, np.random.default_rng(2))
    ids = {prog.lab.index(x) for x in on}
    cpl, rng = yv.couplings(prog, vev), np.random.default_rng(7)
    h = yv.mass_matrix(prog, vev)[0]
    light = yv.light_q(prog, h)
    out = {"extra U(1)": free, "|vev|^2": set(sq.values()),
           "F conditions broken": sum(set(c) <= ids for c in prog.conds), "light Q": len(light),
           "u d d": len(cpl.get(("C_d", "C_d", "C_u"), {})),
           "masses": {b: (int(np.linalg.matrix_rank(h[np.ix_(r, c)], tol=1e-9)), len(r), len(c))
                      for b, (r, c) in prog.model.blocks().items()}}
    for up in (True, False):
        ws = kinds["W_u" if up else "W_d"]
        out["up" if up else "down"] = [
            int(np.linalg.matrix_rank(light @ yv.yukawa(prog, cpl, x, up), tol=1e-9))
            for x in [{w: float(w == v) for w in ws} for v in ws] + [{w: rng.normal() for w in ws}]]
    return out


def natural(r=1., octets=1):
    """Gaugino mass (GeV) at which unification gives triplet mass = r * gaugino mass."""
    lo, hi = 1e3, 1e16
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if la.spectrum(mid, octets)[1] > r * mid else (lo, mid)
    return lo


def main():
    par = Parity()
    print("search:", par.quarks(), flush=True)
    print("orders, W, theta^3 adjoint, F-terms:", *symmetry(par.prog))
    for k, x in analyse(par.prog).items():
        print("  ", k, x)
    for r in (1, 1e-2, 1e-4):
        m = natural(r)
        print(f"triplet = {r:g} m: m = {m:.1e} GeV, neutrino {gl.neutrino(m):.1e}")


if __name__ == "__main__":
    main()
