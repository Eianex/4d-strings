"""Orbit 0: is the baryon symmetry of the quark vacua always an R-symmetry? (R6035)

The gaugino mass has the charge of W, so a symmetry that survives it must treat W as neutral.
The question: is there a D-flat set of vevs with a quotient G = charges / (vevs, W) in which
Q u H_u and Q d H_d are neutral for some doublets and no u d d (45 triples) is? Same integer
program, cuts and limits as e6_proton_lepton_lock.py (exponents <= 9, |vev|^2 ratio <= 50,
floating-point MILP),
with the R-charge row made free. `control` keeps the R-charge exact: solutions must then exist
(R6016). Canonical shift.

`doublets` is a tree-level toy of the lepton mass once supersymmetry is broken: left-handed
doublets of charge -1/2 (L, gaugino, adjoint) against +1/2 (gaugino, adjoint), with <nu> in the
same antitriplet as L and the adjoint vev v, Majorana mass m of the gaugino, mass mu of the
adjoint. The light doublet has a gaugino component c, and e^c - gaugino - H_u* gives a Yukawa
coupling sqrt(2) g c with no superpotential term.

`neutrino` is the usual gaugino seesaw of a lepton doublet whose scalar partner has a part of the
light Higgs vev: m_nu = (g^2 + g_Y^2) v^2 x^2 / (2 m), v = 174 GeV, x the overlap, m the common
mass of the light SU(2) x U(1) gauginos. Couplings run in the Standard Model up to m.

`mixing` works on the all-order vacuum of R6017/R6018. It gives the class of every weak antitriplet
in the unbroken symmetry, and the fewest vevs (or conjugates) that turn one into another. Equal
classes mean that L_i e_j H_k^dagger nu_l^dagger is allowed for all i, j, k, l.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_gaugino_lepton.py
"""

import itertools
from collections import Counter

import e6_degree7 as d7
import e6_lepton_number as ln
import e6_proton_lepton_lock as pl
import e6_scales as sc
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


class NoR(ln.LeptonNumber):
    """Quark Yukawas allowed and every u d d forbidden; ``free``: W counts as neutral."""

    def __init__(self, free=True):
        super().__init__()
        self.shifts = (0, 1, 2) if free else (0,)
        pl.MODS[14, 0] = 1 if free else 3

    def allowed(self, on):
        q = pl.lv.Discrete(self.prog, [self.lab[i] for i in on])
        return [t for t in self.udd if any(
            q.reduce([round(x) for x in self.total(t) + s * pl.W]) == q.w for s in self.shifts)]

    def quarks(self):
        """(D-flat set or None, rounds, cuts)"""
        k = self.prog.model.kinds()
        cu, cd, wu, wd = (ln.one(*k[x]) for x in ("C_u", "C_d", "W_u", "W_d"))
        q = [(t, g) for t in ("T3", "T1") for g in range(3)]
        wanted, cuts = [([], [q, cu, wu]), ([], [q, cd, wd])], []
        for rounds in itertools.count():
            cuts = [c for c in cuts if not any(set(b) < set(c) for b in cuts)]
            on = self.solve(wanted, cuts)
            if on is None:
                return None, rounds, len(cuts)
            bad = self.allowed(on)
            if not bad:
                return [self.lab[i] for i in on], rounds, len(cuts)
            old = len(cuts)
            for t in bad:
                c = self.certificate(t, on)
                for p in itertools.permutations(range(3)) if c else ():
                    new = sorted(self.lab.index((n, None if g is None else p[g]))
                                 for n, g in (self.lab[i] for i in c))
                    if new not in cuts:
                        cuts.append(new)
            assert len(cuts) > old


def doublets(nu, v, m, mu, g=.7):
    """Yukawa sqrt(2) g c of the light doublet; c is its gaugino component."""
    mat = np.array([[g * nu, m, g * v], [0, g * v, mu]])         # rows: gaugino+, adjoint+
    return np.sqrt(2) * g * abs(np.linalg.svd(mat)[2][-1][1])


def neutrino(m, x=1.):
    """Neutrino mass in eV for gauginos of mass m (GeV)."""
    a1, a2, _ = sc.INV - sc.SM / (2 * np.pi) * np.log(m / sc.MZ)
    return 4 * np.pi * (1 / a2 + .6 / a1) * (174 * x) ** 2 / (2 * m) * 1e9


def mixing():
    """({kind: set of classes}, {kind: {fewest vevs between two multiplets: pairs}})"""
    lock = pl.Lock()
    prog, kinds = lock.prog, lock.prog.model.kinds()
    on = [x for x in d7.r6017(prog) if x in lock.lab]
    q, k = pl.lv.Discrete(prog, on), len(on)
    a = np.array([lock.vec(*x) for x in on]).T
    out, deg = {}, {}
    for kind in ("W_d", "W_u"):
        out[kind] = {q.reduce([round(x) for x in lock.vec(n)]) for n in kinds[kind]}
        deg[kind] = Counter()
        for x, y in itertools.combinations(kinds[kind], 2):
            rhs = lock.vec(x) - lock.vec(y)
            s = milp(np.r_[np.ones(2 * k), 0, 0], integrality=np.ones(2 * k + 2),
                     bounds=Bounds(np.r_[np.zeros(2 * k), -99, -99],
                                   np.r_[20 * np.ones(2 * k), 99, 99]),
                     constraints=LinearConstraint(np.c_[a, -a, pl.MODS], rhs, rhs))
            deg[kind][None if s.x is None else round(s.fun)] += 1
    return out, deg


def main():
    for free in (False, True):
        print("W counts as neutral:", free, "->", NoR(free).quarks(), flush=True)
    pl.MODS[14, 0] = 3
    print("classes of the weak antitriplets and vevs that mix them:", *mixing())
    for args in ((.1, 1, .1, .1), (.1, 1, .1, 0), (.1, .1, .1, .1), (.01, 1, .01, .01),
                 (1, 0, .1, .1)):
        print("nu, v, m, mu =", args, " lepton Yukawa", round(doublets(*args), 5))

    for m in (1e14, 1e15, 1e16):
        print(f"gaugino mass {m:.0e} GeV: neutrino mass {neutrino(m):.4f} eV x overlap^2")


if __name__ == "__main__":
    main()
