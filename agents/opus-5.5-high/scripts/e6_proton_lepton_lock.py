"""No symmetry left by a D-flat direction allows a lepton Yukawa and forbids every u d d (R6020).

A D-flat set of fields generates a group of charges (u(1)^12, family weights, Z3 R-charge, twist),
because sum n_i q_i = 0 with all n_i > 0 supplies the inverses. A term X is compatible with the
unbroken symmetry iff class(X) = class(W) modulo that group. Larger sets only allow more terms.
27 L H e triples have a u d d twin (e6_udd_lhe_pairing.py). For each of the other 18, a
mixed-integer program looks for a D-flat set that completes it (exponents <= 9, |vev|^2 ratio
<= 50) and does not complete any u d d. Every u d d that is completed gives a cut: its smallest
set of fields, with the six relabellings of the family directions, cannot be on together. Cuts
are valid for all triples. The search ends infeasible, or prints a direction.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_proton_lepton_lock.py [--all-shifts]
"""

import itertools
import sys

import e6_lepton_vacuum as lv
import e6_yukawa_vacuum as yv
import exotics as ex
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from strings4d import e6_three_three_one as m

W = np.array([0.] * 14 + [1, 0])
MODS = np.zeros((16, 2))
MODS[14, 0], MODS[15, 1] = 3, 6


class Lock:
    def __init__(self, key=ex.CANON):
        self.prog = prog = yv.Program(key)
        self.d = object.__new__(lv.Discrete)            # only its charge vectors are used
        self.d.prog = prog
        vecs = [(x, self.vec(*x)) for x in prog.lab]
        vecs = [(x, v) for x, v in vecs if v.any()]     # adjoints and moduli carry no charge
        self.lab = [x for x, _ in vecs]
        self.m = np.array([v for _, v in vecs]).T
        k, pairs = prog.model.kinds(), itertools.combinations
        self.udd = [(*p, u) for p in pairs(k["C_d"], 2) for u in k["C_u"]]
        self.lhe = [(*p, u) for p in pairs(k["W_d"], 2) for u in k["W_u"]]
        twins = {self.key(t) for t in self.udd}
        self.free = [t for t in self.lhe if self.key(t) not in twins]
        self.cuts = []

    def vec(self, name, g=None):
        mo = self.prog.model
        return np.array(self.d.vec(mo.fs[mo.name[name]], g), float)

    def total(self, t):
        return sum(self.vec(n) for n in t)

    def key(self, t):
        v = self.total(t)
        return (*v[:14], v[14] % 3)

    def certificate(self, t, on, big=12):
        """Indices of the smallest subset of ``on`` with an integer combination completing t."""
        k, a = len(on), self.m[:, on]
        rhs, one, z = W - self.total(t), np.eye(k), np.zeros((k, 2))
        s = milp(np.r_[np.ones(k), np.zeros(k + 2)], integrality=np.ones(2 * k + 2),
                 bounds=Bounds(np.r_[np.zeros(k), -big * np.ones(k), -99, -99],
                               np.r_[np.ones(k), big * np.ones(k), 99, 99]),
                 constraints=[LinearConstraint(np.c_[np.zeros((16, k)), a, MODS], rhs, rhs),
                              LinearConstraint(np.c_[-big * one, one, z], -np.inf, 0),
                              LinearConstraint(np.c_[big * one, one, z], 0, np.inf)])
        return None if s.x is None else [on[i] for i in range(k) if s.x[i] > .5]

    def master(self, lepton):
        """Smallest D-flat set that completes ``lepton`` and respects the cuts, or None."""
        n = len(self.lab)
        rhs, one, z, z2 = W - self.total(lepton), np.eye(n), np.zeros((n, n)), np.zeros((n, 2))
        flat = np.c_[np.zeros((14, n)), self.m[:14], np.zeros((14, n + 2))]
        cons = [LinearConstraint(np.c_[np.zeros((16, 2 * n)), self.m, MODS], rhs, rhs),
                LinearConstraint(flat, 0, 0),
                LinearConstraint(np.c_[-one, one, z, z2], -np.inf, 0),
                LinearConstraint(np.c_[-yv.EPS * one, one, z, z2], 0, np.inf),
                LinearConstraint(np.c_[-9 * one, z, one, z2], -np.inf, 0)]
        if self.cuts:
            r = np.zeros((len(self.cuts), 3 * n + 2))
            for i, c in enumerate(self.cuts):
                r[i, c] = 1
            cons.append(LinearConstraint(r, -np.inf, [len(c) - 1 for c in self.cuts]))
        s = milp(np.r_[np.ones(n), np.zeros(2 * n + 2)], constraints=cons,
                 integrality=np.r_[np.ones(n), np.zeros(n), np.ones(n + 2)],
                 bounds=Bounds(np.r_[np.zeros(3 * n), -99, -99],
                               np.r_[np.ones(2 * n), 9 * np.ones(n), 99, 99]))
        if s.status == 2:
            return None
        assert s.x is not None, s.message
        return [i for i in range(n) if s.x[i] > .5]

    def allowed(self, on):
        """The u d d triples compatible with the symmetry that the fields ``on`` leave."""
        q = lv.Discrete(self.prog, [self.lab[i] for i in on])
        return [t for t in self.udd
                if q.reduce([round(x) for x in self.total(t)]) == q.w]

    def search(self, lepton):
        """(None, rounds) if infeasible, else (the D-flat set without u d d, rounds)."""
        for rounds in itertools.count():
            self.cuts = [c for c in self.cuts if not any(set(b) < set(c) for b in self.cuts)]
            on = self.master(lepton)
            if on is None:
                return None, rounds
            bad = self.allowed(on)
            if not bad:
                return [self.lab[i] for i in on], rounds
            old = len(self.cuts)
            for t in bad:
                c = self.certificate(t, on)
                for p in itertools.permutations(range(3)) if c else ():
                    new = sorted(self.lab.index((n, None if g is None else p[g]))
                                 for n, g in (self.lab[i] for i in c))
                    if new not in self.cuts:
                        self.cuts.append(new)
            assert len(self.cuts) > old


def main(all_shifts=False):
    for key in (m.load() if all_shifts else [ex.CANON]):
        lock = Lock(key)
        print("\n==", key, "L H e without twin:", len(lock.free), flush=True)
        out = []
        for t in lock.free:
            on, rounds = lock.search(t)
            out.append(on)
            print("  ", t, "none" if on is None else on, "rounds", rounds, "cuts", len(lock.cuts),
                  flush=True)
        print("   directions that separate L H e from every u d d:",
              sum(x is not None for x in out), flush=True)


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
