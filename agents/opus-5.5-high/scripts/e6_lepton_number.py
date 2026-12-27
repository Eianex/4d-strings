"""Can a D-flat direction tell the leptons from the Higgs doublets? (R6021)

Q L d together with u d d makes the proton decay; Q L d is absent if a symmetry separates L from
H_d. For every set of n doublets L among the six W_d and every assignment of L_i to the e^c of
three W_u, the program looks for a D-flat set of vevs such that
  allowed: L_i H e_i for each i, Q d H, Q u H_u, with H any doublet outside L, chosen
  independently in each term (one Higgs doublet is the special case where all agree);
  forbidden: Q L_i d and L_i L_j e for all indices.
Same cuts and same limits as e6_proton_lepton_lock.py. Q is in T3, the light one (R6015).
With --partial: three doublets L with all the forbidden terms, but only two of them massive.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_lepton_number.py [--partial] [n ...]
"""

import itertools
import sys

import e6_proton_lepton_lock as pl
import e6_yukawa_vacuum as yv
import e6_z3_scan as zs
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def one(*names):
    return [(n, None) for n in names]


class LeptonNumber(pl.Lock):
    def total(self, t):
        if not hasattr(self, "comp"):
            self.comp = {x: np.array(v, float) for x, v in zs.components(self).items()}
        names = [x if isinstance(x, tuple) else (x, None) for x in t]
        return sum((self.comp[x] for x in names), np.zeros(16))

    def is_allowed(self, q, t):
        return q.reduce([round(x) for x in self.total(t)]) == q.w

    def solve(self, wanted, cuts):
        """Smallest D-flat set completing every wanted term [(fixed fields, [alternatives, ..])]
        and respecting ``cuts``, or None."""
        k, c = len(self.lab), len(wanted)
        base = 2 * k + c * (k + 2)
        n = base + sum(len(g) for _, gs in wanted for g in gs)
        lb, ub, cons, al = np.zeros(n), np.ones(n), [], base

        def block(rows, parts, lo, hi):
            a = np.zeros((rows, n))
            for at, x in parts:
                a[:, at:at + x.shape[1]] = x
            cons.append(LinearConstraint(a, lo, hi))

        for i, (fixed, groups) in enumerate(wanted):
            b, rhs = 2 * k + i * (k + 2), pl.W - self.total(fixed)
            parts = [(b, self.m), (b + k, pl.MODS)]
            for g in groups:
                parts.append((al, np.array([self.comp[x] for x in g]).T))
                block(1, [(al, np.ones((1, len(g))))], 1, 1)
                al += len(g)
            block(16, parts, rhs, rhs)
            block(k, [(0, -9 * np.eye(k)), (b, np.eye(k))], -np.inf, 0)
            ub[b:b + k], lb[b + k:b + k + 2], ub[b + k:b + k + 2] = 9, -99, 99
        block(14, [(k, self.m[:14])], 0, 0)
        block(k, [(0, -np.eye(k)), (k, np.eye(k))], -np.inf, 0)
        block(k, [(0, -yv.EPS * np.eye(k)), (k, np.eye(k))], 0, np.inf)
        if cuts:
            r = np.zeros((len(cuts), n))
            for i, x in enumerate(cuts):
                r[i, x] = 1
            cons.append(LinearConstraint(r, -np.inf, [len(x) - 1 for x in cuts]))
        integ = np.ones(n)
        integ[k:2 * k] = 0
        s = milp(np.r_[np.ones(k), np.zeros(n - k)], constraints=cons, integrality=integ,
                 bounds=Bounds(lb, ub))
        if s.status == 2:
            return None
        assert s.x is not None, s.message
        return [i for i in range(k) if s.x[i] > .5]

    def find(self, leptons, es, cuts, massive=None):
        """(D-flat set or None, rounds). ``cuts`` depends only on ``leptons`` and is extended.
        ``massive``: the leptons that need a mass term (default all), one per entry of ``es``."""
        kinds = self.prog.model.kinds()
        cu, cd, wu = kinds["C_u"], kinds["C_d"], kinds["W_u"]
        higgs = one(*[h for h in kinds["W_d"] if h not in leptons])
        wanted = [(one(li, e), [higgs]) for li, e in zip(massive or leptons, es, strict=True)]
        wanted.append(([("T3", 0)], [one(*cd), higgs]))      # family relabelling fixes T3's index
        wanted.append(([], [[("T3", g) for g in range(3)], one(*cu), one(*wu)]))
        bad = [[("T3", g), *one(d, li)] for g in range(3) for d in cd for li in leptons]
        bad += [one(a, b, u) for a, b in itertools.combinations(leptons, 2) for u in wu]
        for rounds in itertools.count():
            cuts[:] = [c for c in cuts if not any(set(b) < set(c) for b in cuts)]
            on = self.solve(wanted, cuts)
            if on is None:
                return None, rounds
            q = pl.lv.Discrete(self.prog, [self.lab[i] for i in on])
            hit = [t for t in bad if self.is_allowed(q, t)]
            if not hit:
                return on, rounds
            old = len(cuts)
            for t in hit:
                c = self.certificate(t, on)
                for p in itertools.permutations(range(3)) if c else ():
                    new = sorted(self.lab.index((n, None if g is None else p[g]))
                                 for n, g in (self.lab[i] for i in c))
                    if new not in cuts:
                        cuts.append(new)
            assert len(cuts) > old

    def describe(self, on):
        q = pl.lv.Discrete(self.prog, [self.lab[i] for i in on])
        rank = np.linalg.matrix_rank(self.m[:14][:, on])
        return (" ".join(n + ("" if g is None else f":{g}") for n, g in (self.lab[i] for i in on))
                + f" | U(1) left {10 - rank}, class of W {'not ' if any(q.w) else ''}0, u d d "
                + str(sum(self.is_allowed(q, one(*t)) for t in self.udd)))


def main(sizes):
    ln = LeptonNumber()
    kinds = ln.prog.model.kinds()
    for n in sizes:
        found = total = 0
        for leptons in itertools.combinations(kinds["W_d"], n):
            cuts, here = [], []
            for es in itertools.permutations(kinds["W_u"], n):
                on, _ = ln.find(leptons, es, cuts)
                total += 1
                if on is not None:
                    here.append((es, on))
            found += len(here)
            print("  ", *leptons, "directions:", len(here), "cuts", len(cuts), flush=True)
            if here:
                print("      e.g.", *here[0][0], ln.describe(here[0][1]), flush=True)
        print("==", n, "lepton doublets:", found, "of", total, "assignments", flush=True)


def partial():
    ln = LeptonNumber()
    kinds = ln.prog.model.kinds()
    found = total = 0
    for leptons in itertools.combinations(kinds["W_d"], 3):
        cuts, here = [], []
        for two in itertools.combinations(leptons, 2):
            for es in itertools.permutations(kinds["W_u"], 2):
                on, _ = ln.find(leptons, es, cuts, two)
                total += 1
                if on is not None:
                    here.append((two, es, on))
        found += len(here)
        print("  ", *leptons, "directions:", len(here), "cuts", len(cuts), flush=True)
        if here:
            print("      e.g.", *here[0][0], *here[0][1], ln.describe(here[0][2]), flush=True)
    print("== three protected, two massive:", found, "of", total, "assignments", flush=True)


if __name__ == "__main__":
    if "--partial" in sys.argv:
        partial()
        sys.exit()
    main([int(x) for x in sys.argv[1:]] or [3, 2, 1])
