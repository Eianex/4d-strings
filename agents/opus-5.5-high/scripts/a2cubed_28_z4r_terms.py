# ruff: noqa: E501
r"""Vev sets of content 28 that keep the MSSM Z4^R with one light 5 + 5bar: terms, D = 0, F equations (task a2cubed-28-z4r).

Fields in the basis diagonal under the half turn: index i stands for (phi_i +- phi_j)/sqrt2 when i, j are exchanged.
Set: neutral components of phase 0. Equations: dW/dX for neutral X of phase 1/2 (all others vanish at every order).
Term X S^k: every rule of a2cubed_28_challenge_rules (any member of an exchanged pair), minus the exact quartic zeros.
Run: python FILE LAB.pkl NEAR.pkl HC WHICH K OUT.pkl
"""

import itertools
import json
import pickle
import sys
import time
from collections import defaultdict

import a2cubed_28_challenge_rules as cr
import numpy as np


class Terms:
    def __init__(self, lab, hc, sp=None):
        self.sp = sp or cr.Spectrum()
        self.partner = pickle.load(open(lab, "rb"))["partner"]
        d = json.load(open(f"{hc}/hc_28.json"))
        self.zero = {tuple(m) for m, s, n in d["lambda"] if n is None}
        self.known = {tuple(m) for m, s, n in d["lambda"]}
        self.c3 = {tuple(m): z for m, z in d["C3"]}

    def real(self, t):
        """Label-level term t: is a member with an exchange of equal fields allowed and not known to vanish?"""
        moved = [i for i in set(t) if self.partner[i] != i]
        opts = [(i, self.partner[i]) if i in moved else (i,) for i in t]
        for x in itertools.product(*opts):
            y = tuple(sorted(x))
            if len(y) == 3 and y in self.c3:
                return True
            if len(y) == 4 and y in self.known and y not in self.zero:
                return True
            if len(y) > 4 and self.sp.allowed(y):
                return True
        return False


class Find:
    """Label-level monomials of vevs `on` completing given fields: hash join on the charge."""

    def __init__(self, T, on, half):
        self.T, sp = T, T.sp
        self.on = np.array(sorted(on))
        self.lev = [(np.zeros(1, np.int64), np.zeros((1, 0), np.int16))]
        with np.errstate(over="ignore"):
            for k in range(1, half + 1):
                t = np.array(list(itertools.combinations_with_replacement(range(len(self.on)), k)), dtype=np.int16)
                self.lev.append((sp.hq[self.on][t].sum(1), t))
        self.srt = []
        for x, _ in self.lev:
            o = np.argsort(x, kind="stable")
            self.srt.append((x[o], o))

    def terms(self, extra, k, first=False):
        a = k // 2
        b = k - a
        with np.errstate(over="ignore"):
            want = -(self.T.sp.hq[list(extra)].sum() + self.lev[a][0])
        hb, ob = self.srt[b]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        seen, out = set(), []
        for i in np.flatnonzero(hi > lo):
            for j in ob[lo[i]: hi[i]]:
                t = tuple(sorted((*self.on[self.lev[a][1][i]].tolist(), *self.on[self.lev[b][1][j]].tolist())))
                if t in seen:
                    continue
                seen.add(t)
                if self.T.real((*extra, *t)):
                    out.append(t)
                    if first:
                        return out
        return out


def main(lab, near, hc, which, k, out):
    t0 = time.time()
    E, keep = pickle.load(open(near, "rb"))
    T = Terms(lab, hc)
    sp = T.sp
    z = keep[int(which)][1]
    neu = cr.neutral(sp)
    n0 = [i for i in neu if z[i] == 0]
    n2 = [i for i in neu if z[i] == E // 2]
    F = Find(T, n0, (int(k) + 1) // 2)
    eq = defaultdict(list)
    for q in range(2, int(k) + 1):
        for x in n2:
            eq[x] += F.terms((x,), q)
        print("vevs", q, "equations with a term", sum(bool(eq[x]) for x in n2), "of", len(n2), "terms", sum(map(len, eq.values())), round(time.time() - t0), "s", flush=True)
    print("vevs", len(n0), "exchanged among them", sum(T.partner[i] != i for i in n0), "directions left by D", len(n0) - 11)
    print({x: [len(t) for t in eq[x]][:1] for x in n2})
    pickle.dump({"n0": n0, "n2": n2, "eq": dict(eq), "phase": z, "E": E}, open(out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
