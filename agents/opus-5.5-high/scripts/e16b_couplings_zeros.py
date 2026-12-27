# ruff: noqa: E501
r"""Exact zeros of the terms X S^k of E16B8B00F3E2 above degree 4, by the picture rule of higher_couplings (task e16b-couplings).

A monomial with zero or two twist fields vanishes if, for SOME choice of which fields carry pictures -1/2, -1/2 and -1 (the rest in picture 0), no choice of
images and of roots of T_F with a simple pole closes the momentum: the amplitude does not depend on that choice. Only the existence of a closing
combination is tested (sets of partial sums), so cancellations between pieces are not found: the list of zeros is a lower bound.
Monomials with four or more twist fields are left as unknown.
Without twist fields only the first 40 assignments are tried.
Run: python FILE FIELDS.pkl PHASES.pkl GAMMAS.pkl K OUT.json [GAMMAS, e.g. 0,2]
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter

import numpy as np


class Closure:
    # a lower bound on the zeros: coefficient_rule_pictures.symmetric finds more (R7972)
    most = 40

    def __init__(self, amp):
        self.amp, self.al, self.memo = amp, amp.al, {}
        self.k0 = self.key(amp.K0)

    @staticmethod
    def key(v):
        return tuple(np.round(v).astype(np.int64).tolist())

    def vecs(self, i, pic, sp, images, even):
        k = i, pic, sp, images, even
        if k not in self.memo:
            out = {self.key(self.al.e(v) if even else v) for _, v, _ in self.amp.terms(i, pic, sp, images)}
            self.memo[k] = np.array(sorted(out), np.int64).reshape(len(out), -1)
        return self.memo[k]

    @staticmethod
    def add(sums, vs):
        if not len(sums) or not len(vs):
            return np.zeros((0, sums.shape[1] if sums.ndim == 2 else 34), np.int64)
        x = (sums[:, None, :] + vs[None, :, :]).reshape(-1, sums.shape[1])
        return np.unique(x, axis=0)

    def reach(self, start, lists):
        s = start
        for v in sorted(lists, key=len):
            s = self.add(s, v)
            if not len(s):
                return False
        return bool((s == 0).all(1).any())

    def zero(self, ids):
        """True: exact zero by the picture rule. False: some combination closes in every assignment tried. None: four or more twist fields."""
        al, amp = self.al, self.amp
        tw = [i for i in ids if al.tw[i]]
        ev = [i for i in ids if not al.tw[i]]
        if len(tw) > 2:
            return None
        if tw:
            a, b = tw
            for a, b in ((tw[0], tw[1]), (tw[1], tw[0])):
                start = np.array([self.key(amp.tket(b, -1)[0] + amp.tket(a, 1)[0] - amp.K0)], np.int64)
                for j in sorted(set(ev)):
                    rest = list(ev)
                    rest.remove(j)
                    lists = [self.vecs(j, -1, 0, False, True)] + [self.vecs(i, 0, 0, False, True) for i in rest]
                    if not self.reach(start, lists):
                        return True
            return False
        start = -np.array([self.k0], np.int64)
        tried = 0
        for a, b in sorted(set(itertools.permutations(ids, 2))):
            if tried > self.most:                              # many fields: only the first assignments (the list of zeros stays a lower bound)
                return False
            rest = list(ids)
            rest.remove(a)
            rest.remove(b)
            for c in sorted(set(rest)):
                r = list(rest)
                r.remove(c)
                lists = [self.vecs(a, -0.5, 1, True, False), self.vecs(b, -0.5, -1, True, False), self.vecs(c, -1, 0, True, False)]
                lists += [self.vecs(i, 0, 0, True, False) for i in r]
                tried += 1
                if not self.reach(start, lists):
                    return True
        return False


def main(fields, phases, gam, K, out, which="0,1,2,3,4,5,6,7"):
    import higher_couplings_amplitude as h
    import z4r_e16b_count as zc
    from z4r_e16b_gamma import load

    d, fl, act = load(phases)
    amp = h.Amplitude(pickle.load(open(fields, "rb")))
    cl, T, K = Closure(amp), zc.Terms(d, fl), int(K)
    known, rec, t0 = {}, [], time.time()
    for gi, g in enumerate(x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == "clean"):
        if str(gi) not in which.split(","):
            continue
        S, X = g["S"], g["X"]
        eq = T.equations(S, X, K)
        stat, zeros = Counter(), []
        for x in X:
            for k, ms in sorted(eq[x].items()):
                for m in ms:
                    t = tuple(sorted([x, *(S[p] for p in m)]))
                    if t not in known:
                        t1 = time.time()
                        known[t] = cl.zero(t)
                        if time.time() - t1 > 20:
                            print("   slow", t, known[t], f"{time.time() - t1:.0f} s", flush=True)
                    z = known[t]
                    stat[k, sum(amp.al.tw[i] for i in t), {True: "zero", False: "closes", None: "unknown"}[z]] += 1
                    if z:
                        zeros.append([x, [S[p] for p in m]])
        dead = [x for x in X if eq[x] and all(known[tuple(sorted([x, *(S[p] for p in m)]))] for ms in eq[x].values() for m in ms)]
        print("gamma", gi, "| (vevs, twist fields, kind): terms", sorted(stat.items()), "| equations whose every term up to", K, "vevs is zero:", dead, f"| {time.time() - t0:.0f} s", flush=True)
        rec.append({"gamma": gi, "S": S, "X": X, "zeros": zeros, "counts": [[*k, v] for k, v in sorted(stat.items())]})
        json.dump({"note": "zeros: [X, vevs] monomials X prod(vevs) that vanish by the picture rule; lower bound, see the script.", "K": K, "gammas": rec}, open(out, "w"), separators=(",", ":"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
