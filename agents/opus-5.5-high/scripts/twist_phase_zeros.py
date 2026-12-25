# ruff: noqa: E501
r"""Exact zeros of terms with four twist fields and any number of untwisted fields, without integration (task twist-phase).

Positions and pictures: twist fields A, B in picture -1/2; of the other fields (two twist fields C, D and the E fields) one is in picture -1 and the
rest in picture 0. Sewing in the channel (A B)(C D E...):
  G = sum over lattice vectors P with even part c + d + sum e_j of  phase(P) * F(o_P^2, o_P.o_E1, ..., positions),
the free-field function F depending on the row only through the left and right norms of its N-odd part o_P and its products with the N-odd
parts of the E momenta (and, for an excited twist field in picture 0, a polynomial in o_P.exc). The term vanishes identically if, for SOME
assignment of pictures, every closing piece (choice of roots of T_F and of images) has all its level sums zero. Lower bound on the zeros:
pieces are not combined with each other, levels are not combined with each other.
With no closing piece at all this is the picture rule of e16b_couplings_zeros.py extended to four twist fields.
"""

import itertools

import numpy as np
from higher_couplings_algebra import S
from higher_couplings_amplitude import FourTwist


class Levels:
    def __init__(self, form, cut=10.0, most=400):
        self.form, self.amp, self.al = form, form.amp, form.amp.al
        self.tool = FourTwist.__new__(FourTwist)
        self.tool.al, self.tool.amp, self.tool.cut = self.al, self.amp, cut
        self.most = most
        self.memo = {}

    def twist(self, i, pic):
        """[(momentum, excited direction or None)]"""
        if pic == -1:
            return [(self.al.vec(i), None)]
        return [(m, ex) for m, _, _, ex in self.form.zero(i)]

    def piece(self, a, b, c, d, es):
        """None: the momentum does not close. Else the largest |level sum|."""
        al, amp = self.al, self.amp
        ee = sum((al.e(v) for _, v in es), np.zeros_like(a))
        if np.abs(a + b + c[0] + d[0] + ee - amp.K0).max() > 1e-6:
            return None
        rows = self.tool.kernel(amp.section(c[0] + d[0] + ee))
        m = al.coef(amp.K0) - rows
        ne = sum((n for n, _ in es), np.zeros(al.rank, np.int64))
        f = self.tool.phases(rows, b) + self.tool.phases(m + ne, d[0]) + ((m @ al.M % 2) * ne).sum(1) % 2 / 2 + ((m @ al.M % 2) * rows).sum(1) % 2 / 2
        ph = np.exp(2j * np.pi * f)
        p = rows @ al.b
        o = (p - p @ al.N) / 2
        lab = [np.einsum("ni,ij,nj->n", o, mt, o) / 2 / S**2 for mt in (al.metl, al.metr)]
        for _, v in es:
            oe = (v - v @ al.N) / 2
            lab += [o @ mt @ oe / S**2 for mt in (al.metl, al.metr)]
        key = np.round(np.stack(lab, 1) * 144).astype(np.int64)
        _, inv = np.unique(key, axis=0, return_inverse=True)
        inv = inv.ravel()
        exc = [x[1] for x in (c, d) if x[1] is not None]
        worst = 0.0
        for k in range(len(exc) + 1):
            for sub in itertools.combinations(exc, k):
                wt = ph.copy()
                for x in sub:
                    wt = wt * (o @ al.metr @ x) / S**2
                tot = np.bincount(inv, wt.real) + 1j * np.bincount(inv, wt.imag)
                worst = max(worst, float(np.abs(tot).max()))
        return worst

    def assignment(self, a, b, tc, td, pc, pd, ev, pe):
        """(closing pieces, largest level sum) with twist fields tc, td in pictures pc, pd and the E fields ev in pictures pe."""
        amp = self.amp
        am, bm = amp.tket(a, 1)[0], amp.tket(b, -1)[0]
        lists = [[(n, v) for n, v, _ in amp.terms(i, p, 0, True)] for i, p in zip(ev, pe, strict=True)]
        need = amp.K0 - am - bm
        num, worst = 0, 0.0
        for c in self.twist(tc, pc):
            for d in self.twist(td, pd):
                rest = need - c[0] - d[0]
                # partial sums of the even parts, to prune
                for es in self.close(lists, rest):
                    w = self.piece(am, bm, c, d, es)
                    assert w is not None
                    num += 1
                    worst = max(worst, w)
                    if worst > 1e-6 or num > self.most:
                        return num, worst
        return num, worst

    def close(self, lists, rest):
        """Choices (one term per list) whose even parts add to rest."""
        al = self.al
        if not lists:
            return [()] if np.abs(rest).max() < 1e-6 else []
        ev = [[al.e(v) for _, v in lst] for lst in lists]
        tail = [None] * (len(lists) + 1)
        tail[len(lists)] = {tuple(np.zeros(len(rest), int))}
        for k in reversed(range(len(lists))):
            tail[k] = {tuple(np.round(np.array(t) + e).astype(int)) for t in tail[k + 1] for e in ev[k]}
        out = []

        def go(k, need, acc):
            if tuple(np.round(need).astype(int)) not in tail[k]:
                return
            if k == len(lists):
                out.append(tuple(acc))
                return
            for t, e in zip(lists[k], ev[k], strict=True):
                go(k + 1, need - e, [*acc, t])

        go(0, rest, [])
        return out

    def zero(self, ids, first=None):
        """(True, assignment) if some assignment of pictures gives an exact zero, (False, least non-zero level sum info) otherwise. Exactly four twist fields."""
        al = self.al
        key = tuple(sorted(ids))
        if key in self.memo:
            return self.memo[key]
        tw = [i for i in key if al.tw[i]]
        ev = [i for i in key if not al.tw[i]]
        assert len(tw) == 4
        res = (False, None)
        done = False
        for a, b in itertools.combinations(range(4), 2):
            c, d = (tw[k] for k in range(4) if k not in (a, b))
            opts = [(pc, pd, tuple(0 for _ in ev)) for pc, pd in ((0, -1), (-1, 0))]
            for j in sorted({ev.index(x) for x in set(ev)}):
                opts.append((0, 0, tuple(-1 if k == j else 0 for k in range(len(ev)))))
            for pc, pd, pe in opts:
                num, worst = self.assignment(tw[a], tw[b], c, d, pc, pd, ev, pe)
                if num <= self.most and worst < 1e-6:
                    res = (True, (int(tw[a]), int(tw[b]), int(c), int(d), pc, pd, pe, num))
                    done = True
                    break
            if done:
                break
        self.memo[key] = res
        return res


def closes(res):
    """True if the zero comes with no closing piece at all (the picture rule)."""
    return bool(res[0] and res[1][-1] == 0)



def test(fields, four):
    """The rule on the quartics with four twist fields against their exact values (JSON of twist_phase_run.py four)."""
    import json
    import pickle
    from collections import Counter

    import higher_couplings_amplitude as h
    import twist_phase as tp

    amp = h.Amplitude(pickle.load(open(fields, "rb")))
    lev = Levels(tp.Form(amp))
    stat = Counter()
    for q, z in json.load(open(four))["lambda"]:
        r = lev.zero(tuple(q))
        kind = "no piece closes" if closes(r) else "level sums" if r[0] else "not zero by the rule"
        stat[kind, "exact zero" if abs(z) < 1e-5 else "exact non-zero"] += 1
    print(fields, sorted(stat.items()))


if __name__ == "__main__":
    import sys

    test(*sys.argv[1:])
