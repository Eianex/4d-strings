"""Search of supports of M26: which singlets on, with D = 0 and F = 0 possible, what stays light.

S1 along T3R, S2+ and/or S2- along B-L.  Terms with up to TOP vevs.  D = 0: a positive combination
of the U(1) charges is zero.  F = 0: every derivative of W is either empty or has two monomials or
more (they can cancel).  Ranks are generic (random numbers modulo a prime).
Run: python m26_supports.py TOP SIZE OUT.json
"""

import itertools
import json
import sys

import m26_orders as mo
import numpy as np
from scipy.optimize import linprog

P = 2147483629
PARTS = {"Q": False, "u": True}  # True: also with an odd number of S1


def rank(m):
    """Rank modulo P."""
    m = [[int(x) % P for x in r] for r in m]
    r, cols = 0, len(m[0])
    for c in range(cols):
        k = next((i for i in range(r, len(m)) if m[i][c]), None)
        if k is None:
            continue
        m[r], m[k] = m[k], m[r]
        inv = pow(m[r][c], -1, P)
        for i in range(r + 1, len(m)):
            if m[i][c]:
                f = m[i][c] * inv % P
                m[i] = [(x - f * y) % P for x, y in zip(m[i], m[r], strict=True)]
        r += 1
        if r == len(m):
            break
    return r


class Terms:
    """All monomials of the vevs, once, as bit masks."""

    def __init__(self, model, top, axes=None):
        """axes: {adjoint: "T" (along T3R) or "B" (along B-L)}."""
        self.model = model
        self.axes = axes or {"S1": "T", "S2+": "B", "S2-": "B"}
        self.names = [n for n in model.v if n[0] in "NS"]
        self.bit = {n: 1 << i for i, n in enumerate(self.names)}
        v = np.array([model.v[n] for n in self.names])
        w, mask, odd1, odd2, order, count = [], [], [], [], [], []
        for n in range(top + 1):
            c = np.array(list(itertools.combinations_with_replacement(range(len(v)), n)), int)
            c = c.reshape(len(c) if n else 1, n)
            w.append(v[c].sum(1) if n else np.zeros((1, v.shape[1]), int))
            mask.append(np.bitwise_or.reduce(1 << c, axis=1) if n else np.zeros(1, int))
            s1, s2 = (
                sum(
                    ((c == i).sum(1) for i, x in enumerate(self.names) if self.axes.get(x) == ax),
                    np.zeros(len(c), int),
                )
                for ax in "TB"
            )
            odd1.append(s1 % 2 == 1)
            odd2.append(s2 % 2 == 1)
            order.append(np.full(len(s1), n))
            count.append(c)
        self.w, self.mask = np.concatenate(w), np.concatenate(mask)
        self.odd1, self.odd2 = np.concatenate(odd1), np.concatenate(odd2)
        self.order, self.monomials = np.concatenate(order), [tuple(x) for c in count for x in c]

    def of(self, *outer):
        """Indices of the monomials that multiply the outer fields in W."""
        base = sum((self.model.v[x] for x in outer), np.zeros(self.w.shape[1], int))
        t = self.w + base
        good = (t[:, 0] % 3 == 0) & (t[:, 1] % 3 == 0) & (t[:, 11:] == 0).all(1)
        good &= (t[:, 2:5] % 3 == 0).all(1) & (t[:, 2:5] >= 3).all(1)
        k = np.nonzero(good)[0]
        return k[[mo.allowed(x) for x in t[k]]] if len(k) else k

    def show(self, i):
        return "*".join(self.names[j] for j in self.monomials[i])


class Matrices:
    def __init__(self, terms):
        self.t = terms
        names = list(terms.model.v)
        self.h = [n for n in names if n[0] == "H"]
        self.g = [n for n in names if n[0] == "G"]
        self.f = [n for n in names if n[0] == "F"]
        self.hh = {}
        for a, b in itertools.combinations_with_replacement(range(len(self.h)), 2):
            self.hh[a, b] = terms.of(self.h[a], self.h[b])
        self.gf = {
            (a, b): terms.of(x, y) for a, x in enumerate(self.g) for b, y in enumerate(self.f)
        }
        self.ff = {x: terms.of(x) for x in terms.names}

    def on(self, idx, support):
        return idx[(self.t.mask[idx] & ~support) == 0]

    def tens(self, support, part, rng, top=99, values=None):
        """Mass matrix (Hu, Hd) or (triplet, antitriplet) of the eleven 10."""
        n = len(self.h)
        m = np.zeros((n, n), object)
        t = self.t
        for (a, b), idx in self.hh.items():
            k = self.on(idx, support)
            k = k[t.order[k] <= top]
            if part == "D":
                k = k[~t.odd2[k]]
                odd = t.odd1[k]
            else:
                k = k[~t.odd1[k]]
                odd = t.odd2[k]
            even_part = rng.integers(1, P) if (~odd).any() else 0
            odd_part = rng.integers(1, P) if odd.any() and a != b else 0
            m[a, b] = int(even_part) + int(odd_part)
            m[b, a] = int(even_part) - int(odd_part)
        return m

    def families(self, support, odd, rng, top=99):
        m = np.zeros((len(self.g), len(self.f)), object)
        t = self.t
        for (a, b), idx in self.gf.items():
            k = self.on(idx, support)
            k = k[t.order[k] <= top]
            if not odd:
                k = k[~t.odd1[k]]
            m[a, b] = int(rng.integers(1, P)) if len(k) else 0
        return m

    def flat(self, support):
        """(possible, number of conditions with cancellation)."""
        t, need = self.t, 0
        for x, idx in self.ff.items():
            k = self.on(idx, support)
            if not len(k):
                continue
            s1 = t.odd1[k] ^ (t.axes.get(x) == "T")
            s2 = t.odd2[k] ^ (t.axes.get(x) == "B")
            tilt = s1 & s2 if x in t.axes else s1 & False  # tr(S1 S2) = 0, but its slope is not
            for z in (~s1 & ~s2, tilt):
                n = int(z.sum())
                if n == 1:
                    return False, 0
                need += n > 1
        return True, need


def dflat(charges):
    c = np.array(charges, float).T
    r = linprog(np.zeros(c.shape[1]), A_eq=c, b_eq=np.zeros(3), bounds=(1, None))
    return r.status == 0


def main(top, size, path):
    model = mo.Model()
    terms = Terms(model, top)
    mats = Matrices(terms)
    singles = [n for n in terms.names if n[0] == "N"]
    rng = np.random.default_rng(1)
    rows, stat = [], {"dflat": 0, "fflat": 0}
    free = [n for n in singles if n in ("N8", "N14+", "N14-")]
    charged = [n for n in singles if n not in free]
    cores = []
    for k in range(size + 1):
        for c in itertools.combinations(charged, k):
            if not k or dflat([model.v[x][11:] for x in c]):
                cores.append(c)
    stat["dflat"] = len(cores)
    print(len(cores), "D-flat sets", flush=True)
    for c in cores:
        for s2 in (("S2+",), ("S2-",), ("S2+", "S2-")):
            for r in range(len(free) + 1):
                for extra in itertools.combinations(free, r):
                    names = ("S1", *s2, *c, *extra)
                    sup = sum(terms.bit[x] for x in names)
                    ok, need = mats.flat(sup)
                    if not ok:
                        continue
                    stat["fflat"] += 1
                    d = [11 - rank(mats.tens(sup, p, rng)) for p in "DT"]
                    f = [7 - rank(mats.families(sup, o, rng)) for o in (False, True)]
                    rows.append(
                        {"on": names, "cancel": need, "D": d[0], "T": d[1], "Q": f[0], "u": f[1]}
                    )
    rows.sort(key=lambda x: (x["T"], x["Q"] + x["u"], x["D"], len(x["on"])))
    print(stat)
    for r in rows[:40]:
        print(r)
    json.dump({"stat": stat, "rows": rows[:3000]}, open(path, "w"))


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
