"""One support of vevs in one string of the list: F = 0, D = 0, mass matrices order by order.

Only monomials of the fields that are on are built, so high orders are cheap.
Run: python m26_vacuum.py SHIFT T1,T2 "S1 N3 ..." ORDER [B|T]   (axis of the adjoints)
"""

import itertools
import pickle
import sys
from collections import Counter
from pathlib import Path

import four_planes_cycle as cy
import four_planes_cycle_scan as scan
import four_planes_spectrum as sp
import m26_labels as lab
import m26_orders as mo
import m26_supports as ms
import m26_sweep as sw
import numpy as np

CACHE = Path("/tmp/m26-vacuum")


def string(shift, torsion):
    """(algebra, fields with names, exact cubic terms).  Names: F the 16 of the families, G the
    other 16, H 10, S 45, N singlets, T and V with hidden colour; + and - the class of plane 1."""
    path = CACHE / f"string{shift}_{torsion[0]}_{torsion[1]}.pkl"
    if path.exists():
        with open(path, "rb") as f:
            return pickle.load(f)
    first = (
        (np.array([1, 0, 0, 0, 0, 0]) / 3, scan.ZERO2, scan.ZERO2),
        (np.zeros(6), scan.ZERO2, scan.ZERO2),
    )
    model = scan.shifts()[shift]
    alg, sec = sp.spectrum(model, cy.table(first), torsion)
    fields = sw.resolve(model, alg, sp.fields(model, alg, sec))
    fam = Counter(f.labels[0] for f in fields if f.dims[0] == 16).most_common(1)[0][0]
    count, groups = Counter(), {}
    for f in fields:
        d = f.dims
        if d[0] == 16:
            kind = "F" if f.labels[0] == fam else "G"
        elif d[0] == 1:
            kind = "N" if d[1] == 1 else "T" if f.labels[1] == (1, 0) else "V"
        else:
            kind = {45: "S", 10: "H"}[d[0]]
        key = kind, f.g, f.h, tuple(np.round(f.free, 3))
        if key not in groups:
            count[kind] += 1
            groups[key] = f"{kind}{count[kind]}", []
        groups[key][1].append(f)
    for name, same in groups.values():
        for i, f in enumerate(same):
            c = f.right[0]
            f.name = name + ("" if len(same) == 1 else "0+-"[c[1]] if c else "abc"[i])
    assert len({f.name for f in fields}) == len(fields)
    _, cubic = sw.cubic(fields, sp.Invariants(alg))
    out = alg, fields, [tuple(fields[i].name for i in t) for t in cubic]
    CACHE.mkdir(exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump(out, f)
    return out


class Support:
    def __init__(self, fields, on, axes, top):
        self.model = mo.Model([f for f in fields if f.dims[1] == 1])
        self.on, self.axes, self.top = list(on), axes, top
        v = np.array([self.model.v[n] for n in self.on])
        self.count, self.sum = [], []
        for n in range(top + 1):
            c = np.array(list(itertools.combinations_with_replacement(range(len(v)), n)), int)
            c = c.reshape(len(c) if n else 1, n)
            self.count.append(c)
            self.sum.append(v[c].sum(1) if n else np.zeros((1, 14), int))

    def terms(self, *outer):
        """[(order, odd along T3R, odd along B-L, names)] of the monomials that multiply outer."""
        base = sum((self.model.v[x] for x in outer), np.zeros(14, int))
        out = []
        for c, w in zip(self.count, self.sum, strict=True):
            t = w + base
            good = (t[:, 0] % 3 == 0) & (t[:, 1] % 3 == 0) & (t[:, 11:] == 0).all(1)
            good &= (t[:, 2:5] % 3 == 0).all(1) & (t[:, 2:5] >= 3).all(1)
            for i in np.nonzero(good)[0]:
                if mo.allowed(t[i]):
                    m = [self.on[j] for j in c[i]]
                    odd = [sum(self.axes.get(x) == a for x in m) % 2 == 1 for a in "TB"]
                    out.append((len(m), *odd, "*".join(m)))
        return out

    def slopes(self):
        """Non-zero derivatives of W, for each singlet and adjoint of the string."""
        out = {}
        for x in self.model.v:
            if x[0] in "NS":
                a = self.axes.get(x)
                found = []
                for t in self.terms(x):
                    odd = t[1] ^ (a == "T"), t[2] ^ (a == "B")
                    if odd == (False, False) or (x in self.axes and odd == (True, True)):
                        found.append(t)
                if found:
                    out[x] = found
        return out

    def pairs(self):
        h = [n for n in self.model.v if n[0] == "H"]
        g = [n for n in self.model.v if n[0] == "G"]
        f = [n for n in self.model.v if n[0] == "F"]
        ten = {p: self.terms(*p) for p in itertools.combinations_with_replacement(h, 2)}
        return h, g, f, ten, {(a, b): self.terms(a, b) for a in g for b in f}


def split_ten(p, t):
    """Terms that act on the doublets and on the triplets of a product of two 10."""
    d = [x for x in t if not x[2] and not (p[0] == p[1] and x[1])]
    c = [x for x in t if not x[1] and not (p[0] == p[1] and x[2])]
    return d, c


def report(shift, torsion, on, top, axis="B"):
    _, fields, _ = string(shift, torsion)
    axes = {f.name: axis for f in fields if f.dims[0] == 45}
    s = Support(fields, on, axes, top)
    print("on:", *on, "| adjoints along", {"B": "B-L", "T": "T3R"}[axis])
    print("slopes of W up to", top, "vevs:")
    for x, t in s.slopes().items():
        print("  ", x, len(t), [y[3] for y in t][:6])
    h, g, f, ten, six = s.pairs()

    def show(z):
        if not z:
            return "-"
        low = min(x[0] for x in z)
        return f"{low}: " + " ".join(x[3] for x in z if x[0] == low)[:90]

    for p, t in ten.items():
        d, c = split_ten(p, t)
        if d or c:
            print("  ", *p, "| D", show(d), "| T", show(c))
    for p, t in six.items():
        if t:
            print("  ", *p, "| u", show(t), "| Q", show([x for x in t if not x[1]]))
    rng = np.random.default_rng(3)
    for n in range(1, top + 1):
        light = []
        for part in "DT":
            m = np.zeros((len(h), len(h)), object)
            for (a, b), t in ten.items():
                z = [x for x in split_ten((a, b), t)["DT".index(part)] if x[0] <= n]
                odd = [x[1] if part == "D" else x[2] for x in z]
                e = int(rng.integers(1, ms.P)) if not all(odd) else 0
                o = int(rng.integers(1, ms.P)) if any(odd) and a != b else 0
                i, j = h.index(a), h.index(b)
                m[i, j], m[j, i] = e + o, e - o
            light.append(len(h) - ms.rank(m))
        for q in (True, False):
            m = np.zeros((len(g), len(f)), object)
            for (a, b), t in six.items():
                if any(x[0] <= n and not (q and x[1]) for x in t):
                    m[g.index(a), f.index(b)] = int(rng.integers(1, ms.P))
            light.append(len(f) - ms.rank(m))
        print("  up to", n, "vevs: light doublets, triplets, Q, u =", *light)
    return s


if __name__ == "__main__":
    a = sys.argv
    report(int(a[1]), tuple(map(int, a[2].split(","))), a[3].split(), int(a[4]), *a[5:6])
