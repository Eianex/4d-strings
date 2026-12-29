"""Exact supports and ranks of the mass matrices of M26, order by order, for a choice of vevs.

S1 lies along T3R and S2+, S2- along B-L, so a product of m fields S1 and n fields S2 gives
  doublets of a 10: non-zero only if n is even;     triplets: only if m is even;
  Q, L of a 16: only if m is even;                  u, d, e, nu: always.
(The fields that are left over close in traces, and tr(S1 S2) = 0.)  Coefficients are drawn once per
SO(10) invariant (one per way to split the S between the chain and the traces): ranks are generic.
"""

import itertools
import pickle
import sys

import four_planes_best as best
import m26_labels as lab
import numpy as np

SLOTS = {"H": 10, "F": 16, "G": 16}


def load(path="/tmp/m26-vacuum/fields.pkl"):
    try:
        with open(path, "rb") as f:
            return pickle.load(f)
    except FileNotFoundError:
        alg, fs, _, inv = best.build()
        fields = lab.resolve(best.MODEL, alg, fs, best.names(fs))
        with open(path, "wb") as f:
            pickle.dump(fields, f)
        return fields


def vector(f):
    """(cycle, turn, H1, H2, H3, right labels (6), charges X, A, B in units of 1/36)."""
    r = []
    for x in f.right:
        n = [0, 0, 0]
        if x is not None:
            n[x[1]] = x[0]
        r += [n[0] - n[2], n[1] - n[2]]
    x = np.array(f.free)[[0, 8, 9]] * 36
    q = np.round(x).astype(int)
    assert abs(x - q).max() < 0.02
    return np.array([*f.g, *f.h, *r, *q])


def allowed(v):
    """Selection rules for the total vector of a term of the superpotential."""
    if v[0] % 3 or v[1] % 3 or v[11:].any():
        return False
    for p in range(3):
        h = v[2 + p]
        if h % 3 or h < 3 or (v[5 + 2 * p], v[6 + 2 * p]) not in lab.reachable(h // 3 - 1):
            return False
    return True


class Model:
    def __init__(self, fields=None):
        self.fields = fields or load()
        self.v = {f.name: vector(f) for f in self.fields}
        self.kind = {f.name: f.name[0] for f in self.fields}

    def terms(self, outer, vevs, top):
        """[monomial] of vevs (sorted tuples of names) with up to `top` fields that multiply the
        outer fields in W."""
        base = sum((self.v[x] for x in outer), np.zeros(14, int))
        need = -base[11:]
        out = []
        for n in range(top + 1):
            for m in itertools.combinations_with_replacement(vevs, n):
                if m:
                    t = self.table(vevs, n)[m]
                    if (t[11:] != need).any():
                        continue
                    if allowed(base + t):
                        out.append(m)
                elif allowed(base):
                    out.append(m)
        return out

    def table(self, vevs, n):
        key = tuple(vevs), n
        cache = self.__dict__.setdefault("_tab", {})
        if key not in cache:
            cache[key] = {
                m: sum(self.v[x] for x in m)
                for m in itertools.combinations_with_replacement(vevs, n)
            }
        return cache[key]


def adjoints(m):
    return sum(x == "S1" for x in m), sum(x[:2] == "S2" for x in m)


def show(z):
    return f"{len(z[0])}: " + " ".join("*".join(m) for m in z if len(m) == len(z[0])) if z else "-"


def main():
    model = Model()
    vevs = sys.argv[1].split(",")
    top = int(sys.argv[2])
    tens = [n for n in model.v if n[0] == "H"]
    print("W of the vevs alone and with one more singlet:")
    for x in [None] + [n for n in model.v if n[0] in "NS"]:
        t = model.terms([x] if x else [], vevs, top + 1)
        t = [
            m
            for m in t
            if adjoints(m + ((x,) if x else ()))[0] % 2 == 0
            and adjoints(m + ((x,) if x else ()))[1] % 2 == 0
        ]
        if t:
            print("  ", x, *["*".join(m) for m in t[:8]], len(t))
    for a, b in itertools.combinations_with_replacement(tens, 2):
        t = model.terms([a, b], vevs, top)
        if t:
            d = [m for m in t if adjoints(m)[1] % 2 == 0]
            c = [m for m in t if adjoints(m)[0] % 2 == 0]
            print(a, b, "| D", show(d), "| T", show(c))
    for a, b in itertools.product(
        [n for n in model.v if n[0] == "G"], [n for n in model.v if n[0] == "F"]
    ):
        t = model.terms([a, b], vevs, top)
        if t:
            q = [m for m in t if adjoints(m)[0] % 2 == 0]
            print(
                a,
                b,
                "| u",
                len(t[0]),
                "*".join(t[0]),
                "| Q",
                (len(q[0]), "*".join(q[0])) if q else "-",
            )


if __name__ == "__main__":
    main()
