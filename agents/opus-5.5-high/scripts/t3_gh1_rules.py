# ruff: noqa: E501, E741
"""Which symmetry can forbid u d d in T3 when no extra u, d or e pair is left?  Whole numbers modulo 2 and 3 only (task t3-gh1, R8520-R8525).

Every field has a charge vector in a lattice of rank 26 (colour, weak projected out).  A symmetry that respects the space group = a homomorphism of that lattice to Z_2 or Z_3 that vanishes on the picture changes
R; its value on W may be non-zero (R symmetry).  Modulo 2 the value on W is always 0: every order-2 symmetry of T3 is an ordinary one.  Modulo 3 it can be 1.  A symmetry survives a set S of vevs iff it vanishes on S.
characters(p): all of them, restricted to the matter and to the seven neutrinos, modulo hypercharge (128 and 6561).
Group: a symmetry group given by such rows.  light(): what W leaves massless (class c pairs with w - c), then the three families after the K pairs (c with -c).  Allowed operators are those of class w.
Run: python FILE OUT.json [SETS.json]     SETS: list of stored sets [[field, ...], ...] of the type GH1
"""

import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model, hnf
from t3_proton_cubic import Cubic
from t3_screen_point import FB, FC

SIX = {"Q": 1, "u": -4, "d": 2, "e": 6, "L": -3, "H": 3, "D": -2, "ub": 4, "eb": -6, "n": 0}
PARTNER = {"Q": None, "u": "ub", "d": "D", "e": "eb", "L": "H"}
# neutral fields with a name: F_a Fc_i h_ai (a, i = 1, 2) and F_3 Fc_3 h_33; Fc_i Fc_j S_ij (i = 1, 2; j = 3, 4, 5); S_0 S_ij K_ij; mirrors
NAME = {250: "v1", 279: "v2", 396: "v3", 193: "v4", 75: "v5", 129: "vb1", 455: "vb2", 333: "A1", 422: "A2", 107: "B1", 205: "B2", 255: "C", 463: "K13", 404: "K23", 52: "K14", 187: "K24", 158: "K25", 143: "K15", 44: "N11", 88: "N22", 91: "N12", 15: "N21"}


def reduced(rows, p, first=()):
    """Reduced echelon form modulo p, columns FIRST before the others."""
    a, r = np.array(rows, np.int64) % p, 0
    for j in [*first, *(j for j in range(a.shape[1]) if j not in first)]:
        q = np.flatnonzero(a[r:, j])
        if not len(q):
            continue
        a[[r, q[0] + r]] = a[[q[0] + r, r]]
        a[r] = a[r] * pow(int(a[r, j]), -1, p) % p
        for z in np.flatnonzero(a[:, j]):
            if z != r:
                a[z] = (a[z] - a[z, j] * a[r]) % p
        r += 1
        if r == len(a):
            break
    return a[:r]


def nullspace(rows, p):
    a = reduced(rows, p)
    piv = [int(np.flatnonzero(x)[0]) for x in a]
    out = []
    for f in (j for j in range(a.shape[1]) if j not in piv):
        v = np.zeros(a.shape[1], np.int64)
        v[f] = 1
        v[piv] = -a[:, f] % p
        out.append(v)
    return np.array(out)


class Charges:
    def __init__(self):
        self.m = m = Model(km.DATA / "t3_vacuum_table.json.gz")
        self.c = c = Cubic(m)
        rs = [[int(6 * km.Fr(x)) for x in v] + [0] * 10 for v in m.d["colour and weak"]]
        vec = {i: [int(x) for x in km.project(m.v[i], m.lab[i], *rs)] for i in range(len(m.v)) if c.kind.get(i)}
        R, W = [[6 * z for z in r] for r in m.R], [6 * z for z in m.W]
        self.lat = hnf([*vec.values(), *R, W])
        self.co, self.R, self.W = {i: self.coord(x) for i, x in vec.items()}, [self.coord(r) for r in R], self.coord(W)
        self.heads = {k: sorted({c.head[i] for i in c.head if c.kind.get(i) == k}) for k in SIX if k != "n"}
        self.nu, self.nb = [x[3] for x in FC], [x[3] for x in FB]
        self.field = [i for k in ("Q", "u", "d", "e", "L", "H", "D", "ub", "eb") for i in self.heads[k]] + self.nu + self.nb
        self.at = {i: n for n, i in enumerate(self.field)}
        self.y = np.array([SIX[c.kind[i]] for i in self.field] + [0])
        self.rows = np.array([self.co[i] for i in self.field] + [self.W])

    def coord(self, v):
        o = []
        for p in self.lat:
            q = next(j for j, x in enumerate(p) if x)
            assert v[q] % p[q] == 0
            o.append(v[q] // p[q])
            v = [a - o[-1] * b for a, b in zip(v, p, strict=True)]
        assert not any(v)
        return o

    def characters(self, p, on=()):
        """Rows: values on the matter, the neutrinos and W; symmetries that vanish on ON; modulo hypercharge."""
        a = reduced(nullspace(self.R + [self.co[i] for i in on], p) @ self.rows.T, p)
        x = np.array(list(itertools.product(range(p), repeat=len(a)))) @ a % p
        y = self.y % p
        j = int(np.flatnonzero(y)[0])
        return np.unique((x - (x[:, j] * pow(int(y[j]), -1, p) % p)[:, None] * y) % p, axis=0)

    def index(self, on):
        """Order of the group of symmetries left by the vevs ON (hypercharge out)."""
        h = hnf(self.R + [self.co[i] for i in on])
        return len(h), int(np.prod([abs(next(x for x in p if x)) for p in h], dtype=object))


class Group:
    def __init__(self, ch, rows):
        """rows: [(p, values)]"""
        self.ch, self.mod = ch, np.array([p for p, _ in rows])
        x = np.array([x for _, x in rows])
        self.w = tuple((x[:, -1] % self.mod).tolist())
        self.cl = {i: tuple(r) for i, r in zip(ch.field, (x[:, :-1].T % self.mod).tolist(), strict=True)}
        self.zero = tuple(0 for _ in rows)
        self.on = [i for i in ch.nu if self.cl[i] == self.zero], [i for i in ch.nb if self.cl[i] == self.zero]

    def add(self, *a):
        return tuple(int(sum(x) % p) for x, p in zip(zip(*a, strict=True), self.mod, strict=True))

    def neg(self, a):
        return tuple(int(-x % p) for x, p in zip(a, self.mod, strict=True))

    def light(self):
        n = {k: Counter(self.cl[i] for i in self.ch.heads[k]) for k in SIX if k != "n"}
        if self.on[0] and self.on[1]:  # eaten by the gauge bosons of the broken Pati-Salam group: u and e with their conjugates
            for k, o, t in (("u", "ub", 0), ("e", "eb", 2)):
                r = self.add(self.cl[FC[0][t]], self.neg(self.cl[FC[0][3]]))
                n[k][r] -= 1
                n[o][self.neg(r)] -= 1
        l, f = {}, {}
        for k, o in PARTNER.items():
            b = n[o] if o else Counter()
            par = lambda c: self.add(self.w, self.neg(c))  # noqa: E731
            l[k] = +Counter({c: z - b.get(par(c), 0) for c, z in n[k].items()})
            x = Counter(l[k])
            if o:
                l[o] = +Counter({c: z - n[k].get(par(c), 0) for c, z in b.items()})
                x.subtract(Counter({self.neg(c): z for c, z in l[o].items()}))
            f[k] = +x if min(x.values(), default=0) >= 0 else None
        return l, f

    def report(self):
        """extra: pairs u, d, e, H that only K can join (None: some pair has no mass).  udd and, for every light H_u with its partner, the numbers of allowed Yukawas and lepton operators of the families."""
        l, f = self.light()
        if any(x is None for x in f.values()):
            return None
        up = lambda k: [c for c, n in f[k].items() for _ in range(n)]  # noqa: E731
        r = {"extra": [sum(l[k].values()) for k in ("ub", "D", "eb", "H")], "udd": sum(self.add(u, a, b) == self.w for u in f["u"] for a, b in {tuple(sorted(x)) for x in itertools.combinations(up("d"), 2)}), "higgs": []}
        r["uude"] = sum(self.add(a, b, x, y) == self.w for a, b in itertools.combinations(up("u"), 2) for x in up("d") for y in up("e"))
        for hu in l["H"]:
            hd = self.neg(hu)
            if hd in l["L"]:
                n = lambda a, b, h: sum(self.add(x, y, h) == self.w for x in f[a] for y in f[b])  # noqa: E731, B023
                r["higgs"].append({"top": n("Q", "u", hu), "bottom": n("Q", "d", hd), "tau": n("L", "e", hd), "QdL": sum(n("Q", "d", x) for x in f["L"])})
        return r


def patterns(ch):
    """Every Z3 R symmetry, alone and with one Z2, that keeps a neutrino and a mirror neutrino on, joins every extra pair and leaves top and bottom allowed.  {(symmetry, extra u d e pairs or not, udd, QdL): number}."""
    ok = lambda x: any(x[ch.at[i]] == 0 for i in ch.nu) and any(x[ch.at[i]] == 0 for i in ch.nb)  # noqa: E731
    three, two = [x for x in ch.characters(3) if x[-1] == 1 and ok(x)], [x for x in ch.characters(2) if ok(x) and x.any()]
    n, keep = Counter(), []
    for a in three:
        for b in [None, *two]:
            g = Group(ch, [(3, a)] + ([(2, b)] if b is not None else []))
            r = g.report() if g.on[0] and g.on[1] else None
            y = [h for h in r["higgs"] if h["top"] and h["bottom"]] if r else []
            if not y:
                if b is None:
                    break  # a finer symmetry only makes the masses harder
                continue
            k = ("Z3R" if b is None else "Z3R x Z2", "no extra u d e" if not any(r["extra"][:3]) else "extra u d e", "udd" if r["udd"] else "no udd", "QdL" if min(h["QdL"] for h in y) else "no QdL")
            n[k] += 1
            if k[1:3] == ("no extra u d e", "no udd"):
                keep.append((g, r))
    return n, keep


if __name__ == "__main__":
    ch = Charges()
    c2, c3 = ch.characters(2), ch.characters(3)
    out = {"symmetries of the matter": {"order 2": len(c2), "order 3": len(c3)}, "values on W": {"order 2": sorted(set(c2[:, -1].tolist())), "order 3": sorted(set(c3[:, -1].tolist()))}}
    n, keep = patterns(ch)
    out["patterns"] = {", ".join(k): v for k, v in sorted(n.items())}
    out["neutrinos on in the patterns without udd and without extra u d e"] = {str(k): v for k, v in Counter(len(g.on[0]) for g, _ in keep).items()}
    out["all neutral fields on"] = ch.index(ch.m.ne)
    if len(sys.argv) > 2:
        out["sets"] = []
        for S in json.loads(Path(sys.argv[2]).read_text()):
            x = [v for v in ch.characters(3, S) if v[-1] == 1]
            g = Group(ch, [(3, x[0])])
            u = lambda k: {str(c[0]): n for c, n in g.light()[1][k].items()}  # noqa: E731, B023
            out["sets"].append({"S": S, "named": [NAME[i] for i in NAME if i in S], "order 2": len(ch.characters(2, S)), "order 3 with W charged": len(x), "index": ch.index(S), "index after one vev less": sorted({ch.index([i for i in S if i != j]) for j in S}), "charges of the families": {k: u(k) for k in PARTNER}, "report": g.report()})
    print(json.dumps({k: v for k, v in out.items() if k != "sets"}, indent=1))
    for r in out.get("sets", []):
        print({k: v for k, v in r.items() if k != "S"})
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1, default=int))
