# ruff: noqa: E501, E741
r"""Products of ANY degree at one point of m15_flavour.py: is some product that is not listed as large as the largest listed one of its entry?  They are added to the table and the programme is repeated (task m15-flavour).

Whole numbers: largest product at the sizes l among all that the charges, sectors and right-moving momenta allow (up to 40 of each vev).  The half turn and the hidden invariants are checked afterwards; a product that they forbid
is excluded with its multiples and the search goes on.
Run: python FILE LABELS.pkl TERMS.pkl POINT.pkl OUT.pkl NAMES|fit|all ROUNDS [TABLES.pkl|'' F,mass,..]
"""

import pickle
import sys
import time

import m15_flavour as mf
import m15_window as mw
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

NEAR = float(np.log(3))


class Deep:
    def __init__(self, labels, d):
        self.p, self.d, self.out, self.stop = mw.zero51(labels, 4, 1), d, {}, 0
        m, on = self.p.ct.m, self.p.t.on
        self.m, self.n, self.at = m, d.n, self.p.t.c.name.index
        mod = np.array(m.mod)
        self.k = np.flatnonzero(mod > 0)
        a = np.zeros((len(mod) + 3, self.n + len(self.k)))
        a[: len(mod), : self.n] = np.array(m.x[on]).T
        a[self.k, self.n + np.arange(len(self.k))] = mod[self.k]
        a[len(mod) :, : self.n] = m.c.r[on].T
        self.a, self.memo = a, {}

    def bare(self, f, l, cuts):
        """Largest product that goes with the fields F and is no multiple of one of CUTS: exponents or None."""
        m, n, k, nb, most = self.m, self.n, len(self.k), len(cuts), 40
        r, top = (m.t - m.x[f].sum(0)).astype(float), -6 - m.c.r[f].sum(0)
        w = n + k
        rows, lo, hi = [sp.csr_matrix(np.c_[self.a, np.zeros((len(self.a), nb * n))])], [np.r_[r, np.full(3, -np.inf)]], [np.r_[r, top]]
        for q, cut in enumerate(cuts):
            ix = np.flatnonzero(cut)
            b = np.zeros((len(ix) + 1, w + nb * n))
            b[np.arange(len(ix)), ix] = 1
            b[np.arange(len(ix)), w + q * n + ix] = most + 1
            b[-1, w + q * n + ix] = 1
            rows.append(sp.csr_matrix(b))
            lo.append(np.r_[np.full(len(ix), -np.inf), 1])
            hi.append(np.r_[np.array(cut)[ix] + most, np.inf])
        c = -np.minimum(l + mf.GD, -1e-3)
        s = milp(np.r_[c, np.zeros(k + nb * n)], constraints=LinearConstraint(sp.vstack(rows), np.concatenate(lo), np.concatenate(hi)), integrality=np.ones(w + nb * n),
                 bounds=Bounds(np.r_[np.zeros(n), np.full(k, -1e4), np.zeros(nb * n)], np.r_[np.full(n, most), np.full(k, 1e4), np.ones(nb * n)]), options={"time_limit": 4})
        if s.x is None:
            self.stop += s.status != 2
            return None
        return np.round(s.x[:n]).astype(int)

    def largest(self, tag, l, near):
        """New products of the entry within NEAR of the largest listed one."""
        d, new = self.d, []
        f = [self.at(x) for x in d.fields[tag]]
        e = d.e[tag]
        top = float((e @ l + d.c[tag]).max()) if len(e) else -60.0
        if tag[0] == "F" and top < mf.TINY + 1:
            top, near = mf.TINY, 0.0
        bad = self.out.setdefault(tag, [])
        for _ in range(12):
            x = self.bare(f, l, [*bad, *new])
            if x is None:
                return new
            v = float(x @ l) + float(mf.law(x.sum() + mf.SHIFT[tag[0]] + 3))
            if v < top - near or any((o <= x).all() for o in e):            # listed, or a multiple of a listed one, or small
                return new
            g = [*f, *(self.p.t.on[a] for a in np.repeat(np.arange(self.n), x))]
            if self.p.t.ok(g):
                new.append(x)
            else:
                bad.append(x)
        self.stop += 1
        return new

    def every(self, l, near=NEAR, kinds=("F", "mass", "Y", "T", "LNH", "LLHH", "NN")):
        k, t0 = {}, time.time()
        for tag in self.d.e:
            if tag[0] in kinds:
                new = self.largest(tag, l, near)
                if new:
                    self.d.add(tag, np.array(new, float))
                    k[tag[0]] = k.get(tag[0], 0) + len(new)
                    print(tag, [" ".join(self.d.names[i] for i in np.repeat(np.arange(self.n), x)) for x in new][:3], round(float(max(x @ l for x in new)), 1), f"{time.time() - t0:.0f} s", flush=True)
        print("added", k, "stopped", self.stop, f"{time.time() - t0:.0f} s", flush=True)
        return k


def main(labels, terms, point, out, names, rounds, tables="", only=""):
    d, l = mf.Data(terms), pickle.load(open(point, "rb"))[1]
    names = {"all": mf.ALL, "fit": mf.FIT}.get(names) or names.split(",")
    D = Deep(labels, d)
    kinds = ("F", "mass", "Y", "T", "LNH", "LLHH", "NN") if "nu" in names else ("F", "mass", "Y", "T")
    kinds = tuple(only.split(",")) if only else kinds
    for _ in range(int(rounds)):
        new = D.every(l, kinds=kinds)
        b = mf.descend(d, l, names, steps=1, radius=0.01)
        print("same point with the new products:", round(b[0], 3), {k: round(v, 2) for k, v in b[2].items() if v > 1e-3}, flush=True)
        if not new:
            break
        b = mf.descend(d, l, names, steps=30, radius=0.7)
        print("moved:", round(b[0], 3), {k: round(v, 2) for k, v in b[2].items() if v > 1e-3}, flush=True)
        l = b[1]
        pickle.dump(b, open(out, "wb"))
        if tables:
            pickle.dump({"e": d.e, "c": d.c}, open(tables, "wb"))
    pickle.dump(b, open(out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
