# ruff: noqa: E501
"""Chiral fields with all momenta and the selection rules of Z6-I x Z3 on right lattice A2^3 (a2cubed-28).

Basis of a2cubed_check_engine.py: right rotations of order 3 are shifts, so the only twist left is the
involution N = (nu, swap a1 <-> a2 in planes 1 and 2). A massless field is then one of
  E  N-even sector: (|P> + phase |N P>)/sqrt 2, or |P> alone if N P = P, with P = (P_L, P_R);
  T  N-odd sector: twist field x exponential of the N-even momentum (d fixed-point copies, oscillators).
Rules for a monomial of n fields, all conservation laws of free bosons on the sphere:
  G  the N-even part of P_L adds up to 0 (15 charges);
  S  the sectors add up to 0 mod (6, 3);
  H  R = -r_B (sum of R = 1 for a field): sum R = (1, 1, 1) + m, m_i >= 0, sum m = n - 3;
  P  the N-even part of P_R adds up to 0 with m_i vectors of S_i, the roots in dbar X_i: three per plane,
     {a1, a2, -a1-a2} or their negatives, fixed by the phases of dbar X_i under theta and phi;
  N  without T fields the N-odd parts of (P_L, P_R) add up to 0 for some choice of images; a root of a
     picture change brings its own odd part.
Lengths and labels are in integers: P_L / 432 in block coordinates, P_R in twelfths, R in sixths.
"""

import itertools
import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import a2cubed_check_models as cm
import numpy as np
from a2cubed_check_engine import G18, U, ints
from a2cubed_check_left import A2, EPS

DATA = Path(__file__).resolve().parents[1] / "data"
NEEDED = {28: 0, 2: 1}  # my torsion label of a2cubed_check_fields.json


class Field:
    __slots__ = ("charge", "copy", "lab", "lev", "n", "odd", "pr", "r", "ro")


def build(row):
    return next(cm.models(DATA / "a2cubed_definitions.json", row, (0,), (NEEDED[row],), (0,)))


def states(m, helicity=-0.5):
    """[(sector, P_L, P_R, r, left level, weight)] of massless states with given helicity: weight is
    1/2 for a momentum that N moves (the mirror is listed too)."""
    lat, out = m.lat, []
    for g in G18:
        u, odd = m.shift(g), g[0] % 2
        rs = [x for x in m.right_states(g, 0.0) if abs(x[2][0] - helicity) < EPS]
        top = 2 - (lat.n / 8 if odd else 0)
        if not rs:
            continue
        pl = lat.projected(u[:22], top) if odd else lat.dual(u[:22], top)
        lev = (top - np.einsum("ni,ij,nj->n", pl, lat.gram, pl)) / 2
        f = 1 + odd
        ok = np.abs(f * lev - np.round(f * lev)) < 1e-5
        pl, lev = pl[ok], np.round(f * lev[ok]) / f
        keep = [2] if odd and m.nr else None
        groups = defaultdict(list)
        for i, x in enumerate(m.label(pl - u[:22], keep) if len(pl) else []):
            groups[x].append(i)
        fixed = np.abs(pl @ lat.nu - pl).max(1) < EPS if len(pl) else []
        for t, pr, r in rs:
            fr = np.abs(pr @ m.sig - pr).max() < EPS
            labels = [(t[2],)] if keep else [lb for lb, c in m.right["glue"].items() if t in c]
            for idx in (groups[lb] for lb in labels if lb in groups):
                p = np.hstack([pl[idx], np.tile(np.concatenate([pr, r]), (len(idx), 1))])
                lv, one = lev[idx], lev[idx] == 1
                n, r0 = lat.n, lat.r
                if odd:
                    w = m.d * np.where(lv == 0, 1, np.where(one, n * (n + 1) // 2 + r0, n))
                    w = {0: w, 1: w}
                else:
                    w = {0: np.where(one, 22, 1),
                         1: np.where(one, r0 - n, 1) * fixed[idx] * fr}
                tot = np.zeros(len(idx), complex)
                for h in G18:
                    ph = np.exp(2j * np.pi * (m.base(g, h, p, lv) + m.c[g, h])) / 18
                    tot += ph * w[h[0] % 2]
                for i, x, v in zip(idx, tot, lv, strict=True):
                    assert abs(x.imag) < 1e-6
                    if x.real > 1e-6:
                        out.append((g, pl[i], pr, r, float(v), round(x.real, 6)))
    return out


class Fields:
    def __init__(self, row=28, model=None, frame=None):
        if model is None:
            _, self.row, model, frame = build(row)
        self.m, self.fr, lat = model, frame, model.lat
        self.lat = lat
        seen, rows = {}, []
        for g, pl, pr, r, lv, x in states(model):
            mir, mr = pl @ lat.nu, pr @ model.sig
            key = min((tuple(ints(432 * a, 1e-3)), tuple(ints(12 * b, 1e-3)))
                      for a, b in ((pl, pr), (mir, mr)))
            key = (g, key, tuple(ints(6 * r)), lv)
            if key in seen:
                assert abs(x - 0.5) < 1e-6
                continue
            seen[key] = 1
            moved = np.abs(pl - mir).max() > EPS or np.abs(pr - mr).max() > EPS
            if g[0] % 2 == 0 and moved:
                assert abs(x - 0.5) < 1e-6
                x = 1
            for c in range(round(x)):
                f = Field()
                f.n, f.copy, f.lev = g, c, lv
                f.charge = tuple(ints(216 * (pl + mir), 1e-3).tolist())
                f.odd = tuple(ints(216 * (pl - mir), 1e-3).tolist())
                f.pr = ints(6 * (pr + mr), 1e-3)
                f.ro = ints(6 * (pr - mr), 1e-3)
                f.r = ints(-6 * r + np.array([-3, 3, 3, 3]))[1:]
                rows.append(f)
        self.f = [f for f in rows if f.r.sum() == 6 and f.r.min() >= 0]
        self.gaugini = len(rows) - len(self.f)
        self.labels()
        self.roots()

    # --------------------------------------------------------------- gauge labels
    def labels(self):
        """lab = weights (l1, l2, 2T, 6Y) under colour, weak, hypercharge; Q is (0, 1, 1, 1)."""
        self.sign = 1
        if self.fr is None:
            for x in self.f:
                x.lab = (0, 0, 0, 0)
            return
        a, b, w, f = self.fr
        q = np.array([x.charge for x in self.f]) / U
        ip = self.lat.ip
        y = f - (4 * a + 2 * b) / 3 - w
        l1, l2, t = (ints(2 * ip(q, x) / ip(x, x)) for x in (a, b, w))
        yy = ints(6 * ip(q, y))
        self.sign = 1 if ((l1 == 0) & (l2 == 1) & (t == 1) & (yy == 1)).sum() == 3 else -1
        if self.sign == -1:
            l1, l2, t, yy = l2, l1, t, -yy
        for x, *k in zip(self.f, l1, l2, t, yy, strict=True):
            x.lab = tuple(int(v) for v in k)

    def roots(self):
        """S_i in the coordinates of P_R: (even part, odd part), twelfths."""
        rt = np.array([[1, 0], [0, 1], [-1, -1]])
        self.s = []
        for i in range(3):
            good = []
            for sg in (1, -1):
                ok = True
                for g in range(2):
                    v = self.m.W[g][22:28][2 * i: 2 * i + 2]
                    ph = sg * rt @ A2 @ v
                    if g == 0 and self.m.sw[i]:  # the swap adds signs: compare theta^2
                        ph = 2 * ph
                        ph = ph + sg * rt @ A2 @ np.array([0.5, 0.5])
                    # dbar X_i transforms with e(-r_i) or e(r_i): convention fixed by `assert` below
                    x = ph + (2 if g == 0 and self.m.sw[i] else 1) * self.m.W[g][29 + i]
                    ok &= np.abs(x - np.round(x)).max() < 1e-6
                if ok:
                    good.append(sg)
            assert len(good) == 1, (i, good)
            z = np.zeros((3, 6))
            z[:, 2 * i: 2 * i + 2] = good[0] * rt
            zm = z @ self.m.sig
            self.s.append((ints(6 * (z + zm)), ints(6 * (z - zm))))

        @lru_cache(None)
        def reach(m, full):
            if not any(m):
                return frozenset({(0,) * 12})
            i = next(k for k in range(3) if m[k])
            low = reach(tuple(a - (k == i) for k, a in enumerate(m)), full)
            e, o = self.s[i]
            o = o if full else 0 * o
            step = np.unique(np.hstack([e, o]), axis=0).tolist()
            return frozenset(tuple(a + b for a, b in zip(x, y, strict=True))
                             for x in low for y in step)

        self.reach = reach

    # --------------------------------------------------------------- rules
    def allowed(self, idx, why=False):
        fs = [self.f[i] for i in idx]
        n = len(fs)
        if np.sum([f.charge for f in fs], 0).any():
            return "G" if why else False
        if sum(f.n[0] for f in fs) % 6 or sum(f.n[1] for f in fs) % 3:
            return "S" if why else False
        m = np.sum([f.r for f in fs], 0) - 6
        if (m % 6).any() or m.min() < 0 or m.sum() != 6 * (n - 3):
            return "H" if why else False
        m = tuple((m // 6).tolist())
        p = tuple((-np.sum([f.pr for f in fs], 0)).tolist())
        if (*p, *(0,) * 6) not in self.reach(m, False):
            return "P" if why else False
        if not any(f.n[0] % 2 for f in fs) and not self.odd_sum(fs, m, p):
            return "N" if why else False
        return "" if why else True

    def odd_sum(self, fs, m, p):
        """Some choice of images closes the N-odd momenta (left, and right with the roots of m)."""
        o = [(*f.odd, *f.ro) for f in fs if any(f.odd) or any(f.ro)]
        goal = {x[6:] for x in self.reach(m, True) if x[:6] == p}
        have = {(0,) * 28}
        for x in o:
            have = {tuple(a + s * b for a, b in zip(y, x, strict=True)) for y in have
                    for s in (1, -1)}
        return any(not any(y[:22]) and y[22:] in goal for y in have)


def check_export(fl, row=28):
    d = json.loads((DATA / "a2cubed_check_fields.json").read_text())[f"content {row}"]
    want = Counter()
    for x in d["fields"]:
        for c in x["components"]:
            want[tuple(x["sector"]), tuple(c), tuple(-v for v in x["6 r_B"][1:])] += 1
    have = Counter((f.n, f.charge, tuple(f.r.tolist())) for f in fl.f)
    return sum(((want - have) + (have - want)).values())


def cubic(fl):
    """All allowed cubic monomials (i <= j <= k)."""
    by = defaultdict(list)
    for i, x in enumerate(fl.f):
        by[x.charge].append(i)
    q = np.array([x.charge for x in fl.f])
    out = []
    for i, j in itertools.combinations_with_replacement(range(len(q)), 2):
        for k in by.get(tuple((-q[i] - q[j]).tolist()), ()):
            if k >= j and fl.allowed((i, j, k)):
                out.append((i, j, k))
    return out


if __name__ == "__main__":
    import sys

    row = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    fl = Fields(row)
    m = fl.m
    print("fixed-point copies d", m.d, "det of the N-even lattice", m.detG, "n, right", m.lat.n, m.nr)
    print("fields", len(fl.f), "gaugini", fl.gaugini, "difference with the export",
          check_export(fl, row), "family sign", fl.sign)
    print("levels", Counter((f.n[0] % 2, f.lev) for f in fl.f), "copies", Counter(f.copy for f in fl.f))
    print("without any charge", sum(not any(f.charge) for f in fl.f))
    g = fl.lat.gram
    def norm(f):
        return (round(float(np.array(f.odd) @ g @ np.array(f.odd)) / 432**2, 6),
                          round(float(f.ro @ m.gr @ f.ro) / 144, 6), f.n[0] % 2)
    print("odd norms (left, right, N-odd sector)", Counter(norm(f) for f in fl.f))
    print("S", [(a.tolist(), b.tolist()) for a, b in fl.s])
    c = cubic(fl)
    print("cubic", len(c), Counter(tuple(sorted(fl.f[i].lab for i in x)) for x in c).most_common(8))
