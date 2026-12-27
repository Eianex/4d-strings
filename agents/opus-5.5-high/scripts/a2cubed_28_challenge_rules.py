# ruff: noqa: E501
"""Own selection rules, characters and orders for content 28 of the A2^3 class (task a2cubed-28-challenge).

Written without the code of a2cubed_orders.py or a2cubed_symmetries.py. Input: data/a2cubed_28_momenta.json, the 263
chiral components with N-even charge, N-odd part, right momentum (twelfths), H-momentum R = -6 r_B and sector.
Rules for n fields of W (N = the involution theta^3):
  G  sum of the N-even charges is 0;                S  sectors add up to 0 mod (6, 3);
  H  m_i = sum R_i / 6 - 1 is an integer >= 0. Each chiral field has sum R = 1, so sum m = n - 3 by itself;
  P  the right momentum is minus a sum of m_i roots of plane i, all of one Z3 orbit {a1, a2, -a1 - a2};
  N  if every sector is N-even, the N-odd momenta close for some choice of images;
  I  an invariant of the hidden SU(2): no singlet-of-the-Standard-Model doublet appears more often than all the
     other doublets together (coloured or weak repeats are antisymmetric already and are left alone).
"""

import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
SMROLE = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 1, 0, -2): "D", (0, 0, 1, -3): "L",
          (0, 0, 1, 3): "H", (0, 0, 0, 6): "e", (0, 0, 0, -6): "E", (0, 0, 2, 0): "W3", (2, 0, 0, -2): "six",
          (0, 2, 0, 2): "sixb"}


class Spectrum:
    def __init__(self):
        d = json.loads((DATA / "a2cubed_28_momenta.json").read_text())
        f = d["fields"]
        col = lambda k: np.array([x[k] for x in f], dtype=np.int64)  # noqa: E731
        self.q, self.odd, self.pr, self.ro, self.r, self.n, self.lab = map(
            col, ("charge", "odd", "pr", "ro", "r", "n", "lab"))
        c = json.loads((DATA / "a2cubed_check_fields.json").read_text())["content 28"]
        self.roots = np.array(c["simple roots (over 432): a, b (colour), w (weak), hidden A1"], dtype=np.int64)
        self.y = np.array([int(x) for x in c["Y (over 432)"]])
        # Cartan matrix of the blocks 22222222222: A2 repeated; the metric of the note, x.y = x g y / 432^2
        self.g = np.kron(np.eye(11, dtype=np.int64), np.array([[2, -1], [-1, 2]]))
        self.multiplets()
        rng = np.random.default_rng(28)
        self.h = rng.integers(-(2**62), 2**62, 22)
        with np.errstate(over="ignore"):
            self.hq = self.q @ self.h

    def multiplets(self):
        """Group components by root strings; role from the highest weight."""
        w = []                                                   # Dynkin labels under the four simple roots
        for a in self.roots:
            nn = a @ self.g @ a
            x = 2 * (self.q @ self.g @ a)
            assert not (x % nn).any()
            w.append(x // nn)
        self.w = np.array(w).T
        # what is left after projecting on the Standard Model roots (exact, common denominator 3)
        a, b, t, h = self.roots
        l1, l2, l3, l4 = self.w.T
        smp = np.outer(2 * l1 + l2, a) + np.outer(l1 + 2 * l2, b)
        self.res = 6 * self.q - 2 * smp - 3 * np.outer(l3, t)                     # hidden weight still inside
        self.abel = self.res - 3 * np.outer(l4, h)
        key = defaultdict(list)
        for i in range(len(self.q)):
            key[(*self.abel[i], *self.n[i], *self.r[i], *self.pr[i])].append(i)
        self.mult, self.fields = np.zeros(len(self.q), int), []
        for v in key.values():
            tops = [i for i in v if self.w[i].min() >= 0]
            top = max(tops, key=lambda i: self.w[i].sum())
            dim = self.dim(self.w[top])
            copies = len(v) // dim
            assert len(v) == copies * dim
            by = defaultdict(list)
            for i in v:
                by[tuple(self.w[i])].append(i)
            for c in range(copies):
                m = len(self.fields)
                comp = {}
                for k, z in by.items():
                    share = len(z) // copies
                    comp[k] = z[c * share]
                    for i in z[c * share: (c + 1) * share]:
                        self.mult[i] = m
                lab = (*[int(x) for x in self.w[top][:3]], self.y6(top))
                self.fields.append({"comp": comp, "top": self.w[top], "role": SMROLE.get(lab, "1"), "lab": lab,
                                    "hid": int(self.w[top][3]), "rep": top})
        self.role = defaultdict(list)
        for m, x in enumerate(self.fields):
            self.role[x["role"]].append(m)

    def y6(self, i):
        x = 6 * (self.q[i] @ self.g @ self.y)
        assert x % 432**2 == 0
        return int(x // 432**2)

    @staticmethod
    def dim(w):
        a, b, t, h = (int(x) for x in w)
        return (a + 1) * (b + 1) * (a + b + 2) // 2 * (t + 1) * (h + 1)

    def comp(self, m, a=0, b=0, t=0, h=0):
        return self.fields[m]["comp"][a, b, t, h]

    # ---------------------------------------------------------------- the rules
    def allowed(self, idx):
        idx = list(idx)
        if self.q[idx].sum(0).any() or self.n[idx, 0].sum() % 6 or self.n[idx, 1].sum() % 3:
            return False
        m = self.r[idx].sum(0) - 6
        if (m % 6).any() or m.min() < 0:
            return False
        m = m // 6
        assert m.sum() == len(idx) - 3
        v = -self.pr[idx].sum(0)
        c = []
        for i in (0, 1):
            x, y = v[2 * i: 2 * i + 2]
            z = x + 6 * m[i]
            if x != y or z % 18 or not 0 <= z // 18 <= m[i]:
                return False
            c.append(int(m[i] - z // 18))                               # roots with an odd part
        x, y = v[4:]
        if x % 12 or y % 12 or (m[2] - (x + y) // 12) % 3:
            return False
        n3 = (m[2] - (x + y) // 12) // 3
        if min(n3, n3 + x // 12, n3 + y // 12) < 0:
            return False
        if not (self.n[idx, 0] % 2).any() and not self.images(idx, c):
            return False
        k, total = defaultdict(int), 0
        for i in idx:
            x = self.fields[self.mult[i]]
            total += x["hid"]
            k[self.mult[i]] += x["hid"] * (x["role"] == "1")
        return 2 * max(k.values()) <= total

    def images(self, idx, c):
        goal = {(6 * a, -6 * a, 6 * b, -6 * b, 0, 0) for a in range(-c[0], c[0] + 1, 2)
                for b in range(-c[1], c[1] + 1, 2)}
        have = {(0,) * 28}
        for i in idx:
            o = (*self.odd[i], *self.ro[i])
            if any(o):
                have = {tuple(int(a + s * b) for a, b in zip(x, o, strict=True)) for x in have for s in (1, -1)}
        return any(not any(x[:22]) and x[22:] in goal for x in have)


class Finder:
    """Monomials of k neutral components that complete given fields: hash join on the charge, then `allowed`."""

    def __init__(self, sp, ids, half=2):
        self.sp, self.ids = sp, np.array(sorted(ids))
        self.lev = [(np.zeros(1, np.int64), np.zeros((1, 0), int))]
        with np.errstate(over="ignore"):
            for k in range(1, half + 1):
                t = np.array(list(itertools.combinations_with_replacement(range(len(self.ids)), k)))
                self.lev.append((sp.hq[self.ids][t].sum(1), t))
        self.sorted = [(x[np.argsort(x, kind="stable")], np.argsort(x, kind="stable")) for x, _ in self.lev]

    def terms(self, extra, k, first=False):
        sp, a = self.sp, k // 2
        b = k - a
        with np.errstate(over="ignore"):
            want = -(sp.hq[list(extra)].sum() + self.lev[a][0])
        hb, ob = self.sorted[b]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        out = set()
        for i in np.flatnonzero(hi > lo):
            for j in ob[lo[i]: hi[i]]:
                t = tuple(sorted((*self.ids[self.lev[a][1][i]].tolist(), *self.ids[self.lev[b][1][j]].tolist())))
                if t not in out and sp.allowed((*extra, *t)):
                    if first:
                        return [t]
                    out.add(t)
        return sorted(out)

    def order(self, extra, kmax):
        for k in range(max(0, 3 - len(extra)), kmax + 1):
            t = self.terms(extra, k, True)
            if t:
                return k, t[0]
        return None


def neutral(sp):
    """Components of Standard Model singlets (the hidden doublets give two each)."""
    return [i for m in sp.role["1"] for i in sp.fields[m]["comp"].values()]


OPS = {  # components (a, b, t) of one monomial of the invariant; colour weights add up to 0
    "Q u H": (("Q", (0, 1, 1)), ("u", (0, -1, 0)), ("H", (0, 0, -1))),
    "Q d L": (("Q", (0, 1, 1)), ("d", (0, -1, 0)), ("L", (0, 0, -1))),
    "L L e": (("L", (0, 0, 1)), ("L", (0, 0, -1)), ("e", (0, 0, 0))),
    "L H": (("L", (0, 0, 1)), ("H", (0, 0, -1))),
    "D d": (("D", (0, 1, 0)), ("d", (0, -1, 0))),
    "E e": (("E", (0, 0, 0)), ("e", (0, 0, 0))),
    "six": (("six", (2, 0, 0)), ("sixb", (-2, 0, 0))),
    "W3": (("W3", (0, 0, 2)), ("W3", (0, 0, -2))),
    "u d d": (("u", (1, 0, 0)), ("d", (-1, 1, 0)), ("d", (0, -1, 0))),
    "Q Q Q L": (("Q", (0, 1, 1)), ("Q", (1, -1, 1)), ("Q", (-1, 0, -1)), ("L", (0, 0, -1))),
    "Q Q D": (("Q", (0, 1, 1)), ("Q", (1, -1, -1)), ("D", (-1, 0, 0))),
    "u u d e": (("u", (1, 0, 0)), ("u", (-1, 1, 0)), ("d", (0, -1, 0)), ("e", (0, 0, 0))),
}


def rows(sp, op):
    """For each leg the list of (multiplet, component index); hidden doublets give both components."""
    return [[(m, i) for m in sp.role[r] for k, i in sp.fields[m]["comp"].items() if k[:3] == w] for r, w in OPS[op]]


if __name__ == "__main__":
    s = Spectrum()
    print({k: len(v) for k, v in s.role.items()}, "neutral components", len(neutral(s)))
