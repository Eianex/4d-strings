# ruff: noqa: E501
"""Content 51 of the A2^3 class: second code (task a2cubed-51-check). Fields, selection rules and term finder.

Input: data/a2cubed_51_check_fields.json only (labels, no rules). For n fields of the superpotential (N = theta^3):
  G  sum of the N-even left momenta is 0;     S  sectors add up to 0 mod (6, 3);
  H  m_i = sum r_i / 6 - 1 is an integer >= 0 (sum m = n - 3 follows: every chiral field has sum r = 6);
  P  minus the sum of the right momenta is a sum of m_i roots of plane i, all from the three roots in dbar X_i;
  N  if every sector is N-even the N-odd parts close for some choice of images, with the odd parts of those roots;
  I  hidden invariance. RULE_I = "exact" (default since task rule-i-audit, 25 December 2026): the monomial lies in an invariant of the
     whole hidden group, computed on full multiplets (hidden_exact.py). RULE_I = "shortcut": the old rule, kept ONLY to reproduce old
     tables: the hidden weights add up to 0 (inside G) and no single multiplet carries more than half of the spin. The shortcut is
     WRONG: it removes true invariants when one multiplet alone forms a singlet (bidoublet determinant, square of a triplet) or when
     copies of a multiplet charged under two factors are contracted antisymmetrically (reports local-b565-second, local-551d-second,
     rule-i-audit). RULE_I = "off": no hidden test beyond G. The environment variable RULE_I sets the default.
     Since 27 December 2026 (task old-checks): two legs with colour or weak isospin in ONE multiplet are tested with every non-abelian root, colour and weak
     isospin included: their contraction there fixes the symmetry of the hidden one. Before, both symmetries passed (SM_EXCHANGE=old gives that back).
"""

import itertools
import json
import os
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
RULE_I = os.environ.get("RULE_I", "exact")                             # "exact", "shortcut" (old, wrong) or "off"
U = 432
NAMES = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Qb", (1, 0, 0, -4): "u", (0, 1, 0, 4): "ub", (1, 0, 0, 2): "d", (0, 1, 0, -2): "db",
         (0, 0, 1, -3): "L", (0, 0, 1, 3): "H", (0, 0, 0, 6): "e", (0, 0, 0, -6): "eb", (0, 0, 2, 0): "W3",
         (2, 0, 0, -2): "six", (0, 2, 0, 2): "sixb", (1, 1, 0, 0): "octet", (0, 0, 0, 0): "1", (1, 0, 1, 5): "X", (0, 1, 1, -5): "Xb"}


class Content:
    def __init__(self, path=DATA / "a2cubed_51_check_fields.json"):
        d = self.d = json.loads(Path(path).read_text())
        f = d["fields"]
        self.q, self.odd, self.pr, self.ro, self.r, self.n = (np.array([x[k] for x in f], dtype=np.int64)
                                                              for k in ("charge", "odd", "pr", "ro", "r", "n"))
        self.id = [(x["m"], x["h"]) for x in f]
        self.g = np.array(d["gram"], dtype=np.int64)
        a, b, w = np.array(d["sm roots a, b, w"], dtype=np.int64)
        self.roots = np.array(d["roots"], dtype=np.int64)
        y = np.array(d["6Y functional (6 q gram y / 432)"])          # the vector y itself, floats with small denominator
        self.y36 = np.round(36 * y).astype(np.int64)
        assert np.abs(self.y36 - 36 * y).max() < 1e-5
        lam = np.array([self.dynkin(x) for x in (a, b, w)]).T
        y6 = 6 * (self.q @ self.g @ self.y36)
        assert not (y6 % (36 * U)).any()
        y6 //= 36 * U
        qrow = ((lam[:, 0] == 0) & (lam[:, 1] == 1) & (lam[:, 2] == 1) & (y6 == 1)).sum()
        self.flip = bool(qrow < 3)                                   # the list has the conjugate of the Standard Model
        self.sm = np.c_[lam[:, 1], lam[:, 0], lam[:, 2], -y6] if self.flip else np.c_[lam, y6]
        self.a, self.b, self.wk = (b, a, w) if self.flip else (a, b, w)
        hid = [r for r in self.roots if not np.abs(self.roots_ip(r, (a, b, w))).any()]
        self.hroots = [r for r in hid if tuple(r) > tuple(-r)]
        self.hw = np.array([self.dynkin(r) for r in self.hroots]).reshape(-1, len(f)).T
        self.mult = defaultdict(list)                                # (id, hidden comp) -> all colour and weak components
        for i, k in enumerate(self.id):
            self.mult[k].append(i)
        self.top, self.name = {}, {}
        self.by = defaultdict(list)
        for k, v in self.mult.items():
            t = max(v, key=lambda i: (self.sm[i, 0] + self.sm[i, 1] + self.sm[i, 2], self.sm[i, 0]))
            t = next(i for i in v if self.sm[i, :3].min() >= 0 and self.sm[i, :3].sum() == self.sm[t, :3].sum())
            self.top[k] = t
            self.name[k] = NAMES.get(tuple(int(x) for x in self.sm[t]), "?")
            self.by[self.name[k]].append(k)
        self.neutral = {k: self.top[k] for k in self.by["1"]}
        rng = np.random.default_rng(51)
        self.h = rng.integers(-(2**62), 2**62, 22)
        with np.errstate(over="ignore"):
            self.hq = self.q @ self.h
        self.steps = [[(tuple(e), tuple(o)) for e, o in zip(*p, strict=True)]
                      for p in d["right roots of dbar X (even; odd), twelfths"]]

    def roots_ip(self, r, others):
        return np.array([r @ self.g @ x for x in others])

    def dynkin(self, a):
        x = 2 * (self.q @ self.g @ a)
        nn = a @ self.g @ a
        assert not (x % nn).any()
        return x // nn

    @lru_cache(None)  # noqa: B019
    def reach(self, m):
        """All (even, odd) sums of m_i roots of plane i."""
        if not any(m):
            return frozenset({((0,) * 6, (0,) * 6)})
        i = next(k for k in range(3) if m[k])
        low = self.reach(tuple(a - (k == i) for k, a in enumerate(m)))
        return frozenset((tuple(a + b for a, b in zip(x, e, strict=True)), tuple(a + s * b for a, b in zip(y, o, strict=True)))
                         for x, y in low for e, o in self.steps[i] for s in (1,))

    def allowed(self, idx, why=False):
        idx = list(idx)
        if self.q[idx].sum(0).any():
            return "G" if why else False
        if self.n[idx, 0].sum() % 6 or self.n[idx, 1].sum() % 3:
            return "S" if why else False
        m = self.r[idx].sum(0) - 6
        if (m % 6).any() or m.min() < 0:
            return "H" if why else False
        m = tuple(int(x) for x in m // 6)
        assert sum(m) == len(idx) - 3
        p = tuple(int(-x) for x in self.pr[idx].sum(0))
        goal = {o for e, o in self.reach(m) if e == p}
        if not goal:
            return "P" if why else False
        if not (self.n[idx, 0] % 2).any():
            have = {(0,) * 28}
            for i in idx:
                o = (*self.odd[i].tolist(), *self.ro[i].tolist())
                if any(o):
                    have = {tuple(x + s * y for x, y in zip(z, o, strict=True)) for z in have for s in (1, -1)}
            if not any(not any(z[:22]) and z[22:] in goal for z in have):
                return "N" if why else False
        if RULE_I == "exact":
            if not self.hidden().inside(idx) or (self.shared(idx) and not self.whole(idx)):
                return "I" if why else False
        elif RULE_I == "shortcut" and self.shortcut(idx):
            return "I" if why else False
        else:
            assert RULE_I in ("exact", "shortcut", "off"), RULE_I
        return "" if why else True

    def shared(self, idx):
        """Two legs charged under colour or weak isospin in one multiplet."""
        m = [self.id[i][0] for i in idx if any(self.sm[i][:3])]
        return len(set(m)) < len(m) and os.environ.get("SM_EXCHANGE") != "old"

    def whole(self, idx):
        """The monomial lies in an invariant of the whole non-abelian group; not decided (a colour octet with the two neutral states) counts as allowed."""
        if getattr(self, "_whole", None) is None:
            import hidden_exact

            self._whole = hidden_exact.Group(self, "all")
        return self._whole.inside(idx) is not False

    def hidden(self):
        if getattr(self, "_hidden", None) is None:
            import hidden_exact

            self._hidden = hidden_exact.Group(self, "hidden")
        return self._hidden

    def shortcut(self, idx):
        """The old rule I (wrong, see the header): True if it would remove the term."""
        for c in range(self.hw.shape[1]):
            spin = defaultdict(int)
            for i in idx:
                spin[self.id[i][0]] += abs(int(self.hw[i, c]))
            if 2 * max(spin.values()) > sum(spin.values()) and self.symmetric(idx):
                return True
        return False

    def symmetric(self, idx):
        """True if repeated multiplets are the same Standard Model component (then their spins add up)."""
        seen = {}
        for i in idx:
            m = self.id[i][0]
            if m in seen and tuple(self.sm[seen[m]]) != tuple(self.sm[i]):
                return False
            seen[m] = i
        return True

    def comp(self, k, a=0, b=0, t=0):
        """Component of multiplet k with the given Standard Model weights."""
        return next(i for i in self.mult[k] if tuple(self.sm[i, :3]) == (a, b, t))


class Finder:
    """All terms with k vevs that complete given fields: hash join on the charge."""

    def __init__(self, c, ids, half=3):
        self.c, self.ids = c, np.array(sorted(ids))
        self.lev = [(np.zeros(1, np.int64), np.zeros((1, 0), int))]
        with np.errstate(over="ignore"):
            for k in range(1, half + 1):
                t = np.array(list(itertools.combinations_with_replacement(range(len(self.ids)), k)), dtype=np.int16)
                s = np.zeros(len(t), np.int64)
                for j in range(k):
                    s += c.hq[self.ids][t[:, j]]
                o = np.argsort(s, kind="stable")
                self.lev.append((s[o], t[o]))

    def terms(self, extra, k, first=False):
        a, b = k // 2, k - k // 2
        with np.errstate(over="ignore"):
            want = -(self.c.hq[list(extra)].sum() + self.lev[a][0])
        hb, tb = self.lev[b]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        out, seen = [], set()
        for i in np.flatnonzero(hi > lo):
            x = self.ids[self.lev[a][1][i]].tolist()
            for j in range(lo[i], hi[i]):
                t = tuple(sorted(x + self.ids[tb[j]].tolist()))
                if t in seen:
                    continue
                seen.add(t)
                if self.c.allowed((*extra, *t)):
                    out.append(t)
                    if first:
                        return out
        return sorted(out)


# one component choice of each invariant; colour weights of (0,1): (0,1), (1,-1), (-1,0)
OPS = {
    "Q u H": (("Q", (0, 1, 1)), ("u", (0, -1, 0)), ("H", (0, 0, -1))),
    "Q d L": (("Q", (0, 1, 1)), ("d", (0, -1, 0)), ("L", (0, 0, -1))),
    "L L e": (("L", (0, 0, 1)), ("L", (0, 0, -1)), ("e", (0, 0, 0))),
    "H L": (("H", (0, 0, 1)), ("L", (0, 0, -1))),
    "db d": (("db", (0, 1, 0)), ("d", (0, -1, 0))),
    "ub u": (("ub", (0, 1, 0)), ("u", (0, -1, 0))),
    "Qb Q": (("Qb", (0, -1, -1)), ("Q", (0, 1, 1))),
    "eb e": (("eb", (0, 0, 0)), ("e", (0, 0, 0))),
    "W3 W3": (("W3", (0, 0, 2)), ("W3", (0, 0, -2))),
    "octet octet": (("octet", (1, 1, 0)), ("octet", (-1, -1, 0))),
    "Xb X": (("Xb", (-1, 0, -1)), ("X", (1, 0, 1))),
    "sixb six": (("sixb", (-2, 0, 0)), ("six", (2, 0, 0))),
}


def legs(c, op):
    return [[(k, c.comp(k, *w)) for k in c.by[r]] for r, w in OPS[op]]


if __name__ == "__main__":
    c = Content()
    print("flip", c.flip, {k: len(v) for k, v in c.by.items()}, "hidden roots", len(c.hroots))
    print("fields with hidden spin and Standard Model charge", sorted({(c.name[k], k[0]) for k, i in c.top.items()
                                                                       if c.hw[i].any() and c.name[k] != "1"}))
    print("right roots", c.steps)
