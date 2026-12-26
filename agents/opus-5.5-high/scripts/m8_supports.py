# ruff: noqa: E501
"""28:666: every set of vevs that keeps an exact R-type symmetry (W with a non-trivial phase), D = 0 and only U(1)_Y, at any order.

Mode "triality": vevs neutral under the first kept baryon triality; the R symmetry is a character of the exact labels, W has phase 1/3.
Mode "mirror":   no triality; the R symmetry is F t with F the isometry (W has phase 1/2 up to thirds); pairs exchanged by F give two fields.
Tree over "field on / field off". A leaf is a maximal set S: all fields whose phase is trivial once S is on. Cuts, all necessary conditions:
  D = 0 for the Cartan charges with the Fayet-Iliopoulos term, using only fields still possible; rank one less than the number of charges;
  a colour tie (22 or 24) and the weak tie (38) can be on;
  masses: with the phases still open, a matching must exist that leaves no pair of Q, u, d, e or L without mass.
Every statement is by selection rules only: no coefficient enters.
Run: PYTHONPATH=<repo>/src:. python FILE triality|mirror OUT.json SECONDS [free]      free: no cut by masses
"""

import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from det192_filters_fields import KIND, bar
from det192_filters_masses import rank
from det192_filters_scan import dim
from m8_common import M8
from m8_isometry_mu import Extended, System
from scipy.optimize import linprog

NM = {v: k for k, v in KIND.items()}
TIES = ((22, 24), (38,))


class Labels:
    """Same interface as Extended, for characters of the labels only."""

    def __init__(self, m, on):
        self.w, self.cw = m.w.tolist(), Fr(0)
        g = m.g
        self.fields = [(g.type[i], m.x[i].tolist(), Fr(0), (i,)) for i in range(len(g.x)) if g.type[i] != NM["1"] or i in on]
        self.eaten = [(bar(t), (m.w - np.array([int(a) for a in k])).tolist(), Fr(0), ("eaten",)) for t, k in zip(g.et, g.ex, strict=True)]
        self.start = System().add([3] + [0] * 16, Fr(0)).add(self.w, Fr(1, 3))

    pair, same = Extended.pair, Extended.same


class Tree:
    def __init__(self, m, x, charge, trace, masses, seconds, z=None):
        self.z = z
        self.m, self.x, self.seconds, self.t0 = m, x, seconds, time.time()
        self.vev = [f for f in x.fields if f[0] == NM["1"]]
        self.q, self.t = np.array([charge(f) for f in self.vev], float), np.array(trace, float)
        self.need = len(self.t) - 1
        allf = x.fields + x.eaten
        self.by = {t: [f for f in allf if f[0] == t] for t in {f[0] for f in allf}}
        self.masses, self.st, self.leaves = masses, Counter(), {}
        an = [m.f.p[m.g.states[f[3][0]][0]] @ m.f.trace for f in self.vev]
        self.order = np.argsort(np.round(an, 3), kind="stable").tolist()

    def flat(self, on):
        """Fields that can be on in a D = 0 point using only `on`; [] when there is none."""
        n = len(on)
        if n == 0 or np.linalg.matrix_rank(self.q[on]) < self.need:
            return []
        z = linprog(np.r_[-np.ones(n), np.zeros(n), 0], A_eq=np.c_[self.q[on].T, self.q[on].T, self.t], b_eq=np.zeros(len(self.t)),
                    bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if z.status:
            return []
        s = [i for i, v in zip(on, z.x[:n] + z.x[n:2 * n], strict=True) if v > 1e-7]
        return s if np.linalg.matrix_rank(self.q[s]) >= self.need else []

    def chi(self, *fs):
        """Triality of the vevs' stabiliser: the sum of the fields has the triality of W (0)."""
        return self.z is None or sum(self.m.phases(self.z, np.array([f[1]]))[0] for f in fs) % 3 == 0

    def massless(self, s, cut=False, sure=False):
        """Pairs left without mass by type: fewest over the phases still open, or (sure) with couplings neutral under every
        element that the vevs keep. "mu": 0 when the H_u H_d pair can be massive too."""
        def ok(f, h):
            n = self.x.pair(s, f, h)
            return n is s if sure else n is not None and self.chi(f, h)
        out = {}
        for t, light in (("Q", 3), ("u", 3), ("d", 3), ("e", 3), ("L", 4)):
            a, b = self.by[NM[t]], self.by[bar(NM[t])]
            assert len(a) == len(b) + 3
            k = rank(np.array([[ok(f, h) for h in b] for f in a]))
            out[t] = len(a) - light - min(k, len(a) - light)
            if t == "L" and not cut:
                out["mu"] = min(1, len(b) - k)
            if cut and out[t]:
                return None
        return out

    def run(self):
        self.go(self.x.start, frozenset(), True)
        return self

    def go(self, s, off, fresh):
        self.st["nodes"] += 1
        if time.time() - self.t0 > self.seconds:
            self.st["out of time"] = 1
            return
        on, maybe = [], []
        for i, f in enumerate(self.vev):
            if i in off:
                continue
            n = s.add(f[1], -f[2])
            if n is None:
                off = off | {i}
            elif n is s:
                on.append(i)
            else:
                maybe.append(i)
        ok = set(self.flat(sorted(on + maybe)))
        if not ok:
            self.st["cut: D or rank"] += 1
            return
        if not all(any(self.vev[i][3][0] in t for i in ok) for t in TIES):
            self.st["cut: ties"] += 1
            return
        if fresh and self.masses and self.massless(s, True) is None:
            self.st["cut: masses"] += 1
            return
        maybe = [i for i in self.order if i in ok and i in set(maybe)]
        if not maybe:
            self.leaves.setdefault(tuple(sorted(on)), s)
            return
        i = maybe[0]
        self.go(s.add(self.vev[i][1], -self.vev[i][2]), off, True)
        self.go(s, off | {i}, False)

    def describe(self, k):
        """What the symmetry of a leaf allows, at any order. Phases are fixed by k up to hypercharge."""
        x, s = self.x, self.leaves[k]
        out = {"vevs": [list(self.vev[i][3]) for i in k], "can be on": [list(self.vev[i][3]) for i in self.flat(list(k))]}
        out["F equations"] = [list(f[3]) for f in self.vev if x.pair(s, f) is s]
        out["massless"], y = self.massless(s, sure=True), {}
        for n, a, b, h in (("up", "Q", "u", bar(NM["L"])), ("down", "Q", "d", NM["L"]), ("lepton", "L", "e", NM["L"])):
            fa, fb, fh = ([f for f in x.fields if f[0] == t] for t in (NM[a], NM[b], h))
            y[n] = min(3, rank(np.array([[any(x.pair(s, p, q, r) is s for r in fh) for q in fb] for p in fa])))
        out["yukawa rank"] = y
        o = [f for f in x.fields if f[0] == (1, 1, 0, 0)]
        out["octet pairs allowed"] = [[f[3][0], h[3][0]] for i, f in enumerate(o) for h in o[i:] if x.pair(s, f, h) is s]
        return out


def main(mode, path, seconds, masses):
    m = M8()
    if mode == "triality":
        x = Labels(m, set(m.neutral(m.kept[0])))
        tree = Tree(m, x, lambda f: m.x[f[3][0]][1:], m.trace, masses, seconds, m.kept[0])
    else:
        x = Extended(m, m.isometry())
        free = [j for j, d in enumerate(x.div) if d == 0]
        t = sum(np.array(f[1], float)[free] * dim(f[0]) for f in x.fields)
        tree = Tree(m, x, lambda f: np.array(f[1], float)[free], t, masses, seconds)
    tree.run()
    mx = [k for k in tree.leaves if not any(set(k) < set(q) for q in tree.leaves)]
    print(mode, "vev fields", len(tree.vev), dict(tree.st), "sets", len(tree.leaves), "maximal", len(mx), "sizes", dict(Counter(map(len, mx))), round(time.time() - tree.t0), "s", flush=True)
    rows = [tree.describe(k) for k in mx]
    rows.sort(key=lambda r: (sum(v for k, v in r["massless"].items() if k != "mu"), len(r["F equations"]) - len(r["vevs"])))
    for r in rows[:25]:
        print(len(r["vevs"]), "vevs", len(r["F equations"]), "F eq", r["massless"], r["yukawa rank"], "octets", r["octet pairs allowed"])
    json.dump(rows, open(path, "w"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:] != ["free"])
