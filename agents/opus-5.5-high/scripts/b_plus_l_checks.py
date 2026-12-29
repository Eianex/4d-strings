# ruff: noqa: E501
r"""Two cheap tests of m33-base (top, pairs of charge 1/2) and the term u d d L Hu, for the strings with a U(1) like B + L  (task b-plus-l, step 3)

top: is there D = 0 with X exact, no cubic F term alone, and one up-type Higgs with a cubic top left without ANY cubic mass?  Sufficient for a cubic top; "no" is only a warning (a mixture could still be light).
half: pairs (1,1)_1/2: n1 of them can have a one-value mass with every allowed value on (matching); the others get two values at best; size 0.56 per value, unit 1e17 GeV, those chiral under X at v = 1e12 GeV, those without any mass at m_S.  Against it, the least mean mass the forces ask with every other pair free.
uddLHu: X-charge over all odd copies; 0 = X does not guard it.
Run: python FILE OUT.json SEARCH.json
"""
import itertools
import json
import sys

import numpy as np
from asym_planes2_forces import shifts
from b_plus_l_colour import Setting
from b_plus_l_search import r3
from m32_forces import bare, top
from scipy.optimize import linear_sum_assignment, linprog
from sixth_susy_engine import cubics
from sixth_susy_parity import pairs


class Checks(Setting):
    def __init__(self, r, h):
        super().__init__(r, h)
        M = self.M
        self.T = {tuple(sorted(int(i) for i in t)) for t in cubics(M.ch)}
        self.col = np.round(M.P @ M.c.T).astype(int)
        self.t3, self.y6 = np.round(M.P @ M.w[0]).astype(int), 6 * M.P @ M.Y

    def is_(self, i, col, y, weak):
        return tuple(self.col[i]) in col and abs(self.y6[i] - y) < .02 and bool(self.t3[i]) == weak

    def top(self):
        tri, one, s, tops, mass = [(1, 0), (-1, 1), (0, -1)], [(0, 0)], set(self.on), set(), {}
        anti = [(-a, -b) for a, b in tri]
        for t in self.T:
            for i, j, k in itertools.permutations(t):
                if self.is_(k, one, 3, True) and not self.odd[k]:
                    if any(self.is_(i, c, 1, True) and self.is_(j, b, -4, False) for c, b in ((tri, anti), (anti, tri))) and self.odd[i] and self.odd[j]:
                        tops.add(k)
                    if self.is_(i, one, -3, True) and not self.odd[i] and j in s:
                        mass.setdefault(k, set()).add(j)
        res = {k: self.solve(off=mass.get(k, ()))[1] for k in sorted(tops)}
        return {"up Higgs components with a cubic top": len(tops), "stay light": sum(v == "ok" for v in res.values()), "time": sum(v == "time" for v in res.values())}

    def half(self):
        s, one = set(self.on), [(0, 0)]
        A = [i for i in range(len(self.odd)) if self.is_(i, one, 3, False)]
        B = [i for i in range(len(self.odd)) if self.is_(i, one, -3, False)]
        L = np.zeros((len(A), len(B)))
        for t in self.T:
            for i, j, k in itertools.permutations(t):
                if i in A and j in B and k in s and self.odd[i] == self.odd[j]:
                    L[A.index(i), B.index(j)] = 1
        n1 = int(L[linear_sum_assignment(-L)].sum())
        n = min(len(A), len(B))
        chi = int(self.h["massless while X is exact"].get("(1,1) 3", [0])[0])
        gone = int(sum(m for a, b, m in self.h["never massive"] if (a, b) == ("(1,1)", 3.)))
        rest = max(n - n1 - max(chi, gone), 0)
        out = {"pairs": n, "with a one-value mass": n1, "chiral under X": chi, "without mass": gone}
        for ms in (1e9, 1e10):
            logs = n1 * np.log(5.6e16) + rest * np.log(3.1e16) + max(chi - gone, 0) * np.log(1e12) + gone * np.log(ms)
            out[f"{ms:.0e}"] = {"at most (GeV)": float(f"{np.exp(logs / (n1 + rest + max(chi, gone))):.2g}"), "asked (GeV)": self.asked(ms)}
        return out

    def asked(self, ms, err=.5):
        p = [(a, b, float(m)) for a, b, m, _ in pairs(self.v, self.odd)]
        M = self.M
        w = (np.abs(M.P @ M.c.T) < .1).all(1) & (np.abs(self.y6) < .02) & (self.t3 != 0)
        p += [("(1,2)", 0., w.sum() / 4)]
        S = [(a, b, m, np.array(shifts(f"{a} {b}")) * 2) for a, b, m in p if m > 0]
        S = [t for t in S if np.abs(t[3]).max() > 0]
        G, j, best = np.array([t[3] for t in S]), [k for k, t in enumerate(S) if (t[0], t[1]) == ("(1,1)", 3.)], None
        for x in np.arange(1, 40, .5):
            t, r = np.log(top(x) / ms) / 2 / np.pi, bare(x, ms) - x * np.array([self.r["kY"], 1, 1])
            c = np.zeros(len(S))
            c[j] = -1                                                  # lightest pairs allowed
            z = linprog(c, A_ub=np.vstack([G.T, -G.T]), b_ub=np.r_[r + err, -r + err], bounds=[(0, q[2] * t) for q in S])
            if z.status == 0:
                m = float(top(x) * np.exp(2 * np.pi * z.fun / sum(S[k][2] for k in j)))
                best = m if best is None else min(best, m)
        return best and float(f"{best:.2g}")

    def udd(self):
        M, X = self.M, self.M.P @ np.array(self.h["X"])
        c = [sorted(set(r3(X[M.at[k][self.odd[M.at[k]]]]).tolist())) for k in ("u", "d", "L-")]
        hu = self.h["charges q u d l e hu hd"][5]
        return sorted({round(u + d + e + q + hu, 2) + 0. for u in c[0] for d in c[1] for e in c[1] for q in c[2]})


if __name__ == "__main__":
    out, seen = [], set()
    for r in json.load(open(sys.argv[2]))["rows"]:
        for h in r.get("hits", []):
            key = (str(r["V"]) if "V" in r else str(r.get("l")), str(sorted(h["massless while X is exact"].items())), str(h["never massive"]))
            if key in seen:
                continue
            c = Checks(r, h)
            if not (h["D = 0 with X exact"] and (not h["never massive"] or all(x is None or x > 0 for x in c.exchange()))):
                continue
            seen.add(key)
            out.append({"V": r.get("V", r.get("l")), "z": h["z"], "values": h["values"], "uddLHu": c.udd(), "top": c.top(), "half": c.half()})
            print(out[-1], flush=True)
            json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"))
