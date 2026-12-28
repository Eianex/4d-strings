# ruff: noqa: E501, E741
r"""Ordinary symmetries of order 2 that keep one Higgs pair light, in the three-line models of planes_charm_third (task planes-charm).

A gauge element y/2, y in M* = {E8 + E8 vectors with whole products with V, a, b, c}; charge of a field = y.p mod 2; all 2^16 classes, those that commute with colour and the weak force.
excess(R, x) = copies of R with charge x - copies of conjugate R with charge x: what stays light once every pair allowed by the symmetry is heavy.
Asked: Q, u, d, e light in one charge each with Q u H_u, Q d H_d, L e H_d allowed; one H_u light; nothing else light except neutral fields.
Vevs: neutral fields with charge 0 and D = 0 (support by linear programming).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json [THIRD.json x]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np
import origin16_whole as Wh
import planes_charm_third as T3
import wminus_charges as C
from planes_charm_rules import echelon
from scipy.optimize import linprog

FAM = {tuple(map(float, k)): v for k, v in Wh.FAM.items()}


def dual_basis(w):
    """Basis (16, 16) of M* from the 3 x lines w."""
    B = np.zeros((16, 16))
    B[:8, :8] = B[8:, 8:] = C.SIMPLE
    G = np.rint(B @ w.T).astype(int) % 3
    k = len(w)
    # integer kernel of x.G = 0 mod 3
    rows = [[*G[i].tolist(), *np.eye(16, dtype=int)[i].tolist()] for i in range(16)] + [[*(3 * np.eye(k, dtype=int)[i]).tolist(), *[0] * 16] for i in range(k)]
    e = [b[k:] for j, b in echelon(rows) if j >= k]
    assert len(e) == 16
    return np.array(e) @ B


class Study:
    def __init__(self, s):
        self.w = np.array(s["w"]) / 2
        self.y = np.array([float(Fraction(v)) for v in s["Y"]])
        self.p, self.m, self.tw, self.f = T3.raw(self.w)
        self.B = dual_basis(self.w)
        z = self.p @ self.B.T
        assert np.abs(z - np.rint(z)).max() < 1e-6
        self.z = np.rint(z).astype(int) % 2
        self.lab = np.rint(self.p[:, :8] @ np.array([C.A1, C.A2, C.B0]).T).astype(int)
        self.q = np.round(6 * self.p @ self.y, 5) + 0.0
        sm = np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0)])
        self.sm = np.r_[sm, self.y[None]]
        a = np.array(list(itertools.product((0, 1), repeat=16)))
        self.a = a[((a @ np.rint(self.B @ sm.T).astype(int)) % 2 == 0).all(1)]
        self.types = defaultdict(list)
        for i in np.flatnonzero((self.lab >= 0).all(1)):
            self.types[(*self.lab[i].tolist(), self.q[i])].append(i)
        self.neutral = np.array(self.types.get((0, 0, 0, 0.0), []), int)
        self.trace = (self.m[:, None] * self.p).sum(0)

    def excess(self):
        """{type: (copies with charge 0, with charge 1) for every element of self.a}"""
        n = {}
        for t, idx in self.types.items():
            c = self.z[idx] @ self.a.T % 2
            one = self.m[idx] @ c
            n[t] = np.c_[self.m[idx].sum() - one, one]
        out = {}
        for t in n:
            c = (t[1], t[0], t[2], -t[3] + 0.0)
            if t != c:
                out[t] = n[t] - n.get(c, np.zeros_like(n[t]))
        for t in list(out):
            c = (t[1], t[0], t[2], -t[3] + 0.0)
            out.setdefault(c, -out[t])
        return out

    def good(self, pairs=1):
        """Elements that pass with the given number of light Higgs pairs, with the charges of (Q, u, d, L, e, Hu)."""
        x = self.excess()
        name = {v: k for k, v in FAM.items()}
        ok = np.ones(len(self.a), bool)
        for t, e in x.items():
            c = (t[1], t[0], t[2], -t[3] + 0.0)
            if t not in FAM and c not in FAM:
                ok &= (e == 0).all(1)
        ch = {}
        for k in "Qude":
            e = x[name[k]]
            ok &= (np.sort(e, 1) == [0, 3]).all(1)
            ch[k] = e.argmax(1)
        e = x[name["L"]]
        ok &= (np.sort(e, 1) == [-pairs, 3 + pairs]).all(1)
        ch["L"], ch["Hu"] = e.argmax(1), e.argmin(1)
        ok &= (ch["Q"] + ch["u"] + ch["Hu"]) % 2 == 0
        ok &= (ch["Q"] + ch["d"] + ch["L"]) % 2 == 0
        ok &= ch["e"] == 0
        return np.flatnonzero(ok), ch, x

    def flat(self, i):
        """Neutral fields that can be on with charge 0; rank of their weights; extra gauge bosons left."""
        s = self.neutral[(self.z[self.neutral] @ self.a[i]) % 2 == 0]
        n = len(s)
        if not n:
            return s, 0, None
        A = np.c_[self.p[s].T, self.trace / max(np.abs(self.trace).max(), 1), np.zeros((16, n))]
        r = linprog(np.r_[np.zeros(n), -1, -np.ones(n)], A_ub=np.c_[-np.eye(n), np.zeros((n, 1)), np.eye(n)], b_ub=np.zeros(n), A_eq=A, b_eq=np.zeros(16), bounds=[(0, None)] * n + [(0, 1)] * (n + 1), method="highs")
        if r.status:
            return s[:0], 0, None
        on = s[r.x[n + 1 :] > 1e-7]
        fi = r.x[n] > 1e-7 or np.abs(self.trace).max() < 1e-9
        rt = T3.qk.fam.e8_roots()
        rt = rt[(np.rint(rt @ self.w.T).astype(int) % 3 == 0).all(1)]
        own = np.array([np.linalg.matrix_rank(np.r_[self.sm[:3], v[None]]) == 3 for v in rt])
        left = 0
        P = self.p[on]
        for v in rt[~own]:
            hidden = np.abs(self.sm @ v).max() < 1e-9
            if not hidden and not np.abs(P @ v).max(initial=0) > 1e-9:
                left += 1
        return on, int(np.linalg.matrix_rank(P)) if len(on) else 0, (fi, left)


if __name__ == "__main__":
    keep = []
    third = len(sys.argv) > 3                                          # models of planes_charm_third, one pair; otherwise the stored two-line models, three pairs
    L = json.load(open(sys.argv[2] if third else T3.DATA / "origin16.json"))
    for n, s in enumerate(L if third else L["models"]):
        if third and not s["fields"]["u"][1]:
            continue
        if not third:
            s["w"] = (2 * np.r_[T3.R.model(s), np.zeros((1, 16))]).tolist()
        S = Study(s)
        g, ch, x = S.good(1 if third else 3)
        res = Counter()
        for i in g:
            on, rk, fl = S.flat(i)
            k = "".join(str(int(ch[c][i])) for c in ("Q", "u", "d", "L", "e", "Hu"))
            res[k, len(on), rk, fl and (bool(fl[0]), fl[1])] += 1
            if fl and fl[1] == 0:
                keep.append({"model": n, "class": s["class"], "k_Y": s["k_Y"], "element": S.a[i].tolist(), "charges Q u d L e Hu": k, "on": len(on), "rank": rk, "fi": bool(fl[0])})
        print(n, s["class"], s["k_Y"], "elements", len(g), "of", len(S.a), "|", sorted(res.items(), key=lambda t: -t[0][2])[:4], flush=True)
    json.dump(keep, open(sys.argv[1], "w"))
