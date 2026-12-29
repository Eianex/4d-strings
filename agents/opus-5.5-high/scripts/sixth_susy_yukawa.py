# ruff: noqa: E501, E741
r"""Cubic masses of quarks and leptons with the exact filter (left lattice, right lattice, H-momentum) for the strings of sixth_susy_scan.py  (task sixth-susy, step 2)

One component of colour and weak for every field, all hidden components kept.  Rank = rank of sum_l h_l C_ijl with the signs of the covariant lattice (sixth_susy_signs.py) and generic h; `one` = the largest rank with one single H component; `line` = the ranks at 20 fixed generic directions agree.
Run: python FILE E8_OR_E6 SCAN.json OUT.json
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from sixth_susy_engine import chirals, gauge, left
from sixth_susy_scan import NAME


def pick(P, c, w, Y, q):
    """Indices of fields with colour weight (Dynkin), weak weight and 6Y = q."""
    a, b, y = np.round(P @ c.T).astype(int), np.round(P @ w[0]).astype(int), 6 * P @ Y
    return np.flatnonzero((a == q[0]).all(1) & (b == q[1]) & (np.abs(y - q[2]) < 1e-3))


# one component each: colour weight (1,0) for triplets, (-1,0) for antitriplets; weak up = 1, down = -1
KIND = {"Q+": ((1, 0), 1, 1), "Q-": ((1, 0), -1, 1), "u": ((-1, 0), 0, -4), "d": ((-1, 0), 0, 2), "Hu-": ((0, 0), -1, 3), "Hu+": ((0, 0), 1, 3), "L+": ((0, 0), 1, -3), "L-": ((0, 0), -1, -3), "e": ((0, 0), 0, 6),
        "~Q+": ((-1, 0), 1, -1), "~Q-": ((-1, 0), -1, -1), "~u": ((1, 0), 0, 4), "~d": ((1, 0), 0, -2), "~e": ((0, 0), 0, -6), "N": ((0, 0), 0, 0)}


class Model:
    def __init__(self, tag, V, ic, iw, Y=None):
        self.L, self.V = left(NAME[tag]), V
        self.g = gauge(self.L, V)
        self.al = algebra(self.g)
        self.ch = chirals(self.L, V)
        self.P = np.array([x[1] for x in self.ch])
        self.K = np.array([x[0] for x in self.ch])
        self.k, self.h = np.array([x[2] for x in self.ch]), np.array([x[3] for x in self.ch])
        self.c, self.nQ = orient(self.P, self.al[ic][1], self.al[iw][1])
        self.w = self.al[iw][1]
        self.X = np.c_[self.P, self.k, self.h]
        if Y is not None:
            self.set(Y)

    def set(self, Y):
        self.Y = np.array(Y)
        self.at = {n: pick(self.P, self.c, self.w, self.Y, q) for n, q in KIND.items()}

    def index(self, H):
        return {tuple(np.round(self.X[l] * 360).astype(int).tolist()): int(l) for l in H}

    def cubic(self, A, B, H):
        """[(i, j, l)] positions in the lists A, B, H."""
        goal = np.r_[np.zeros(self.X.shape[1] - 3), 1, 1, 1]
        at = {}
        for n, l in enumerate(H):
            at.setdefault(tuple(np.round(self.X[l] * 360).astype(int).tolist()), []).append(n)
        out = []
        if not len(H) or not len(A) or not len(B):
            return out
        S = np.round((goal - self.X[A][:, None] - self.X[B][None]) * 360).astype(int)
        lo, hi = np.round(self.X[H].min(0) * 360), np.round(self.X[H].max(0) * 360)
        for i, j in np.argwhere(((S >= lo) & (S <= hi)).all(2)):
            for l in at.get(tuple(S[i, j].tolist()), []):
                out.append((int(i), int(j), int(l)))
        return out


def ranks(T, na, nb, nh, sign=None, seed=0):
    """(generic rank, largest rank of one component, terms, H components that couple)."""
    if not T:
        return 0, 0, 0, 0
    rng = np.random.default_rng(seed)
    s = sign if sign is not None else rng.choice([-1., 1.], len(T))

    def mat(h):
        M = np.zeros((na, nb))
        for (i, j, l), e in zip(T, s, strict=True):
            M[i, j] += e * h[l]
        return M
    g = max(np.linalg.matrix_rank(mat(rng.normal(size=nh)), tol=1e-7) for _ in range(3))
    o = max(np.linalg.matrix_rank(mat(np.eye(nh)[l]), tol=1e-7) for l in {l for *_, l in T})
    return int(g), int(o), len(T), len({l for *_, l in T})


def origin(M, A):
    """Sector and plane of the fields: U12, U3, T1, T2, T3."""
    return dict(Counter("U3" if M.K[i] == 0 and M.h[i][2] > .5 else "U12" if M.K[i] == 0 else f"T{M.K[i]}" for i in A))


def masses(M):
    a = M.at
    out = {}
    for n, (A, B, H) in {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+"), "lepton": ("e", "L-", "L+")}.items():
        T = M.cubic(a[A], a[B], a[H])
        out[n] = (*ranks(T, len(a[A]), len(a[B]), len(a[H])), dict(Counter("".join(sorted("U" if M.K[x] == 0 else str(M.K[x]) for x in (a[A][i], a[B][j], a[H][l]))) for i, j, l in T)))
    for n, (A, B) in {"Q ~Q": ("Q+", "~Q-"), "u ~u": ("u", "~u"), "d ~d": ("d", "~d"), "e ~e": ("e", "~e"), "Hu L": ("Hu-", "L+")}.items():
        T = M.cubic(a[A], a[B], a["N"])
        out[n] = ranks(T, len(a[A]), len(a[B]), len(a["N"]))[:1] + (min(len(a[A]), len(a[B])),)
    out["where"] = {n: origin(M, a[n]) for n in ("Q+", "~Q+", "u", "d", "e", "L+", "Hu-")}
    return out


if __name__ == "__main__":
    tag, t0, out, seen = sys.argv[1], time.time(), [], {}
    for r in json.load(open(sys.argv[2]))["rows"]:
        for q in r["sm"]:
            for s in q.get("sol", []):
                if s["free"]:
                    out.append({"V": r["V"], "c": q["c"], "w": q["w"], "free": len(s["free"]), "Y": s["Y"]})
                    continue
                M = Model(tag, r["V"], q["c"], q["w"], s["Y"])
                o = {"V": r["V"], "algebra": r["algebra"], "c": q["c"], "w": q["w"], "Y": s["Y"], "kY": s["kY"], "mirror Q": s["mirror Q"], "Higgs": s["Higgs"], "fractional": s["fractional"], "numbers": s["numbers"], "neutral": len(M.at["N"]), "masses": masses(M)}
                out.append(o)
    json.dump(out, open(sys.argv[3], "w"))
    print(len(out), round(time.time() - t0), "s")
