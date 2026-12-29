# ruff: noqa: E501, E741
"""CORE-29: does the number of families separate the 3 from the 4? (report core-four.md, R11260 to R11279)

One operation G = (V1, V2, V3 | u ; v) on the lattice E8 x E8 x (L* | L*) x SO(8): it turns only the right side
(u is the shift of L conjugate to the turn) and moves nothing on the left. Every V of the given order is listed
up to symmetry (Kac labels, rotations of the extended diagram of L, exchange of equal blocks).

Reading of the Standard Model. Colour A2 and weak A1 are orthogonal root systems of the unbroken forces, at level 1.
All colour singlets of the whole string (massive ones too) have whole charge if and only if
    W = Y + (coweight of A2) + (coweight of A1)
pairs integrally with the self-dual lattice of the string, so W is one of its purely left vectors:
    W^2 = Y^2 + 2/3 + 1/2 = 2 (k_Y = 5/3; W is a root and SU(5) is unbroken), 4 (k_Y = 17/3), ...
For W^2 = 2 and 4 the list of W is finite and is searched completely.

  sizes            size of each finite list
  scan NAME OUT [V3=0]  all strings of one line of CASES (or those with nothing on the L block); writes json
  show OUT...      table of the possible net numbers
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
import core_short as cs  # noqa: E402
from core_check import E8N, E8V, components, spinors  # noqa: E402

# name: (turn setting of core_short, order of the operation)
CASES = {
    "E6-3": ("E6 (1,1,1)/3", 3), "A222-3": ("A2+A2+A2 (1,1,1)/3", 3),
    "D6-4": ("D6 (1,1,2)/4", 4), "A33-4": ("A3+A3 (1,1,2)/4", 4), "D411-4": ("D4+A1+A1 (1,1,2)/4", 4),
    "A33-8": ("A3+A3 (1,1,2)/4", 8),  # V3 = 0: the fourth power is a phase, not the identity
    "E6-6": ("E6 (1,1,2)/6", 6),
}


def marks_of(S):
    """per simple factor: (indices, marks, highest root)"""
    out, left = [], set(range(len(S)))
    while left:
        comp, st = [], [left.pop()]
        while st:
            i = st.pop()
            comp.append(i)
            for j in list(left):
                if abs(S[i] @ S[j]) > 0.5:
                    left.discard(j)
                    st.append(j)
        comp.sort()
        r = cs.closed(S[comp])
        c = np.round(r @ np.linalg.pinv(S[comp])).astype(int)
        out.append((comp, c[np.argmax(c.sum(1))]))
    return out


class Case:
    def __init__(self, name):
        self.name = name
        setname, self.n = CASES[name]
        S, u, turn, t = cs.setting(setname)
        self.S, self.u, self.D, self.t = S, u, cs.Dual(S), t
        self.v = np.array([0, turn[0], turn[1], -turn[2]], float) / t if sum(turn) == 2 * turn[2] else np.array([0, 1, 1, -2]) / 3
        self.dual = np.linalg.pinv(S).T
        self.right()
        # left vectors of L* near zero
        y = self.D.y
        self.zero = [i for i, c in enumerate(self.D.c) if not any(c)]
        self.short = y[self.zero][(y[self.zero] ** 2).sum(1) < 4.1]
        self.shell = {}

    def cls(self, w):
        co = w @ np.linalg.pinv(self.S)
        return tuple(int(round(840 * x)) % 840 for x in co)

    def right(self):
        """(sector) -> {(class, phase): [helicity -1/2, +1/2]}; also the sectors where the right side can be empty"""
        n, u, v = self.n, self.u, self.v
        self.tab, self.empty = [], {}
        for k in range(n):
            out = defaultdict(lambda: [0, 0])
            y, yn, yc = self.D.near(k * u, 1.0)
            for r in spinors(k * v):
                ok = abs(yn + r @ r - 1) < 1e-6
                for a, c in zip(y[ok], [yc[i] for i in np.where(ok)[0]], strict=True):
                    q = round(24 * n * (a @ u + r @ v)) % (24 * n)
                    out[c, q][int(r[0] > 0)] += 1
            self.tab.append(dict(out))
            kv = k * v
            if np.allclose(kv, np.round(kv)) and int(round(kv.sum())) % 2 == 0 and any(yn < 1e-9):
                self.empty[k] = yc[int(np.argmin(yn))]

    def V3s(self):
        if self.name == "A33-8":
            return [np.zeros(self.S.shape[1])]
        want = self.cls(self.n * self.u)
        per = []
        for comp, marks in marks_of(self.S):
            m, opts = [1, *marks], []
            for s in itertools.product(*[range(self.n // x + 1) for x in m]):
                if np.dot(s, m) == self.n:
                    opts.append((s, np.array(s[1:]) @ self.dual[comp] / self.n))
            per.append(opts)
        out = {}
        for ch in itertools.product(*per):
            V = sum(x[1] for x in ch)
            if self.cls(self.n * V) != want:
                continue
            # equivalence V3 -> V3 + (any vector of L*), Weyl group, automorphisms: same spectrum of the shift on roots and on every class
            key = self.invariant(V)
            if key not in out or V @ V < out[key] @ out[key] - 1e-9:
                out[key] = V
        return list(out.values())

    def invariant(self, V):
        """for each block of the lattice the sorted phases of the roots; equal blocks may be exchanged"""
        res = []
        for comp, _ in marks_of(self.S):
            r = cs.closed(self.S[comp])
            res.append((len(r), tuple(sorted(Counter(np.round(self.n * (r @ V)).astype(int) % self.n).items()))))
        return tuple(sorted(res))

    def near8(self, s, k):
        key = ("e8", s, k)
        if key not in self.shell:
            V = cs.element(s)[0]
            y, n = cs.shell(E8V, k * V)
            self.shell[key] = (y, n, y @ V)
        return self.shell[key]

    def strings(self):
        # orders dividing the turn order for the E8 labels
        els = cs.kac_list(self.t)
        for V3 in self.V3s():
            for s1, s2 in itertools.combinations_with_replacement(els, 2):
                V1, V2 = cs.element(s1)[0], cs.element(s2)[0]
                G2 = V1 @ V1 + V2 @ V2 + V3 @ V3 - self.u @ self.u - self.v @ self.v
                x = self.n * G2 / 2
                if abs(x - round(x)) < 1e-6:
                    yield s1, s2, V3, G2

    def spectrum(self, s1, s2, V3, G2):
        """roots, {momentum: [left-handed, right-handed]}"""
        n, M = self.n, 24 * self.n
        roots, chir = [], {}
        for k in range(n):
            A, B, Z = self.near8(s1, k), self.near8(s2, k), self.D.near(k * V3, 2.0)
            pz = Z[0] @ V3
            by = defaultdict(list)
            for j, x in enumerate(np.round(B[1], 4)):
                by[x].append(j)
            by = {x: np.array(j) for x, j in by.items()}
            need = defaultdict(dict)
            for (c, q), ab in self.tab[k].items():
                need[c][q] = ab
            for m, (zn, zc) in enumerate(zip(Z[1], Z[2], strict=True)):
                gauge = self.empty.get(k) == zc
                if zc not in need and not gauge:
                    continue
                for x, js in by.items():
                    ii = np.where(abs(A[1] + x + zn - 2) < 2e-4)[0]
                    if not len(ii):
                        continue
                    q = M * (A[2][ii][:, None] + B[2][js][None] + pz[m] - k * G2 / 2)
                    qi = np.round(q).astype(int)
                    assert abs(q - qi).max() < 1e-3
                    qi %= M
                    if gauge:
                        for a, b in np.argwhere(qi == 0):
                            roots.append(np.concatenate([A[0][ii[a]], B[0][js[b]], Z[0][m]]))
                    for qq, ab in need[zc].items() if zc in need else ():
                        for a, b in np.argwhere(qi == qq):
                            p = tuple(np.round(np.concatenate([A[0][ii[a]], B[0][js[b]], Z[0][m]]), 8) + 0.0)
                            c = chir.setdefault(p, [0, 0])
                            c[0] += ab[0]
                            c[1] += ab[1]
        return np.array(roots), chir

    def pure4(self, s1, s2, V3, G2):
        """purely left lattice vectors of norm 4 of the string"""
        out = []
        for k, cl in self.empty.items():
            # exact lattice: shifted vectors up to norm 4 in each block
            V1, V2 = cs.element(s1)[0], cs.element(s2)[0]
            if k == 0:
                Z = self.short
                blocks = [(E8V, E8N, E8V @ V1), (E8V, E8N, E8V @ V2), (Z, (Z**2).sum(1), Z @ V3)]
            else:
                a, b = big8(k * V1), big8(k * V2)
                Z = self.D.near(k * V3, 4.0)
                sel = [i for i, c in enumerate(Z[2]) if c == cl]
                blocks = [(a, (a**2).sum(1), a @ V1), (b, (b**2).sum(1), b @ V2), (Z[0][sel], Z[1][sel], Z[0][sel] @ V3)]
            for m in range(len(blocks[2][0])):
                for x in sorted(set(np.round(blocks[1][1], 4))):
                    ii = np.where(abs(blocks[0][1] + x + blocks[2][1][m] - 4) < 2e-4)[0]
                    if not len(ii):
                        continue
                    jj = np.where(abs(blocks[1][1] - x) < 1e-4)[0]
                    q = blocks[0][2][ii][:, None] + blocks[1][2][jj][None] + blocks[2][2][m] - k * G2 / 2
                    a, b = np.where(abs(q - np.round(q)) < 1e-6)
                    if len(a):
                        out.append(np.hstack([blocks[0][0][ii[a]], blocks[1][0][jj[b]], np.repeat(blocks[2][0][m][None], len(a), 0)]))
        return np.vstack(out)


BIG = None


def big8(s):
    """vectors of E8 + s with norm <= 4 (s first reduced); lattice vectors up to norm 8 are enough: (2 + 1)^2 = 9 needs 8"""
    global BIG
    if BIG is None:
        r = [x for x in itertools.product(range(-2, 3), repeat=8) if sum(a * a for a in x) <= 8 and sum(x) % 2 == 0]
        h = [x for x in itertools.product((-2.5, -1.5, -0.5, 0.5, 1.5, 2.5), repeat=8) if sum(a * a for a in x) <= 8.01 and sum(x) % 2 == 0]
        BIG = np.array(r + h, float)
    red = s.copy()
    while True:
        n = ((E8V - red) ** 2).sum(1)
        i = int(np.argmin(n))
        if n[i] > red @ red - 1e-9:
            break
        red = red - E8V[i]
    y = BIG + red
    return y[(y**2).sum(1) < 4.0001]


# ---------- readings ----------
def pairs(roots):
    """one colour A2 per simple force, one weak A1 per simple piece of what commutes with it: (a, b, c)"""
    fs = cs.factors(roots)
    out = []
    for i, f in enumerate(fs):
        if len(f) < 2:
            continue
        a = f[0]
        b = next(x for x in f if abs(a @ x + 1) < 1e-6)
        mine = cs.closed(f)
        rest = mine[(abs(mine @ a) < 1e-6) & (abs(mine @ b) < 1e-6)]
        for c in cs.factors(rest) if len(rest) else []:
            out.append((a, b, c[0], components(mine)[0], components(mine)[0], True))
        for j, g in enumerate(fs):
            if j != i:
                out.append((a, b, g[0], components(mine)[0], components(cs.closed(g))[0], False))
    return out


def read(P, m, W, a, b, c):
    """for each W: net number N if the net matter is exactly N complete families (0 included), else None"""
    lab = np.round(np.stack([P @ a, P @ b, P @ c], 1)).astype(int)
    hw = (lab >= 0).all(1)
    P, m, lab = P[hw], m[hw], lab[hw]
    w3, w2 = (2 * a + b) / 3, c / 2
    Y = np.round(6 * (P @ W.T - (P @ (w3 + w2))[:, None])).astype(int)
    kinds = list(map(tuple, lab))
    res = np.zeros(len(W), int)
    good = np.ones(len(W), bool)

    def count(kind, y):
        sel = [i for i, t in enumerate(kinds) if t == kind]
        return ((Y[sel] == y) * m[sel][:, None]).sum(0) if sel else np.zeros(len(W), int)

    res = count((0, 1, 1), 1)
    want = {((0, 1, 1), 1): 1, ((1, 0, 0), 2): 1, ((1, 0, 0), -4): 1, ((0, 0, 1), -3): 1, ((0, 0, 0), 6): 1}
    mirror = {((0, 1, 1), 1): ((1, 0, 1), -1), ((1, 0, 0), 2): ((0, 1, 0), -2), ((1, 0, 0), -4): ((0, 1, 0), 4), ((0, 0, 1), -3): ((0, 0, 1), 3), ((0, 0, 0), 6): ((0, 0, 0), -6)}
    full = dict.fromkeys(want, 1) | {x: -1 for x in mirror.values()}
    for kind in set(kinds):
        sel = [i for i, t in enumerate(kinds) if t == kind]
        for y in np.unique(Y[sel]):
            good &= count(kind, y) == full.get((kind, int(y)), 0) * res
    for (kind, y), s in full.items():
        good &= count(kind, y) == s * res
    return res, good


def analyse(case, st, W4=True):
    s1, s2, V3, G2 = st
    roots, chir = case.spectrum(*st)
    net = {p: a - b for p, (a, b) in chir.items() if a != b}
    row = {"s": [s1, s2], "V3": [str(Fr(float(x)).limit_denominator(48)) for x in case.S @ V3], "forces": " x ".join(components(roots)) if len(roots) else "", "net": sum(abs(x) for x in net.values()) // 2}
    if not net:
        return row
    row["anomaly"] = float(cs.check(case.S, Counter(net)))
    P, m = np.array(list(net)), np.array(list(net.values()))
    five, seven = Counter(), Counter()
    ex = {}
    pp = pairs(roots)
    for a, b, c, f3, _, same in pp:
        if same:
            W = roots[(np.round(roots @ a) == 1) & (np.round(roots @ b) == 0) & (np.round(roots @ c) == 1)]
            if len(W):
                r, g = read(P, m, W, a, b, c)
                assert g.all(), "SU(5) reading must always be complete"
                five.update({(abs(int(x)), f3) for x in r})
    if W4 and pp:
        L4 = case.pure4(*st)
        for a, b, c, f3, f2, same in pp:
            sel = (abs(L4 @ a - 1) < 1e-6) & (abs(L4 @ b) < 1e-6) & (abs(L4 @ c - 1) < 1e-6)
            W = L4[sel]
            if not len(W):
                continue
            r, g = read(P, m, W, a, b, c)
            for x in sorted({abs(int(y)) for y in r[g]}):
                seven[x, f3, f2, same] += int((abs(r[g]) == x).sum())
                if x == 3 and "ex" not in ex:
                    w = W[g][np.where(abs(r[g]) == 3)[0][0]]
                    ex = {"ex": [f3, f2, same], "a": a.tolist(), "b": b.tolist(), "c": c.tolist(), "W": w.tolist()}
    row["k53"] = sorted([k[0], k[1]] for k in five)
    row["k173"] = sorted([*k, v] for k, v in seven.items())
    if ex:
        row["example"] = ex
    return row


def sizes():
    for name in CASES:
        c = Case(name)
        st = list(c.strings())
        print(f"{name:8s} order {c.n}: V3 {len(c.V3s())}, elements of one E8 {len(cs.kac_list(c.t))}, strings after level matching {len(st)}", flush=True)


def scan(name, path, *opt):
    c, rows, t0 = Case(name), [], time.time()
    st = [s for s in c.strings() if "V3=0" not in opt or not s[2].any()]
    for i, s in enumerate(st):
        rows.append(analyse(c, s, "no4" not in opt))
        if i % 20 == 0:
            print(name, i, len(st), f"{time.time() - t0:.0f}s", rows[-1]["forces"], rows[-1].get("k53"), flush=True)
        if i % 20 == 19 or i == len(st) - 1:
            json.dump(rows, open(path, "w"))


def show(*paths):
    for p in paths:
        rows = json.load(open(p))
        ch = [r for r in rows if r["net"]]
        print(f"== {p}: strings {len(rows)}, with net matter {len(ch)}, largest anomaly {max(r['anomaly'] for r in ch):.0e}")
        a = Counter(x for r in ch for x in {k[0] for k in r["k53"]})
        b = Counter(x for r in ch for x in {k[0] for k in r["k173"]})
        d = Counter(x for r in ch for x in {k[0] for k in r["k173"] if not k[3]})
        print("   families, k_Y = 5/3 (SU(5) unbroken): number: strings", dict(sorted(a.items())))
        print("   families, k_Y = 17/3: number: strings", dict(sorted(b.items())))
        print("   the same with colour and weak in different simple forces", dict(sorted(d.items())))
        for r in ch:
            if any(k[0] == 3 for k in r["k53"] + r["k173"]):
                print("     three:", r["s"], r["V3"], r["forces"], "net", r["net"], "| 5/3:", r["k53"], "| 17/3:", [k for k in r["k173"] if k[0] == 3])


if __name__ == "__main__":
    globals()[ARGS[0]](*ARGS[1:])
