# ruff: noqa: E501, E731, E741, N803, N806
"""build-exactp1: exact one-loop masses of the four strings without scalar twins, left lattice D10 x E7 x A5 (report build-exactp1.md)
P1 = 26368, P2 = 24440, P3 = 18191, P4 = 18036 of build_nextlattice.py; env FW = its folder (next_who.pkl), PYTHONPATH with build_readall.py
The sum is the one of build_exact24.py; only the left lattice changes: D10 in ten lines, E7 as D6 x SU(2), A5 as SU(2)^3 and two lines.

texts               : V, group and our forces of the four
invariance NAME     : Z(t), Z(t + 1), Z(-1/t) of the string and of its mother t^2
exact NAME IDS SECONDS GRID.. : exact masses, appended to FW/exactp_NAME.txt; mother NAME IDS : the same in the mother, zero except for the anomalous charge
table NAME R, close NAME R SECONDS KINDS : by kind, and the steepest groups by an integer program; R = reading (0, 1)
free NAME R        : can an adjustment of the broken U(1)s lift everything of ours (linear problem)
"""
import collections
import os
import pickle
import sys

import build_exact24 as E24
import build_nextlattice as N
import numpy as np

NAMES = {"P1": 26368, "P2": 24440, "P3": 18191, "P4": 18036}
PI, R2, R3 = np.pi, np.sqrt(2), np.sqrt(3)
MEMO = {}
N.engine()


def data(name):
    if "D" not in MEMO:
        MEMO["D"] = pickle.load(open(N.DIR + "who.pkl", "rb"))
    z = next(k for k in MEMO["D"] if k[0] == NAMES[name])
    seen, out = set(), []
    for r in MEMO["D"][z]["readings"]:                                    # readings with top and bottom, one of each
        k = tuple(np.round(r["x"]["Y"], 4))
        if r["same"] and k not in seen:
            seen.add(k)
            out.append(r["x"])
    return z, out


def get(name):
    if name not in MEMO:
        z, rd = data(name)
        s = N.string(z).spectrum()
        s.raw, s.readings = list(s.G), rd
        s.sel = np.array([rd[0][k] for k in ("a", "b", "Y", "c")])
        MEMO[name] = s
    return MEMO[name]


class Loop(E24.Loop):
    def __init__(self, s, step=1):
        self.s, self.step, self.N, self.over = s, step, 12 // step, 1
        L20 = E24.L20
        I = np.eye(10)
        e7 = np.zeros((8, 7))                                             # six lines and the direction (x7 - x8) / sqrt 2
        e7[:6, :6], e7[6, 6], e7[7, 6] = np.eye(6), 1 / R2, -1 / R2
        a5 = np.zeros((14, 5))
        for i in range(3):
            a5[2 * i, i], a5[2 * i + 1, i] = 1 / R2, -1 / R2
        a5[:4, 3], a5[4:6, 4] = (.5, .5, -.5, -.5), R3 / 2
        self.at = [slice(0, 10), slice(10, 17), slice(17, 22)]
        self.FL = np.zeros((33, 22))
        self.FL[:10, :10], self.FL[10:19, 10:17], self.FL[19:, 17:] = I, np.linalg.pinv(N.seven()) @ e7, a5
        self.V = s.v @ self.FL
        assert abs(self.V @ self.V - s.V2) < 1e-6
        _, _, e6, c6, r6 = L20.T10.lat()
        self.SR = S = L20.T10.simple(r6, np.random.default_rng(3).normal(size=6))
        self.FR = L20.frame6(S, e6[c6 == 1])
        self.x = np.linalg.solve(S, np.ones(6)) / 12
        self.X, self.v = self.x @ self.FR, np.array([1, 1 / 12, 7 / 12, -8 / 12])
        self.r2 = self.x @ self.x + self.v @ self.v

    @staticmethod
    def dn(th, sh, be, p):
        """classes 0, v, s, c of D_n; even sum of the spinor weight is c (as in build_nextlattice)"""
        out, tot = [0, 0, 0, 0], sh.sum()
        for hf in (0, .5):
            for ep in (0, 1):
                t = np.exp(-1j * PI * ep * tot) / 2
                for i in range(len(sh)):
                    t = t * th(sh[i] + hf, be[i] + ep / 2, p[i])
                e, o = (0, 1) if hf == 0 else (3, 2)
                out[e] = out[e] + t
                out[o] = out[o] + t * (-1)**ep
        return out

    def blocks(self, b, lt, sh, be, p):
        if b == 0:
            return self.dn(lt, sh, be, p)
        if b == 1:
            d = self.dn(lt, sh[:6], be[:6], p[:6])
            a0, a1 = (lt(h / R2 + sh[6], be[6], p[6], R2) for h in (0, 1))
            return [d[0] * a0 + d[3] * a1, d[1] * a1 + d[2] * a0]
        out = []
        for g in range(6):                                                # x = whole - g/6: three pairs (d_i = difference, S_i = sum, same parity), S_1 + S_2 + S_3 = g
            t = 0
            for s3 in range(4):
                for n in range(4):
                    if (n - g + s3) % 2 == 0:
                        s1 = (g - s3 + n) // 2
                        s2 = s1 - n
                        q = lt(n / 2 + sh[3], be[3], p[3], 2.) * lt(R3 / 2 * (s3 - g / 3) + sh[4], be[4], p[4], 2 * R3)
                        for i, x in enumerate((s1, s2, s3)):
                            q = q * lt(x % 2 / R2 + sh[i], be[i], p[i], R2)
                        t = t + q
            out.append(t)
        return out

    def lefts(self, lt, p):
        out, memo = {}, {}

        def block(b, aa, k):
            sh, be = aa * self.V[self.at[b]], k * self.V[self.at[b]]
            key = b, tuple(np.round(sh * 1e6)), tuple(np.round(be * 1e6))
            if key not in memo:
                memo[key] = self.blocks(b, lt, sh, be, p[self.at[b]])
            return memo[key]
        for a, aa, k in self.pairs():
            w = np.exp(2j * PI * k * aa * (self.r2 - self.s.V2) / 2) / self.N
            B, sums = [block(b, aa, k) for b in range(3)], collections.defaultdict(int)
            for c, j in N.WORD:
                sums[j] = sums[j] + B[0][c[0]] * B[1][c[1]] * B[2][SIGN * c[2] % 6]
            for j, t in sums.items():
                out[a, k, j] = w * t
        return out


SIGN = 1


def feels(s, Q, r=0):
    """by component: what each scalar feels of our forces in the reading r; S = charges (colour, colour, 6Y, weak)"""
    x = s.readings[r]
    S = np.round(np.c_[2 * Q.p @ x["a"], 2 * Q.p @ x["b"], 6 * Q.p @ x["Y"], 2 * Q.p @ x["c"]]).astype(int)
    own = {id(g) for _, g, _ in s.raw if max(np.abs(g @ x["a"]).max(), np.abs(g @ x["c"]).max()) > 1e-6}
    hid = np.vstack([g for _, g, _ in s.raw if id(g) not in own])
    col, weak, h = S[:, :2].any(1), S[:, 3] != 0, np.abs(Q.p @ hid.T).max(1) > 1e-6
    return np.where(col & weak, "colour and weak", np.where(col, "colour", np.where(weak, "weak", np.where(S[:, 2] != 0, "electric", np.where(h, "hidden", "neutral"))))), S[:, 2], S


E24.get, E24.Loop = get, Loop
E24.path = lambda name: os.environ["FW"] + f"/exactp_{name}.txt"


def invariance(name):
    E24.invariance(name)


def exact(*a):
    E24.exact(*a)


def mother(*a):
    E24.exact(*a, mother="1")


def reading(r):
    E24.feels = lambda s, Q: feels(s, Q, int(r))


def table(name, r="0"):
    reading(r)
    E24.table(name)


def close(name, r="0", limit="20", which="anything,ours,neutral"):
    reading(r)
    E24.close(name, limit, which)


def texts():
    for name in NAMES:
        s, (z, rd) = get(name), data(name)
        print(name, "| labels", z, "| group", "+".join(sorted(a for a, _, _ in s.G)), "| 36 V =", *[np.round(36 * b, 3).tolist() for b in N.blocks(z)])
        for n, x in enumerate(rd):
            print("    reading", n, x["place"], "lock", x["out"][1], *[f"| {k}" + " = " + str(np.round(36 * x[k], 3).tolist()) for k in ("a", "b", "c", "Y")])


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
