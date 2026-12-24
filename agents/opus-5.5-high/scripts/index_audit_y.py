"""Hypercharge of the hits of index_audit_scan.py, with all 22 charges.

integral DIR LOG    every F = Y + (2 a + b) / 3 + w / 2 in L' with F.V integer and F^2 = 4 or less
                    (integral electric charges at every mass level), content, scalars that tie the
                    halves and are neutral under Y, roots in the span of the Standard Model charges
any DIR LOG         every direction Y, fractional charges allowed, k_Y <= 26/3, neutral on one tying
                    scalar of each diagonal (complete search of e6_z6i_levels_y.Search)
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODE DIR LOG [levels like 22 21 12 11]
"""

import itertools
import json
import sys
import time
from collections import Counter
from types import SimpleNamespace

import e6_z6i_levels_y as ly
import index_audit_rank22 as r22
import index_audit_scan as sn
import numpy as np

EPS = 1e-4
FLAT = np.array([1.] * 14 + [.5**.5] * 8)                 # (14 | y) -> orthonormal
ly.sc = SimpleNamespace(euclid=lambda x: x, proj=lambda x: x)      # only for ly.entries


class Hit:
    cur, lift, four = None, None, None
    memo = None, None

    def __init__(self, d, row):
        if Hit.cur != row["type"]:
            Hit.cur, Hit.lift, Hit.four = row["type"], r22.Lift(row["type"]), None
        self.row, x = row, Hit.lift
        key = row["type"], row["class"]
        if Hit.memo[0] != key:
            h = r22.classes(d, row["type"])[row["class"]]
            Hit.memo = key, (*x.spectrum(h), x.shift(h))
        self.s, roots, v = Hit.memo[1]
        self.v, self.roots = v * FLAT, roots * FLAT
        self.k3, self.k2 = row["levels"]
        self.q = np.vstack([a for a, _ in self.s.values()]) * FLAT
        self.n = np.concatenate([b for _, b in self.s.values()])
        self.sec = np.concatenate([[k] * len(b) for k, (_, b) in self.s.items()])
        self.co = sn.coroots(SimpleNamespace(r=roots), row["colour"], row["weak"]) * FLAT
        self.lat = SimpleNamespace(b=(x.dual @ x.proj22) * FLAT)
        col, w = row["colour"], row["weak"]
        s = self.q[np.abs(self.q @ self.co.T).max(1) < EPS]
        self.halves = []
        if len(col) == 4:
            self.halves.append(self.roots[list(col[:2])])
        if len(w) == 2:
            self.halves.append(self.roots[[w[0]]])
        self.ties = [half(s[np.abs(s @ r.T).max(1) > EPS]) for r in self.halves]

    def fs(self, top=4.):
        """F in L' with F^2 = top and the products of the Standard Model."""
        if Hit.four is None:
            b = (Hit.lift.big @ Hit.lift.proj22) * FLAT
            c = r22.zi.short(b @ b.T, np.zeros(22), top)
            c = np.round(c).astype(np.int8)
            f = (c.astype(np.float32) @ b.astype(np.float32))
            Hit.four = f[np.abs((f**2).sum(1) - top) < 1e-3]
        f = Hit.four
        ok = np.abs(f @ self.co[2].astype(np.float32) - self.k2) < 1e-3
        f = f[ok].astype(float)
        f = f[np.abs(f @ self.co[:2].T - [self.k3, 0]).max(1) < 1e-3]
        t = f @ self.v
        return f[np.abs(t - np.round(t)) < 1e-3]

    y = ly.Hit.y
    content = ly.Hit.content

    def verdict(self, y):
        """(ties neutral under Y for each diagonal, roots in the span of the Standard Model charges,
        singlet scalars, rank of the Cartan left by them)."""
        sm = np.vstack([self.co, y])
        tie = [int((np.abs(t @ y) < EPS).sum()) for t in self.ties]
        p = sm.T @ np.linalg.inv(sm @ sm.T) @ sm
        inside = int((np.abs(self.roots @ p - self.roots).max(1) < 1e-3).sum())
        s = self.q[np.abs(self.q @ sm.T).max(1) < EPS]
        return tie, inside, len(s), 22 - (np.linalg.matrix_rank(s, tol=1e-3) if len(s) else 0)


def half(s):
    """One of each pair +-s, no repeats."""
    if not len(s):
        return s
    k = np.sign(s @ np.random.default_rng(1).normal(size=22))
    s = np.round(s * k[:, None], 6) + 0.
    return s[np.unique(np.round(s @ np.random.default_rng(3).normal(size=22), 4),
                       return_index=True)[1]]


def rows(log, levels):
    for line in open(log):
        r = json.loads(line)
        if not levels or "".join(map(str, r["levels"])) in levels:
            yield r


def integral(d, log, levels):
    stat, seen, t0 = Counter(), set(), time.time()
    for row in rows(log, levels):
        x, lv = Hit(d, row), tuple(row["levels"])
        stat["hits", lv] += 1
        got = set()
        for f in x.fs():
            y = x.y(f)
            c = x.content(y)
            if not ly.families(ly.net(c)):
                continue
            tie, inside, ns, rank = x.verdict(y)
            got.add((all(tie), inside))
            pairs = {str(t): int(min(k, c.get(ly.bar(t), 0)) if t != ly.bar(t) else k)
                     for t, k in c.items() if t >= ly.bar(t) and t != (0, 0, 0, 0)}
            key = (lv, row["group"], json.dumps(sorted(pairs.items())), all(tie), inside, rank)
            if key in seen:
                continue
            seen.add(key)
            print(json.dumps({"type": row["type"], "class": row["class"], "levels": lv, "group":
                row["group"], "kY": round(2 * y @ y, 4), "ties": tie, "roots inside": inside,
                "singlets": ns, "Cartan left": int(rank), "pairs": {k: v for k, v in pairs.items()
                                                                   if v}, "F": np.round(f, 6
                ).tolist(), "colour": row["colour"], "weak": row["weak"]}), flush=True)
        for g in got:
            stat[lv, "three families; tied, roots inside the SM span", g] += 1
    print({str(k): v for k, v in stat.items()}, round(time.time() - t0), "s")


class Search(ly.Search):
    def __init__(self, x, also, limit=20000):
        self.e, self.other = ly.entries(x)
        self.t, self.co, self.limit, self.nodes = x.n @ x.q, x.co, limit, 0
        self.found, self.seen, self.full = [], set(), True
        s = np.zeros((0, 22)), np.zeros(0)
        for z in (*x.co, self.t, *also):
            s = self.add(s, z, 0.) or s
        for k, aim in (("Q", 1 / 2), ("T", -1.)):
            s = s and self.add(s, sum(n * z for z, n in self.e[k]), aim)
        if s:
            self.go(s)


def anyway(d, log, levels):
    stat, t0, done = Counter(), time.time(), set()
    for row in rows(log, levels):
        lv = tuple(row["levels"])
        x = Hit(d, row)
        g = np.vstack([x.co, x.n @ x.q])
        a = np.round(np.abs(np.column_stack([x.n, x.q @ (x.q.T @ x.n), x.q @ g.T])), 1)
        sig = hash((lv, a[np.lexsort(a.T)].tobytes()))
        if sig in done:
            stat[lv, "repeated"] += 1
            continue
        done.add(sig)
        stat[lv, "searched"] += 1
        best, full = None, True
        for also in itertools.product(*x.ties):
            z = Search(x, also)
            full &= z.full
            for new in sorted(z.found, key=lambda t: t[1] @ t[1]):
                y = new[1] @ new[0]
                if best is not None and y @ y > best @ best - 1e-4:
                    break
                if ly.families(ly.net(x.content(y))):
                    best = y
                    break
        stat[lv, "not complete"] += not full
        if best is None:
            continue
        stat[lv, "with three families"] += 1
        c = x.content(best)
        tie, inside, ns, rank = x.verdict(best)
        print(json.dumps({"type": row["type"], "class": row["class"], "levels": lv, "group":
            row["group"], "kY": round(2 * best @ best, 5), "ties": tie, "roots inside": inside,
            "singlets": ns, "Cartan left": int(rank), "content": {str(t): (int(k), int(c.get(
                ly.bar(t), 0))) for t, k in sorted(c.items(), key=str) if t >= ly.bar(t)
                and t != (0, 0, 0, 0)}, "Y": np.round(best, 6).tolist(), "colour": row["colour"],
            "weak": row["weak"]}), flush=True)
        if stat[lv, "searched"] % 50 == 0:
            print({str(k): v for k, v in stat.items()}, round(time.time() - t0), "s", flush=True)
    print({str(k): v for k, v in stat.items()}, round(time.time() - t0), "s")


if __name__ == "__main__":
    {"integral": integral, "any": anyway}[sys.argv[1]](sys.argv[2], sys.argv[3], sys.argv[4:])
