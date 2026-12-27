# ruff: noqa: E501
"""Is there an exact symmetry of a det 192 model that sends W to minus W (times a cube root of 1)?

On the right only -1 (times the centraliser of the twist in the Weyl group of E6, all of whose elements turn W by cube roots of 1)
does it. -1 inverts E6*/E6, so on the left it needs an isometry g of L' that inverts L'*/L', with g V = V mod L'*, and that commutes
with SU(3) x SU(2) x U(1)_Y. Such a g normalises the Cartan torus, fixes the sums of the two halves and Y, may exchange the halves,
and up to the hidden Weyl group permutes the hidden simple roots. All such isometries of the massless charges are listed (colour
refinement and backtracking), then the exact conditions are tested in integers.
Run: PYTHONPATH=<repo>/src:. python FILE OUT.jsonl [i ...]
"""

import json
import sys
import time
from collections import Counter

import det192_filters_fields as ff
import det192_tests_rules as ru
import index_audit_y as iy
import numpy as np

rng = np.random.default_rng(12)


class Config:
    """Vectors with a first colour; ip = inner products times 36 as integers (hash of them for the refinement)."""

    def __init__(self, v, colour):
        self.v = v
        ip = v @ v.T * 36
        self.ip = np.round(ip).astype(int)
        assert np.abs(ip - self.ip).max() < 1e-4
        _, self.jp = np.unique(self.ip, return_inverse=True)
        self.jp = self.jp.reshape(self.ip.shape)
        self.salt = rng.integers(1, 2**61, (self.jp.max() + 1, 2), dtype=np.uint64)
        self.start = colour

    def refine(self, c):
        """Stable colouring; colours are canonical hashes (equal for the two sides of an isometry)."""
        c = c.astype(np.uint64)
        k = len(np.unique(c))
        while True:
            m = (self.salt[self.jp, 0] ^ c[None]) * np.uint64(0x9E3779B97F4A7C15)
            m = (m ^ (m >> np.uint64(31))) * np.uint64(0xBF58476D1CE4E5B9) + self.salt[self.jp, 1]
            m ^= m >> np.uint64(29)
            c = c * np.uint64(0x94D049BB133111EB) + (m * m + m).sum(1, dtype=np.uint64)
            n = len(np.unique(c))
            if n == k:
                return c
            k = n


def isometries(a, cap=5000):
    """All permutations of the vectors that preserve colours and inner products."""
    out, nodes = [], 0
    c0 = a.refine(a.start)

    def go(c, d):
        nonlocal nodes
        nodes += 1
        if len(out) >= cap or nodes > 20 * cap:
            return
        if (np.sort(c) != np.sort(d)).any():
            return
        u, n = np.unique(c, return_counts=True)
        if len(u) == len(c):
            p = np.empty(len(c), int)
            p[np.argsort(c)] = np.argsort(d)
            if (a.ip[np.ix_(p, p)] == a.ip).all():
                out.append(p)
            return
        x = u[n > 1][np.argmin(n[n > 1])]
        i = np.flatnonzero(c == x)[0]
        e = c.copy()
        e[i] ^= np.uint64(12345678901)
        e = a.refine(e)
        for j in np.flatnonzero(d == x):
            f = d.copy()
            f[j] ^= np.uint64(12345678901)
            go(e, a.refine(f))
    go(c0, c0)
    return out, nodes, len(np.unique(c0))


def study(right, i, r):
    f = ff.fields(right, r)
    lift = iy.Hit.lift
    b = (lift.big @ lift.proj22) * iy.FLAT
    h, y = f.halves, f.y
    hid = f.roots[(np.abs(f.roots @ np.vstack([h, y]).T) < 1e-5).all(1)]
    pos = hid[hid @ ru.GEN > 0]
    at = {tuple(np.round(x, 4) + 0.) for x in pos}
    simple = np.array([x for x in pos if not any(tuple(np.round(x - z, 4) + 0.) in at for z in pos)]).reshape(-1, 22)
    # different charges by sector, with multiplicity
    key = Counter(zip(f.k.tolist(), map(tuple, (np.round(f.p @ b.T * 36).astype(int)).tolist()), strict=True))
    binv = np.linalg.inv(b.T) / 36
    ks = list(key)
    p = np.array([z[1] for z in ks]) @ binv
    sm = np.round(np.stack([p @ (h[1] + h[3]), p @ (h[0] + h[2]), p @ (h[4] + h[5]), 6 * p @ y], 1)).astype(int)
    lab = [("f", z[0], key[z], *s) for z, s in zip(ks, sm.tolist(), strict=True)]
    others = f.roots[(np.abs(f.roots @ np.vstack([h, y]).T) > 1e-5).any(1)]
    os = np.round(np.stack([others @ (h[1] + h[3]), others @ (h[0] + h[2]), others @ (h[4] + h[5]), 6 * others @ y], 1)).astype(int)
    v = np.vstack([p, h, simple, others])
    lab += [("a",), ("b",), ("a",), ("b",), ("w",), ("w",)] + [("s",)] * len(simple) + [("r", *s) for s in os.tolist()]
    num = {x: k + 1 for k, x in enumerate(sorted(set(lab), key=str))}
    c = np.array([num[x] * 7919 for x in lab], np.uint64)
    cfg = Config(v, c)
    ps, nodes, colours = isometries(cfg)
    rec = {"entry": i, "name": f.name, "rank": int(np.linalg.matrix_rank(v, tol=1e-6)), "vectors": len(v), "colours": colours, "isometries": len(ps), "nodes": nodes}
    stat, keep = Counter(), []
    pin = np.linalg.pinv(v)
    dual = np.linalg.inv(b @ b.T) @ b
    glue = lambda t: np.round(3 * (dual @ t)).astype(int) % 3                                                        # noqa: E731
    for q in ps:
        g = (pin @ v[q]).T                                                    # g v_i = v_q(i)
        assert np.abs(v @ g.T - v[q]).max() < 1e-5
        integral = np.abs((m := b @ g.T @ dual.T) - np.round(m)).max() < 1e-5
        if not integral:
            stat["not an isometry of L'"] += 1
            continue
        s = {tuple(glue(g @ t - e * t)) == (0,) * 22 for t in dual for e in (1,)}
        kind = "keeps glue" if s == {True} else "inverts glue"
        w = b @ (g @ f.v - f.v)
        fix = np.abs(w - np.round(w)).max() < 1e-5
        one = np.abs(g - np.eye(22)).max() < 1e-6
        k = "identity" if one else f"{kind}; V {'fixed' if fix else 'moved'}"
        stat[k] += 1
        if kind == "inverts glue" and fix:
            keep.append(np.round(b @ g.T @ dual.T).astype(int).tolist())
    rec["kinds"] = dict(stat)
    rec["g"] = keep[:4]
    return rec


if __name__ == "__main__":
    right, es = ru.Right(), ff.entries()
    for i in [int(x) for x in sys.argv[2:]] or range(len(es)):
        t0 = time.time()
        r = study(right, i, es[i])
        with open(sys.argv[1], "a", newline="\n") as o:
            o.write(json.dumps(r) + "\n")
        print({k: v for k, v in r.items() if k != "g"}, round(time.time() - t0, 1), round(ff.memory()), "MB", flush=True)
        ff.guard()
