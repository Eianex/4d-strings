r"""Diagonal colour and weak on the order-2 neighbours of rank 12 and 10 (task rank12-order2).

A subgroup SU(3) or SU(2) of level 2 is either a root subgroup of level 2 (coroot 2a, a^2 = 1) or
the diagonal of two orthogonal ones of level 1 (coroot a + a', a^2 = a'^2 = 2). `rank12_order2.py`
reads the first kind; here at least one of the two is diagonal. F in I, F^2 = 4, F.h integer and
F.a = 1, F.b = 0, F.w = 1 for every half (colour roots a, b with a.b = -1; weak root w), so that
each half commutes with 6 Y = 6 F - 4 A - 2 B - 3 W; k = (2, 2, 10/3).
One frame per orbit of the unbroken Weyl group: F dominant, then every root dominant for the
roots orthogonal to all the vectors chosen before (stabilisers of points are reflection groups).
Only lattices with different fingerprints are read (equal ones gave equal tables in `one`).
Run: python FILE scan ONE.jsonl OUT.jsonl
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import quotient_three_rank12 as q3
import rank12_order2 as r2

EPS = 1e-6


class Frames:
    def __init__(self, lat, h6):
        self.lat, gi = lat, lat.gi
        rt, n = q3.roots_at(lat, h6)
        self.rt, self.n = rt, n
        v = np.random.default_rng(1).normal(size=len(gi)) @ gi
        self.pos = rt[rt @ v > 0]
        f = lat.f4[np.abs((y := lat.f4 @ gi @ np.array(h6) / 6) - np.round(y)) < EPS]
        self.f = f[(f @ gi @ self.pos.T > -EPS).all(1)] if len(f) else f
        self.ip = np.round(rt @ gi @ rt.T, 4)
        self.pp = np.round(rt @ gi @ self.pos.T, 4)            # root . positive root

    def pick(self, cand, free):
        """One of each orbit: cand dominant for the positive roots flagged free."""
        return [i for i in cand if (self.pp[i, free] > -EPS).all()]

    def chain(self, f, kinds):
        """Tuples of root indices: colour (a, b[, a', b']), weak (w[, w'])."""
        fr = np.round(self.rt @ self.lat.gi @ f, 4)
        fp = np.round(self.pos @ self.lat.gi @ f, 4)
        lev = {1: self.n == 2, 2: self.n == 1}
        steps = [("a", k) for k in range(len(kinds[0]))] + [("w", k) for k in range(len(kinds[1]))]

        def go(m, done, free):
            if m == len(steps):
                yield tuple(done)
                return
            what, k = steps[m]
            level = kinds[0 if what == "a" else 1][k]
            ok = lev[level] & (fr == 1)
            for i in done:
                ok = ok & (self.ip[i] == 0)
            for i in self.pick(np.flatnonzero(ok), free):
                fa = free & (self.pp[i] == 0)
                if what == "w":
                    yield from go(m + 1, [*done, i], fa)
                    continue
                ok = lev[level] & (fr == 0) & (self.ip[i] == -self.n[i] / 2)
                for j in done:
                    ok = ok & (self.ip[j] == 0)
                for j in self.pick(np.flatnonzero(ok), fa):
                    yield from go(m + 1, [*done, i, j], fa & (self.pp[j] == 0))
        yield from go(0, [], fp == 0)


KINDS = {"diag, root": ((1, 1), (2,)), "root, diag": ((2,), (1, 1)), "diag, diag": ((1, 1), (1, 1)),
         "root, root": ((2,), (2,))}


def scan(lat, h6, kinds=("diag, root", "root, diag", "diag, diag")):
    """[(kind, F, roots, (Q, u, d, L, e), net exotics)] of every frame, one per content."""
    fr = Frames(lat, h6)
    if not len(fr.f):
        return []
    tot = Counter()
    for c in lat.count(h6).values():
        tot.update(c)
    tot = {q: k for q, k in q3.net(tot).items() if abs(k) > EPS}
    q = np.array(list(tot)).reshape(-1, len(lat.gi)) / 72 @ lat.gin
    k = np.array([*tot.values()]) / 2
    qr, qf = q @ lat.gi @ fr.rt.T, 6 * q @ lat.gi @ fr.f.T
    out, seen = [], set()
    for s, f in enumerate(fr.f):
        for kind in kinds:
            kc, kw = KINDS[kind]
            for t in fr.chain(f, (kc, kw)):
                m = 2 * len(kc)
                scale = 2 if len(kc) == 1 else 1
                a, b = (scale * qr[:, t[i:m:2]].sum(1) for i in (0, 1))
                w = (2 if len(kw) == 1 else 1) * qr[:, t[m:]].sum(1)
                lab = np.round(np.stack([a, b, w], 1)).astype(int)
                y = np.round(qf[:, s] - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2], 3)
                ck = hash((lab.tobytes(), y.tobytes()))
                if ck in seen:
                    continue
                seen.add(ck)
                d = q3.zi.content(lab, y, k)
                v = [round(d.get(x, 0) - d.get((x[1], x[0], x[2], -x[3]), 0)) for x in q3.FAM]
                ex = sum(x not in q3.FAM and (x[1], x[0], x[2], -x[3]) not in q3.FAM for x in d)
                sg = -1 if v[0] < 0 or v[0] == 0 and v[4] < 0 else 1
                out.append((kind, f.tolist(), t, tuple(sg * x for x in v), ex))
    return out


def main(src, path):
    path, seen, pars = Path(path), set(), {}
    done = {json.loads(x)["fingerprint"] for x in path.read_text().splitlines()
            } if path.exists() else set()
    for row in map(json.loads, Path(src).read_text().splitlines()):
        fp = row.get("fingerprint")
        if not fp or fp in seen:
            continue
        seen.add(fp)
        if fp in done:
            continue
        t0, key = time.time(), tuple(row["id"][:4])
        if key not in pars:
            pars = {key: q3.Lattice(key[0], q3.TYPES[key])}
        lat = pars[key]
        for c in row.get("chain") or [row["c"]]:
            lat = r2.Neighbour(lat, c)
        # true rank: no root of Gamma' projects to zero, so no neutral current beyond I
        pr = lat.x @ lat.g @ lat.i.T
        assert np.abs(pr).max(1).min() > EPS
        stat, hits, spread, hs = Counter(), [], Counter(), r2.Shifts(lat).out
        for h6 in hs:
            rows = scan(lat, h6)
            for kind in {r[0] for r in rows}:
                stat[kind, "classes with a frame"] += 1
            for kind, n in {(r[0], r[3][0]) for r in rows if not r[4] and len(set(r[3])) == 1}:
                stat[kind, n] += 1
            for r in rows:
                spread[r[0]] += 1
                if not r[4] and set(r[3]) == {3}:
                    hits.append({"6 h": h6, "kind": r[0], "F": r[1],
                                 "roots": [int(i) for i in r[2]]})
        out = {"fingerprint": fp, "id": row["id"], "c": row.get("chain") or row["c"],
               "classes": len(hs),
               "contents": dict(spread), "table": [[*k, v] for k, v in stat.items()], "hits": hits,
               "seconds": round(time.time() - t0, 1)}
        with path.open("a", encoding="utf8", newline="\n") as fh:
            fh.write(json.dumps(out) + "\n")
        print(row["id"], len(hs), dict(spread), dict(stat), "hits", len(hits), out["seconds"],
              flush=True)


if __name__ == "__main__":
    main(*sys.argv[2:])
