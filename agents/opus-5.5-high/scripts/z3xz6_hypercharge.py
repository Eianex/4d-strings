"""Hypercharge of the candidates of z3xz6_levels.py (task z3xz6).

For each candidate, net 3 (3, 2) + 6 (3bar, 1) with colour and weak in separate factors: the
complete search
Search of e6_z6i_levels_y.py (branch local-z6i-levels) over every direction Y of the Cartan torus
with
k_Y <= 26/3, no charge quantisation assumed, orthogonal to the anomalous charge, that gives exactly
three
net families. Then, for the least k_Y: roots that carry Standard Model charge and are not colour or
weak
(0: nothing enlarges the group), what is left when all neutral scalars take a vev, and all the
content.
Needs e6_z6i_levels.py and e6_z6i_levels_y.py of that branch in the path.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;EXTRA python FILE LOG OUT
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_levels_y as ly
import e6_z6i_scan as sc
import numpy as np
import z3xz6_adjoint as za


class Hit:
    def __init__(self, r):
        self.m = za.model(r)
        fr = np.array(r["a, b, w"])
        self.k3, self.k2 = r["levels"]
        self.co = np.array([2 * z / (z @ z) for z in fr])
        sp, d = sc.space(r["case"]), r["216 delta"]
        c = np.zeros(14, int) if d is None else np.round(2 * np.array(d) / 216 @ sp.co).astype(int)
        self.lat = sc.Lattice(sp, c, 2)
        self.roots, self.neutral = self.m.vectors()
        q, n = self.m.left_handed()
        y = np.round(72 * q @ sc.euclid(sc.proj(self.lat.b)).T).astype(np.int64)
        _, i, j = np.unique(y, axis=0, return_index=True, return_inverse=True)
        self.q, self.n = q[i], np.round(np.bincount(j.ravel(), n)).astype(int)

    content, broken, y = ly.Hit.content, ly.Hit.broken, ly.Hit.y


def signature(x):
    g = np.vstack([x.co, x.n @ x.q])
    return hash(
        np.array(
            sorted(
                np.column_stack(
                    [x.n, np.round(np.abs(x.q @ x.q.T @ x.n), 1), np.round(np.abs(x.q @ g.T), 2)]
                ).tolist()
            )
        ).tobytes()
    )


def main(log, out):
    stat, done, t0 = Counter(), set(), time.time()
    for i, line in enumerate(open(log, encoding="utf8")):
        r = json.loads(line)
        stat["candidates"] += 1
        x = Hit(r)
        s = signature(x), r["group"]
        if s in done:
            stat["repeated"] += 1
            continue
        done.add(s)
        z = ly.Search(x)
        stat["different spectra"] += 1
        stat["search not complete"] += not z.full
        good = [
            f
            for f in sorted(z.found, key=lambda t: t[1] @ t[1])
            if ly.families(ly.net(x.content(f[1] @ f[0])))
        ]
        if not good:
            stat["no hypercharge"] += 1
            print(i, r["case"], r["levels"], r["group"], "no Y, nodes", z.nodes, z.full, flush=True)
            continue
        y = good[0][1] @ good[0][0]
        sm = np.vstack([x.co, y])
        extra = int((np.abs(x.roots @ sm.T).max(1) > 1e-4).sum()) - 8
        c = x.content(y)
        row = {
            **r,
            "row": i,
            "kY": round(2 * y @ y, 5),
            "Y": y.tolist(),
            "solutions": len(good),
            "free directions": 14 - len(good[0][1]),
            "roots with SM charge beyond the SM": extra,
            "(charged singlets, SM-charged roots left, rank left)": x.broken(y),
            "nodes": z.nodes,
            "multiplets": {
                str(t): [k, c.get(ly.bar(t), 0)]
                for t, k in sorted(c.items(), reverse=True)
                if t >= ly.bar(t) and t != (0, 0, 0, 0)
            },
        }
        stat["with hypercharge"] += 1
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(row) + "\n")
        print(
            "  Y",
            i,
            r["case"],
            r["levels"],
            r["group"],
            "kY",
            row["kY"],
            "extra roots",
            extra,
            x.broken(y),
            "neutral",
            x.neutral,
            row["multiplets"],
            flush=True,
        )
    print(dict(stat), round(time.time() - t0), "s")


if __name__ == "__main__":
    main(*sys.argv[1:])
