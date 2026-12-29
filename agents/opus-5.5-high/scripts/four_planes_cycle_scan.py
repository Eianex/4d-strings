"""Every shift of the Z3 x Z3 string with a cycle of three E6 that keeps SU(3) x SU(2) at level 3.

Hypercharge of the unified group inside the diagonal E6: levels (3, 3, 5), see hypercharge().
Run: python four_planes_cycle_scan.py OUT.json
"""

import itertools
import json
import sys
from collections import Counter

import four_planes_cycle as cy
import four_planes_scan as sc
import four_planes_spectrum as sp
import numpy as np
from four_planes_engine import A2, E6, INV6, REPS6, e

REPS = [(0, 0), (0, 1), (1, 0), (1, 1), (1, 2)]
ZERO2, THIRD = np.zeros(2), np.array([1.0, 0.0]) / 3
SM_ROOTS = (*sc.COL, sc.LEFT[0])


def shifts():
    """All level-matched (s, u); u0 only matters modulo a third of a root."""
    free = [k * THIRD for k in (0, 1, -1)]
    s0s = [
        x
        for n in itertools.product(range(3), repeat=6)
        if sc.near_int(np.array([(x := np.array(n) @ INV6 / 3) @ E6 @ r for r in SM_ROOTS]))
    ]
    ss = [(a, b, c) for a in s0s for b in free for c in free]
    us = [(k * REPS6[1] / 3, b, c) for k in (0, 1, 2) for b in free for c in free]

    def whole(x):
        return abs(x - round(x)) < 1e-6

    ss = [s for s in ss if whole(1.5 * cy.dot(s, s))]
    us = [u for u in us if whole(1.5 * cy.dot(u, u))]
    return [(s, u) for s in ss for u in us if whole(3 * cy.dot(s, u))]


def index(model, tab):
    """[(torsion, charges, numbers)], conjugate sectors counted twice through their partners."""
    eps, orbit, bad = cy.phases(model, tab)
    if bad > 1e-6:
        return None
    parts = {}
    for g in REPS:
        p = []
        for o in (0, 1, 2):
            some = {k: v for k, v in eps.items() if k[0] == g and orbit[k] == o}
            p.append(cy.spectrum(g, some, model) if some else {})
        keys = sorted(set().union(*p))
        parts[g] = keys, [np.array([q.get(k, 0) for k in keys], complex) for q in p]
    good = list(itertools.product(range(0, 72, 4), repeat=2))
    for g in REPS:
        _, (a, b, c) = parts[g]
        keep = []
        for x1, x2 in good:
            v = a + e(x1 / 72) * b + e(x2 / 72) * c
            if not len(v) or abs(v - np.round(v.real)).max() < 1e-4:
                keep.append((x1, x2))
        good = keep
    out = []
    for x1, x2 in good:
        rows, nums = [], []
        for g in REPS:
            keys, (a, b, c) = parts[g]
            v = a + e(x1 / 72) * b + e(x2 / 72) * c
            n = np.round(v.real).astype(int)
            rows += [k for k, m in zip(keys, n, strict=True) if m]
            nums += [m * (1 if g == (0, 0) else 2) for m in n if m]
        out.append(((x1, x2), np.array(rows).reshape(-1, 10), np.array(nums)))
    return out


def anomaly(rows, nums, seed=0):
    rng = np.random.default_rng(seed)
    worst = 0
    for _ in range(4):
        z = rng.normal(size=6), rng.normal(size=2), rng.normal(size=2)
        q = rows[:, :6] @ E6 @ z[0] + rows[:, 6:8] @ A2 @ z[1] + rows[:, 8:] @ A2 @ z[2]
        t1, t3 = nums @ q, nums @ q**3 / 6
        worst = max(worst, abs(t3 - t1 * cy.dot(z, z) / 24) / (abs(nums) @ abs(q) ** 3 / 6))
    return worst


def hypercharge():
    """Y = K.y with y = t + w: t the T8 direction of the left SU(3) in E6, w a right weight.
    y^2 = 5/6, so k_Y = 6 y^2 = 5 at level 3 and k_Y / k_2 = 5/3."""
    r1, r2 = np.eye(6)[1], -np.array([1, 2, 2, 3, 2, 1.0])
    y = sc.T + (2 * r1 + r2) / 3
    assert abs(6 * y @ E6 @ y - 5) < 1e-9
    return y


def families(charges, y):
    """Net families of a set of charges (antiparticles included)."""
    k = np.array(list(charges))
    n = np.array(list(charges.values()))
    fake = np.concatenate([k[:, :6], np.zeros((len(k), 6))], axis=1)
    fake[:, 6:] = (k[:, :6] @ E6 @ (y - sc.T))[:, None] * INV6[0]
    return sc.read({a: b // 2 for a, b in sc.content(fake, n, np.eye(6)[0]).items()})


def main(path):
    first = (np.array([1, 0, 0, 0, 0, 0]) / 3, ZERO2, ZERO2), (np.zeros(6), ZERO2, ZERO2)
    tab, y = cy.table(first), hypercharge()
    models = shifts()
    print(len(models), "level-matched shifts", flush=True)
    stats, nets, kinds = Counter(), Counter(), {}
    for num, model in enumerate(models):
        found = index(model, tab)
        stats[f"{len(found)} torsions"] += 1
        for tor, rows, nums in found:
            stats["models"] += 1
            if len(rows) and anomaly(rows, nums) > 1e-3:
                stats["anomaly fails"] += 1
            alg, sec = sp.spectrum(model, tab, tor)
            c = Counter()
            for q, m in zip(map(tuple, rows), nums, strict=True):
                c[q] += int(m)
                c[tuple(-x + 0.0 for x in q)] -= int(m)
            net = families(c, y) if c else ("families", 0)
            nets[str(net)] += 1
            total = Counter()
            for m in sec.values():
                for lab, dims, _, n in m:
                    total["x".join(map(str, dims)) + "".join(f" {v}" for v in lab)] += n
            key = json.dumps([sorted(alg.names), alg.neutral, str(net), sorted(total.items())])
            kinds.setdefault(key, [0, num, [int(t) for t in tor]])[0] += 1
    out = []
    for key, (n, num, tor) in kinds.items():
        names, rank, net, total = json.loads(key)
        out.append(
            {
                "strings": n,
                "shift": num,
                "torsion": tor,
                "group": names,
                "rank": rank,
                "net": net,
                "left_handed": dict(total),
            }
        )
    out.sort(key=lambda x: (x["net"], x["group"]))
    head = {"level_matched": len(models), "stats": dict(stats), "nets": dict(nets.most_common())}
    with open(path, "w") as f:
        f.write(
            json.dumps(head)[:-1] + ', "spectra": [\n' + ",\n".join(map(json.dumps, out)) + "\n]}\n"
        )
    print(head, len(out), "spectra")


if __name__ == "__main__":
    main(sys.argv[1])
