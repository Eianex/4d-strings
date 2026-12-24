"""A row of z3xz6_hypercharge.py in the exact engine of z3xz6_engine.py (task z3xz6).

Engine: all left-handed fermions charge by charge against the lattice count (the torsion that agrees
is named),
multiplets under SU(3) x SU(2) x U(1)_Y from the engine alone, all vectors, N, tachyons in every
sector, closure,
Green-Schwarz; the scalars are the partners of the fermions (N = 1). Multiplets by sector.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;EXTRA python FILE HYP_LOG LINE
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_levels_y as ly
import numpy as np
import z3xz6_engine as ze
import z3xz6_hypercharge as hy
import z3xz6_index as zx


def by_charge(q, n, case, sign=1):
    y = np.round(72 * sign * q @ zx.basis(case).T).astype(int)
    c = Counter()
    for x, k in zip(y.tolist(), n, strict=True):
        c[tuple(x)] += int(round(float(k)))
    return +c


class View:
    """Same reading functions as z3xz6_hypercharge.Hit for given charges and numbers."""

    def __init__(self, hit, q, n):
        self.co, self.q, self.n = hit.co, q, n

    content = ly.Hit.content


def main(log, line):
    r = json.loads(open(log, encoding="utf8").read().splitlines()[int(line)])
    t0, hit, y, case = time.time(), hy.Hit(r), np.array(r["Y"]), r["case"]
    h, s = np.array(r["216 h"]) / 216, np.array(r["216 s"]) / 216
    d = None if r["216 delta"] is None else np.array(r["216 delta"]) / 216
    m = ze.Model(case, h, s, 0, d)
    mine = by_charge(hit.q, hit.n, case)
    for ch in range(3):
        m.choice = ch
        spec = ze.spectrum(m)
        weyl, by = ze.fermions(spec)
        st = spec[0, 0]
        gaug = Counter()  # one gaugino per vector, all sectors g at rest
        vec = Counter()
        for g, x in spec.items():
            for (c, k, _), n in x.items():
                if k[0] == 1 and not any(k[1:]):
                    vec[c] += n * (1 if ze.PAIRED[g] == g else 2)
        gaug = vec
        left = Counter(weyl)
        left.subtract(gaug)
        assert min(left.values()) >= 0, "a vector without gaugino"
        zero = [c for c in left if not any(c)]
        neutral = sum(left.pop(c) for c in zero)
        left = +left
        q, n = ze.charges(m, list(left)), np.array(list(left.values()))
        diff = []
        for sg in (1, -1):
            e = by_charge(q, n, case, sg)
            diff.append(sum(abs(e[k] - mine[k]) for k in {*e, *mine}))
        print(
            "torsion", ch, "engine minus index over all left-handed fermions", min(diff), flush=True
        )
        if min(diff) == 0:
            break
    else:
        raise SystemExit("no torsion agrees")
    sg = 1 if diff[0] == 0 else -1
    c = View(hit, sg * q, n).content(y)
    table = {
        str(t): [int(k), int(c.get(ly.bar(t), 0))]
        for t, k in sorted({t: c.get(t, 0) for t in {*c, *map(ly.bar, c)}}.items(), reverse=True)
        if t >= ly.bar(t) and t != (0, 0, 0, 0)
    }
    sector = {}
    for g, w in by.items():
        w = Counter(w)
        if g in ((0, 0), (3, 0)):
            w.subtract({c0: k for c0, k in ze_vectors(spec, g).items()})
        w = +Counter({a: b for a, b in w.items() if any(a)})
        if w:
            z = View(hit, sg * ze.charges(m, list(w)), np.array(list(w.values()))).content(y)
            sector[str(g)] = {
                str(t): int(k)
                for t, k in sorted(z.items(), reverse=True)
                if t[:3] != (0, 0, 0) or t[3]
            }
    qn, nn = zx.merge(q, n.astype(float), case)
    n1 = sum(
        k
        for (a, b, p), k in st.items()
        if not any(a) and not p and b[0] == ze.HALF and len(set(b[1:])) == 1
    )
    cart = sum(k for (a, b, p), k in st.items() if not any(a) and not p and b[0] == 1)
    out = {
        "row": {
            k: r[k]
            for k in (
                "case",
                "216 h",
                "216 s",
                "kappa",
                "216 delta",
                "levels",
                "group",
                "kY",
                "Y",
                "a, b, w",
            )
        },
        "engine minus index": 0,
        "engine torsion": ch,
        "N": n1 / cart,
        "vectors": {
            "charged": sum(k for a, k in vec.items() if any(a)),
            "neutral": sum(k for a, k in vec.items() if not any(a)),
        },
        "neutral chiral multiplets": neutral,
        "charged left-handed fermions": int(n.sum()),
        "multiplets (l1, l2, 2T, 6Y): [left, conjugate]": table,
        "exactly three net families": bool(ly.families(ly.net(c))),
        "Green-Schwarz defect": float(zx.gs(case, qn, nn)),
        "Y on the anomalous charge": float(abs((n @ q) @ y)),
        "roots with SM charge beyond the SM": int(
            (np.abs(hit.roots @ np.vstack([hit.co, y]).T).max(1) > 1e-4).sum()
        )
        - 8,
        "breaking by neutral scalars": hit.broken(y),
        "by sector": sector,
    }
    print(json.dumps(out), round(time.time() - t0), "s", flush=True)
    out["closure defect"] = float(
        m.closure([((0, 1), (4, 0)), ((4, 1), (0, 2)), ((0, 1), (1, 0)), ((3, 1), (1, 0))])
    )
    print("closure", out["closure defect"], round(time.time() - t0), "s", flush=True)
    out["tachyons"] = sum(
        sum(v.values()) * (1 if ze.PAIRED[g] == g else 2) for g, v in ze.spectrum(m, True).items()
    )
    print("tachyons", out["tachyons"], round(time.time() - t0), "s", flush=True)
    data = json.loads(ze.DATA.read_text())
    data.setdefault("three families", []).append(out)
    ze.DATA.write_text(json.dumps(data, indent=1) + "\n", encoding="utf8")


def ze_vectors(spec, g):
    return {c: n for (c, k, _), n in spec[g].items() if k[0] == 1 and not any(k[1:])}


if __name__ == "__main__":
    main(*sys.argv[1:])
