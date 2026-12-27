"""Three-family hits of z6ii_rest_scan.py: full charged content by sector eta^b (index program).

Per distinct model (gauge group, content): is every root with Standard Model charge inside
SU(3) x SU(2) (`other roots`), chiral multiplets as {(l1, l2, 2T, 6Y): [number by sector]},
vector-like pairs, octets and weak triplets by sector, the test of the vevs of SM singlets
(`breaking` of e6_z6i_scan.py: 8 roots left = Standard Model; it is NOT a flatness test).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE OUT.json LOG [LOG ...]
"""

import json
import sys
from collections import Counter, defaultdict

import e6_next_class as nc
import e6_z6i_scan as sc
import numpy as np
import z3xz6_index as zx
import z6ii_rest_index as zr

NAMES = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L",
         (0, 0, 0, 6): "e"}


def multiplets(q, n, fr, zero):
    """{(l1, l2, 2T, 6Y): number} of left-handed fields (not net); zero: neutral states."""
    a, b, r, f = fr
    q, n = np.vstack([q, np.zeros((1, 18))]), np.append(n, zero)
    lab = np.round(np.stack([2 * q @ a, 2 * q @ b, 2 * q @ r], 1)).astype(int)
    y = 6 * q @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
    assert np.abs(y - np.round(y)).max(initial=0) < 1e-4
    return nc.multiplets(lab, np.round(y), n)


def model(row):
    d, h = (np.array(row[k]) / 216 for k in ("216 d", "216 h"))
    dl = None if row["216 delta"] is None else np.array(row["216 delta"]) / 216
    return zr.Model(row["case"], d, h, row["k"], dl)


def labels(m, q):
    """Exact integer labels of charges: (unique rows, index of each charge)."""
    y = 72 * q @ zx.basis(m.case).T
    z = np.round(y).astype(np.int64)
    assert np.abs(y - z).max() < 1e-3
    u, inv = np.unique(z, axis=0, return_inverse=True)
    return u, inv.ravel()


def fields(m):
    """{(a, b): (charges, numbers)} of the left-handed chiral fields, gauginos removed."""
    out = {}
    for a in (0, 1):
        for b in range(6):
            q, n = m.states(a, b, -0.5)
            q, n = sc.euclid(q[n > 0]), n[n > 0]
            if len(q):
                key, inv = labels(m, q)
                w = np.bincount(inv, n)
                p, _, ph, x = m.left(a, 0)
                p = sc.euclid(p[zr.near(ph) & (x > 0)]) if b == 0 else []
                index = {tuple(t): i for i, t in enumerate(key.tolist())}
                for t in {tuple(t) for t in labels(m, p)[0].tolist()} if len(p) else ():
                    w[index[t]] -= 1
                assert (np.abs(w - np.round(w)) < 1e-6).all() and w.min() > -1e-6
                first = np.zeros(len(key), int)
                first[inv[::-1]] = np.arange(len(q))[::-1]
                q, n = q[first][w > 0.5], np.round(w[w > 0.5])
            out[a, b] = q, n
    return out


def analyse(row):
    m = model(row)
    r, neutral = m.vectors()
    fr = [np.array(x) for x in row["frame"]]
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    sm = np.array([a, b, w, y])
    charged = int((np.abs(r @ sm.T).max(1) > 1e-4).sum())
    by = fields(m)
    con = defaultdict(dict)
    for s in range(6):  # roots of the sector x join (0, b) and (1, b): only b labels a multiplet
        q, n = (np.concatenate([by[a_, s][i] for a_ in (0, 1)]) for i in (0, 1))
        zero = sum(m.neutral(a_, s, -0.5) for a_ in (0, 1)) - 14 * (s == 0)  # Cartan gauginos
        if len(q) or zero:
            for k, v in multiplets(q, n, fr, zero).items():
                con[k][str(s)] = v
    tot = {k: sum(v.values()) for k, v in con.items()}
    if sum(tot.get(k, 0) - tot.get(nc.bar(k), 0) for k in NAMES) < 0:
        con = {nc.bar(k): v for k, v in con.items()}
        tot = {nc.bar(k): v for k, v in tot.items()}
    net = {k: v - tot.get(nc.bar(k), 0) for k, v in tot.items()}
    exact = {k: v for k, v in net.items() if v > 0} == {k: 3 for k in NAMES}
    pairs = {NAMES.get(k, str(k)): min(v, tot.get(nc.bar(k), 0)) for k, v in tot.items()
             if k != nc.bar(k) and (k in NAMES or (nc.bar(k) not in NAMES and k > nc.bar(k)))}
    lh = {"all": Counter({tuple(x): 1 for q, _ in by.values() for x in q})}
    left = sc.breaking(lh, r, fr)
    return {"case": row["case"], "neighbour": row["216 delta"] is not None, "group": row["group"],
            "neutral vectors besides 14": neutral,
            "three exact": exact, "other roots with SM charge": charged - 8,
            "pairs": {k: v for k, v in sorted(pairs.items()) if v},
            "octets by sector": con.get((1, 1, 0, 0), {}),
            "weak triplets by sector": con.get((0, 0, 2, 0), {}),
            "SM singlets": tot.get((0, 0, 0, 0), 0),
            "by sector": {NAMES.get(k, str(k)): v for k, v in sorted(con.items()) if any(k)},
            "SM-charged roots, rank left by all singlets": list(left[1:]),
            "row": {k: row[k] for k in ("case", "k", "216 d", "216 h", "216 delta", "frame")}}


def main(out, *logs):
    seen = {}
    for log in logs:
        for line in open(log, encoding="utf8"):
            row = json.loads(line)
            if row["families"] != 3 or not row["outside SU(5)"]:
                continue
            x = analyse(row)
            key = json.dumps([x[k] for k in ("group", "other roots with SM charge", "by sector")],
                             sort_keys=True)
            seen.setdefault(key, {**x, "times": 0})["times"] += 1
    res = sorted(seen.values(), key=lambda x: (x["other roots with SM charge"],
                                               sum(x["pairs"].values())))
    for x in res:
        print(json.dumps({k: v for k, v in x.items() if k not in ("row", "by sector")}), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write("[\n" + ",\n".join(json.dumps(x) for x in res) + "\n]\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
