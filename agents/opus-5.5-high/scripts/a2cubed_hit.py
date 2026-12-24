"""Three-family rows of a2cubed_scan.py: full light content, and the exact engine (task a2cubed).

`table LOG OUT`   every row with three complete families outside SU(5): all charged left-handed
fermions
                  of the index sectors as SU(3) x SU(2) x U(1)_Y multiplets, vectors with Standard
                  Model
                  charge beyond its own, breaking by neutral scalars; one line per distinct content,
                  fewest charged pairs first. (States and conjugates with the same charge in the
                  same
                  sector cancel here: the engine gives the full count.)
`engine OUT LINE...`  the engine: charge by charge against the index, the full table, all vectors
with the
                  neutral ones, N, tachyons, closure, Green-Schwarz. Appends to data/a2cubed.json.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE ...
"""

import json
import sys
from collections import Counter
from pathlib import Path

import a2cubed_index as ai
import a2cubed_lattices as al
import a2cubed_scan as sc
import numpy as np

DATA = Path(__file__).parents[1] / "data/a2cubed.json"
WEIGHTS = {  # weights of the colour representations in Dynkin labels
    (0, 0): [(0, 0)],
    (1, 0): [(1, 0), (-1, 1), (0, -1)],
    (0, 1): [(0, 1), (1, -1), (-1, 0)],
    (1, 1): [(1, 1), (-1, 2), (2, -1), (0, 0), (0, 0), (1, -2), (-2, 1), (-1, -1)],
    (2, 0): [(2, 0), (0, 1), (-2, 2), (1, -1), (-1, 0), (0, -2)],
    (0, 2): [(0, 2), (1, 0), (2, -2), (-1, 1), (0, -1), (-2, 0)],
}


def rebuild(row, lats=None):
    base = (lats or list(al.cases().values()))[row["case"]]
    if row["delta"] is None:
        lat = base
    else:
        d = np.array(row["delta"]) / 12
        lat = al.Lat(base.kinds, base.code, base.perm, base.sign, d)
    h, s, fr = (np.round(432 * np.array(row[k])) / 432 for k in ("h", "s", "frame"))
    assert all(
        np.abs(a - np.array(row[k])).max() < 1e-6 for a, k in ((h, "h"), (s, "s"), (fr, "frame"))
    )
    return lat, h, s, fr


def labels(lat, q, fr):
    a, b, w, f = fr
    lab = [2 * lat.ip(q, x) for x in (a, b, w)]
    y = 6 * lat.ip(q, f) - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
    x = np.stack([*lab, y], 1)
    z = np.round(x).astype(int)
    assert np.abs(x - z).max(initial=0) < 1e-3, "6 Y or a label not an integer"
    return z


def multiplets(lat, q, n, fr):
    """{(l1, l2, 2T, 6Y): number} of left-handed multiplets; asserts that nothing is left over."""
    c = Counter()
    for t, k in zip(labels(lat, q, fr).tolist(), n, strict=True):
        c[tuple(t)] += float(k)
    assert all(abs(k - round(k)) < 1e-4 for k in c.values())
    c = Counter({t: round(k) for t, k in c.items()})
    out = {}
    tops = [t for t in c if t[0] >= 0 and t[1] >= 0 and t[2] >= 0]
    for t in sorted(tops, key=lambda t: (-t[0] - t[1], -t[2])):
        k = c[t]
        if not k:
            continue
        assert k > 0, (t, k)
        out[t] = k
        for u in WEIGHTS[t[:2]]:
            for z in range(-t[2], t[2] + 1, 2):
                c[(*u, z, t[3])] -= k
    assert not any(c.values()), "incomplete multiplet"
    return out


def bar(t):
    return t[1], t[0], t[2], -t[3]


def pairs(tab):
    """{multiplet (net > 0 side or the larger label): [left, conjugate]}, neutral singlets left
    out."""
    out = {}
    for t in {*tab, *map(bar, tab)}:
        u = bar(t)
        if t == u == (0, 0, 0, 0):
            continue
        a, b = tab.get(t, 0), tab.get(u, 0)
        if a > b or (a == b and t >= u):
            out[t] = [a, b]
    return dict(sorted(out.items(), reverse=True))


def fractional(t):
    """Electric charge T3 + Y not an integer after colour neutralisation."""
    return bool((t[3] + 3 * t[2] - 2 * (t[0] - t[1])) % 6)


def gauge(lat, m, fr, q):
    """Roots with Standard Model charge beyond its own 8, and those left when all the neutral
    scalars
    take a value; rank left."""
    r = m.roots()
    sm = labels_r(lat, r, fr)
    own = sc.in_span(lat, r, fr)
    z = labels(lat, q, fr)
    s = np.unique(np.round(q[~z.any(1)], 6), axis=0)
    s = s[np.abs(s).max(1, initial=0) > 1e-6]
    keep = np.abs(lat.ip(r, s)).max(1, initial=0) < 1e-5 if len(s) else np.ones(len(r), bool)
    rank = lat.r - (np.linalg.matrix_rank(lat.euclid(s), tol=1e-5) if len(s) else 0)
    return {
        "roots in the span of the SM charges": own,
        "roots with SM charge beyond the SM": int(sm.sum()) - 8,
        "after all neutral scalars": [int((keep & sm).sum()) - 8, int(keep.sum()), int(rank)],
        "neutral charged scalars": len(s),
    }


def labels_r(lat, r, fr):
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    assert abs(lat.ip(y, y) - 5 / 3) < 1e-6  # k_Y = 10/3
    return np.abs(np.stack([lat.ip(r, x) for x in (a, b, w, y)], 1)).max(1) > 1e-5


def left_handed(m):
    """Charged left-handed fermions without gauginos of the index sectors, up to a total
    conjugation."""
    q, n = [], []
    for g in ai.HALF:
        for x in (0, 1):
            a, b = m.sector(g, x)
            # inverse of (g, x): the CPT image; for g = 1 both halves are in the list
            q.append(a * np.sign(b)[:, None])
            n.append(np.abs(b) * (0.5 if g == (0, 0) else 1))
    q, n = np.vstack(q), np.concatenate(n)
    return q[n > 1e-6], n[n > 1e-6]


def orient(tab):
    """Three families as (3, 2)_{1/6}: conjugate the table if they are mirrored."""
    a = tab.get((0, 1, 1, 1), 0) - tab.get((1, 0, 1, -1), 0)
    return tab if a > 0 else {bar(t): k for t, k in tab.items()}


def table(log, out):
    seen, stat, lats = {}, Counter(), list(al.cases().values())
    for i, line in enumerate(open(log, encoding="utf8")):
        row = json.loads(line)
        if not (row["families"] == 3 and row["outside SU(5)"]):
            continue
        stat["rows"] += 1
        lat, h, s, fr = rebuild(row, lats)
        m = ai.Index(lat, h, s, row["kappa"])
        q, n = left_handed(m)
        tab = pairs(orient(multiplets(lat, q, n, fr)))
        net = sorted(a - b for a, b in tab.values() if a != b)
        assert net == [3] * 5, net
        assert not any(map(fractional, tab))
        g = gauge(lat, m, fr, q)
        key = row["case"], str(tab), str(row["group [rank, roots, level, short]"])
        if key in seen:
            seen[key]["times"] += 1
            continue
        seen[key] = {
            "line": i,
            "times": 1,
            "charged pairs": sum(b if a != b else a for a, b in tab.values()),
            "table": {str(t): v for t, v in tab.items()},
            **g,
            "row": row,
        }
    res = sorted(seen.values(), key=lambda t: t["charged pairs"])
    with open(out, "w", encoding="utf8") as fo:
        fo.writelines(json.dumps(x) + "\n" for x in res)
    for x in res:
        print(
            x["line"], "case", x["row"]["case"], "x", x["times"], "pairs", x["charged pairs"],
            x["roots with SM charge beyond the SM"], x["after all neutral scalars"],
            x["row"]["group [rank, roots, level, short]"], x["table"],
        )  # fmt: skip
    print(dict(stat), "distinct", len(res))


def engine(out, *lines):
    import a2cubed_engine as en

    rows = [json.loads(x) for x in open(out, encoding="utf8")]
    for i in map(int, lines):
        x = rows[i]
        lat, h, s, fr = rebuild(x["row"])
        kappa = x["row"]["kappa"]
        m = en.Model(lat, h, s)
        for ch in en.torsion(m, lat, h, s, kappa):
            res, spec, weyl, m = en.compare(lat, h, s, ch, closure=False, m=m)[0]
            if res["engine minus index, kappa = 0, 1, 2"][kappa] == 0:
                break
        else:
            raise SystemExit("no torsion agrees")
        vec = Counter()
        for g, st in spec.items():
            for (c, r, _), k in st.items():
                if r[0] == 1 and not any(r[1:]):
                    vec[c] += k * (1 if en.PAIRED[g] == g else 2)
        left = Counter(weyl)
        left.subtract(vec)  # one gaugino per vector
        assert min(left.values()) >= 0
        neutral = sum(k for c, k in left.items() if not any(c))
        left = {c: k for c, k in left.items() if k and any(c)}
        q, n = en.charges(m, list(left)), np.array(list(left.values()), float)
        tab = pairs(orient(multiplets(lat, q, n, fr)))
        rec = {
            "row": x["row"],
            "engine": res,
            "neutral chiral multiplets": neutral,
            "charged left-handed fermions": int(n.sum()),
            "multiplets (l1, l2, 2T, 6Y): [left, conjugate]": {str(t): v for t, v in tab.items()},
            "exactly three net families": sorted(a - b for a, b in tab.values() if a != b)
            == [3] * 5,
            "fractional electric charges": sum(map(fractional, tab)),
            "Green-Schwarz defect": float(ai.gs(lat, q, n)),
            **gauge(lat, ai.Index(lat, h, s, x["row"]["kappa"]), fr, q),
        }
        rec["closure defect"] = m.closure(
            [((0, 1), (4, 0)), ((4, 1), (0, 2)), ((0, 1), (1, 0)), ((3, 1), (1, 0))]
        )
        rec["tachyons"] = sum(
            sum(v.values()) * (1 if en.PAIRED[g] == g else 2)
            for g, v in en.spectrum(m, True, True).items()
        )
        print(json.dumps({k: v for k, v in rec.items() if k != "row"}), flush=True)
        data = json.loads(DATA.read_text()) if DATA.exists() else {}
        data.setdefault("three families", []).append(rec)
        DATA.write_text(json.dumps(data, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    {"table": table, "engine": engine}[sys.argv[1]](*sys.argv[2:])
