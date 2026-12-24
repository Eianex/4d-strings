# ruff: noqa: E501
"""Can the group with an e-type (or u-type) vector survive the Fayet-Iliopoulos vevs? (skeptic-3)

For models whose gauge group has a root with the charges of e^c (or u^c), i.e. an SU(2)_R: is there a D-flat set of
vevs, neutral under SU(3) x SU(2) x U(1)_Y and under that root, with the Fayet-Iliopoulos term cancelled? If so the
vector may be much lighter than M_s, its mass being set by a second, smaller vev. Cartan D-terms, exact fractions for
the answer "yes" (a rational point) are not computed: linear program with residual below 1e-9.
Then the ranks of the mass matrices with those vevs alone, up to three of them (upper bounds).
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE DEFINITIONS.json ROW:TORSION[:ORDER] ...   or   FILE a2cubed_wide.json KEY ...
"""

import json
import random
import sys
from collections import Counter, defaultdict

import a2cubed_check_models as cm
import numpy as np
from scipy.optimize import linprog
from skeptic3_masses import P, rank_p

PAIRS = {"Q": ((0, 1, 1, 1), (0, -1, -1, -1)), "u": ((1, 0, 0, -4), (-1, 0, 0, 4)), "d": ((1, 0, 0, 2), (-1, 0, 0, -2)),
         "L": ((0, 0, 1, 3), (0, 0, -1, -3)), "e": ((0, 0, 0, 6), (0, 0, 0, -6))}


def ranks(sp, lat, fr, y, root, kmax=3):
    """Largest rank of every mass matrix with vevs neutral under the Standard Model and under `root`: charges, sectors
    and H-momentum only (necessary rules), one free coefficient per product of components."""
    st = [(np.array(q), g, np.array([3 - z for z in r[1:]]) // 1) for g, (t, _) in sp.spectrum.items() for (q, r), n in t.items() if r[0] == -3 for _ in range(n)]
    # gauginos carry no pair charges and would only add spurious singlets of charge zero: dropped below
    q = np.array([s[0] for s in st])
    lab = np.round(np.stack([2 * lat.ip(q / 432, x) for x in fr[:3]] + [6 * lat.ip(q / 432, y)], 1)).astype(int)
    on = [i for i in range(len(st)) if not lab[i].any() and q[i].any() and abs(lat.ip(q[i] / 432, root)) < 1e-6 and tuple(np.round(q[i])) not in sp.gauge]
    h = np.random.default_rng(1).integers(-(2**55), 2**55, 22)
    hq = [int(v) for v in q.astype(object) @ h.astype(object)]
    rnd = random.Random(2)
    val = {i: rnd.randrange(1, P) for i in on}
    prod = defaultdict(list)  # sum of hashes -> (sector sum, H sum, product, k)
    level = [(0, (0, 0), np.zeros(3, int), 1, -1)]
    for k in range(1, kmax + 1):
        new = []
        for s, g, r, v, last in level:
            for a in range(max(last, 0), len(on)):
                i = on[a]
                new.append((s + hq[i], (g[0] + st[i][1][0], g[1] + st[i][1][1]), r + st[i][2], v * val[i] % P, a))
        for s, g, r, v, _ in new:
            prod[s].append((g, r, v, k))
        level = new
    out = {}
    for name, (ta, tb) in PAIRS.items():
        a = [i for i in range(len(st)) if tuple(lab[i]) == ta and tuple(q[i]) not in sp.gauge]
        b = [i for i in range(len(st)) if tuple(lab[i]) == tb and tuple(q[i]) not in sp.gauge]
        res = []
        m = [[0] * len(b) for _ in a]
        for k in range(1, kmax + 1):
            for x, i in enumerate(a):
                for z, j in enumerate(b):
                    for g, r, v, kk in prod.get(-hq[i] - hq[j], ()):
                        if kk != k or (g[0] + st[i][1][0] + st[j][1][0]) % 6 or (g[1] + st[i][1][1] + st[j][1][1]) % 3:
                            continue
                        w = r + st[i][2] + st[j][2]
                        if (w % 6).any() or (w // 6 - 1).min() < 0:
                            continue
                        m[x][z] = (m[x][z] + v * rnd.randrange(1, P)) % P
            res.append(rank_p(m) if a and b else 0)
        out[name] = f"{len(a)} x {len(b)}: {res}"
    return out


def table(path, w):
    row, tor, *o = map(int, w.split(":"))
    _, _, mod, fr = next(iter(cm.models(path, row, (o[0] if o else 0,), (tor,), (0,))))
    return mod, fr


def wide(path, key):
    """A model of a2cubed_wide.json by its key."""
    d = json.load(open(path, encoding="utf8"))
    x = next(m for m in d["models"] if m["key"] == key)
    c = d["cases"][x["case"]]
    lat = cm.Left(c["blocks"], c["code"], c["perm"], c["sign"])
    r = cm.glue_vectors(lat)
    order, tor = x["engine (order of planes, torsion)"]
    h, s = (np.array(x[k], float) / 432 for k in ("432 h", "432 s"))
    fr = [np.array(v, float) / 432 for v in x["432 frame a, b, w, F"]]
    return cm.Model(lat, cm.a2cubed_right(), r if order == 0 else r[[1, 0, 2]], h, s, tor), fr


def study(path, w):
    mod, fr = wide(path, w) if ":" not in w else table(path, w)
    sp, lat = cm.Spectrum(mod), mod.lat
    a, b, wk, f = fr
    y = f - (4 * a + 2 * b) / 3 - wk
    q = np.array(list(sp.chiral), float) / 432
    n = np.array(list(sp.chiral.values()), float)
    lab = np.stack([2 * lat.ip(q, x) for x in (a, b, wk)] + [6 * lat.ip(q, y)], 1)
    r = np.array([x for x in sp.gauge if any(x)], float) / 432
    rl = np.round(np.stack([2 * lat.ip(r, x) for x in (a, b, wk)] + [6 * lat.ip(r, y)], 1)).astype(int)
    kinds = Counter(map(tuple, rl.tolist()))
    neutral = np.abs(lab).max(1) < 1e-6
    basis = np.linalg.svd(q)[2][: lat.r]
    t = n @ q @ basis.T
    for target, name in (((0, 0, 0, 6), "e"), ((1, 0, 0, -4), "u"), ((0, 1, 0, 4), "u")):
        for i in np.flatnonzero((rl == target).all(1)):
            ok = neutral & (np.abs(lat.ip(q, r[i])) < 1e-6) & (np.abs(q).max(1) > 1e-6)
            c = q[ok] @ basis.T
            s = linprog(np.zeros(len(c)), A_eq=c.T, b_eq=-t, bounds=(0, None), method="highs")
            res = "no D-flat set"
            if s.status == 0:
                # largest support: which singlets can be on
                on = np.zeros(len(c), bool)
                for j in range(len(c)):
                    if not on[j]:
                        z = np.zeros(len(c) + 1)
                        z[j] = -1
                        u = linprog(z, A_eq=np.hstack([c.T, t[:, None]]), b_eq=np.zeros(len(t)), bounds=(0, 1), method="highs")
                        if u.status == 0 and u.x[j] > 1e-7:
                            on |= u.x[:-1] > 1e-7
                rank = np.linalg.matrix_rank(c[on], tol=1e-6)
                left = np.abs(lat.ip(r, q[ok][on])).max(1) < 1e-6
                keep = Counter(map(tuple, rl[left].tolist()))
                res = f"D-flat, {int(on.sum())} of {len(c)} charges on, rank left {lat.r - rank}, roots left {int(left.sum())}: SM-charged beyond 8: { {k: v for k, v in keep.items() if k[3] or (k[0] == k[1] == 0 and k[2] and 0)} }"
            print(w, name, "root", i, f"norm {float(lat.ip(r[i], r[i])):.2f}", "|", res, "| residual", None if s.x is None else f"{np.abs(c.T @ s.x + t).max():.0e}", flush=True)
            if s.status == 0:
                print("    ranks with up to 1, 2, 3 of those vevs:", ranks(sp, lat, fr, y, r[i]), flush=True)
    print(w, "roots with hypercharge:", {k: v for k, v in kinds.items() if k[3]})


if __name__ == "__main__":
    for m in sys.argv[2:]:
        study(sys.argv[1], m)
