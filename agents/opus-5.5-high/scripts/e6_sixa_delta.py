"""The 6A classes with exchange divided further by one gauge shift delta of order p = 2 or 3.

theta = nu exp(2 pi i H.p) runs over the shift classes of e6_sixa_shifts.py that contain a 6A
element; delta is any point of order p of the torus that nu fixes (every commuting shift, a set
that contains the delta of the 6A frame). For each H: orbits of delta under the reflections that
fix H modulo I*; delta^2 even; all choices of discrete torsion (H + y, y in I*, y.delta = j/p);
theta of order 6 and level matched on the new lattice; then colour SU(3) and weak SU(2) at level 2,
F with F^2 = 4 and F.H, F.delta integer (k_Y/k_2 = 5/3, standard charges), SU(5) not forced; then
the net index with the Green-Schwarz relation as a check of each model.
Output: one line per class with counts, and one JSON row per distinct net content of a class.
Needs the files named in e6_sixa_shifts.py. p = 2: 2 minutes; p = 3: about 2 hours.
Run: python FILE SHIFTS.json P LOG [A | B]
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_index as zi
import e6_z6i_scan as s
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

EPS = 1e-6


def stabiliser(sp, c, g):
    """Conjugates of the generators that fix c.b/6 modulo I*."""
    out, todo = [], list(sp.gens)
    seen = {x.tobytes() for x in todo}
    while todo:
        x = todo.pop()
        t = (c @ x - c) @ g / 6
        if np.abs(t - np.round(t)).max() < EPS:
            out.append(x)
        for y in sp.gens:
            z = np.round(np.linalg.inv(y)).astype(int) @ x @ y
            if z.tobytes() not in seen:
                seen.add(z.tobytes())
                todo.append(z)
    return out


def orbits(p, gens, most=40):
    """Representatives of the orbits of (Z/p)^14 (some may be split if gens is cut to `most`)."""
    size, w = p**14, p ** np.arange(14)
    lab = np.arange(size, dtype=np.int32)
    if len(gens) > most:
        gens = [gens[i] for i in np.random.default_rng(2).permutation(len(gens))[:most]]
    for g in gens:
        q = np.empty(size, np.int32)
        for i in range(0, size, 200000):
            e = (np.arange(i, min(size, i + 200000))[:, None] // w) % p
            q[i:i + 200000] = ((e @ g) % p) @ w
        m = coo_matrix((np.ones(size, np.int8), (lab, lab[q])), shape=(size, size))
        lab = connected_components(m, directed=False)[1].astype(np.int32)[lab]
        first = np.full(size, size, np.int32)
        np.minimum.at(first, lab, np.arange(size, dtype=np.int32))
        lab = first[lab]
    return (np.flatnonzero(lab == np.arange(size))[:, None] // w) % p


def even(c, g, p):
    """A representative of c mod p with (c.b/p)^2 even, or None."""
    if (c @ g @ c) % (2 * p):
        return None
    if (c @ g @ c) % (2 * p * p):
        more = (c + p * t * x for x in np.eye(14, dtype=int) for t in range(1, p))
        return next((x for x in more if (x @ g @ x) % (2 * p * p) == 0), None)
    return c


def integral(x):
    return np.abs(x - np.round(x)).max() < EPS


def matched(lat, h):
    x, g = lat.dual, s.G24
    return integral(np.r_[3 * h @ g @ h, 3 * np.einsum("ni,ij,nj->n", x, g, x) + 6 * x @ g @ h,
                          (6 * x @ g @ x.T).ravel()])


def torsion(e, p, ginv):
    """Coefficients y of vectors of I* with y.delta = j/p, one for each j that occurs."""
    out = {0: np.zeros(14)}
    for i in range(14):
        for m in range(1, p):
            out.setdefault(int(m * e[i]) % p, m * ginv[i])
    return out.values()


def study(sp, lat, h, famb, feu):
    """(group, contents) of a model, or a word that says where it stops."""
    r = s.unbroken(lat, h)
    ok = np.abs((t := famb @ s.G24 @ h) - np.round(t)) < EPS
    fr = s.frames(r, feu[ok]) if ok.any() else []
    if not fr:
        return "no colour x weak x F"
    fr = [w for w, n in zip(fr, s.roots_in_span(r, fr), strict=True) if n == 8]
    if not fr:
        return "SU(5) forced"
    m = zi.Model(sp.case, h, lat.delta, lat.m)
    m.dd = lat.d1
    q, n = s.net_index(m)
    assert s.gs_defect(q, n, sp.b) < 1e-6 * max(1, n.sum()), "Green-Schwarz"
    comp = s.components(r[np.abs(r).max(1) > 1e-9])
    name = " x ".join(f"{s.label(*t[:2])}_{t[2]}" for t in comp)
    return name, {s.canon(s.reading(q, n, w)) for w in fr}


def plain(con):
    return [[list(a), b] for a, b in con]


def main(path, p, log, cases="AB", study=study, encode=plain):
    data, p, t0 = json.load(open(path)), int(p), time.time()
    for case in cases:
        sp = s.space(case)
        g, ginv = np.round(sp.g).astype(int), np.linalg.inv(sp.g)
        used = {}
        for name, v in data[case]["w"].items():
            for a, b, _ in v:
                used.setdefault((a, b), []).append(name)
        for row in data[case]["plain"]:
            key = tuple(row["key"])
            if key not in used:
                continue
            c = np.array(row["c"])
            stat, found = Counter(), set()
            for e in orbits(p, stabiliser(sp, c, g)):
                stat["orbits of delta"] += 1
                e = even(e.astype(int), g, p)
                if e is None or not e.any():
                    continue
                lat = s.Lattice(sp, e, p)
                famb = None
                for y in torsion(e, p, ginv):
                    h = (c / 6 + y) @ sp.b
                    if not integral(6 * h @ s.G24 @ lat.dual.T) or not matched(lat, h):
                        stat["not consistent"] += 1
                        continue
                    stat["models"] += 1
                    if famb is None:
                        famb, feu = lat.f_vectors()
                    res = study(sp, lat, h, famb, feu)
                    if isinstance(res, str):
                        stat[res] += 1
                        continue
                    stat["with net index"] += 1
                    for con in res[1] - found:
                        found.add(con)
                        with open(log, "a") as f:
                            f.write(json.dumps({
                                "case": case, "p": p, "class": key, "elements": used[key],
                                "216 h": np.round(216 * h).astype(int).tolist(),
                                "216 delta": np.round(216 * lat.delta).astype(int).tolist(),
                                "group": res[0], "D1": lat.d1,
                                "net": encode(con)}) + "\n")
            print(case, key, used[key], "p", p, dict(stat), "distinct contents", len(found),
                  round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
