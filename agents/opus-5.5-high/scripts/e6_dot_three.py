"""Three-family models of e6_dot_scan.py: unbroken group around the Standard Model and exotics.

rank FILE.jsonl ...    each different (lattice, levels, lift, h, colour, weak) with net (3,3,3,3,3):
                       simple factors that contain colour and weak, massless content, one line each
check [MODEL ...]      models of ../data/e6_dot_three_models.json (all if none is named):
                       spectrum by the Hamiltonian counter and by the exact engine (front_a3),
                       exact Green-Schwarz (front_b25), supersymmetries, tachyons, exotics
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE rank|check ...
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import e6_dot_lattices as dl
import e6_dot_scan as ds
import numpy as np
import verify_dot_lattices as vd

from strings4d import front_a3 as fa
from strings4d import front_b25 as b25

LAT = {}


def lattice(name):
    if name not in LAT:
        LAT.clear()
        LAT[name] = dl.Lattice(name)
    return LAT[name]


def shift(x, row):
    return (np.array(row["h3"]) / 3 + np.array(row["h2"]) / 2) @ x.b


def vectors(x, h):
    """Charges (orthonormal, projected on I) of the massless charged vectors."""
    ph = x.roots @ x.g @ h
    ok = np.where(x.fix, dl.is_int(ph), dl.is_int(2 * ph))
    q = x.roots[ok] @ x.ch
    q = q[np.abs(q).max(1) > 1e-6]
    return np.unique(np.round(q, 6) + 0., axis=0)


def factor(v, seed):
    """Roots of the simple factor connected with the root seed; (number, rank, number long)."""
    on = np.abs(v @ seed) > 1e-6
    while True:
        new = (np.abs(v @ v[on].T) > 1e-6).any(1)
        if (new == on).all():
            break
        on = new
    r = v[on]
    n2 = (r**2).sum(1)
    return len(r), int(np.linalg.matrix_rank(r, tol=1e-5)), int((n2 > n2.min() + .01).sum())


def frame(x, row):
    lev = row["levels"]
    e = [np.array(row[f"coroot {z}"]) @ x.b @ x.ch for z in "abw"]
    roots = [e[0] / lev[0], e[1] / lev[0], e[2] / lev[1]]
    return e, roots, np.array(row["F"]) @ x.b @ x.ch


def content(q, n, fr, step=6):
    """Counter {(l1, l2, lw, 6 Y): number} of left-handed highest weights. step = 6: F.q is an
    integer; step = 1: 6 F.q is an integer."""
    a, b, w, f = fr
    lab = [np.round(q @ t).astype(int) for t in (a, b, w)]
    y = np.round(6 / step * (q @ f)).astype(int) * step - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
    wt = Counter()
    for t, m in zip(zip(*lab, y, strict=True), n, strict=True):
        wt[tuple(map(int, t))] += m
    out = Counter()

    def mult(l1, l2, lw):
        """Weights of the small representations that occur."""
        c = {(0, 0): [(0, 0)], (1, 0): ds.TRIPLET[1, 0], (0, 1): ds.TRIPLET[0, 1],
             (1, 1): [(1, 1), (-1, 2), (2, -1), (0, 0), (0, 0), (1, -2), (-2, 1), (-1, -1)],
             (2, 0): [(2, 0), (0, 1), (-2, 2), (1, -1), (-1, 0), (0, -2)],
             (0, 2): [(0, 2), (1, 0), (2, -2), (-1, 1), (0, -1), (-2, 0)]}[l1, l2]
        return [(*u, k) for u in c for k in range(-lw, lw + 1, 2)]
    for t in sorted(wt, key=lambda t: (-t[0] - t[1], -t[2])):
        k = round(wt[t], 4)
        if min(t[:3]) < 0 or abs(k) < 1e-3 or t == (0, 0, 0, 0):
            continue
        assert k > 0, ("not a sum of representations", t, k)
        out[t] = int(round(k))
        assert abs(out[t] - k) < 1e-3
        for u in mult(*t[:3]):
            wt[(*u, t[3])] -= k
    return out


def exotics(c):
    """{representation: (left-handed, conjugate)} with both members listed once."""
    out = {}
    for t, k in c.items():
        s = (t[1], t[0], t[2], -t[3])
        if s not in out:
            out[t] = (k, c.get(s, 0) if s != t else 0)
    return out


def rows(files):
    seen, out = set(), []
    for f in files:
        for line in open(f):
            r = json.loads(line)
            key = json.dumps([r[k] for k in ("lattice", "levels", "lift", "h3", "h2")]
                             + [r[f"coroot {z}"] for z in "abw"] + [r["F"]])
            if r["net Q u d L e"] == [3] * 5 and key not in seen:
                seen.add(key)
                out.append(r)
    return out


def rank(files):
    best = {}
    for i, r in enumerate(rows(files)):
        x = lattice(r["lattice"])
        h = shift(x, r)
        fr, root, f = frame(x, r)
        v = vectors(x, h)
        fac = factor(v, root[0]), factor(v, root[2])
        exact = fac[0][:2] == (6, 2) and fac[1][:2] == (2, 1)
        q, n = x.weyl(r["lift"], h, x.sector2(np.array(r["h3"]) @ x.b / 3),
                      x.sector3(np.array(r["h2"]) @ x.b / 2))
        c = content(q, n, (*fr, f))
        extra = sum((c.total(), -15))
        key = (r["lattice"], *r["levels"], r["lift"], r["tachyons"] > 0, exact)
        best.setdefault(key, []).append((extra, i, fac, len(v)))
    for k, t in sorted(best.items(), key=str):
        t.sort()
        print(k, len(t), "fewest multiplets beyond 3 families:", t[0], Counter(
            u[2] for u in t).most_common(3), flush=True)


def check(r):
    x = lattice(r["lattice"])
    print(json.dumps(r))
    h = shift(x, r)
    fr, root, f = frame(x, r)
    v = vectors(x, h)
    print("vectors", len(v), "colour factor", factor(v, root[0]), "weak factor",
          factor(v, root[2]))
    bas = x.orb.lats[1].basis
    he = [sum(Fr(2 * a + 3 * b, 6) * Fr(str(bas[k, j])) for k, (a, b) in enumerate(
        zip(r["h3"], r["h2"], strict=True))) for j in range(28)]
    q, n = x.weyl(r["lift"], h, x.sector2(np.array(r["h3"]) @ x.b / 3),
                  x.sector3(np.array(r["h2"]) @ x.b / 2))
    orb = dl.orbifold(x.name, r["lift"], he)
    spec = fa.spectrum(orb)
    w = fa.weyl_fermions(spec)
    co = np.linalg.inv(np.array(orb.I.G.tolist(), float)) @ np.array(orb.I.basis.tolist(), float)
    qe = np.array([[float(t) for t in k] for k in w]) @ co @ x.ch
    ne = np.array([float(k) for k in w.values()])
    ch = np.abs(qe).max(1) > 1e-6
    mine, ref = vd.table(q, n), vd.table(qe[ch], ne[ch])
    print("engine: Weyl", int(ne.sum()), "charged", int(ne[ch].sum()), "| charges that differ:",
          sum(abs(mine.get(k, 0) - ref.get(k, 0)) > 1e-3 for k in {*mine, *ref}))
    print("engine: N =", fa.supersymmetries(orb, spec), "tachyons", fa.tachyons(orb),
          "Green-Schwarz (exact)", b25.green_schwarz(orb, spec))
    c = content(qe[ch], ne[ch], (*fr, f))
    print("(l1, l2, lw, 6Y): (number, conjugates), left-handed, gauginos included")
    for t, k in sorted(exotics(c).items(), reverse=True):
        print("  ", t, k, "net", k[0] - k[1])
    vv = v @ np.array([*fr, f]).T
    print("vectors with Standard Model charge", Counter(map(tuple, np.round(
        vv[np.abs(vv).max(1) > 1e-6]).astype(int).tolist())).most_common(12))


if __name__ == "__main__":
    if sys.argv[1] == "rank":
        rank(sys.argv[2:])
    else:
        d = json.loads((dl.DATA.parent / "e6_dot_three_models.json").read_text())
        for name in sys.argv[2:] or d:
            print("==", name)
            check(d[name])
