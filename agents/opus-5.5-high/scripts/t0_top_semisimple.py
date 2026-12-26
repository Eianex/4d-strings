# ruff: noqa: E501
"""Full-rank semisimple points of the class E6^3 A2^2 with two E6 and two A2 exchanged (task t0-top).

The untwisted gauge algebra is E6 (level 1) x E6 (level 2) x A2 (level 2), broken by the shift h.  By Borel - de Siebenthal
an inner automorphism leaves a semisimple group only at a vertex of the alcove: E6 -> E6 (mark 1, three centre elements),
SU(6) x SU(2) (mark 2) or SU(3)^3 (mark 3); A2 -> A2.  On the exchanged pair h = (v, v) / 2 with v such a vertex (a pair
root survives, symmetric or antisymmetric, iff its pairing with v is an integer).

  list                     every vertex with every centre element: order of the shift and level matching for N = 6, 12, 18
  run RIGHT TYPE           engine run (R1120) of one level-matched class; RIGHT = Z6I-swap | Z6II-swap; stored in /tmp/t0-top
  sm KMAX OUT FILE ...     every regular colour x weak SU(2) (roots of one factor each, or both in one E6): net families without
                           hypercharge, number of triples (3,2)(3b,1)(1,2) of zero charge and by the sector and H-momentum rules,
                           and exact three-family (or n-family) hypercharges breaking at most KMAX simple roots of the commutant
  read FILE ...            group, matter by highest weights, net content, anomaly tensors
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ...
"""

import itertools
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2_11_build as ab
import a2_11_read as rd
import a2_11_second as sec
import a2cubed_lattices as al
import numpy as np

from strings4d import front_a3 as fa
from strings4d import front_a29 as f29

OUT = Path("/tmp/t0-top")
MARK = {"E6": (None, 1), "A5A1": (1, 2), "A2^3": (3, 3)}  # node (Bourbaki, from 0) and its mark


def shift(t1, c1, t2, c2, c3):
    g = sec.gens()
    inv = np.linalg.inv(al.cartan("6"))

    def vertex(t, c):
        k, m = MARK[t]
        return c * g["6"] + (sec.frac([inv[k]]) / m if k is not None else 0 * g["6"])

    v1, v2 = vertex(t1, c1), vertex(t2, c2) / 2
    return sec.put({0: v1, 1: v2, 2: v2, 3: c3 * g["2"] / 2, 4: -c3 * g["2"] / 2})


def classes(orb):
    for t1, t2 in itertools.product(MARK, repeat=2):
        for c1, c2, c3 in itertools.product(range(3), repeat=3):
            h = shift(t1, c1, t2, c2, c3)
            pair = h * orb.gl * orb.ambient.T
            order = int(np.lcm.reduce([int(x.q) for x in pair]))
            n = int(np.lcm(order, 6))
            n2 = (h * orb.gl * h.T)[0]
            yield (t1, c1, t2, c2, c3), n, n2, (n * n2 / 2).is_integer, h


def listing():
    orb = sec.base("Z6I-swap")
    tab = {}
    for name, n, n2, ok, _ in classes(orb):
        # centre: c3 is glued to the right lattice and (c1, c2) ~ (c1 + 1, c2 + 2), so only c1 + c2 mod 3 is left; it is
        # absorbed by the Weyl group when one of the two vertices is SU(3)^3
        z = (name[1] + name[3]) % 3 if "A2^3" not in (name[0], name[2]) else 0
        tab.setdefault((name[0], name[2], min(z, -z % 3)), Counter())[n, str(n2 % 1), ok] += 1
    for k, v in tab.items():
        print(k, "matched" if any(x[2] for x in v) else "NOT matched", dict(v))


def run(right, t1, c1, t2):
    t0 = time.time()
    orb = sec.base(right)
    h = shift(t1, int(c1), t2, 0, 0)
    n2 = (h * orb.gl * h.T)[0]
    assert (3 * n2).is_integer
    x = list(h * orb.ambient.inv())
    m = fa.Orbifold(6, orb.gram_l, orb.gram_r, orb.A, [Fr(int(y.p), int(y.q)) for y in x], orb.phiL, orb.phiR, orb.v)
    chars = f29.lift_characters(m)
    m.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in chars.items() if any(vals)}
    res = {"right": right, "N": 6, "v": (t1, c1, t2), "I": m.I.basis * orb.ambient, "gl": orb.gl, "spec": {}, "below": {}, "closure": None}
    for a in range(6):
        res["spec"][a] = m.sector(a)
        print(right, t1, c1, t2, "sector", a, sum(res["spec"][a].values()), f"[{time.time() - t0:.0f} s]", flush=True)
    res["closure"] = m.closure_defect([(a, b) for a in range(4) for b in range(6)])
    print("closure", res["closure"], f"[{time.time() - t0:.0f} s]", flush=True)
    (OUT / f"ss_{right}_{t1}_{c1}_{t2}.pkl").write_bytes(pickle.dumps(res))


def dims(r, w):
    return rd.show(w, r)


def read(f):
    res = pickle.loads(Path(f).read_bytes())
    r = rd.Reader(res)
    print("=====", res["right"], res["v"], r.name(), "closure", res["closure"])
    allf, tot = Counter(), {}
    for a in range(6):
        by = {}
        for (ch, rr), k in r.left.get(a, {}).items():
            by.setdefault(rr, Counter())[ch] += k
            allf[ch] += k
        for rr, c in sorted(by.items()):
            d = r.decompose(c)
            tot[a, rr] = d
            print("  sector", a, "r", [str(x) for x in rr], " + ".join(f"{k} {dims(r, w)}" for (w, _), k in sorted(d.items(), reverse=True)))
    net = Counter(allf)
    for q, k in allf.items():
        net[tuple(-x for x in q)] -= k
    net = {q: k for q, k in net.items() if k > 0}
    print("  left-handed fermions", sum(allf.values()), "net chiral states", sum(net.values()))
    rd.anomalies(r, allf)


def coroot(r, x):
    n = r.ip(x, x)
    return tuple(2 * a / n for a in x)


def embeddings(model, r):
    """{(colour factor, weak factor): coroots (alpha, beta, gamma)}: one per Weyl class (SU(3), SU(2) and E6 factors only)."""
    fac = model.factors()
    out = {}
    for f, cf in enumerate(fac):
        a = cf[0]
        b = next((x for x in cf if 2 * model.ip(x, a) / model.ip(a, a) == -1), None)
        if b is None:
            continue
        for g, cg in enumerate(fac):
            w = next((x for x in cg if model.ip(x, a) == 0 == model.ip(x, b)), None)
            if w is not None:
                out[f, g] = tuple(coroot(r, x) for x in (a, b, w))
    return fac, out


def triples(r, v):
    """(net Q, by charge, by rules, sectors) for (3,2)(3b,1)(1,2) with the colour orientation of the net Q."""
    fs = [(q, a, rr, k) for a, st in r.left.items() for (q, rr), k in st.items() if min(rr) < 0]
    q = np.array([[float(x) for x in f[0]] for f in fs])
    gi = np.array([[float(x) for x in row] for row in r.gi])
    lab = np.round(q @ gi @ np.array([[float(x) for x in y] for y in v]).T).astype(int)
    mult = np.array([f[3] for f in fs])
    net = int(mult[(lab == (1, 0, 1)).all(1)].sum() - mult[(lab == (-1, 0, 1)).all(1)].sum())
    s = 1 if net >= 0 else -1
    where = {}
    for k in np.flatnonzero((lab == (0, 0, -1)).all(1)):
        where.setdefault(tuple(np.round(6 * q[k]).astype(int).tolist()), []).append(k)
    by, ok, sec_ = 0, 0, Counter()
    for i in np.flatnonzero((lab == (s, 0, 1)).all(1)):
        for j in np.flatnonzero((lab == (-s, 0, 0)).all(1)):
            for k in where.get(tuple(np.round(-6 * (q[i] + q[j])).astype(int).tolist()), ()):
                m = int(mult[i] * mult[j] * mult[k])
                by += m
                h = [sum(fs[z][2][c] for z in (i, j, k)) for c in (1, 2, 3)]
                if (fs[i][1] + fs[j][1] + fs[k][1]) % 6 == 0 and all(x == Fr(-1, 2) for x in h):
                    ok += m
                    sec_["".join(str(fs[z][1]) for z in (i, j, k))] += m
    return net, by, ok, dict(sec_)


def sm(kmax, out, *files):
    import json

    import strings4d.rigid_census_vacua as rv
    import strings4d.rigid_wl_three as tw

    res = {}
    for f in files:
        r = rd.Reader(pickle.loads(Path(f).read_bytes()))
        fields = [q for st in r.left.values() for (q, _), k in st.items() for _ in range(k)]
        model = rv.CModel(r.gi, r.roots, fields)
        fac, emb = embeddings(model, r)
        name = Path(f).stem
        res[name] = {"group": r.name(), "factors (roots, level)": [(len(c), str(2 / max(model.ip(x, x) for x in c))) for c in fac], "readings": {}}
        print("=====", name, r.name(), flush=True)
        for c, v in emb.items():
            net, by, ok, sectors = triples(r, v)
            row = {"net Q": net, "triples by charge": by, "by rules": ok, "sectors": sectors, "Y": []}
            _, its = tw.items(model, v)
            col = Counter()
            for rho, _, m in its:
                if rho[:2] != (0, 0):
                    col[rho] += m
            col = {k: m for k, m in col.items() if m}
            row["net colour"] = {str(k): m for k, m in col.items()}
            fam = net and col == {(1, 0, 1): net, (1, 0, 0): -2 * net}
            row["complete quark families"] = bool(fam)
            if fam and (ok or kmax == "0"):            # without an allowed triple there is no top for any hypercharge
                fr = tw.Frame(model, v)
                tgt = tw.target(abs(net), 1 if net > 0 else -1)
                t0, cut = time.time(), 0
                for k in range(int(kmax) + 1):
                    for face in itertools.combinations(range(fr.ns), k):
                        if time.time() - t0 > 300:
                            cut += 1
                            continue
                        coords, it2, ineq = fr.items(face)
                        if not coords:
                            continue
                        try:
                            sols, _ = tw.hypercharges(it2, tgt, len(coords), limit=1500, ineq=ineq)
                        except RuntimeError:
                            cut += 1
                            continue
                        for sp in tw.maximal(sols):
                            y = fr.y(coords, sp.point())
                            row["Y"].append({"face": list(face), "dim": sp.dim, "Y": [str(x) for x in y], "Y.Y x 2": str(2 * model.ip(y, y)), "top": top(r, v, y, net)})
                row["cut faces"] = cut
            res[name]["readings"][str(c)] = row
            print(c, {k: x for k, x in row.items() if k != "Y"}, [(y["face"], y["dim"], y["Y.Y x 2"], y["top"]) for y in row["Y"]], flush=True)
        Path(out).write_text(json.dumps(res))


def top(r, v, y, net):
    """Number of Q u^c H component triples allowed by charge and by rules for the hypercharge y."""
    s = 1 if net > 0 else -1
    fs = [(q, a, rr, k, [r.ip(q, x) for x in v], r.ip(q, y)) for a, st in r.left.items() for (q, rr), k in st.items() if min(rr) < 0]
    qs = [f for f in fs if f[4] == [s, 0, 1] and f[5] == Fr(1, 6)]
    us = [f for f in fs if f[4] == [-s, 0, 0] and f[5] == Fr(-2, 3)]
    hs = {}
    for f in fs:
        if f[4] == [0, 0, -1] and f[5] == Fr(1, 2):
            hs.setdefault(f[0], []).append(f)
    by = ok = 0
    for a in qs:
        for b in us:
            for c in hs.get(tuple(-x - z for x, z in zip(a[0], b[0], strict=True)), ()):
                m = a[3] * b[3] * c[3]
                by += m
                ok += m * ((a[1] + b[1] + c[1]) % 6 == 0 and all(a[2][i] + b[2][i] + c[2][i] == Fr(-1, 2) for i in (1, 2, 3)))
    return by, ok


if __name__ == "__main__":
    if sys.argv[1] == "list":
        listing()
    elif sys.argv[1] == "run":
        run(*sys.argv[2:])
    elif sys.argv[1] == "sm":
        sm(*sys.argv[2:])
    else:
        for f in sys.argv[2:]:
            read(f)
