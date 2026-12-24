"""The Z6-I class with theta -> theta (-1)^F: right twist (1/6, 1/6, 2/3), no supersymmetry and no
extra order-2 element (task z6i-class, feasibility of the case without supersymmetry).

For a frame (colour a, b; weak w; F) and a representation with an odd Dynkin label (Q, u, d, L) the
points fixed by the exchange do not count (x.a integer is even for them), and the others come in
pairs (x, sigma x). With P the number of pairs in U and T2, T1 and T3 the net twisted ones:
    supersymmetric Z6-I  N = 3 P + T1 + T3,     with (-1)^F  M = T1 + T3 - 3 P.
Tachyons at tree level: only theta, x in I'* + h with x^2 = 2/3 (scan: before the projection, so
"no tachyon" is sufficient).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TYPES LOG [type ...]
     ... python FILE verify LOG I ...   (exact engine)
"""

import json
import sys
from collections import Counter

import e6_z6i_index as zi
import e6_z6i_nosusy as ns
import e6_z6i_scan as sc
import e6_z6i_types as zt
import numpy as np

EPS = 1e-6


def parts(m):
    """Charges (orthonormal) and columns: points of U + T2, signed fixed points, T1, T3."""
    ch, val = [], []

    def add(q, cols):
        w = np.zeros((len(q), 4))
        for i, x in cols:
            w[:, i] = x
        ch.append(q)
        val.append(w)
    for k in range(m.m):
        q, hh, fx = m.sector(0, k)
        g = np.abs(zi.frac(2 * hh) - 1 / 3) < 1e-4
        s = np.where(np.abs(zi.frac(hh) - 1 / 6) < 1e-4, 1., -1.)
        add(q[g], [(0, 1), (1, np.where(fx, s, 0)[g])])
        q, hh, fx = m.sector(2, k)
        add(q, [(0, 1), (1, np.where(fx, zi.C2 * np.cos(6 * np.pi * hh), 0))])
        q, hh, _ = m.sector(1, k)
        add(q, [(2, 1)])
    q, hh, k2 = m.theta3()
    add(q, [(3, np.array([zi.C3.get(int(x), 0) for x in m.phase3(hh, k2)], float) / 2)])
    return sc.euclid(np.vstack(ch)), np.vstack(val)


def weights(q, n, fr):
    """Signed number of the highest weights of Q, u, d, L, e (frames x 5)."""
    a, b, w, f = (np.array(x) for x in zip(*fr, strict=True))
    la, lb, lw = 2 * q @ a.T, 2 * q @ b.T, 2 * q @ w.T
    y = 6 * q @ f.T - 4 * la - 2 * lb - 3 * lw
    return np.array([sum(s * (n @ (np.abs(la - s * t[0]) + np.abs(lb - s * t[1]) + np.abs(
        lw - s * t[2]) + np.abs(y - s * t[3]) < 1e-3)) for s in (1, -1)) for t in sc.FAM]).T


def tachyon(m):
    """Points of norm 2/3 in the sector theta."""
    ff = ns.NoSusy(m.case, m.h, m.d if m.m > 1 else np.zeros(24), 0)
    return sum(len(ff.coset("1", m.h + k * ff.f, 2 / 3)[0]) for k in range(m.m))


def scan(path, log, which):
    d = json.load(open(path))["types"]
    tot = {"N": Counter(), "M": Counter()}
    for t in which or range(len(d)):
        case, p, c = d[t]["case A"] or d[t]["case B"]
        sp = sc.space(case)
        lat = sc.Lattice(sp, np.array(c), p)
        amb, eu = lat.f_vectors()
        stat, here = Counter(), {"N": Counter(), "M": Counter()}
        for h, _ in zt.h_classes(sp, lat):
            stat["classes"] += 1
            u = amb @ sc.G24 @ h
            good = np.abs(u - np.round(u)) < EPS
            r = sc.unbroken(lat, h)
            fr = sc.frames(r, eu[good]) if good.any() else []
            if not fr:
                continue
            out = sc.roots_in_span(r, fr) == 8
            m = zi.Model(case, h, lat.delta, lat.m)
            q, v = parts(m)
            w = np.stack([weights(q, v[:, i], fr) for i in range(4)], 2)
            assert np.abs(w[:, :4, 1]).max() < EPS, "a fixed point counts"
            half = w[:, :4, 0] / 2
            assert np.abs(half - np.round(half)).max() < EPS, "points not in pairs"
            x = {"N": 1.5 * w[..., 0] + w[..., 1] / 2 + w[..., 2] + w[..., 3]}
            x["M"] = w[..., 2] + w[..., 3] + w[..., 1] / 2 - 1.5 * w[..., 0]
            for k, y in x.items():
                same = (np.abs(y - y[:, :1]) < EPS).all(1)
                for o in (True, False):
                    for n in np.unique(np.abs(np.round(y[same & (out == o), 0]))):
                        here[k]["outside" if o else "inside", int(n)] += 1
            three = (np.abs(np.abs(x["M"]) - 3) < EPS).all(1) & (np.ptp(x["M"], 1) < EPS) & out
            for i in np.flatnonzero(three):
                n = v[:, 2] + v[:, 3] + v[:, 1] / 2 - 1.5 * v[:, 0]
                net = sc.reading(q, n, fr[i])
                if not sc.is_exact(net)[1]:
                    stat["three, with exotic net fermions"] += 1
                    continue
                n2 = tachyon(m)
                stat["three"] += 1
                stat["three, no tachyon"] += not n2
                comp = sc.components(r)
                name = " x ".join(f"{sc.label(*y[:2])}_{y[2]}" for y in comp)
                kind = [next(sc.label(*y[:2]) for y in comp if np.abs(y[3] - z).max(1).min() < 1e-5)
                        for z in (fr[i][0], fr[i][2])]
                with open(log, "a") as fo:
                    h1, d1 = (np.round(216 * x).astype(int).tolist() for x in (h, lat.delta))
                    fo.write(json.dumps({"type": t, "case": case, "p": p, "216 h": h1, "216 delta":
                                         d1, "group": name, "kind": kind, "tachyons": n2}) + "\n")
                break
        print(t, d[t]["roots"], dict(stat), *(f"{k} {sorted(v.items())}" for k, v in here.items()),
              flush=True)
        for k in tot:
            tot[k].update(here[k])
    print("all", {k: sorted(v.items()) for k, v in tot.items()})


def verify(row):
    """Net charged fermions and tachyons of a log row in the exact engine, right twist
    (1/6, 1/6, 2/3)."""
    import e6_next_class as nc
    import e6_z6i_models as mo

    from strings4d import front_a3 as fa
    ang, v = nc.TWISTS["Z6-I"]
    nc.TWISTS["Z6-I"] = (ang, [*v[:-1], v[-1] + 1])
    orb = mo.orbifold(row)
    spec = fa.spectrum(orb)
    nc.TWISTS["Z6-I"] = (ang, v)
    base = np.array(orb.base.tolist(), float)[:, :24]
    gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
    m = zi.Model(row["case"], *(np.array(row[k]) / 216 for k in ("216 h", "216 delta")), row["p"])
    q, w = parts(m)
    n = w[:, 2] + w[:, 3] + w[:, 1] / 2 - 1.5 * w[:, 0]
    net = Counter()
    for a in range(6):
        for (c, r, _), k in spec[a].items():
            if abs(r[0]) == nc.HALF and any(c):
                x = sc.euclid(sc.proj(np.array([float(t) for t in c]) @ gi @ base))[0]
                net[tuple(np.round(x, 5) + 0.)] += k if r[0] < 0 else -k
    c = np.array(list(net))
    k = np.array(list(net.values()), float)
    y = np.vstack([q, -q])
    n = np.concatenate([n, -n])
    diff = [abs(z - s * n[np.abs(y - x).max(1) < 1e-4].sum()) for s in (1, -1)
            for x, z in zip(c, k, strict=True)]
    half = len(c)
    tach = {a: sum(orb.expand(a, b, below=True).get(z, 0) for b in range(6) for z in
                   orb.expand(a, b, below=True)) / 6 for a in range(4)}
    print(row["group"], "net fermions: engine minus index", sum(diff[:half]), "or, other helicity",
          sum(diff[half:]), "of", np.abs(k).sum(), "tachyons by sector",
          {a: round(abs(z), 6) for a, z in tach.items()}, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "verify":
        lines = [json.loads(x) for x in open(sys.argv[2])]
        for i in sys.argv[3:]:
            verify(lines[int(i)])
        sys.exit()
    scan(sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3:]])
