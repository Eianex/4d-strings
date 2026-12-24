"""Every Z6-I model without supersymmetry of the kind (-1)^F e(p.delta), as classes (task
z6i-yukawa-orders).

A model is (I', h, delta, eps): I' one of the 25 invariant lattices with det 768 of e6_z6i_types,
h one of its classes, delta in I'/2 mod I' with delta^2 odd and 2 h.delta integer, eps the discrete
torsion. For a fixed h the delta are taken modulo the reflections of I' that fix h mod I'*.
With I0 = {x in I' : x.delta integer}, the even lattices I' and I'' = I0 + (I0 + delta + x),
x in I' - I0, give the same model with the two spinors of the right side exchanged (its mirror). So
every model appears twice, and only the parent with fewer classes is kept (`partners`).
`count`  number of classes per lattice (with more than 1000 h, a random part of the h).
`scan`   the filters of the task, in order; one JSON line per model with three net families.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE count OUT.pkl
     ... python FILE scan OUT.pkl LOG [type ...] [/STEP] [sSECONDS]
"""

import copy
import json
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import e6_z6i_index as zi
import e6_z6i_nosusy as ns
import e6_z6i_scan as sc
import e6_z6i_types as zt
import numpy as np

DATA = Path(__file__).parents[1] / "data" / "e6_z6i_class.json"
E2 = ((np.arange(2**14)[:, None] >> np.arange(14)) & 1).astype(np.int64)
W2 = 1 << np.arange(14)


def types():
    return json.loads(DATA.read_text())["invariant lattices"]


def lattice(t, prefer="A"):
    x = t[f"case {prefer}"] or t["case A"] or t["case B"]
    sp = sc.space(x[0])
    return sp, sc.Lattice(sp, np.array(x[2]), x[1]), x


def odd(g):
    """Vectors c mod 2 with a representative delta = c / 2, delta^2 odd (delta not in I'*)."""
    n = np.einsum("ni,ij,nj->n", E2, g, E2)
    free = ((E2 @ g) % 2).any(1)                            # another representative changes n by 4
    return (n % 4 == 0) & free, (n % 8 == 4) & ~free


def lift(c, g):
    """Representative of c mod 2 with delta^2 odd and 2 h.delta integer for the 3-part of h."""
    c = 3 * c
    if (c @ g @ c) % 8 != 4:
        i = int(np.flatnonzero((g @ c) % 2)[0])
        c[i] += 6
    assert (c @ g @ c) % 8 == 4
    return c


def partners(g, refl, names):
    """(label of the orbit of each c mod 2, {label: type of the other parent})."""
    ok, _ = odd(g)
    lab = sc.orbits(E2.astype(np.int32), lambda x: x @ W2, refl, 2)
    out = {}
    for r in np.unique(lab[ok]):
        c = lift(E2[r], g)
        v = (g @ c) % 2                                      # x = basis vector with x.delta half
        k = int(np.flatnonzero(v)[0])
        s = c + 2 * np.eye(14, dtype=np.int64)[k]             # 2 (delta + x)
        assert (s @ g @ s) % 8 == 0
        out[int(r)] = names[zt.invariants(zt.neighbour(g.astype(float), s))[0]]
    return lab, out


def classes(lat, h, refl, g, inv, ok):
    """Representatives (c mod 2) and orbit sizes of the admissible delta for h."""
    co = h @ sc.G24 @ lat.b.T @ inv                          # h in the basis of I'
    hd = 3 * E2 @ g @ co                                      # 2 h.(3 delta), see `lift`
    on = ok & (np.abs(hd - np.round(hd)) < 1e-6)
    fix = []
    for m in refl:
        d = (co @ m - co) @ g                                 # in I'* if integer
        if np.abs(d - np.round(d)).max() < 1e-6:
            fix.append(m)
    lab = np.arange(2**14)
    if fix:
        lab = sc.orbits(E2.astype(np.int32), lambda x: x @ W2, fix, 2)
    return np.unique(lab[on], return_counts=True)


def count(path, only=()):
    ts = types()
    names = {(t["det"], t["norm 4"], t["roots"]): t["type"] for t in ts}
    out = pickle.loads(Path(path).read_bytes()) if Path(path).exists() else {}
    for t in ts:
        if t["type"] in out or t["det"] != 768 or only and t["type"] not in only:
            continue
        t0 = time.time()
        sp, lat, x = lattice(t)
        g = np.round(lat.g).astype(np.int64)
        inv = np.linalg.inv(lat.g)
        refl = zt.invariants(np.round(lat.g))[1]
        few = zt.invariants(np.round(lat.g), True)[1]
        ok, dual = odd(g)
        lab, par = partners(g, few, names)
        hs = zt.h_classes(sp, lat)
        part = 1 + len(hs) // 1000                                # 1 of `part` classes of h
        some = np.random.default_rng(t["type"]).permutation(len(hs))[::part]
        hs = [hs[i] for i in sorted(some)]
        n, rows = Counter(), []
        for h, _ in hs:
            r, _ = classes(lat, h, refl, g, inv, ok)
            rows.append((h, r))
            for y in r:
                n[par[int(lab[y])]] += 1
        out[t["type"]] = {"case": x, "rows": rows, "partner": par, "lab": lab, "count": n,
                          "part": part}
        print(t["type"], t["roots"], "h", len(hs), "times", part, "odd delta", ok.sum(),
              "in I'*", dual.sum(), "classes", sum(n.values()),
              "by partner", dict(sorted(n.items())),
              round(time.time() - t0), "s", flush=True)
        with open(path, "wb") as f:
            pickle.dump(out, f)


class Model(ns.NoSusy):
    """NoSusy on the lattice I' = {n.even integer} + Z even (extra even shift of order m)."""

    def __init__(self, case, h, delta, eps, even=None, m=1):
        super().__init__(case, h, delta, eps)
        self.even = np.zeros((4, 6)) if even is None else np.array(even, float).reshape(4, 6)
        self.order, self.memo = m, {}

    def flipped(self):
        """The same model with the other sign of the discrete torsion (shares the points)."""
        out = copy.copy(self)
        out.eps = 1 - self.eps
        return out

    def points(self, a, k, target=None):
        """As in NoSusy; `self.j` = copies of the even shift in each point."""
        if (a, k, target) not in self.memo:
            self.memo[a, k, target] = self.raw(a, k, target)
        (q, hh, *rest), self.j, self.norm = self.memo[a, k, target]
        return q, hh + k * self.eps / 2, *rest

    def raw(self, a, k, target):
        kind, norm = {0: ("U", 2.), 1: ("1", 1.), 2: ("2", 2.), 3: ("3", 1.)}[a]
        self.norm = target or norm
        base, out, n = a * self.h + k * self.f, [], []
        for j in range(self.order):
            q, hh, fx = self.coset(kind, base + j * self.even, self.norm)
            s = np.zeros((len(q), 4, 6))
            s[:, 0] = s[:, 1] = q[:, :6] / 2
            s[:, 2], s[:, 3] = q[:, 6:12], q[:, 12:]
            if self.order > 1:
                t = np.einsum("nbi,ij,bj->n", s - base, zi.C, self.even)
                ok = np.abs(t - np.round(t)) < 1e-5
                q, hh, fx, s = q[ok], hh[ok], fx[ok], s[ok]
            out.append((q, hh - k * self.hd, fx,
                        np.einsum("nbi,ij,bj->n", s, zi.C, self.f), s))
            n.append(np.full(len(q), j))
        return (tuple(np.concatenate(x) for x in zip(*out, strict=True)), np.concatenate(n),
                self.norm)


class Frames:
    """Roots and frames outside SU(5) for one lattice and h, then for each delta."""

    def __init__(self, lat, h, fv):
        self.lat, self.h = lat, h
        amb, eu = fv
        t = amb @ sc.G24 @ h
        on = np.abs(t - np.round(t)) < 1e-6
        self.amb, self.eu = amb[on], eu[on]
        ph = sc.phase(lat.qx, h)
        keep = np.where(lat.fixed, np.abs(ph - np.round(ph)),
                        np.abs(2 * ph - np.round(2 * ph)) / 2) < 1e-6
        keep &= np.abs(lat.x).max(1) > 1e-6
        self.q, self.x = lat.qx[keep], lat.x[keep]
        two = np.abs((self.x**2).sum(1) - 1) < 1e-6
        self.some = bool(on.any()) and two.sum() >= 8

    def of(self, delta):
        t = self.amb @ sc.G24 @ delta
        eu = self.eu[np.abs(t - np.round(t)) < 1e-6]
        if not len(eu):
            return None, []
        t = sc.phase(self.q, delta)
        r = np.unique(np.round(self.x[np.abs(t - np.round(t)) < 1e-6], 7), axis=0)
        fr = sc.frames(r, eu)
        if fr:
            fr = [w for w, k in zip(fr, sc.roots_in_span(r, fr), strict=True) if k == 8]
        return r, fr


def scan(path, log, only=(), step=1, limit=1e9):
    """Filters in order: frame outside SU(5), Green-Schwarz, index 3 and nothing else, tachyons."""
    data, t0 = pickle.loads(Path(path).read_bytes()), time.time()
    total = {t: sum(x["count"].values()) * x.get("part", 1) for t, x in data.items()}
    for t in only or sorted(data):
        d = data[t]
        case, p, c = d["case"]
        sp = sc.space(case)
        lat = sc.Lattice(sp, np.array(c), p)
        g, fv, stat, fam = np.round(lat.g).astype(np.int64), lat.f_vectors(), Counter(), Counter()
        i = 0
        for h, reps in d["rows"]:
            fr0 = Frames(lat, h, fv)
            for y in reps:
                pt = d["partner"][int(d["lab"][y])]
                if (total.get(pt, 1e9), pt) < (total[t], t):       # done from the other parent
                    stat["left to the partner"] += 1
                    continue
                i += 1
                if i % step:
                    continue
                stat["classes"] += 1
                if not fr0.some:
                    continue
                delta = lift(E2[y], g) @ lat.b / 2
                r, fr = fr0.of(delta)
                if not fr:
                    continue
                stat["with a frame"] += 1
                m = Model(case, h, delta, 1, lat.delta, lat.m)
                for eps in (0, 1):
                    m = m.flipped()
                    q, n = sc.net_index(m)
                    if not len(q):
                        continue
                    if sc.gs_defect(q, n, sp.b) > 1e-6 * max(1, n.sum()):
                        stat["Green-Schwarz fails"] += 1
                        continue
                    wc = sc.weight_counts(q, n, fr)
                    same = (wc == wc[:, :1]).all(1)
                    for k in np.unique(np.abs(wc[same, 0])):
                        fam[int(k)] += 1
                    good = [w for w, x in zip(fr, same & (np.abs(wc[:, 0]) == 3), strict=True)
                            if x and sc.is_exact(sc.reading(q, n, w))[1]]
                    if not good:
                        continue
                    tach = m.tachyons()
                    stat["three families"] += 1
                    stat["three families, no tachyon"] += not any(tach)
                    name = " x ".join(f"{sc.label(*x[:2])}_{x[2]}" for x in sc.components(r))
                    with open(log, "a") as fo:
                        fo.write(json.dumps({"type": t, "partner": pt, "case": case, "group": name,
                            "eps": eps, "tachyons": tach, "frames": len(good), "m": lat.m, **{
                                k: np.round(216 * v, 4).tolist() for k, v in (
                                    ("216 h", h), ("216 delta", delta), ("216 even", lat.delta))
                            }}) + "\n")
            if time.time() - t0 > limit:
                stat["stopped"] = 1
                break
        print(t, "of", total[t], "with 1 of", d.get("part", 1), "h,", "step", step, dict(stat),
              "Q=u=d=L=e:", dict(sorted(fam.items())),
              round(time.time() - t0), "s", flush=True)
        if time.time() - t0 > limit:
            break


if __name__ == "__main__":
    if sys.argv[1] == "count":
        count(sys.argv[2], [int(x) for x in sys.argv[3:]])
    else:
        a = sys.argv[4:]
        scan(sys.argv[2], sys.argv[3], [int(x) for x in a if x.isdigit()],
             next((int(x[1:]) for x in a if x[0] == "/"), 1),
             next((float(x[1:]) for x in a if x[0] == "s"), 1e9))
