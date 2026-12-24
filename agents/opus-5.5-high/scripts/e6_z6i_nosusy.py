"""Feasibility: the Z6-I models of e6_z6i_scan divided by (-1)^F e(p.delta) (as model 610).

delta in I/2 with delta^2 odd, 2 delta.h integer; free sign eps (discrete torsion). Fermions of the
sector theta^a f^k: x in the coset of a h + k delta, with e(p.delta) = -1, and opposite chirality
for k = 1 (the other spinor class). So the net index is the sum of e6_z6i_index with a changed
projection, minus the same sum on the shifted cosets. Check: the Green-Schwarz identity.
Tachyons at tree level: k = 1, a = 0 with x^2 = 1, or a = 1 with x^2 = 2/3 (no other sector).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CASE LOG STEP [classes]
     (every STEP-th model)
     ... python FILE verify LOG I ...   (I-th row without tachyon candidate in the exact engine)
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_index as zi
import e6_z6i_scan as sc
import numpy as np

EPS = 1e-6


class NoSusy(zi.Model):
    def __init__(self, case, h, delta, eps):
        super().__init__(case, h)
        self.f, self.eps = np.array(delta, float).reshape(4, 6), eps
        self.hd = float(np.einsum("bi,ij,bj->", self.h, zi.C, self.f))
        self.ff = float(np.einsum("bi,ij,bj->", self.f, zi.C, self.f))

    def points(self, a, k, target=None):
        """(charges, theta phase before -r.v, fixed, x.delta) of the coset a h + k delta, all x with
        the massless norm (or norm target), no projection by f."""
        kind, norm = {0: ("U", 2.), 1: ("1", 1.), 2: ("2", 2.), 3: ("3", 1.)}[a]
        self.norm = target or norm
        keep, self.d, self.m = self.h, np.zeros((4, 6)), 1
        q, hh, fx = self.coset(kind, a * keep + k * self.f, self.norm)
        s = np.zeros((len(q), 4, 6))
        s[:, 0] = s[:, 1] = q[:, :6] / 2
        s[:, 2], s[:, 3] = q[:, 6:12], q[:, 12:]
        xd = np.einsum("nbi,ij,bj->n", s, zi.C, self.f)
        return q, hh - k * self.hd + k * self.eps / 2, fx, xd, s

    def coset(self, kind, s, target):
        b2, b3 = zi.BLOCKS[self.case]
        out, odd = [], kind in ("1", "3")
        for w in [(c, 0, c, None) for c in range(3)] if odd else zi.WORDS:
            x, nx, fx = zi.exchange_pts(kind, w, s[0], target)
            y = b2.pts(kind, w[2], s[2], target)
            if odd:
                z = np.vstack([b3.pts(kind, c, s[3], target) for c in range(3)])
                z = np.unique(np.round(z, 7) + 0., axis=0)
            else:
                z = b3.pts(kind, w[3], s[3], target)
            if not (len(x) and len(y) and len(z)):
                continue
            ny, nz = (np.einsum("ni,ij,nj->n", t, zi.C, t) for t in (y, z))
            i, j = np.nonzero(ny[:, None] + nz[None] < target + EPS)
            p, r = np.nonzero(np.abs(nx[:, None] + (ny[i] + nz[j])[None] - target) < EPS)
            if not len(p):
                continue
            x, y, z, fx = x[p], y[i[r]], z[j[r]], fx[p]
            fz = np.abs(z @ zi.FLIP - z).max(1) < EPS
            hh = zi.dot(x, self.h[0]) + zi.dot(y, self.h[2]) + zi.dot(z, self.h[3])
            out.append((np.hstack([x, y, z @ zi.HF]), hh, fx & fz))
        if not out:
            return np.zeros((0, 18)), np.zeros(0), np.zeros(0, bool)
        return tuple(np.concatenate(t) for t in zip(*out, strict=True))

    def net(self):
        ch, num = [], []
        hq = np.einsum("bi,ij,bj->", self.h, zi.C, self.h)
        for k in (0, 1):
            for a in range(4):
                q, hh, fx, xd, s = self.points(a, k)
                e = xd - k * self.ff + a * self.eps / 2     # lambda.delta + a h.delta + a eps / 2
                ok = np.abs(zi.frac(e) - .5) < 1e-4
                q, hh, fx, s = q[ok], hh[ok], fx[ok], s[ok]
                if a == 0:
                    good = np.abs(zi.frac(2 * hh) - 1 / 3) < 1e-4
                    sg = np.where(np.abs(zi.frac(hh) - 1 / 6) < 1e-4, .5, -.5)
                    q, n = q[good], (1.5 + np.where(fx, sg, 0))[good]
                elif a == 1:
                    n = np.ones(len(q))
                elif a == 2:
                    n = 1.5 + np.where(fx, zi.C2 * np.cos(6 * np.pi * hh) / 2, 0)
                else:
                    y = s - 3 * self.h - k * self.f
                    k2 = np.einsum("nbi,ij,nbj->n", y, zi.C, y)
                    f = np.round(12 * zi.frac(1.5 * k2 + hh - 1.5 * hq)).astype(int) % 12
                    n = np.array([zi.C3.get(int(t), 0) for t in f], float) / 2
                ch.append(q)
                num.append((1 - 2 * k) * n)
        return np.vstack(ch), np.concatenate(num)

    def tachyons(self):
        out = []
        q, hh, fx, xd, _ = self.points(0, 1, 1.)
        ok = np.abs((t := xd - (self.ff - 1) / 2) - np.round(t)) < EPS
        th = np.where(fx, hh, 2 * hh)
        out.append(int((ok & (np.abs(th - np.round(th)) < EPS)).sum()))
        q, hh, fx, xd, _ = self.points(1, 1, 2 / 3)
        t = xd + self.eps / 2 - (self.ff - 1) / 2
        out.append(int((np.abs(t - np.round(t)) < EPS).sum()))
        return out


def odd_classes(sp):
    """Orbits of delta in I/2 with delta^2 odd: representatives in 3 I/2, stabilisers."""
    e = sp.digits(2).astype(np.int32)
    w = 2 ** np.arange(14)
    lab = sc.orbits(e, lambda x: x @ w, sp.gens, 2)
    g = np.round(sp.g).astype(int)
    for r, size in zip(*np.unique(lab, return_counts=True), strict=True):
        c = e[r].astype(int)
        if (c @ g @ c) % 4:
            continue
        if (c @ g @ c) % 8 == 0:
            c = next((x for i in range(14) if (x := c + 2 * np.eye(14, dtype=int)[i]) @ g @ x % 8),
                     None)
            if c is None:
                continue
        yield 3 * c, int(size), sc.stabiliser(sp, r, e, w, 2)


def frames_of(case, h, delta):
    """(roots, frames outside SU(5)) of a model."""
    lat = sc.Lattice(sc.space(case), np.zeros(14, int))
    amb, eu = lat.f_vectors()
    good = np.ones(len(amb), bool)
    keep = np.ones(len(lat.qx), bool)
    for v, order in ((h, 2), (delta, 1)):
        t, ph = amb @ sc.G24 @ v, sc.phase(lat.qx, v)
        good &= np.abs(t - np.round(t)) < EPS
        keep &= np.where(lat.fixed, np.abs(ph - np.round(ph)),
                         np.abs(order * ph - np.round(order * ph)) / order) < EPS
    r = np.unique(np.round(lat.x[keep], 7), axis=0)
    fr = sc.frames(r, eu[good])
    return r, [w for w, k in zip(fr, sc.roots_in_span(r, fr), strict=True) if k == 8]


def verify(row):
    """The model of a log row in the exact engine (e6_no_susy.Split), all twelve sectors: tachyons,
    bosons minus fermions, net index against this file, multiplets of the Standard Model."""
    import e6_no_susy as en
    import e6_z6i_models as mo
    h, delta = (np.array(row[k]) / 216 for k in ("216 h", "216 delta"))
    orb = mo.orbifold({**row, "p": 1, "216 delta": [0] * 24})
    base = np.array(orb.base.tolist(), float)[:, :24]
    gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
    d = np.round(2 * delta @ sc.G24 @ base.T @ gi, 6)
    assert np.abs(d - np.round(d)).max() < EPS
    split = en.Split(orb, d.astype(int), 1 - 2 * row["eps"])
    ch, num, bos, bn, tach = [], [], [], [], []
    count = Counter()
    for a in range(6):
        for k in (0, 1):
            for (c, _, r), v in en.sector(split, a, k).items():
                x = sc.euclid(sc.proj(np.array([float(t) for t in c]) @ gi @ base))[0]
                fermion = abs(r[0]) == en.Fr(1, 2)
                count["fermions" if fermion else "bosons"] += v
                if fermion and r[0] < 0:
                    ch.append(x)
                    num.append(v)
                elif not fermion and r[0] == 0:
                    bos.append(x)
                    bn.append(v)
            if sum(en.sector(split, a, k, below=True).values()):
                tach.append((a, k))
    ch, num, bos, bn = (np.array(x, float) for x in (ch, num, bos, bn))
    q, n = sc.net_index(NoSusy(row["case"], h, delta, row["eps"]))
    e = np.zeros(len(q))
    lost = 0
    for x, v in zip(ch, num, strict=True):
        for y, s in ((x, v), (-x, -v)):
            t = np.abs(q - y).max(1)
            if t.min() < 1e-4:
                e[t.argmin()] += s
    for x in ch:                                           # charges with no net number in the index
        if min(np.abs(q - x).max(1).min(), np.abs(q + x).max(1).min()) > 1e-4:
            m = [num[np.abs(ch - s * x).max(1) < 1e-4].sum() for s in (1, -1)]
            lost += m[0] - m[1]
    print("group", row["group"], "tachyonic sectors", tach, dict(count))
    print("net fermions: engine minus index", np.abs(e - n).sum(), "of", n.sum(), "others", lost)
    r, frs = frames_of(row["case"], h, delta)
    comp = sc.components(r)
    for w in frs:
        net = sc.is_exact(sc.reading(q, n, w))
        if not (net[1] and len(set(net[0])) == 1 and net[0][0] in (3, -3)):
            continue
        kind = [next(sc.label(*y[:2]) for y in comp if np.abs(y[3] - z).max(1).min() < 1e-5)
                for z in (w[0], w[2])]
        print("frame: colour and weak in", kind, "net", net[0])
        for name, x, m in (("left-handed fermions", ch, num), ("real scalars", bos, bn)):
            c = Counter()
            for y, k in zip(np.round(x, 5) + 0., m, strict=True):
                c[tuple(y)] += k
            print("  ", name, "(l1, l2, 2T, 6Y):", dict(sorted(mo.table({"all": c}, w)[0].items())))
        print("   vevs of all singlet scalars: (charges, roots left with Standard Model "
              "charge, rank left)", sc.breaking({"all": c}, r, w))


def main(case, log, step, only=()):
    sp, t0 = sc.space(case), time.time()
    base = sc.Lattice(sp, np.zeros(14, int))
    famb, feu = base.f_vectors()
    h2 = base.two_parts()
    for i, (c, size, stab) in enumerate(odd_classes(sp)):
        if only and i not in only:
            continue
        delta = c @ sp.b / 2
        h3 = [-2 * x @ sp.b / 3 for x, _ in sc.three_parts(sp, stab)]
        fd = famb @ sc.G24 @ delta
        fok = np.abs(fd - np.round(fd)) < EPS
        stat, fam, bad = Counter(), Counter(), 0
        hs = [x + y for y in h3 for x in h2]
        hs = [h for h in hs if abs((t := 2 * h @ sc.G24 @ delta) - round(t)) < EPS][::step]
        for h in hs:
            fh = famb @ sc.G24 @ h
            good = fok & (np.abs(fh - np.round(fh)) < EPS)
            r = sc.unbroken(base, h)
            xd = sc.phase(base.qx, delta)
            ph = sc.phase(base.qx, h)
            keep = np.abs(xd - np.round(xd)) < EPS
            keep &= np.where(base.fixed, np.abs(ph - np.round(ph)),
                             np.abs(2 * ph - np.round(2 * ph)) / 2) < EPS
            r = np.unique(np.round(base.x[keep], 7), axis=0)
            fr = sc.frames(r, feu[good]) if good.any() else []
            if good.any() and fr:
                fr = [w for w, k in zip(fr, sc.roots_in_span(r, fr), strict=True) if k == 8]
            if not fr:
                continue
            for eps in (0, 1):
                stat["models with a frame"] += 1
                m = NoSusy(case, h, delta, eps)
                q, n = sc.net_index(m)
                if len(q) and sc.gs_defect(q, n, sp.b) > 1e-6 * max(1, n.sum()):
                    bad += 1
                    continue
                wc = sc.weight_counts(q, n, fr)
                same = (wc == wc[:, :1]).all(1)
                for k in np.unique(np.abs(wc[same, 0])):
                    fam[int(k)] += 1
                for w, x in zip(fr, wc, strict=True):
                    if len(set(x)) == 1 and abs(x[0]) == 3:
                        _, exact = sc.is_exact(sc.reading(q, n, w))
                        if exact:
                            t = m.tachyons()
                            stat["exact 3"] += 1
                            stat["exact 3, no tachyon"] += not any(t)
                            name = " x ".join(f"{sc.label(*y[:2])}_{y[2]}" for y in
                                              sc.components(r))
                            kind = [next(sc.label(*y[:2]) for y in sc.components(r) if np.abs(
                                y[3] - z).max(1).min() < 1e-5) for z in (w[0], w[2])]
                            with open(log, "a") as fo:
                                fo.write(json.dumps({"case": case, "delta": i, "216 h": np.round(
                                    216 * h).astype(int).tolist(), "216 delta": np.round(
                                    216 * delta).astype(int).tolist(), "eps": eps, "group": name,
                                    "kind": kind,
                                    "tachyons": t}) + "\n")
                            break
        print(case, "odd delta class", i, "orbit", size, "h3", len(h3), "models tried", len(hs),
              dict(stat), "Green-Schwarz fails", bad, "Q=u=d=L=e:", dict(sorted(fam.items())),
              round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "verify":
        todo = [json.loads(x) for x in open(sys.argv[2])]
        todo = [x for x in todo if not any(x["tachyons"])]
        for i in sys.argv[3:]:
            verify(todo[int(i)])
        sys.exit()
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), [int(x) for x in sys.argv[4:]])
