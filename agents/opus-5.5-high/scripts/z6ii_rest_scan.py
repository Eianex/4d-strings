"""Families of the Z2 x Z6-II orbifolds of z6ii_rest_index.py: a seeded random sample.

Rule, fixed before counting. Lattice: case A or B, without or with a random order-2 neighbour
delta that keeps det I = 768 (with 192 the exchange is inner and the rank 22).
d: uniform in I/2 with d^2 integer and left rank 14 (`rank_kept`). A frame (colour roots
a, b; weak root w; F in I with F^2 = 4 and F.d integer; levels 2, 2) uniform among those of the
quotient by x at h = 0. h: uniform in I/6 modulo I among the vectors that keep the frame
(h.a = 0 for roots of untwisted pairs, the phase of the sector x otherwise; h.F integer) and are
level matched. Torsion k uniform. Then ALL frames of the true gauge group are read.
Counted per model: complete families (Q = u = d = L = e, nothing else net), inside or outside
SU(5) (outside: exactly 8 roots in the span of the Standard Model charges).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE CASE MODELS SEED LOG [delta]
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z3xz6_index as zx
import z6ii_rest_index as zr

EPS = 1e-6
PER = 20  # models per (delta, d, frame): 5 frames per d


def twisted_roots(m):
    """(charges, eta phase) of the vectors of the quotient by x, from both sectors, at h = 0."""
    out = []
    for a in (0, 1):
        q, _, _, w = m.left(a, 0)
        out.append((sc.euclid(q[w > 0]), np.full((w > 0).sum(), a)))
    return np.vstack([x[0] for x in out]), np.concatenate([x[1] for x in out])


def rand_solution(rng, a, b, p, size):
    a, b = np.array(a) % p, np.array(b) % p
    m = np.c_[a, b].astype(int)
    piv, r = [], 0
    for j in range(a.shape[1]):
        k = next((i for i in range(r, len(m)) if m[i, j]), None)
        if k is None:
            continue
        m[[r, k]] = m[[k, r]]
        m[r] = m[r] * pow(int(m[r, j]), -1, p) % p
        for i in range(len(m)):
            if i != r:
                m[i] = (m[i] - m[i, j] * m[r]) % p
        piv.append(j)
        r += 1
    if m[r:, -1].any():
        return np.zeros((0, a.shape[1]), int)
    x = rng.integers(0, p, (size, a.shape[1]))
    x[:, piv] = 0
    x[:, piv] = (m[:r, -1] - x @ m[:r, :-1].T) % p
    return x


def frames_of(r, fam, feu, shifts):
    ok = np.ones(len(fam), bool)
    for x in shifts:
        t = fam @ sc.G24 @ x
        ok &= np.abs(t - np.round(t)) < EPS
    return sc.frames(r, feu[ok]) if ok.any() else []


def theories(sp, rng, neighbour, stat):
    """Endless (Lattice, delta, c2, d, vectors of I with F^2 = 4)."""
    g0 = np.round(sp.g).astype(int)
    plain, fplain = sc.Lattice(sp, np.zeros(14, int), 2), None
    while True:
        lat, delta = plain, None
        if neighbour:
            c = rng.integers(0, 2, 14)
            if (c @ g0 @ c) % 8 or not c.any():
                continue
            lat = sc.Lattice(sp, c, 2)
            if lat.det != 768:  # there the exchange is inner: rank 22, level 1
                stat["neighbours with det 192, not used"] += 1
                continue
            delta = lat.delta
            fv = lat.f_vectors()
        else:
            fplain = fplain or plain.f_vectors()
            fv = fplain
        g = np.round(lat.g).astype(int)
        c2 = rng.integers(0, 2, 14)
        if (c2 @ g @ c2) % 4:
            continue
        d = c2 @ lat.b / 2
        if not zr.Model(sp.case, d, np.zeros(24), 0, delta).rank_kept():
            continue
        yield lat, delta, c2, d, fv


def models(sp, rng, neighbour, stat):
    for lat, delta, c2, d, fv in theories(sp, rng, neighbour, stat):
        stat["quotients by x"] += 1
        m = zr.Model(sp.case, d, np.zeros(24), 0, delta)
        r, tw = twisted_roots(m)
        fr = frames_of(np.unique(np.round(r, 7) + 0.0, axis=0), *fv, (d,))
        if not fr:
            stat["quotients without frame"] += 1
            continue
        g = np.round(lat.g).astype(int)
        eb = sc.euclid(sc.proj(lat.b))
        for i in rng.integers(len(fr), size=5):
            k = int(rng.integers(2))
            conds, rhs = [], []
            for y in fr[i][:3]:
                hit = np.flatnonzero(np.abs(r - y).max(1) < 1e-5)
                assert len(set(tw[hit])) == 1, "charge in both sectors"
                # h.y + a (t - d.h/2) = h.y + a k/2 integer
                v = 2 * eb @ y  # integral on 2 I*
                w = np.round(v).astype(int)
                assert np.abs(v - w).max() < 1e-5
                conds.append(w)  # h.y + a k / 2 integer: c.w = 6 a k mod 12
                rhs.append(6 * int(tw[hit[0]]) * k)
            if any((w % 2).any() for w in conds):
                stat["frame with half-integral products"] += 1
            f = np.round(eb @ fr[i][3]).astype(int)
            hs = pick(rng, g, conds, rhs, f, c2)
            if not hs:
                stat["frame without h"] += 1
            for c in hs:
                yield lat, delta, d, c @ lat.b / 6, k, fv


def pick(rng, g, conds, rhs, f, c2):
    """c mod 6 (h = c.b/6): c.w = rhs mod 12 with w = twice the products root.b, c.f = 0 mod 6,
    level matching. Products are integral for untwisted roots; for a root of the sector x they can
    be half-integral, then c.w is solved mod 6 only and filtered."""
    rows, val = [f], [0]
    for w, x in zip(conds, rhs, strict=True):
        even = not (w % 2).any()
        rows.append(w // 2 if even else w)
        val.append(x // 2 if even else 0)
    c = 3 * rand_solution(rng, rows, val, 2, 3000) + 4 * rand_solution(rng, rows, val, 3, 3000)
    if not len(c):
        return []
    c = c % 6
    ok = c @ f % 6 == 0
    for w, x in zip(conds, rhs, strict=True):
        ok &= (c @ w - x) % 12 == 0
    ok &= np.einsum("ni,ij,nj->n", c, g, c) % 12 == 0
    ok &= c @ g @ c2 % 2 == 0
    return list(c[ok][:PER])


def study(m, fv):
    """(roots, neutral, {(outside SU(5), content)}, (q, n), frames)."""
    r, neutral = m.vectors()
    fr = frames_of(r, *fv, (m.h.ravel(), m.x.ravel()))
    q, n = m.net()
    gs = zx.gs(m.case, q, n)
    assert gs < 1e-6, ("Green-Schwarz", gs)
    if not fr:
        return r, neutral, [], (q, n)
    free = sc.roots_in_span(r, fr) == 8
    wc = sc.weight_counts(q, n, fr)
    return r, neutral, list(zip(free.tolist(), wc.tolist(), fr, strict=True)), (q, n)


def main(case, count, seed, log, *more):
    sp, rng, t0 = sc.space(case), np.random.default_rng(int(seed)), time.time()
    stat, fam, qnet = Counter(), {True: Counter(), False: Counter()}, Counter()
    pair, last = Counter(), None  # models outside SU(5) by (F/2 is a root of the quotient by x, n)
    for lat, delta, d, h, k, fv in models(sp, rng, "delta" in more, stat):
        if stat["models"] >= int(count):
            break
        m = zr.Model(case, d, h, k, delta)
        if m.extra_gravitini():
            stat["eta^b trivial on the left, skipped"] += 1
            continue
        stat["models"] += 1
        if stat["models"] % 50 == 0:
            zx.free_memory()
        r, neutral, res, (q, n) = study(m, fv)
        stat["with extra neutral vectors"] += neutral > 0
        if not res:
            stat["no frame left"] += 1
            continue
        got, seen = set(), set()
        if last is not d:
            last, roots = d, twisted_roots(zr.Model(case, d, np.zeros(24), 0, delta))[0]
        for free, w, f in res:
            qnet[free, abs(w[0])] += 1
            key = free, abs(w[0])
            if len(set(w)) > 1:
                continue
            tag = bool((np.abs(roots - f[3] / 2).max(1) < 1e-5).any()), int(abs(w[0]))
            if free and tag not in seen and sc.is_exact(sc.reading(q, n, f))[1]:
                seen.add(tag)
                pair[tag] += 1
            if key in got:
                continue
            if not sc.is_exact(sc.reading(q, n, f))[1]:
                continue
            got.add(key)
            if w[0] % 2:
                comp = sc.components(r)
                row = {"case": case, "k": k, "216 d": np.round(216 * d).astype(int).tolist(),
                       "216 h": np.round(216 * h).astype(int).tolist(),
                       "216 delta": None if delta is None
                       else np.round(216 * delta).astype(int).tolist(),
                       "det": lat.det, "families": abs(w[0]), "outside SU(5)": free,
                       "neutral vectors": neutral,
                       "group": " x ".join(f"{sc.label(*t[:2])}_{t[2]}" for t in comp),
                       "frame": [np.round(y, 7).tolist() for y in f]}
                with open(log, "a", encoding="utf8") as fo:
                    fo.write(json.dumps(row) + "\n")
                if free and abs(w[0]) == 3:
                    print("HIT", row["families"], row["group"], neutral, flush=True)
        for x in got:
            fam[x[0]][x[1]] += 1
        if stat["models"] % 2000 == 0:
            show(stat, fam, qnet, t0)
    show(stat, fam, qnet, t0)
    print("outside SU(5), (F/2 root, complete families):", dict(sorted(pair.items())))


def show(stat, fam, qnet, t0):
    print(dict(stat), "| outside SU(5):", dict(sorted(fam[True].items())),
          "| inside:", dict(sorted(fam[False].items())),
          "| net Q outside, readings:",
          dict(sorted((k[1], v) for k, v in qnet.items() if k[0])),
          round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
