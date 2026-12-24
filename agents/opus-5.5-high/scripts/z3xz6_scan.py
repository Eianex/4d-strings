"""Families of the Z3 x Z6 orbifolds of z3xz6_index.py (task z3xz6): a seeded random sample.

Rule, fixed before counting: h uniform among the shift classes without extra shift of z6i-class
(cases A and
B); a colour x weak x F frame of h (levels 2, 2; F in I, F^2 = 4, F.h integer) uniform among those
of its
untwisted roots; s uniform among the order-3 shifts integral on the frame, 3 s^2 and 6 h.s integers;
torsion kappa
uniform. If a combination of h, s is trivial on the left, a gravitino can appear: N > 1, model
skipped.
(The first runs, seeds 1 to 3, skipped every such model.)
Then all the frames of the true gauge group (theta^3 vectors included) are read. Per model:
complete families (Q = u = d = L = e and nothing else), inside or outside SU(5) (roots_in_span = 8).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE CASE MODELS SEED LOG [delta]
(`delta`: also a random order-2 extra shift, integral on the frame)
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z3xz6_index as zx

EPS = 1e-6


def pick_s(rng, g, conds):
    """c mod 3 (s = c.b/3) with conds @ c = 0 mod 3 and c g c = 0 mod 3."""
    while True:
        c = rng.integers(0, 3, (4000, 14))
        ok = ~((c @ conds.T) % 3).any(1)
        c = c[ok]
        c = c[np.einsum("ni,ij,nj->n", c, g, c) % 3 == 0]
        c = c[((c @ g) % 3).any(1)]  # s not in I*
        if len(c):
            return c[0]


def frames_of(lat, r, fvec, shifts):
    amb, eu = fvec
    ok = np.ones(len(amb), bool)
    for x in shifts:
        t = amb @ sc.G24 @ x
        ok &= np.abs(t - np.round(t)) < EPS
    return sc.frames(r, eu[ok]) if ok.any() else []


def study(m, lat, fvec):
    """None, or {(inside SU(5)?, content)} of a model; asserts Green-Schwarz."""
    r, neutral = m.vectors()
    fr = frames_of(lat, r, fvec, (m.h.ravel(), m.s.ravel()))
    q, n = m.net()
    assert zx.gs(m.case, q, n) < 1e-6
    if not fr:
        return r, neutral, []
    free = sc.roots_in_span(r, fr) == 8
    wc = sc.weight_counts(q, n, fr)
    return (
        r,
        neutral,
        [(bool(f), w.tolist(), x) for f, w, x in zip(free, wc, fr, strict=True)] + [(q, n)],
    )


def shifts(sp, rng, delta):
    zero = np.zeros(14, int)
    plain = sc.Lattice(sp, zero, 2)
    h2 = plain.two_parts()
    h3 = [-2 * x @ sp.b / 3 for x, _ in sc.three_parts(sp, sp.gens)]
    fplain = plain.f_vectors()
    g = np.round(sp.g).astype(int)
    while True:
        lat, fv, ld = plain, fplain, None
        if delta:
            c = rng.integers(0, 2, 14)
            if (c @ g @ c) % 8 or not c.any():
                continue
            lat = sc.Lattice(sp, c, 2)
            ld = lat.delta
            t = lat.two_parts()
            if not t:
                continue
            fv = lat.f_vectors()
            h = h3[rng.integers(len(h3))] + t[rng.integers(len(t))]
        else:
            h = h3[rng.integers(len(h3))] + h2[rng.integers(len(h2))]
        fr = frames_of(lat, sc.unbroken(lat, h), fv, (h,))
        if not fr:
            continue
        yield lat, fv, h, ld, fr


def main(case, count, seed, log, *more):
    sp, rng, t0 = sc.space(case), np.random.default_rng(int(seed)), time.time()
    stat, fam, qnet = Counter(), {True: Counter(), False: Counter()}, Counter()
    for lat, fv, h, delta, fr in shifts(sp, rng, "delta" in more):
        if stat["models"] >= int(count):
            break
        x = fr[rng.integers(len(fr))]
        b = lat.b
        eb = sc.euclid(sc.proj(b))
        conds = [np.round(eb @ y).astype(int) for y in (*x[:3], x[3])]
        # roots of level 2 have the charge (a, a) with a.b half-integral sums: use exact products
        c2 = [eb @ y for y in x]
        assert all(np.abs(y - np.round(y)).max() < 1e-5 for y in c2), "frame not in I*"
        conds.append(np.round(6 * b @ sc.G24 @ h).astype(int))
        g = np.round(lat.g).astype(int)
        c = pick_s(rng, g, np.array(conds))
        s = c @ b / 3
        kappa = int(rng.integers(3))
        m = zx.Model(case, h, s, kappa, delta)
        if triv := m.extra_susy():
            if m.gravitini(triv):
                stat["N > 1, skipped"] += 1
                continue
            stat["left-trivial element, N = 1"] += 1
        stat["models"] += 1
        if stat["models"] % 100 == 0:
            zx.free_memory()
        r, neutral, res = study(m, lat, fv)
        if neutral > 1e-6:
            stat["with extra neutral vectors"] += 1
        if not res:
            stat["no frame left"] += 1
            continue
        q, n = res.pop()
        got = set()
        for free, w, f in res:
            qnet[free, abs(w[0])] += 1
            if len(set(w)) > 1:
                continue
            key = free, abs(w[0])
            if key in got:
                continue
            d = sc.reading(q, n, f)
            if not sc.is_exact(d)[1]:
                continue
            got.add(key)
            if abs(w[0]) == 3 or w[0] % 2:
                comp = sc.components(r)
                row = {
                    "case": case,
                    "216 h": np.round(216 * h).astype(int).tolist(),
                    "216 s": np.round(216 * s).astype(int).tolist(),
                    "kappa": kappa,
                    "216 delta": None
                    if delta is None
                    else np.round(216 * delta).astype(int).tolist(),
                    "families": abs(w[0]),
                    "outside SU(5)": free,
                    "neutral vectors": float(neutral),
                    "group": " x ".join(f"{sc.label(*t[:2])}_{t[2]}" for t in comp),
                    "frame": [np.round(y, 7).tolist() for y in f],
                }
                with open(log, "a", encoding="utf8") as fo:
                    fo.write(json.dumps(row) + "\n")
                if free:
                    print("HIT", row["families"], row["group"], neutral, flush=True)
        for k in got:
            fam[k[0]][k[1]] += 1
        if stat["models"] % 500 == 0:
            show(stat, fam, qnet, t0)
    show(stat, fam, qnet, t0)


def show(stat, fam, qnet, t0):
    print(
        dict(stat),
        "| outside SU(5):",
        dict(sorted(fam[True].items())),
        "| inside:",
        dict(sorted(fam[False].items())),
        "| net Q outside, readings:",
        dict(sorted((k[1], v) for k, v in qnet.items() if k[0])),
        round(time.time() - t0),
        "s",
        flush=True,
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
