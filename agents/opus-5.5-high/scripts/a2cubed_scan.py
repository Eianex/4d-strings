"""Families of the Z6-I x Z3 orbifolds with right part A2^3 (task a2cubed): a seeded random sample.

Rule, fixed before counting. For each case of a2cubed_lattices.py with frames outside SU(5), the same
number of models: a frame (a, b, w, F) uniform among those of the unshifted lattice (levels 2, 2; F in I,
F^2 = 4, F/2 not a root, so electric charges are integers and k_Y / k_2 = 5/3); h and s uniform among the
level-matched shifts that keep the frame (random_shifts); torsion kappa uniform. Models with an element
that is trivial on the left are skipped (possible extra gravitini). With `delta`: also a random extra
order-2 shift that keeps F integral, i.e. another left lattice with the same right part.
Counted per model: the drawn frame only. Complete: net (Q, u, d, L, e) = N (1, 1, 1, 1, 1) and nothing else.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODELS_PER_CASE SEED LOG [delta]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_index as ai
import a2cubed_lattices as al
import e6_z6i_index as zi
import numpy as np

FAM = [(0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)]


def reading(lat, q, n, fr):
    """Net numbers of Q, u, d, L, e and True if there is nothing else."""
    a, b, w, f = fr
    lab = np.stack([2 * lat.ip(q, x) for x in (a, b, w)], 1)
    y = 6 * lat.ip(q, f) - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
    assert np.abs(lab - np.round(lab)).max(initial=0) < 1e-4
    d = zi.content(np.round(lab).astype(int), y, n)
    bar = {(k[1], k[0], k[2], -k[3] + 0): v for k, v in d.items()}
    fam = [round(d.get(k, 0) - bar.get(k, 0)) for k in FAM]
    ok = set(d) <= {*FAM, *((k[1], k[0], k[2], -k[3]) for k in FAM)}
    return fam, ok, d


def in_span(lat, r, fr):
    """Roots in the span of the Standard Model charges: 8 outside SU(5)."""
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    ra, rb = lat.ip(r, a), lat.ip(r, b)
    size = 4 / 3 * (ra**2 + ra * rb + rb**2) + lat.ip(r, w) ** 2
    size += lat.ip(r, y) ** 2 / lat.ip(y, y)
    return int((np.abs(size - np.einsum("ni,ij,nj->n", r, lat.gram, r)) < 1e-5).sum())


def group(lat, r):
    """Simple factors as [name, level]."""
    left, out = set(range(len(r))), []
    ip = lat.ip(r, r)
    while left:
        grp = [left.pop()]
        for i in grp:
            near = {j for j in left if abs(ip[i, j]) > 1e-6}
            left -= near
            grp += near
        x = r[sorted(grp)]
        nx = np.einsum("ni,ij,nj->n", x, lat.gram, x)
        rk = np.linalg.matrix_rank(lat.euclid(x), tol=1e-6)
        out.append([int(rk), len(x), int(round(2 / nx.max())), int((nx < nx.max() - 1e-6).sum())])
    return sorted(out)


def with_delta(lat, rng, tries=60):
    """(new lattice, F-compatible) for a random extra order-2 shift, or None."""
    for _ in range(tries):
        c = rng.integers(0, 2, lat.r)
        if not c.any() or (c @ lat.gI @ c) % 8:
            continue
        try:
            return al.Lat(lat.kinds, lat.code, lat.perm, lat.sign, c @ lat.I / 2)
        except (ValueError, AssertionError, StopIteration):
            continue
    return None


def draw(lat, frames, rng):
    fr = frames[rng.integers(len(frames))]
    h, s = ai.random_shifts(lat, rng, [(fr[0], 2), (fr[1], 2), (fr[2], 2), (fr[3], 1)], fr)
    return fr, h, s


def main(count, seed, log, *more):
    rng, t0 = np.random.default_rng(int(seed)), time.time()
    delta = "delta" in more
    total = Counter()
    for ic, lat0 in enumerate(al.cases().values()):
        base, _ = al.frames(lat0)
        if not len(base) and not delta:
            continue
        stat, fams, qnet = Counter(), Counter(), Counter()
        lat, frames = lat0, base
        i = 0
        while i < int(count):
            if delta and i % 5 == 0:
                lat = with_delta(lat0, rng)
                if lat is None:
                    break
                frames, _ = al.frames(lat)
                stat["lattices"] += 1
                if not len(frames):
                    stat["lattices without frames"] += 1
                    i += 5
                    continue
            i += 1
            try:
                fr, h, s = draw(lat, frames, rng)
            except ValueError:
                stat["no shift"] += 1
                continue
            kappa = int(rng.integers(3))
            m = ai.Index(lat, h, s, kappa)
            if m.trivial():
                stat["trivial element"] += 1
                continue
            r = m.roots()
            q, n = m.net()
            assert ai.gs(lat, q, n) < 1e-6
            stat["models"] += 1
            fam, ok, d = reading(lat, q, n, fr)
            free = in_span(lat, r, fr) == 8
            qnet[free, abs(fam[0])] += 1
            if ok and len({*map(abs, fam)}) == 1 and len(set(fam)) == 1:
                fams[free, abs(fam[0])] += 1
                if abs(fam[0]) % 2:
                    row = {
                        "case": ic,
                        "blocks": lat.kinds,
                        "n": lat.n,
                        "det I": lat.detI,
                        "delta": None
                        if lat.delta is None
                        else np.round(12 * lat.delta, 6).tolist(),
                        "h": np.round(h, 9).tolist(),
                        "s": np.round(s, 9).tolist(),
                        "kappa": kappa,
                        "families": abs(fam[0]),
                        "outside SU(5)": free,
                        "group [rank, roots, level, short]": group(lat, r),
                        "frame": [np.round(x, 7).tolist() for x in fr],
                    }
                    with open(log, "a", encoding="utf8") as fo:
                        fo.write(json.dumps(row) + "\n")
                    if free:
                        print(
                            "HIT", abs(fam[0]), row["group [rank, roots, level, short]"], flush=True
                        )
            if i % 50 == 0:
                al.guard()
        total.update({k: v for k, v in fams.items()})
        print(
            ic,
            lat0.kinds,
            "n",
            lat0.n,
            "det",
            lat0.detI,
            dict(stat),
            "| complete outside SU(5):",
            dict(sorted((k[1], v) for k, v in fams.items() if k[0])),
            "| inside:",
            dict(sorted((k[1], v) for k, v in fams.items() if not k[0])),
            "| net Q outside:",
            dict(sorted((k[1], v) for k, v in qnet.items() if k[0])),
            f"{time.time() - t0:.0f} s {al.memory():.0f} MB",
            flush=True,
        )
    print("total", {str(k): v for k, v in sorted(total.items())})


if __name__ == "__main__":
    main(*sys.argv[1:])
