"""Parity of the complete families and the pair X = (3, 2, -5/6) (task odd-families).

Class: Z2 x Z6 with the exchange x at rest on the right; right twist Z6-II (z6ii_rest_index.py) or
Z6-I (the same index with the other right table). Needs the scripts z6ii_rest_*.py and
data/z6ii_rest_right.json of opus-5.5-high/local-z6ii-rest @ 451ea959 in the path.
`scan`   seeded sample of z6ii_rest_scan.models; per reading outside SU(5) without net exotics:
         F/2 a root of the N = 4 quotient by x?, net (Q, u, d, L, e) by sector x^a eta^b.
`table`  X = states of charge +-F/2 in any sector; counts of rule S: N, k of N(1,1,1,1,1) +
         k(0,-1,1,-2,1) against X.
`engine` exact modular engine (z6ii_rest_engine.py) on stored rows, twist Z6-I.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE scan I|II CASE MODELS SEED OUT [delta]
     ... table I|II OUT [OUT ...]      (OUT starts with the letter of the case)
     ... engine ROWS.json [row ...]
     ... z6i TYPES STEP START   (one generator, Z6-I: types "9,12" of data/e6_z6i_class.json)
"""

import json
import sys
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path

import e6_z6i_scan as sc
import numpy as np
import z3xz6_check_spectrum as cs
import z3xz6_index as zx
import z6ii_rest_index as zr
import z6ii_rest_scan as zs


def use_z6i():
    """Replace the right-moving half of z6ii_rest_index.py by the one of the twist Z6-I."""

    @lru_cache(None)
    def right():
        m = cs.Model.__new__(cs.Model)
        ((_, v, r),) = cs.right_shifts("Z6-I")[0]
        m.vr = np.array([[float(a) for a in v]])
        m.r = np.array([[float(a) for a in r]])
        return m

    zr.right = right
    zr.table.cache_clear()
    zr.DATA = Path(tempfile.gettempdir()) / "odd_families_right_z6i.json"
    if not zr.DATA.exists():
        zr.DATA.write_text(json.dumps([zr.compute_table(b) for b in range(6)]))


def by_sector(m):
    """{(a, b): (charges, net left-handed number)}."""
    out = {}
    for a in (0, 1):
        for b in range(6):
            qs, ns = [], []
            for s in (-0.5, 0.5):
                q, n = m.states(a, b, s)
                qs.append(sc.euclid(q[n > 0]))
                ns.append(-2 * s * n[n > 0] / 2)
            out[a, b] = np.vstack(qs), np.concatenate(ns)
    return out


def scan(case, count, seed, out, *more):
    sp, rng, stat = sc.space(case), np.random.default_rng(int(seed)), Counter()
    last, done = None, 0
    with open(out, "w", encoding="utf8") as fo:
        for _, delta, d, h, k, fv in zs.models(sp, rng, "delta" in more, stat):
            if done >= int(count):
                break
            m = zr.Model(case, d, h, k, delta)
            if m.extra_gravitini():
                continue
            done += 1
            if done % 25 == 0:
                zx.free_memory()
            fr = zs.frames_of(m.vectors()[0], *fv, (m.h.ravel(), m.x.ravel()))
            if fr:
                r = m.vectors()[0]
                fr = [x for x, y in zip(fr, sc.roots_in_span(r, fr) == 8, strict=True) if y]
            if not fr:
                continue
            q, n = m.net()
            assert zx.gs(case, q, n) < 1e-6, "Green-Schwarz"
            if last is not d:
                last = d
                roots = zs.twisted_roots(zr.Model(case, d, np.zeros(24), 0, delta))[0]
            parts = np.array([sc.weight_counts(x, 2 * y, fr) for x, y in by_sector(m).values()])
            seen = set()
            for i, f in enumerate(fr):
                if not sc.is_exact(sc.reading(q, n, f))[1]:
                    continue
                root = bool((np.abs(roots - f[3] / 2).max(1) < 1e-5).any())
                key = root, parts[:, i].tobytes()
                if key in seen:
                    continue
                seen.add(key)
                row = {"m": done, "root": root, "P2": parts[:, i].tolist(), "k": k,
                       "d": np.round(216 * d).astype(int).tolist(),
                       "h": np.round(216 * h).astype(int).tolist(),
                       "delta": None if delta is None
                       else np.round(216 * delta).astype(int).tolist(),
                       "fr": [np.round(y, 7).tolist() for y in f]}
                fo.write(json.dumps(row) + "\n")
    print(done, "models", dict(stat))


def x_sectors(m, f):
    """b of the sectors eta^b, b = 0..3, with a massless fermion of charge +-F/2."""
    out = set()
    for a in (0, 1):
        for b in range(4):
            for s in (-0.5, 0.5):
                q, n = m.states(a, b, s)
                q = sc.euclid(q[n > 1e-6])
                if len(q) and min(np.abs(q - f / 2).max(1).min(),
                                  np.abs(q + f / 2).max(1).min()) < 1e-5:
                    out.add(b)
    return tuple(sorted(out))


def table(*files):
    rule, fam, last, m = Counter(), Counter(), None, None
    for name in files:
        for i, line in enumerate(open(name, encoding="utf8")):
            r = json.loads(line)
            w = np.round(np.array(r["P2"]).sum(0) / 2).astype(int)
            n, k = int(w[0]), int(w[4] - w[0])
            assert w.tolist() == [n, n - k, n + k, n - 2 * k, n + k]
            if (name, r["m"]) != last:
                last = name, r["m"]
                if i % 50 == 0:
                    zx.free_memory()
                d, h = (np.array(r[x]) / 216 for x in "dh")
                dl = None if r["delta"] is None else np.array(r["delta"]) / 216
                m = zr.Model(Path(name).name[0], d, h, r["k"], dl)
            x = x_sectors(m, np.array(r["fr"][3]))
            rule[f"X in {x}", "N odd" if n % 2 else "N even", f"k = {k % 4} mod 4"] += 1
            assert k % 2 == 0 and not (x and k % 4), "rule S (a)"
            assert not (n % 2 and not x and k % 4 != 2), "rule S (b)"
            if k == 0:
                fam["X" if x else "no X", abs(n)] += 1
    for c in (rule, fam):
        for key in sorted(c, key=str):
            print(key, c[key])


def engine(rows, *pick):
    from fractions import Fraction as Fr

    import e6_next_class as nc
    import z6ii_rest_engine as en

    model = nc.model
    nc.model = lambda case, _: model(case, "Z6-I")
    en.VT = (Fr(0), Fr(1, 6), Fr(1, 6), Fr(-1, 3))
    data = json.load(open(rows, encoding="utf8"))
    data = data.get("models", data) if isinstance(data, dict) else data
    for i in map(int, pick or range(len(data))):
        en.report(data[i])


def z6i(which, step, start):
    """Rule S in the class with one generator (the exchange inside a Z6-I twist)."""
    import e6_z6i_index as zi
    import e6_z6i_types as ty

    data = Path(__file__).parents[1] / "data/e6_z6i_class.json"
    types, rule = json.loads(data.read_text())["invariant lattices"], Counter()
    for t in map(int, which.split(",")):
        rec = types[t]
        case, p, c = rec["case A"] or rec["case B"]
        for _, lat, hs in ty.source([t], {t: (case, p, c)}, {t: rec["roots"]}):
            famb, feu = lat.f_vectors()
            for h in hs[int(start) :: int(step)]:
                fh = famb @ sc.G24 @ h
                r = sc.unbroken(lat, h)
                fr = sc.frames(r, feu[np.abs(fh - np.round(fh)) < 1e-6])
                fr = [x for x, y in zip(fr, sc.roots_in_span(r, fr) == 8, strict=True) if y
                      ] if fr else []
                if not fr:
                    continue
                m = zi.Model(case, h, lat.delta, lat.m)
                m.dd = lat.d1
                q, n = sc.net_index(m)
                ch = np.vstack([sc.euclid(x) for x, _ in m.chiral().values()])
                for f in fr:
                    w, only = sc.is_exact(sc.reading(q, n, f))
                    if only:
                        k = int(w[4] - w[0])
                        x = min(np.abs(ch - e * f[3] / 2).max(1).min() for e in (1, -1)) < 1e-5
                        rule["X" if x else "no X", "N odd" if w[0] % 2 else "N even",
                             f"k = {k % 4} mod 4", "k = 0" if k == 0 else ""] += 1
    for key in sorted(rule):
        print(key, rule[key])


if __name__ == "__main__":
    what, *args = sys.argv[1:]
    if what == "z6i":
        z6i(*args)
        sys.exit()
    if what == "engine" or args.pop(0) == "I":
        use_z6i()
    {"scan": scan, "table": table, "engine": engine}[what](*args)
