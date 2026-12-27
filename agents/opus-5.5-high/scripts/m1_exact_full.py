# ruff: noqa: E501
r"""Zeros of F to every degree on a set of vevs of 551D40AD725A, and the top Yukawa raised along them (task m1-exact).

The program m1_m4_vacuum.py holds the terms of W to degree 8; the equations that only appear later (m1_exact_high.py) are added here with their first terms, one number per hidden invariant.
Then: zeros from random starts, smallest largest vev, and from there a walk along the zeros that raises the up Yukawa of the light Higgs (the down one under 1) while the sum of |terms of F| of degree 5 and more stays under
CUT (a list, 0.1,0.3) times the one of degree 3 and 4 (exact terms).
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json HIGH.json KEY OUT.json DRAWS STARTS CUT [MASS YUK]
"""

import json
import sys
import time
from collections import defaultdict
from fractions import Fraction

import m1_exact_zeros as ez
import m1_m4_physics as ph
import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np


def full(p, late, seed):
    """Add the late equations: {field: [monomial words]}; a number per invariant of the multiplets.  Terms of these equations already in the program (degree over 8) give way to the listed ones."""
    c, n = p.t.c, p.t.n
    old = [i for i, f in enumerate(p.f) if c.name[f] not in late]
    p.k, p.e, p.f, p.c, p.known = p.k[old], p.e[old], [p.f[i] for i in old], [p.c[i] for i in old], [p.known[i] for i in old]
    at = {c.name[j]: i for i, j in enumerate(p.t.on)}
    rows = defaultdict(list)
    for f, z in late.items():
        for w in z.get("words", []):
            e = np.zeros(n, int)
            for x in w.split():
                a, _, b = x.partition("^")
                e[at[a]] += int(b or 1)
            fl = [c.name.index(f), *(p.t.on[i] for i in np.repeat(np.arange(n), e))]
            rows[tuple(sorted(c.comp[j][0] for j in fl))].append((c.name.index(f), e, c.vector(fl), len(fl)))
    p.k, p.e, new = list(p.k), list(p.e), 0
    for ids, r in sorted(rows.items()):
        rng = np.random.default_rng([seed, *ids])
        z = rng.normal(size=len(r[0][2])) + 1j * rng.normal(size=len(r[0][2]))
        v = np.array([x[2] for x in r], float)
        z = z / max(np.abs(v @ z).max(), 1e-12) * (mv.GST * mv.LAM) ** (r[0][3] - 3)
        for f, e, w, k in r:
            if abs(np.array(w, float) @ z) < 1e-9:
                continue
            p.k.append(k)
            p.f.append(f)
            p.e.append(e.astype(float))
            p.c.append([(complex(a), Fraction(float(b)).limit_denominator(20736)) for a, b in zip(z, w, strict=True) if b])
            p.known.append(False)
            new += 1
    p.k, p.e = np.array(p.k), np.array(p.e)
    p.rows = sorted(set(p.f))
    p.r, p.ne = np.array([p.rows.index(z) for z in p.f], int), len(p.rows)
    p.val = np.array([sum(a * float(y) for a, y in z) for z in p.c])
    p.w = np.ones(len(p.k))
    return new


def drop(p, name):
    """Leave out the equation of one field that the others imply: a broken hidden generator T gives sum_f F_f (T v)_f = 0 over the fields f whose partner has a vev, exactly and degree by degree.
    Needed when the terms of a late equation are not cut at the same degree as those of its partners."""
    old = [i for i, f in enumerate(p.f) if p.t.c.name[f] != name]
    p.k, p.e, p.val, p.w = p.k[old], p.e[old], p.val[old], p.w[old]
    p.f, p.c, p.known = [p.f[i] for i in old], [p.c[i] for i in old], [p.known[i] for i in old]
    p.rows = sorted(set(p.f))
    p.r, p.ne = np.array([p.rows.index(z) for z in p.f], int), len(p.rows)


def poly(x, H, most, types=("Q", "u", "H")):
    """Terms of the Yukawas with the light H: (entry, exponents, coefficient)."""
    p, m, c = x.p, x.p.ct.m, x.c
    b = m.lattice(p.t.on)
    red, out = lambda v: ez.reduce(b, v), []
    h = c.name.index(H)
    st = {t: [j for j, q in enumerate(c.type) if q == t] for t in types}
    for i in st[types[0]]:
        for j in st[types[1]]:
            if red(m.x[i] + m.x[j] + m.x[h]) != red(m.t):
                continue
            for k in range(most + 1):
                for r in p.t.rows([i, j, h], k):
                    a = x.coef([i, j, h, *(p.t.on[q] for q in r)], 3)
                    if abs(a) > 1e-12:
                        out.append(((i, j), np.bincount(np.asarray(r, int), minlength=p.t.n), a))
    return out


def ratio(p, y):
    n = p.t.n
    w = np.abs(np.exp(p.e @ (y[:n] + 1j * y[n:])) * p.val)
    lo, hi = p.k < 5, p.k > 4
    s, t = w[lo].sum(), w[hi].sum()
    return t / s, (w[hi] @ p.e[hi]) / max(t, 1e-300) - (w[lo] @ p.e[lo]) / s


def calm(p, y, steps=300):
    """Along the zeros to the least ratio (terms of degree 5 and more over those of degree 3 and 4)."""
    return lift(p, y, [((0, 0), np.zeros(p.t.n), 1.0)], 1e-4, steps)[0]


def lift(p, y, mon, cut, steps=300, least=2e-3, most=0.6, held=None, cap=1.0):
    """Raise the sum of |Y|^2 along the zeros with ratio < cut, vevs between LEAST and MOST and the sum of |Y|^2 of the terms HELD under CAP^2."""
    n = p.t.n

    def pack(mon):
        keys = sorted({k for k, _, _ in mon})
        return len(keys), np.array([keys.index(k) for k, _, _ in mon]), np.array([z for _, z, _ in mon], float), np.array([z for _, _, z in mon])

    def norm(z, y):
        k, r, e, a = z
        w = np.exp(e @ (y[:n] + 1j * y[n:])) * a
        f = np.zeros(k, complex)
        np.add.at(f, r, w)
        s = (np.abs(f) ** 2).sum()
        return s, np.concatenate([(2 * (np.conj(f[r]) * w)[:, None] * e).real.sum(0), (2 * (np.conj(f[r]) * 1j * w)[:, None] * e).real.sum(0)]) / s / 2

    up, hold = pack(mon), pack(held) if held else None

    def goal(y):
        s, g = norm(up, y)
        q, dq = ratio(p, y)
        v = np.log(s) / 2
        over = np.log(q / cut)
        if over > 0:
            v -= 10 * over**2
            g[:n] -= 20 * over * dq
        if hold:
            t, h = norm(hold, y)
            if t > cap**2:
                v -= 10 * (np.log(t / cap**2) / 2) ** 2
                g -= 20 * np.log(t / cap**2) / 2 * h
        lo, hi = np.maximum(np.log(least) - y[:n], 0), np.maximum(y[:n] - np.log(most), 0)
        v -= 5 * (lo**2).sum() + 5 * (hi**2).sum()
        g[:n] += 10 * lo - 10 * hi
        return v, g, np.sqrt(s)

    rate, best = 0.2, (y, *goal(y))
    for _ in range(steps):
        _, j = p.every(best[0])
        _, s, w = np.linalg.svd(j)
        z = w[int((s > 1e-8 * s[0]).sum()) :]
        d = z.T @ (z @ best[2])
        if np.abs(d).max() < 1e-4:
            break
        new = p.newton(best[0] + rate * d / np.abs(d).max())
        g = goal(new) if new is not None else None
        if g is None or g[0] < best[1] + 1e-6:
            rate /= 2
            if rate < 1e-4:
                break
            continue
        best, rate = (new, *g), min(0.4, rate * 1.3)
    return best[0], float(best[3])


def main(labels, fields, cache, high, key, out, draws, starts, cut, nm=7, ny=5):
    hi, t0, res = json.load(open(high))[key], time.time(), {"key": key, "draws": []}
    names = res["names"] = hi["names"]
    for s in range(1, int(draws) + 1):
        p = ez.problem(labels, fields, cache, names, s)
        first = p.ne
        new = full(p, hi["late equations"], s)
        z = p.solve(int(starts), 7, log=False, up=1.0)
        print("draw", s, "equations", first, "and late ones to", p.ne, "terms", len(p.k), "of them late", new, "| zeros", len(z), "of", starts, f"{time.time() - t0:.0f} s", flush=True)
        low, pool = None, []
        for _, y in z[:12]:
            y = calm(p, p.small(y, steps=250))
            pool.append(y)
            if low is None or ratio(p, y)[0] < ratio(p, low)[0]:
                low = y
        if low is None:
            res["draws"].append({"draw": s, "zeros": 0})
            continue
        r = {"draw": s, "zeros": len(z), "of": int(starts), "first equations": first, "equations": p.ne}
        for tag in ("controlled", *(f"top raised, ratio {q}" for q in cut.split(","))):
            if tag != "controlled":
                H = r["controlled"]["Yukawas"] and r["controlled"]["Yukawas"]["H_u"]
                if not H:
                    break
                x = ph.Physics(labels, None, 0, 100, True, p)
                from m1_exact_physics import Point

                q = Point(labels, p, low, 100, int(nm), 0)              # the light H is a mixture inside one class: its largest part
                w = [(abs(q.li["H"][i, k]), q.c.name[j]) for k in range(q.li["H"].shape[1]) for i, j in enumerate(q.st["H"]) if q.c.name[j] in H]
                mon = poly(x, max(w)[1], int(ny))
                if not mon:
                    break
                held = poly(x, r["controlled"]["Yukawas"]["H_d"][-1], int(ny), ("Q", "d", "L"))
                lim = float(tag.split()[-1])
                pts = [lift(p, y, mon, lim, held=held) for y in [low, *pool]]
                y = max(pts, key=lambda q: q[1] if ratio(p, q[0])[0] < 1.2 * lim else -1)[0]
            else:
                y = low
            V, y = p.sharp(y)
            f = ez.co.facts(p, V, y)
            r[tag] = f | {"vevs": [[float(y[i]), float(y[p.t.n + i])] for i in range(p.t.n)]} | ez.matter(labels, p, y, int(nm), int(ny))[0]
            q = r[tag]["Yukawas"] or {}
            print("  ", tag, "V", mp.nstr(V, 3), "largest", round(f["largest vev"], 3), "least", round(f["least vev"], 4), "ratio", round(ratio(p, y)[0], 3), f["sum of |terms of F| by degree"], "\n      H", q.get("H_u"), q.get("H_d"), "up", q.get("up"), "down", q.get("down"), "lep", q.get("leptons"), "| without mass", r[tag]["without mass"], "| least", {a: v[-1] for a, v in r[tag]["masses"].items() if v}, f"{time.time() - t0:.0f} s", flush=True)
        res["draws"].append(r)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
