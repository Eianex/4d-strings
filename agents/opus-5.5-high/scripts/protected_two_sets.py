# ruff: noqa: E501
"""Point 2 of protected-two: many sets with the symmetry kept, mu of the top's H_u forbidden by one covector, all pairs and rank-3 Yukawas allowed by charges, then real terms.

Integer programme of a2cubed_51_cone.py / wide_proton_set.py with three additions: every hidden root must be broken by some vev that is on; random costs that switch vevs ON
(many different sets, the larger the better for the real terms); optionally only some conditions (to find which one fails first).
Each set is then checked with exact |v|^2, an exact integer covector and all selection rules with at most K vevs (wide_proton_yukawa.Light, random coefficients).
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl OUT.jsonl K SECONDS SEEDS KEY:POINT[:H_u[:H_d]] ...
     SEEDS = 0: only the yes / no table for each H_u and H_d.
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import numpy as np
import wide_proton_scan as ws
import wide_proton_set as st

L, HU = ps.L, ps.HU


def breaking(m):
    """[[positions in m.vev that a hidden root does not annihilate]] for every root outside the Standard Model."""
    f, g, out = m.f, m.g, []
    sm = {tuple(s * (i * f.sm[0] + j * f.sm[1])) for s in (1, -1) for i, j in ((1, 0), (0, 1), (1, 1))} | {tuple(f.sm[2]), tuple(-f.sm[2])}
    for r in f.roots:
        if tuple(r) in sm:
            continue
        k = []
        for n, i in enumerate(m.vev):
            a, h = g.comp[i]
            q = f.mult[a]["high"]
            have = {tuple(v) for v in q.tolist()}
            if abs(f.lat.ip(q[h], r)) > 1e-3 or tuple((q[h] + r).tolist()) in have or tuple((q[h] - r).tolist()) in have:
                k.append(n)
        out.append(k)
    return out


class Programme(co.Programme):
    """The one of a2cubed_51_cone with the roots broken and random costs. st.programme builds it through co.Programme."""

    rng, roots, gain = None, [], 0.0

    def __init__(self, m, **k):
        super().__init__(m, **k)
        for r in Programme.roots:
            self.add([self.s[n] for n in r], 1, 1, np.inf)
        if Programme.rng is not None:
            for n in self.s:
                self.cost[n] = -Programme.gain * Programme.rng.random()


def grow(m, y, on, rng, tries=30):
    """D-flat sets, one component of each multiplet, among the invariant vevs with Y >= 0: `on` first, the others at random. The largest that breaks every root."""
    g, at = m.g, {c: k for k, c in enumerate(m.g.s)}
    good = [i for i in m.vev if float(y @ np.r_[m.qf[i], m.rf[i]]) >= -1e-9]
    best = None
    for t in range(tries):
        v = {g.comp[i][0]: i for i in on} if t % 2 == 0 else {}
        for i in rng.permutation(good):
            v.setdefault(g.comp[i][0], int(i))
        s = g.flat(sorted(at[i] for i in v.values()))
        if s and not pv.roots_left(g, s) and (best is None or len(s) > len(best)):
            best = s
    return best


def main(defs, wide, scan, out, kmax, seconds, seeds, *which):
    kmax, seconds, seeds = int(kmax), float(seconds), int(seeds)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(scan, encoding="utf8"))}
    co.Programme = Programme
    last = None
    for w in which:
        key, point, *sel = w.split(":")
        if last != key:
            n, x = known[key]
            f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
            g, last = ps.Group(f), key
            m = st.model(f, g, key)
            at = {tuple(c): j for j, c in enumerate(g.comp)}
        s = [g.s.index(at[tuple(c)]) for c in rows[key]["points"][int(point)]["set"]]
        gens = pv.kept(g, s)
        m.symmetry(gens)
        Programme.roots = breaking(m)
        cub = m.cubic_up()
        print(key, point, "invariant", len(m.vev), "roots", len(Programme.roots), "cubic up", [[m.name(i) for i in c] for c in cub], flush=True)
        for h in sorted({c[2] for c in cub}):
            if sel and m.name(h) != sel[0]:
                continue
            block = [(h, b) for b in co.sets(m, L) if m.ok(h, b)]
            hds = [b for _, b in block] or co.sets(m, L)
            Programme.rng = None
            if not seeds:
                t0 = time.time()
                line = {"protected": st.programme(m, h, None, seconds, False, False)[0]}
                for hd in hds:
                    line[m.name(hd)] = [st.programme(m, h, hd, seconds, a, b)[0] for a, b in ((True, False), (False, True), (True, True))]
                print("  H_u", m.name(h), "H_d: [masses, Yukawas, both]", line, round(time.time() - t0), "s", flush=True)
                continue
            for hd in hds:
                if len(sel) > 1 and m.name(hd) != sel[1]:
                    continue
                for seed in range(seeds):
                    t0 = time.time()
                    Programme.rng, Programme.gain = np.random.default_rng(seed), (0.0, 1.0)[seed > 0]
                    z, on, y = st.programme(m, h, hd, seconds)
                    if on is None:
                        print("  H_u", m.name(h), "H_d", m.name(hd), seed, z, round(time.time() - t0), "s", flush=True)
                        if z.startswith("impossible"):
                            break
                        continue
                    fl = grow(m, y, on, np.random.default_rng(seed))
                    if fl is None:
                        print("  H_u", m.name(h), "H_d", m.name(hd), seed, z, len(on), "vevs, but no flat set that breaks all", flush=True)
                        continue
                    e = st.evaluate(m, fl, kmax, h)
                    c = st.certificate(m, fl, block)
                    e |= {"key": key, "point": int(point), "H_u": m.name(h), "H_d asked": m.name(hd), "seed": seed, "exact covector": c and [str(v) for v in c]}
                    with open(out, "a", encoding="utf8", newline="\n") as fo:
                        fo.write(json.dumps(e, separators=(",", ":"), default=int) + "\n")
                    print("  H_u", m.name(h), "H_d", m.name(hd), seed, len(on), "->", len(fl), "vevs, missing", e["pairs without mass"], {k: v for k, v in e["mass ranks by order"].items()}, [st.wy.short(q) for q in e["Higgs"]],
                          "group", e["group"], "exact", e["exact D-flat"], c is not None, round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
