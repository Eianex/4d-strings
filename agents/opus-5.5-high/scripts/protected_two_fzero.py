# ruff: noqa: E501
"""One integer programme for B8CDD4279DA2 (protected-two, points 2 and 5): the symmetry exact, D = 0, F = 0 term by term, REAL mass terms for every extra pair and rank-3 Yukawas.

On top of protected_two_real.py:
 - F = 0 term by term: a term of W with at most DEG neutral fields must have two factors off (counted with powers), so W = dW = 0 up to that degree for any coefficients.
   Stricter than F = 0: cancellations between terms of one F equation are not used;
 - mu: `cov` one covector forbids H_u L_j at every order; `free` no condition; `delay=M` no real H_u L_j term with fewer than M vevs for any L_j the symmetry allows;
 - `two`: both components of a hidden doublet may be on. Then D = 0 needs all hidden generators: solved afterwards numerically (pv.solve_d) on the fields that are on.
Conditions can be dropped one by one with WHAT to see which one makes the programme impossible (list as in protected_two_real.py).
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl OUT.jsonl KMASS KYUK DEG MU[,two] SECONDS WHAT KEY:POINT:H_u:H_d ...
"""

import json
import sys
import threading
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import protected_two_all_on as ao
import protected_two_real as re2
import protected_two_sets as p2
import wide_proton_scan as ws
import wide_proton_set as st

L, HU = ps.L, ps.HU
_init = pv.Vacuum.__init__


def vacuum(self, f, g, s, y, kmax):
    """pv.Vacuum with the larger tables of protected_two_all_on.deeper when kmax > 6."""
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    _init(self, f, g, s, y, min(kmax, 4))
    self.k = kmax
    ao.deeper(self.st, kmax)


pv.Vacuum.__init__ = vacuum


def watch(limit=195):
    import ctypes  # noqa: PLC0415

    def run():
        while True:
            if cm.memory() > limit:
                print("over", limit, "MB: stopped", flush=True)
                ctypes.windll.kernel32.TerminateProcess(ctypes.windll.kernel32.GetCurrentProcess(), 9)
            time.sleep(2)

    threading.Thread(target=run, daemon=True).start()


def superpotential(t, deg):
    """[Counter of positions] of the terms of W with 3 to deg neutral fields, all rules."""
    out = []
    for d in range(3, deg + 1):
        for q in t.v.st.monomials((), np.zeros(22, int), d, d):
            if t.v.term((), (), q, []):
                out.append(Counter(q))
    return out


def add_f(p, w):
    for c in w:
        n = sum(c.values())
        p.add([p.s[i] for i in c], [float(k) for k in c.values()], -np.inf, n - 2)


def add_delay(p, t, m, h, order):
    for j in co.sets(m, L):
        if m.ok(h, j):
            for k, s in t((h, j), order - 1):
                if k < order:
                    p.add([p.s[i] for i in s], 1, -np.inf, len(s) - 1)


def full_d(m, on):
    """D = 0 for every hidden generator with all fields of `on` free: (residual, generators left) or None."""
    g, at = m.g, {c: k for k, c in enumerate(m.g.s)}
    z = pv.solve_d(g, sorted(at[i] for i in on))
    return z and (z[1], z[2])


def f_left(w, on):
    """Terms that violate F = 0 term by term for the positions `on`."""
    return sum(sum(k for i, k in c.items() if i not in on) < 2 for c in w)


def main(defs, wide, scan, out, kmass, kyuk, deg, mu, seconds, what, *which):
    watch()
    kmass, kyuk, deg, seconds = int(kmass), int(kyuk), int(deg), float(seconds)
    mode = set(mu.split(","))
    delay = next((int(x.split("=")[1]) for x in mode if x.startswith("delay")), 0)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(scan, encoding="utf8"))}
    last = None
    for z0 in which:
        key, point, hu, hdn = z0.split(":")
        if last != (key, point):
            rf.FULL, rf.EVEN, rf.ODD = rf.sums()
            n, x = known[key]
            f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
            g, last = ps.Group(f), (key, point)
            m = st.model(f, g, key)
            at = {tuple(c): j for j, c in enumerate(g.comp)}
            m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in rows[key]["points"][int(point)]["set"]]))
            p2.Programme.roots, p2.Programme.rng = p2.breaking(m), None
            t = re2.Terms(m, max(kmass, kyuk, delay, (deg + 1) // 2))
            if "two" in mode:
                t.mult = list(range(len(m.vev)))
            w = superpotential(t, deg)
            print(key, point, "invariant", len(m.vev), "terms of W by degree", dict(sorted(Counter(sum(c.values()) for c in w).items())), round(cm.memory()), "MB", flush=True)
            idx = {m.name(i): i for i in range(len(g.comp))}
        h = idx[hu]
        block = [(h, b) for b in co.sets(m, L) if m.ok(h, b)]
        for hd in [idx[hdn]] if hdn != "*" else [b for _, b in block]:
            for group in what.split("+"):
                t0, wh = time.time(), set(group.split(",")) | (set() if "cov" in mode else {"nomu"})
                p = re2.build(m, t, h, hd, wh, kmass, kyuk)
                tag = f"{key}:{point} H_u {hu} H_d {m.name(hd)} {mu} F{deg} K{kmass},{kyuk} {group}"
                if isinstance(p, str):
                    print(tag, "IMPOSSIBLE: not enough entries of", p, flush=True)
                    continue
                if "two" in mode:
                    free_pairs(p, m)
                add_f(p, w)
                if delay:
                    add_delay(p, t, m, h, delay)
                z, on = p.solve(seconds, 0.02)
                k = Counter() if on is None else Counter((a, o) for e, a, o, _ in p.every if p.sol[e] > 0.5)
                orders = {a: sorted(o for (b, o), c in k.items() if b == a for _ in range(c)) for a in dict.fromkeys(a for a, _ in k)}
                print(tag, "size", len(p.lo), len(p.l), z, None if on is None else (len(on), "vevs"), orders, round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
                if on is None or "all" not in wh:
                    continue
                report(m, t, w, h, on, max(kmass, kyuk), mode, out, {"key": key, "point": int(point), "H_u": hu, "H_d asked": m.name(hd), "mode": mu, "F degree": deg, "orders in the programme": orders})


def free_pairs(p, m):
    """Removes the rows `one component of each multiplet`."""
    by = {}
    for k, i in enumerate(m.vev):
        by.setdefault(m.g.comp[i][0], []).append(p.s[k])
    todo = {tuple(v) for v in by.values() if len(v) > 1}
    rows = {}
    for r, c in zip(p.ri, p.ci, strict=True):
        rows.setdefault(r, []).append(c)
    for r, c in rows.items():
        if tuple(c) in todo and p.lo[r] == 0 and p.hi[r] == 1:
            p.hi[r] = len(c)


def report(m, t, w, h, on, kmax, mode, out, head):
    g = m.g
    pos, at = {i: j for j, i in enumerate(g.s)}, {i: k for k, i in enumerate(m.vev)}
    s = sorted(pos[i] for i in on)
    comps = [g.comp[i][0] for i in on]
    e = dict(head)
    if len(set(comps)) < len(comps):
        e["D with all generators (residual, generators left)"] = full_d(m, on)
        fl = s
    else:
        fl = g.flat(s)
        if fl is None or len(fl) < len(s):
            e["flat part"] = fl and len(fl)
            fl = fl or s
    e |= st.evaluate(m, fl, kmax, h)
    e["F terms violated"] = f_left(w, {at[i] for i in on})
    e["mu, first order with each L"] = {m.name(j): next((k for k, q in t((h, j), kmax) if q <= {at[i] for i in on}), None) for j in co.sets(m, L) if m.ok(h, j)}
    if "cov" in mode:
        c = st.certificate(m, fl, [(h, b) for b in co.sets(m, L) if m.ok(h, b)])
        e["exact covector"] = c and [str(v) for v in c]
    with open(out, "a", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(e, separators=(",", ":"), default=int) + "\n")
    print("    ", len(fl), "vevs, missing", e["pairs without mass"], e["mass ranks by order"], [(st.wy.short(q), q["up"]["rank up to k vevs"], q["down"]["rank up to k vevs"], q["lepton"]["rank up to k vevs"]) for q in e["Higgs"]], "group", e["group"], e["grade"],
          "exact D", e["exact D-flat"], e.get("D with all generators (residual, generators left)"), "roots", e["roots left"], "mu", e["mu, first order with each L"], "F bad", e["F terms violated"], round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
